"""
fastspecfit.fastspecfit
=======================

See sandbox/running-fastspecfit for examples.

"""
import os, sys, time
import numpy as np

from astropy.table import Table

from fastspecfit.logger import log
from fastspecfit.modes import get_mode
from fastspecfit.options import add_fitting_options, add_version_option, check_fitting_options, get_dust_slope_bounds, get_tauv_bounds
from fastspecfit.singlecopy import sc_data, _initialize_sc_data
from fastspecfit.util import (
    BoxedScalar, MPPool, FLUXCAL_UNCERTAINTY, NMONTE_DEFAULT, SMOOTH_KNOT_SPACING, fsftime)
from fastspecfit.templates import Templates, VDISP_NOMINAL, VDISP_BOUNDS, TAUV_BOUNDS, DUST_SLOPE
from fastspecfit.cosmo import build_cosmology

# Maximum number of times to look for absorption on top of the emission lines, and
# how many new pixels are needed to look again.
MAXITER_ABSORPTION, MINPIX_ABSORPTION = 3, 50


def make_init_sc_args(args, mode='fastspec'):
    """Build the sc_data.initialize() kwargs from a parsed args Namespace.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments (from :func:`parse` or from
        ``mpi-fastspecfit``).
    mode : str or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Defaults to ``'fastspec'``.

    Returns
    -------
    dict
        Keyword arguments suitable for ``sc_data.initialize(**...)``.

    """
    return {
        'emlines_file':      getattr(args, 'emlinesfile', None),
        'constraints_file':  getattr(args, 'constraintsfile', None),
        'optional_lines':    getattr(args, 'optional_lines', True),
        'fphotofile':        getattr(args, 'fphotofile', None),
        'mode':              mode,
        'ignore_photometry': getattr(args, 'ignore_photometry', False),
        'template_file':     getattr(args, 'templates', None),
        'template_version':  getattr(args, 'templateversion', None),
        'template_imf':      getattr(args, 'imf', None),
        'log_verbose':       getattr(args, 'verbose', False),
        'vdisp_nominal':     getattr(args, 'vdisp_nominal', VDISP_NOMINAL),
        'vdisp_bounds':      getattr(args, 'vdisp_bounds', VDISP_BOUNDS),
        'mapdir':            getattr(args, 'mapdir', None),
        'cosmology':         build_cosmology(getattr(args, 'cosmology', None), args),
    }


def parse(options=None, rank=0):
    """Parse input arguments to fastspec and fastphot scripts.

    Parameters
    ----------
    options : list of str or None, optional
        Command-line argument strings. If ``None``, reads from ``sys.argv``.
    rank : int, optional
        MPI rank of the calling process, used to suppress log output on
        non-zero ranks. Defaults to 0.

    Returns
    -------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments.

    """
    import argparse, sys

    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    add_version_option(parser)

    io_group = parser.add_argument_group('I/O and parallelism')
    io_group.add_argument('redrockfiles', nargs='+', help='Full path to input redrock file(s).')
    io_group.add_argument('-o', '--outfile', type=str, required=True, help='Full path to output filename (required).')
    io_group.add_argument('--mp', type=int, default=1, help='Number of multiprocessing threads per MPI rank.')

    target_group = parser.add_argument_group('Target selection')
    target_group.add_argument('-n', '--ntargets', type=int, help='Number of targets to process in each file.')
    target_group.add_argument('--firsttarget', type=int, default=0, help='Index of first object to to process in each file, zero-indexed.')
    target_group.add_argument('--targetids', type=str, default=None, help='Comma-separated list of TARGETIDs to process.')
    target_group.add_argument('--input-redshifts', type=str, default=None, help='Comma-separated list of input redshifts corresponding to the (required) --targetids input.')
    target_group.add_argument('--input-seeds', type=str, default=None, help='Comma-separated list of input random-number seeds corresponding to the (required) --targetids input.')

    data_group = parser.add_argument_group('Data locations')
    data_group.add_argument('--redux_dir', type=str, default=None, help='Optional full path $DESI_SPECTRO_REDUX.')
    data_group.add_argument('--specprod', type=str, default=None, help="""Optional override of the on-disk spectroscopic
        production directory name under --redux_dir, when it differs from the SPECPROD dependency recorded in the
        Redrock/coadd file headers (e.g., a relocated or "mini" production tree).""")
    data_group.add_argument('--redrockfile-prefix', type=str, default='redrock-', help='Prefix of the input Redrock file name(s).')
    data_group.add_argument('--specfile-prefix', type=str, default='coadd-', help='Prefix of the spectral file(s).')
    data_group.add_argument('--qnfile-prefix', type=str, default='qso_qn-', help='Prefix of the QuasarNet afterburner file(s).')

    add_fitting_options(parser)

    debug_group = parser.add_argument_group('Debugging')
    debug_group.add_argument('--debug-plots', action='store_true', help='Generate a variety of debugging plots (written to $PWD).')
    debug_group.add_argument('--verbose', action='store_true', help='Be verbose (for debugging purposes).')

    if options is None:
        options = sys.argv[1:]

    args = parser.parse_args(options)

    if rank == 0:
        log.info(f'fastspec {" ".join(options)}')

    check_fitting_options(args)
    for option in ('input_redshifts', 'input_seeds'):
        if getattr(args, option) is not None and args.targetids is None:
            errmsg = f'{option} requires targetids.'
            log.critical(errmsg)
            raise ValueError(errmsg)

    return args


def _mask_line_absorption(data):
    """Find absorption on top of the emission lines of a quasar, using the models
    from the previous fit, and add it to ``data['absorbed']``.

    Returns
    -------
    int
        Number of additional pixels.

    """
    from fastspecfit.continuum import ABSORPTION_BITS, combine_absorption, find_absorption

    wave, ivar, absorbed = np.hstack(data['wave']), np.hstack(data['ivar']), data['absorbed']
    good = ivar > 0.
    new = find_absorption(wave / (1. + data['redshift']), np.hstack(data['flux']),
                          data['continuummodel'] + data['emlinemodel'],
                          np.sqrt(ivar) * ((absorbed == 0) & ~data['forest']), data['camerapix'])
    new[new > 0] |= ABSORPTION_BITS['LINES']
    data['absorbed'] = combine_absorption(wave, absorbed | new, good, data['camerapix'])

    return np.count_nonzero((data['absorbed'] > 0) & (absorbed == 0) & good)


def _measure_absorption(data, emmodel):
    """Wavelengths and equivalent widths of the absorption in one spectrum.

    Parameters
    ----------
    data : dict
        Data, including the final mask, ``absorbed``.
    emmodel : :class:`astropy.table.Table`
        Best-fitting model of the coadded spectrum.

    Returns
    -------
    :class:`numpy.ndarray` [ninterval]
        Structured array; see :data:`fastspecfit.io.ABSORPTION_COLUMNS`.

    """
    from fastspecfit.continuum import get_absorption_intervals
    from fastspecfit.io import ABSORPTION_COLUMNS

    fullwave = np.hstack(data['wave'])
    intervals = get_absorption_intervals(fullwave, data['absorbed'],
                                         np.hstack(data['ivar']) > 0., data['camerapix'])
    out = np.zeros(len(intervals), dtype=[(name, dtype) for name, (dtype, _) in ABSORPTION_COLUMNS.items()])

    wave, flux, ivar = data['coadd_wave'], data['coadd_flux'], data['coadd_ivar']
    # Use the line model which was fit, not the one in emmodel, which does not have
    # any lines which were dropped because they are mostly absorbed.
    srt = np.argsort(fullwave) # the cameras overlap
    model = emmodel['CONTINUUM'].value[0] + emmodel['SMOOTHCONTINUUM'].value[0] + \
        np.interp(wave, fullwave[srt], data['emlinemodel'][srt])
    dwave = np.gradient(wave) / (1. + data['redshift']) # rest frame
    for row, (lo, hi, bits) in zip(out, intervals):
        row['WAVEMIN'], row['WAVEMAX'], row['TYPEBITS'] = lo, hi, bits
        # the wavelengths of the coadd can be slightly different
        I = (wave > lo - 0.1) & (wave < hi + 0.1) & (ivar > 0.) & (model > 0.)
        if np.any(I):
            row['EW'] = np.sum(dwave[I] * (1. - flux[I] / model[I]))
            row['EW_IVAR'] = 1. / np.sum((dwave[I] / model[I])**2 / ivar[I])
    return out


def fastspec_one(iobj, data, meta, fastfit_dtype, specphot_dtype, broadlinefit=True,
                 mode='fastspec', constrain_age=False,
                 no_smooth_continuum=False, debug_plots=False, uncertainty_floor=0.01,
                 nmonte=NMONTE_DEFAULT, seed=1, vdisp_nbin=6,
                 tauv_bounds=TAUV_BOUNDS, smooth_knot_spacing=SMOOTH_KNOT_SPACING,
                 fluxcal_uncertainty=FLUXCAL_UNCERTAINTY,
                 dust_slope_bounds=(DUST_SLOPE, DUST_SLOPE)):
    """Fit the continuum and emission lines for a single DESI object.

    Parameters
    ----------
    iobj : int
        Index of the object in the input list, used for log messages.
    data : dict
        Per-object data dictionary from :class:`fastspecfit.io.DESISpectra`.
    meta : :class:`astropy.table.Row`
        Metadata row for this object.
    fastfit_dtype : :class:`numpy.dtype`
        NumPy dtype for the emission-line fitting output table.
    specphot_dtype : :class:`numpy.dtype`
        NumPy dtype for the spectrophotometric output table.
    broadlinefit : bool, optional
        Attempt to fit broad Balmer components. Defaults to ``True``.
    mode : str or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Defaults to ``'fastspec'``.
    constrain_age : bool, optional
        Constrain the stellar population age during fitting. Defaults to
        ``False``.
    no_smooth_continuum : bool, optional
        Skip smooth continuum fitting. Defaults to ``False``.
    debug_plots : bool, optional
        Write diagnostic QA plots to the working directory. Defaults to
        ``False``.
    uncertainty_floor : float, optional
        Minimum fractional uncertainty added in quadrature to the formal
        inverse variance spectrum. Defaults to 0.01.
    nmonte : int, optional
        Number of Monte Carlo realizations for uncertainty estimation.
    seed : int, optional
        Random seed for Monte Carlo reproducibility. Defaults to 1.
    vdisp_nbin : int, optional
        Number of grid points for the velocity dispersion chi2 scan.
        Defaults to 6.
    tauv_bounds : tuple, optional
        Lower and upper bounds on tau(V); equal bounds fix tau(V). Defaults
        to :data:`~fastspecfit.templates.TAUV_BOUNDS`.
    smooth_knot_spacing : float, optional
        Approximate knot spacing of the smooth-continuum spline in Angstroms.
        Defaults to :data:`~fastspecfit.util.SMOOTH_KNOT_SPACING`.
    fluxcal_uncertainty : float, optional
        Fractional uncertainty of the flux calibration at either end of the
        spectrum, modeled as a linear tilt (see
        :func:`~fastspecfit.continuum.continuum_fastspec`).
        Defaults to :data:`~fastspecfit.util.FLUXCAL_UNCERTAINTY`.
    dust_slope_bounds : tuple, optional
        Lower and upper bounds on the slope of the dust attenuation curve; equal
        bounds fix it. Defaults to fixed at
        :data:`~fastspecfit.templates.DUST_SLOPE`.

    Returns
    -------
    meta : :class:`astropy.table.Row`
        Updated metadata row with observed photometry filled in.
    specphot : :class:`numpy.ndarray`
        Spectrophotometric output row.
    fastfit : :class:`numpy.ndarray`
        Emission-line fitting output row.
    emmodel : :class:`astropy.table.Table` or None
        Coadded model spectra table, or ``None`` if ``mode`` does not fit
        spectra.
    absorption : :class:`numpy.ndarray` or None
        Absorption which was masked, or ``None`` if ``mode`` does not fit quasars.

    """
    from fastspecfit.io import one_spectrum, one_stacked_spectrum
    from fastspecfit.emlines import emline_specfit
    from fastspecfit.continuum import continuum_specfit

    mode = get_mode(mode)

    igm = sc_data.igm
    phot = sc_data.photometry
    emline_table = sc_data.emlines.table
    templates = sc_data.templates

    t0 = time.time()

    if mode.fit_spectra:
        log.info(f'Continuum- and emission-line fitting object {iobj} [{phot.uniqueid_col.lower()} ' + \
                 f'{data["uniqueid"]}, seed {seed}, z={data["redshift"]:.6f}].')
    else:
        log.info(f'Continuum fitting object {iobj} [{phot.uniqueid_col.lower()} ' + \
                 f'{data["uniqueid"]}, seed {seed}, z={data["redshift"]:.6f}].')

    if mode.stacked:
        one_stacked_spectrum(data, meta, debug_plots=debug_plots)
    else:
        one_spectrum(data, meta, uncertainty_floor=uncertainty_floor,
                     fastphot=not mode.fit_spectra, debug_plots=debug_plots)

    # Copy parsed photometry from the 'data' dictionary to the 'meta' table.
    if not mode.stacked:
        flux = data['photometry']['nanomaggies']
        fluxivar = data['photometry']['nanomaggies_ivar']
        for iband, band in enumerate(phot.bands):
            meta[f'FLUX_{band.upper()}'] = flux[iband]
            meta[f'FLUX_IVAR_{band.upper()}'] = fluxivar[iband]

        if hasattr(phot, 'fiber_bands'):
            fiberflux = data['fiberphot']['nanomaggies']
            fibertotflux = data['fibertotphot']['nanomaggies']
            for iband, band in enumerate(phot.fiber_bands):
                meta[f'FIBERFLUX_{band.upper()}'] = fiberflux[iband]
                meta[f'FIBERTOTFLUX_{band.upper()}'] = fibertotflux[iband]

    def fit(nmonte=nmonte, debug_plots=debug_plots, nonnegative=False):
        # output structures
        fastfit = BoxedScalar(fastfit_dtype)
        specphot = BoxedScalar(specphot_dtype)

        (continuummodel, smooth_continuum, continuummodel_monte,
         smooth_continuum_monte, specflux_monte) = \
            continuum_specfit(data, fastfit, specphot, templates, igm, phot, constrain_age=constrain_age,
                              no_smooth_continuum=no_smooth_continuum, fastphot=not mode.fit_spectra,
                              components=mode.components,
                              fitstack=mode.stacked, debug_plots=debug_plots, nmonte=nmonte,
                              seed=seed, vdisp_nbin=vdisp_nbin, tauv_bounds=tauv_bounds,
                              smooth_knot_spacing=smooth_knot_spacing,
                              fluxcal_uncertainty=fluxcal_uncertainty,
                              dust_slope_bounds=dust_slope_bounds)

        # Optionally fit the emission-line spectrum.
        if not mode.fit_spectra:
            return specphot, fastfit, None

        data['continuummodel'] = continuummodel + smooth_continuum
        emmodel = emline_specfit(data, fastfit, specphot, continuummodel, smooth_continuum,
                                 phot, emline_table, sc_data.constraints,
                                 broadlinefit=broadlinefit, nonnegative=nonnegative,
                                 debug_plots=debug_plots, specflux_monte=specflux_monte,
                                 continuummodel_monte=continuummodel_monte,
                                 smooth_continuum_monte=smooth_continuum_monte)
        return specphot, fastfit, emmodel

    # The absorption on top of the emission lines of quasars can only be found
    # after fitting the lines. The uncertainties are not needed for this, so only
    # generate the Monte Carlo realizations once the mask is final.
    if 'quasar' in mode.components:
        for _ in range(MAXITER_ABSORPTION):
            fit(nmonte=0, debug_plots=False, nonnegative=True)
            npix = _mask_line_absorption(data)
            log.info(f'Found {npix:,d} additional pixels with absorption after fitting the emission lines.')
            if npix < MINPIX_ABSORPTION:
                break

    specphot, fastfit, emmodel = fit()
    absorption = _measure_absorption(data, emmodel) if 'quasar' in mode.components else None

    log.info(fsftime('fastspec_one', time.time()-t0,
                     context=f'{phot.uniqueid_col.lower()}={data["uniqueid"]}'))

    return meta, specphot.value, fastfit.value, emmodel, absorption


def fastspec(args=None, comm=None, mode='fastspec', verbose=False, mp_pool=None):
    """Main fastspec engine: read, fit, and write results for one or more DESI spectra.

    This is also the engine of the ``fastphot`` and ``stackfit`` modes.

    Parameters
    ----------
    args : :class:`argparse.Namespace` or list of str or None, optional
        Pre-parsed arguments or raw argument list. If ``None``, reads from
        ``sys.argv``.
    comm : :class:`mpi4py.MPI.Comm` or None, optional
        MPI intracommunicator for parallel execution, or ``None`` for
        single-process mode.
    mode : str or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Defaults to ``'fastspec'``.
    verbose : bool, optional
        Enable verbose (debug-level) logging. Defaults to ``False``.
    mp_pool : :class:`fastspecfit.util.MPPool` or None, optional
        Pre-created worker pool to reuse; a new pool is created and closed
        when ``None``.

    Returns
    -------
    int
        Exit code (0 on success).

    """
    from astropy.table import vstack
    from fastspecfit.continuum import n_smooth_knots
    from fastspecfit.io import (DESISpectra, get_output_dtype, create_output_absorption,
                                create_output_meta, create_output_table, write_fastspecfit)

    mode = get_mode(mode)

    if comm:
        rank, size = comm.rank, comm.size
    else:
        rank, size = 0, 1

    if isinstance(args, (list, tuple, type(None))):
        args = parse(args, rank=rank)

    if mode.stacked:
        args.ignore_photometry = True

    if args.fluxcal_uncertainty is None:
        # The errors of the individual spectra average down in a stack, and
        # are at different rest-frame wavelengths. The continuum model of a quasar
        # is flexible enough to be degenerate with the tilt.
        notilt = mode.stacked or 'quasar' in mode.components
        args.fluxcal_uncertainty = 0. if notilt else FLUXCAL_UNCERTAINTY
    args.tauv_bounds = get_tauv_bounds(args, mode)
    dust_slope_bounds = get_dust_slope_bounds(args, mode)

    missing = [infile for infile in args.redrockfiles if not os.path.isfile(infile)]
    if missing:
        log.critical(f'{len(missing)}/{len(args.redrockfiles)} input file(s) not found, e.g., {missing[0]}')
        sys.exit(1)
    if not mode.stacked:
        wrong = [infile for infile in args.redrockfiles if args.redrockfile_prefix not in os.path.basename(infile)]
        if wrong:
            log.critical(f'{wrong[0]} is not a Redrock file ({args.redrockfile_prefix}*.fits). '
                         f'To make figures from a {mode.name} catalog, use fastqa.')
            sys.exit(1)
    if os.path.isdir(args.outfile) or args.outfile.endswith('/'):
        log.critical(f'--outfile must be a file, not a directory: {args.outfile}')
        sys.exit(1)

    # check for mandatory environment variables
    envlist = []
    if not mode.stacked and args.redux_dir is None:
        envlist += ['DESI_SPECTRO_REDUX']
    if not mode.stacked and args.mapdir is None:
        envlist += ['DUST_DIR']
    if not mode.stacked and args.fphotodir is None:
        envlist += ['FPHOTO_DIR']
    if args.templates is None:
        envlist += ['FTEMPLATES_DIR']
    for env in envlist:
        if not env in os.environ:
            errmsg = f'Mandatory environment variable {env} missing.'
            log.critical(errmsg)
            raise KeyError(errmsg)

    if verbose:
        args.verbose = True

    # --debug-plots implies --verbose: diagnostic plots are only useful
    # alongside debug-level log output.
    if getattr(args, 'debug_plots', False):
        args.verbose = True

    targetids = None
    input_redshifts = None
    input_seeds = None

    if args.targetids is not None:
        targetids = [int(x) for x in args.targetids.split(',')]
        if args.input_redshifts is not None:
            input_redshifts = [float(x) for x in args.input_redshifts.split(',')]
            if len(input_redshifts) != len(targetids):
                errmsg = 'targetids and input_redshifts must have the same number of elements.'
                log.critical(errmsg)
                raise ValueError(errmsg)
        if args.input_seeds is not None:
            input_seeds = [np.int64(x) for x in args.input_seeds.split(',')]
            if len(input_seeds) != len(targetids):
                errmsg = 'targetids and input_seeds must have the same number of elements.'
                log.critical(errmsg)
                raise ValueError(errmsg)

    init_sc_args = make_init_sc_args(args, mode=mode)
    t0 = time.time()
    sc_data.initialize(**init_sc_args)
    log.info(fsftime('sc_data_init', time.time()-t0))

    if 'quasar' in mode.components and len(sc_data.templates.fe) == 0:
        errmsg = f'The templates {sc_data.templates.file} do not have the iron emission needed by {mode.name}; ' + \
            'use version 4.1.0 or later.'
        log.critical(errmsg)
        raise ValueError(errmsg)
    iron_template = sc_data.templates.fe_name if 'quasar' in mode.components else None
    if iron_template is not None and iron_template != Templates.FE_NAMES[0]:
        log.warning(f'The templates {sc_data.templates.file} do not have the {Templates.FE_NAMES[0]} ' +
                    f'iron template; using {iron_template}.')

    _own_pool = False
    if rank == 0:
        t0 = time.time()
        if comm is None and mp_pool is None:
            mp_pool = MPPool(args.mp, initializer=_initialize_sc_data,
                             init_argdict=init_sc_args)
            _own_pool = True

        log.debug(fsftime('init_workers', time.time()-t0,
                          context=f'nworkers={args.mp}'))

        log.info(f'Cached stellar templates {sc_data.templates.file}')
        log.info(f'Cached emission-line table {sc_data.emlines.file}')
        log.info(f'Cached photometric filters and parameters {sc_data.photometry.fphotofile}')
        log.info(f'Cached cosmology {sc_data.cosmology!r}')
        log.info(f'Cached {sc_data.igm.reference} IGM attenuation parameters.')

        # Read the data.
        Spec = DESISpectra(phot=sc_data.photometry, cosmo=sc_data.cosmology,
                           fphotodir=args.fphotodir, redux_dir=args.redux_dir)

        if mode.stacked:
            data, meta = Spec.read_stacked(args.redrockfiles, firsttarget=args.firsttarget,
                                           stackids=targetids, ntargets=args.ntargets,
                                           constrain_age=args.constrain_age)
        else:
            try:
                Spec.gather_metadata(args.redrockfiles, firsttarget=args.firsttarget,
                                     targetids=targetids, input_redshifts=input_redshifts,
                                     ntargets=args.ntargets, zmin=args.zmin,
                                     redrockfile_prefix=args.redrockfile_prefix,
                                     specfile_prefix=args.specfile_prefix, qnfile_prefix=args.qnfile_prefix,
                                     use_quasarnet=args.use_quasarnet, specprod=args.specprod)
            except FileNotFoundError as err:
                log.critical(err)
                sys.exit(1) # exit without a traceback
            if len(Spec.specfiles) == 0:
                return 0

            data, meta = Spec.read(sc_data.photometry, fastphot=not mode.fit_spectra,
                                   constrain_age=args.constrain_age)

        ntargets = len(meta)
        ncoeff = sc_data.templates.ntemplates
        cameras, nsmoothknots = None, None
        if mode.fit_spectra:
            cameras = data[0]['cameras']
            # stacked spectra can have different wavelength ranges
            nsmoothknots = [max(n_smooth_knots(wave[0], wave[-1], args.smooth_knot_spacing)
                                for onedata in data
                                for cam, wave in zip(onedata['cameras'], onedata['wave0'])
                                if cam == camera) for camera in cameras]

        fastfit_dtype, fastfit_units, fastfit_nbits = get_output_dtype(
            Spec.specprod, phot=sc_data.photometry,
            linetable=sc_data.emlines.table, ncoeff=ncoeff,
            cameras=cameras, mode=mode, nsmoothknots=nsmoothknots)

        specphot_dtype, specphot_units, specphot_nbits = get_output_dtype(
            Spec.specprod, phot=sc_data.photometry,
            linetable=sc_data.emlines.table, ncoeff=ncoeff,
            cameras=cameras, mode=mode, specphot=True)

        # If using Monte Carlo, generate the random seed(s).
        if args.nmonte > 0:
            if input_seeds is not None:
                # match by ID, because meta can be in a different order
                seedmap = dict(zip(targetids, input_seeds))
                seeds = [seedmap[uniqueid] for uniqueid in meta[sc_data.photometry.uniqueid_col]]
            else:
                rng = np.random.default_rng(seed=args.seed)
                seeds = rng.integers(2**32, size=ntargets, dtype=np.int64)
        else:
            seeds = [1] * ntargets

        nobj = len(meta)
        if args.outfile:
            _outbase = os.path.basename(args.outfile).replace('.fits.gz', '').replace('.fits', '')
            for d in data:
                d['outfile_base'] = _outbase

        fitargs = [{
            'iobj':                iobj,
            'data':                data[iobj],
            'meta':                meta[iobj],
            'fastfit_dtype':       fastfit_dtype,
            'specphot_dtype':      specphot_dtype,
            'broadlinefit':        args.broadlinefit,
            'mode':                mode,
            'constrain_age':       args.constrain_age,
            'no_smooth_continuum': args.no_smooth_continuum,
            'debug_plots':         args.debug_plots,
            'uncertainty_floor':   args.uncertainty_floor,
            'nmonte':              args.nmonte,
            'seed':                seeds[iobj],
            'vdisp_nbin':          args.vdisp_nbin,
            'tauv_bounds':         tuple(args.tauv_bounds),
            'dust_slope_bounds':   dust_slope_bounds,
            'smooth_knot_spacing': args.smooth_knot_spacing,
            'fluxcal_uncertainty': args.fluxcal_uncertainty,
        } for iobj in range(nobj)]


    # Fit in parallel
    t0 = time.time()
    if comm is not None:
        # Rank=0 sends work to all the other ranks (and also does work itself).
        if rank == 0:
            log.info(f'Rank {rank}: distributing {nobj:,d} objects to {comm.size:,d} ranks.')
            fitargs_byrank = np.array_split(fitargs, size)
            for onerank in range(1, size):
                #log.debug(f'Rank 0 sending data on {len(fitargs_byrank[onerank])}/{len(meta)} objects to rank {onerank}')
                comm.send(fitargs_byrank[onerank], dest=onerank)
            fitargs_onerank = fitargs_byrank[rank]
        else:
            fitargs_onerank = comm.recv(source=0)
        #log.debug(f'Rank {rank} received data on {len(fitargs_onerank)} objects from rank 0')

        # Each rank, including rank 0, iterates over each object and then sends
        # the results to rank 0.
        log.info(f'Rank {rank}: fitting {len(fitargs_onerank):,d} objects.')
        t1 = time.time()
        out = []
        for fitarg_onerank in fitargs_onerank:
            out.append(fastspec_one(**fitarg_onerank))
        log.info(fsftime('fit_rank', time.time()-t1,
                         context=f'rank={rank}, nobj={len(out):,d}'))

        if rank > 0:
            #log.debug(f'Rank {rank} sending data on {len(out)} objects to rank 0.')
            comm.send(out, dest=0)
        else:
            for onerank in range(1, size):
                out.extend(comm.recv(source=onerank))
            #log.debug(f'Rank 0 received data on {len(out)} objects.')
            log.info(f'Rank {rank}: collected fitting results for {len(out):,d} ' + \
                     f'objects from {comm.size:,d} ranks.')
    else:
        out = mp_pool.starmap(fastspec_one, fitargs)

    out = list(zip(*out))

    if rank == 0:
        meta = create_output_meta(vstack(out[0]), phot=sc_data.photometry, mode=mode)
        specphot = create_output_table(out[1], meta, specphot_units, specphot_nbits, mode=mode)

        absorption = None
        if 'quasar' in mode.components:
            absorption = create_output_absorption(out[4], meta)

        fastfit, modelspectra = None, None
        if mode.fit_spectra:
            fastfit = create_output_table(out[2], meta, fastfit_units, fastfit_nbits, mode=mode)
            if args.write_models:
                modelspectra = vstack(out[3], join_type='exact', metadata_conflicts='error')

        if comm is None and _own_pool:
            mp_pool.close()

        _elapsed = time.time() - t0
        _ncore = max(args.mp, 1)
        _per_obj = _elapsed * min(ntargets, _ncore) / ntargets
        log.info(fsftime('fit_all', _elapsed,
                         context=f'nobj={ntargets},{_per_obj:.2f}s/obj/core'))

        write_fastspecfit(
            meta, specphot, fastfit, modelspectra=modelspectra, absorption=absorption,
            outfile=args.outfile, specprod=Spec.specprod, coadd_type=Spec.coadd_type,
            fphotofile=sc_data.photometry.fphotofile,
            template_file=sc_data.templates.file,
            emlinesfile=sc_data.emlines.file,
            constraintsfile=sc_data.constraints.file, mode=mode,
            inputz=input_redshifts is not None,
            nmonte=args.nmonte, vdisp_nominal=args.vdisp_nominal, iron_template=iron_template,
            vdisp_bounds=args.vdisp_bounds, tauv_bounds=args.tauv_bounds,
            dust_slope_bounds=dust_slope_bounds,
            seed=args.seed, inputseeds=input_seeds is not None,
            uncertainty_floor=args.uncertainty_floor,
            ignore_photometry=args.ignore_photometry,
            broadlinefit=args.broadlinefit, optional_lines=args.optional_lines,
            constrain_age=args.constrain_age,
            use_quasarnet=args.use_quasarnet,
            no_smooth_continuum=args.no_smooth_continuum,
            smooth_knot_spacing=args.smooth_knot_spacing,
            fluxcal_uncertainty=args.fluxcal_uncertainty,
            cosmology=args.cosmology, omega_m=args.omega_m)

        return 0


def fastphot(args=None, comm=None, verbose=False, mp_pool=None):
    """Main fastphot entry point: fit broadband photometry for DESI objects.

    Parameters
    ----------
    args : :class:`argparse.Namespace` or list of str or None, optional
        Pre-parsed arguments or raw argument list. If ``None``, reads from
        ``sys.argv``.
    comm : :class:`mpi4py.MPI.Comm` or None, optional
        MPI intracommunicator for parallel execution, or ``None`` for
        single-process mode.
    verbose : bool, optional
        Enable verbose (debug-level) logging. Defaults to ``False``.
    mp_pool : :class:`fastspecfit.util.MPPool` or None, optional
        Pre-created worker pool to reuse; a new pool is created and closed
        when ``None``.

    Returns
    -------
    int
        Exit code (0 on success).

    """
    return fastspec(args=args, comm=comm, mode='fastphot', verbose=verbose, mp_pool=mp_pool)


def fastqso(args=None, comm=None, verbose=False, mp_pool=None):
    """Main fastqso entry point: fit the spectra and photometry of quasars.

    All the objects in the input files are modeled as quasars, so select them
    beforehand, e.g., using ``--targetids``.

    Parameters
    ----------
    args, comm, verbose, mp_pool
        See :func:`fastphot`.

    Returns
    -------
    int
        Exit code (0 on success).

    """
    return fastspec(args=args, comm=comm, mode='fastqso', verbose=verbose, mp_pool=mp_pool)


def stackfit(args=None, comm=None, verbose=False):
    """Entry point to fit generic stacked DESI spectra.

    Parameters
    ----------
    args : :class:`argparse.Namespace` or list of str or None, optional
        Pre-parsed arguments or raw argument list. If ``None``, reads from
        ``sys.argv``.
    comm : :class:`mpi4py.MPI.Comm` or None, optional
        MPI intracommunicator for parallel execution, or ``None`` for
        single-process mode.
    verbose : bool, optional
        Enable verbose (debug-level) logging. Defaults to ``False``.

    Returns
    -------
    int
        Exit code (0 on success).

    """
    return fastspec(args=args, comm=comm, mode='stackfit', verbose=verbose)
