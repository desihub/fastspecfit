"""
fastspecfit.mpi
===============

MPI tools.

"""
import os, time
import numpy as np
from collections import deque
from glob import glob
from concurrent.futures import ThreadPoolExecutor
import fitsio
from astropy.table import Table, vstack

from fastspecfit.io import get_qa_filename
from fastspecfit.logger import log
from fastspecfit.modes import get_mode
from fastspecfit.options import add_fitting_options, add_model_options, format_options
from fastspecfit.util import SMOOTH_KNOT_SPACING, fsftime, read_table, spawn_executor

# surveys and programs which are merged into a single HDF5 file; see merge_groups
SV_SURVEYS = ('cmx', 'sv1', 'sv2', 'sv3')
PROGRAMS = ('bright', 'dark', 'other', 'backup')


def _get_ntargets_one(args):
    return get_ntargets_one(*args)


def get_ntargets_one(specfile, htmldir_root, outdir_root, coadd_type='healpix',
                     makeqa=False, overwrite=False, mode='fastspec'):
    """Count the number of targets to process in a single output file."""
    if makeqa:
        if overwrite:
            ntargets = fitsio.FITS(specfile)[1].get_nrows()
        else:
            outdir = os.path.dirname(specfile).replace(outdir_root, htmldir_root)
            pixcol = 'UNIQPIX' if coadd_type == 'uniqpix' else 'HEALPIX'
            meta = fitsio.read(specfile, 'METADATA', columns=['SURVEY', 'PROGRAM', 'TARGETID', pixcol])
            ntargets = 0
            for meta1 in meta:
                pngfile = get_qa_filename(meta1, coadd_type, outdir=outdir, mode=mode)
                #print(pngfile)
                if not os.path.isfile(pngfile):
                    ntargets += 1
    else:
        from fastspecfit.util import ZWarningMask
        zb = read_table(specfile, 'REDSHIFTS', columns=['Z', 'ZWARN'])
        fm = read_table(specfile, 'FIBERMAP', columns=['TARGETID', 'OBJTYPE'])
        J = ((zb['Z'] > 0.001) * (fm['OBJTYPE'] == 'TGT') * (zb['ZWARN'] & ZWarningMask.NODATA == 0))
        ntargets = np.sum(J)
    return ntargets


def findfiles(filedir, prefix='redrock', coadd_type=None, survey=None,
              program=None, healpix=None, tile=None, night=None,
              gzip=False, sample=None, nthreads=1):
    """Find all DESI spectral files matching the given selection criteria.

    Parameters
    ----------
    filedir : :class:`str`
        Root directory to search for files.
    prefix : :class:`str`, optional
        Filename prefix. Default is ``'redrock'``.
    coadd_type : :class:`str` or None, optional
        Coadd type: ``'healpix'``, ``'uniqpix'``, ``'cumulative'``,
        ``'pernight'``, or ``'perexp'``.
    survey : :class:`str` or array-like of str, optional
        DESI survey name(s), e.g. ``'main'``.
    program : :class:`str` or array-like of str, optional
        DESI program name(s), e.g. ``'dark'``.
    healpix : array-like or None, optional
        Specific pixel(s) to include. Pass healpix values when
        ``coadd_type='healpix'``, or uniqpix values when
        ``coadd_type='uniqpix'``.
    tile : array-like or None, optional
        Specific tile ID(s) to include.
    night : array-like or None, optional
        Specific observing night(s) to include.
    gzip : :class:`bool`, optional
        If ``True``, look for ``.fits.gz`` files. Default is ``False``.
    sample : :class:`astropy.table.Table` or None, optional
        Input sample catalog; when provided, file paths are built directly
        from ``SURVEY``, ``PROGRAM``, and ``UNIQPIX`` (or ``HEALPIX``)
        columns.
    nthreads : :class:`int`, optional
        Number of threads used to resolve per-healpix-directory glob
        patterns concurrently (``coadd_type in ('healpix', 'uniqpix')``,
        no explicit ``healpix`` list). This step is dominated by
        filesystem round-trip latency, not CPU, so threads (which release
        the GIL during the underlying syscalls) give a real speedup even
        under CPython. Default of 1 preserves the original sequential
        behavior.

    Returns
    -------
    thesefiles : :class:`numpy.ndarray` of str
        Sorted array of matching file paths.

    """
    if gzip:
        fitssuffix = 'fits.gz'
    else:
        fitssuffix = 'fits'

    if sample is not None: # special case of an input catalog
        if 'UNIQPIX' in sample.colnames:
            pixcol = 'UNIQPIX'
        else:
            pixcol = 'HEALPIX'
        thesefiles, ntargets = [], []
        for onesurvey in sorted(set(sample['SURVEY'].data)):
            S = np.where(onesurvey == sample['SURVEY'])[0]
            for oneprogram in sorted(set(sample['PROGRAM'][S].data)):
                log.info(f'Building file list for survey={onesurvey} and program={oneprogram}')
                P = np.where(oneprogram == sample['PROGRAM'][S])[0]
                upix, _ntargets = np.unique(sample[pixcol][S][P].astype(str), return_counts=True)
                ntargets.append(_ntargets)
                for onepix in upix:
                    thesefiles.append(os.path.join(filedir, onesurvey, oneprogram, str(int(onepix)//100), onepix,
                                                   f'{prefix}-{onesurvey}-{oneprogram}-{onepix}.{fitssuffix}'))
        if len(thesefiles) > 0:
            thesefiles = np.hstack(thesefiles)
            ntargets = np.hstack(ntargets)
        return thesefiles, ntargets
    elif coadd_type in ('healpix', 'uniqpix'):
        thesefiles = []
        if healpix is not None:
            for onesurvey in np.atleast_1d(survey):
                for oneprogram in np.atleast_1d(program):
                    log.info(f'Building file list for survey={onesurvey} and program={oneprogram}')
                    for onepix in healpix:
                        _thesefiles = os.path.join(filedir, onesurvey, oneprogram, str(int(onepix)//100), onepix,
                                                   f'{prefix}-{onesurvey}-{oneprogram}-{onepix}.{fitssuffix}')
                        thesefiles.append(glob(_thesefiles))
        else:
            # Collect every per-healpix-directory glob pattern across all
            # survey/program combinations first, then resolve them
            # concurrently -- this is the expensive part (one filesystem
            # round trip per pattern) and is embarrassingly parallel.
            patterns = []
            for onesurvey in np.atleast_1d(survey):
                for oneprogram in np.atleast_1d(program):
                    log.info(f'Building file list for survey={onesurvey} and program={oneprogram}')
                    allpix = os.path.join(filedir, onesurvey, oneprogram, '*')
                    for onepix in glob(allpix):
                        patterns.append(os.path.join(onepix, '*', f'{prefix}-{onesurvey}-{oneprogram}-*.{fitssuffix}'))

            if nthreads > 1 and len(patterns) > 1:
                with ThreadPoolExecutor(max_workers=nthreads) as executor:
                    thesefiles = list(executor.map(glob, patterns))
            else:
                thesefiles = [glob(pattern) for pattern in patterns]

        if len(thesefiles) > 0:
            thesefiles = np.array(sorted(np.unique(np.hstack(thesefiles))))
    elif coadd_type == 'cumulative':
        # Scrape the disk to get the tiles, but since we read the csv file I don't think this ever happens.
        if tile is None:
            tiledirs = np.array(sorted(set(glob(os.path.join(filedir, 'cumulative', '?????')))))
            if len(tiledirs) > 0:
                tile = [int(os.path.basename(tiledir)) for tiledir in tiledirs]
        if tile is not None:
            thesefiles = []
            for onetile in tile:
                nightdirs = np.array(sorted(set(glob(os.path.join(filedir, 'cumulative', str(onetile), '????????')))))
                if len(nightdirs) > 0:
                    # for a given tile, take just the most recent night
                    thisnightdir = nightdirs[-1]
                    thesefiles.append(glob(os.path.join(thisnightdir, f'{prefix}-[0-9]-{onetile}-thru????????.{fitssuffix}')))
            if len(thesefiles) > 0:
                thesefiles = np.array(sorted(set(np.hstack(thesefiles))))
    elif coadd_type == 'pernight':
        if tile is not None and night is not None:
            thesefiles = []
            for onetile in tile:
                for onenight in night:
                    thesefiles.append(glob(os.path.join(
                        filedir, 'pernight', str(onetile), str(onenight), f'{prefix}-[0-9]-{onetile}-{onenight}.{fitssuffix}')))
            if len(thesefiles) > 0:
                thesefiles = np.array(sorted(set(np.hstack(thesefiles))))
        elif tile is not None and night is None:
            thesefiles = np.array(sorted(set(np.hstack([glob(os.path.join(
                filedir, 'pernight', str(onetile), '????????', f'{prefix}-[0-9]-{onetile}-????????.{fitssuffix}')) for onetile in tile]))))
        elif tile is None and night is not None:
            thesefiles = np.array(sorted(set(np.hstack([glob(os.path.join(
                filedir, 'pernight', '?????', str(onenight), f'{prefix}-[0-9]-?????-{onenight}.{fitssuffix}')) for onenight in night]))))
        else:
            thesefiles = np.array(sorted(set(glob(os.path.join(
                filedir, 'pernight', '?????', '????????', f'{prefix}-[0-9]-?????-????????.{fitssuffix}')))))
    elif coadd_type == 'perexp':
        if tile is not None:
            thesefiles = np.array(sorted(set(np.hstack([glob(os.path.join(
                filedir, 'perexp', str(onetile), '????????', f'{prefix}-[0-9]-{onetile}-exp????????.{fitssuffix}')) for onetile in tile]))))
        else:
            thesefiles = np.array(sorted(set(glob(os.path.join(
                filedir, 'perexp', '?????', '????????', f'{prefix}-[0-9]-?????-exp????????.{fitssuffix}')))))
    else:
        pass
    return thesefiles


def plan_merge(outdir, outprefix, coadd_type, survey, program, healpix,
               tile, night, sample=None, gzip=False, nthreads=1):
    """Build the list of output files to be merged."""
    redrockfiles = None
    if sample is not None: # special case of an input catalog
        outfiles, _ = findfiles(outdir, prefix=outprefix, sample=sample, gzip=gzip)
    else:
        outfiles = findfiles(outdir, prefix=outprefix, coadd_type=coadd_type,
                             survey=survey, program=program, healpix=healpix,
                             tile=tile, night=night, gzip=gzip, nthreads=nthreads)
    log.info(f'Found {len(outfiles)} {outprefix} files to be merged.')
    return redrockfiles, outfiles


def plan_makeqa(outdir, htmldir, outprefix, coadd_type, survey, program,
                healpix, tile, night, sample=None, gzip=False, nthreads=1):
    """Build the list of output files and HTML directories for QA generation, and the
    number of targets in each file (or ``None`` without a sample)."""
    if sample is not None: # special case of an input catalog
        outfiles, ntargets = findfiles(outdir, prefix=outprefix, sample=sample, gzip=gzip)
    else:
        outfiles = findfiles(outdir, prefix=outprefix, coadd_type=coadd_type,
                             survey=survey, program=program, healpix=healpix,
                             tile=tile, night=night, gzip=gzip, nthreads=nthreads)
        ntargets = None
    log.info(f'Found {len(outfiles)} {outprefix} files for QA.')

    #  Hack!--build the output directories and pass them in the 'redrockfiles'
    #  position! for coadd_type=='cumulative', strip out the 'lastnight'
    #  argument.
    if len(outfiles) == 0:
        return [], outfiles, ntargets

    if coadd_type == 'cumulative':
        redrockfiles = np.array([os.path.dirname(os.path.dirname(outfile)).replace(outdir, htmldir)
                                 for outfile in outfiles])
    else:
        redrockfiles = np.array([os.path.dirname(outfile).replace(outdir, htmldir)
                                 for outfile in outfiles])

    return redrockfiles, outfiles, ntargets


def plan(comm=None, specprod=None, specprod_dir=None, coadd_type='healpix',
         survey=None, program=None, healpix=None, tile=None, night=None,
         sample=None, outdir_data='.', mp=1, merge=False, makeqa=False,
         mode='fastspec', overwrite=False, nthreads=1):
    """Determine which files still need to be processed.

    Parameters
    ----------
    comm : MPI communicator or None, optional
        MPI communicator for distributed execution. When ``None``, runs
        single-process.
    specprod : :class:`str` or None, optional
        DESI spectroscopic production name (e.g. ``'iron'``).
    specprod_dir : :class:`str` or None, optional
        Override the standard specprod directory path.
    coadd_type : :class:`str`, optional
        Coadd type: ``'healpix'``, ``'uniqpix'``, ``'cumulative'``,
        ``'pernight'``, or ``'perexp'``. Default is ``'healpix'``.
    survey : :class:`str` or array-like of str, optional
        DESI survey name(s).
    program : :class:`str` or array-like of str, optional
        DESI program name(s).
    healpix : array-like or None, optional
        Specific pixel(s) to process. Pass healpix values when
        ``coadd_type='healpix'``, or uniqpix values when
        ``coadd_type='uniqpix'``.
    tile : array-like or None, optional
        Specific tile ID(s) to process.
    night : array-like or None, optional
        Specific observing night(s) to process.
    sample : :class:`astropy.table.Table` or None, optional
        Input sample catalog; overrides file-system discovery.
    outdir_data : :class:`str`, optional
        Root output directory. Default is ``'.'``.
    mp : :class:`int`, optional
        Number of multiprocessing workers. Default is 1.
    merge : :class:`bool`, optional
        If ``True``, plan for catalog merging rather than fitting. Default is
        ``False``.
    makeqa : :class:`bool`, optional
        If ``True``, plan for QA generation rather than fitting. Default is
        ``False``.
    mode : :class:`str` or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Defaults to ``'fastspec'``.
    overwrite : :class:`bool`, optional
        If ``True``, include files that already have output. Default is
        ``False``.
    nthreads : :class:`int`, optional
        Number of threads used to resolve filesystem glob patterns
        concurrently during planning (see :func:`findfiles`). Default of 1
        preserves the original sequential behavior.

    Returns
    -------
    outdir : :class:`str`
        Root output directory.
    redrockfiles : :class:`list` or :class:`numpy.ndarray`
        Input redrock files to process (or ``None``/``[]`` when merging/QA).
    outfiles : :class:`list` or :class:`numpy.ndarray`
        Corresponding output file paths.
    ntargets : :class:`numpy.ndarray` or None
        Number of targets per file; ``None`` when merging.

    """
    if comm:
        rank, size = comm.rank, comm.size
    else:
        rank, size = 0, 1

    if rank > 0:
        outdir = None
        redrockfiles = None
        outfiles = None
        ntargets = None
    else:
        t0 = time.time()
        mode = get_mode(mode)
        outprefix, gzip = mode.prefix, mode.gzip

        redux_dir = os.path.expandvars(os.environ.get('DESI_SPECTRO_REDUX'))

        # look for data in the standard location
        if coadd_type == 'healpix':
            subdir = 'healpix'
        elif coadd_type == 'uniqpix':
            subdir = 'spectra'
        else:
            subdir = 'tiles'

            # figure out which tiles belong to the SV programs
            if tile is None:
                tilefile = os.path.join(redux_dir, specprod, f'tiles-{specprod}.csv')
                alltileinfo = Table.read(tilefile)
                tileinfo = alltileinfo[['sv' in survey for survey in alltileinfo['SURVEY']]]

                log.info('Retrieved a list of {} {} tiles from {}'.format(
                    len(tileinfo), ','.join(sorted(set(tileinfo['SURVEY']))), tilefile))

                tile = np.array(list(set(tileinfo['TILEID'])))

        if specprod_dir is None:
            specprod_dir = os.path.join(redux_dir, specprod, subdir)

        outdir = os.path.join(outdir_data, specprod, subdir)
        htmldir = os.path.join(outdir_data, specprod, 'html', subdir)

        if merge:
            redrockfiles, outfiles = plan_merge(
                outdir, outprefix, coadd_type, survey, program,
                healpix, tile, night, sample=sample, gzip=gzip, nthreads=nthreads)
            if len(outfiles) == 0:
                log.debug(f'No {outprefix} files in {outdir} found!')
                return '', list(), list(), None
            return outdir, redrockfiles, outfiles, None
        elif makeqa:
            redrockfiles, outfiles, ntargets = plan_makeqa(
                outdir, htmldir, outprefix, coadd_type, survey, program,
                healpix, tile, night, sample=sample, gzip=gzip, nthreads=nthreads)
            # do not return if there are no files, since the other ranks are waiting
            ntargs = [(outfile, htmldir, outdir, coadd_type, True, overwrite, mode)
                      for outfile in outfiles]
        else:
            if sample is not None: # special case of an input catalog
                redrockfiles, ntargets = findfiles(specprod_dir, prefix='redrock', sample=sample)
            else:
                redrockfiles = findfiles(specprod_dir, prefix='redrock', coadd_type=coadd_type,
                                         survey=survey, program=program,
                                         healpix=healpix, tile=tile, night=night,
                                         nthreads=nthreads)

            # In principle, we could parallelize this piece of code...
            nfile = len(redrockfiles)
            outfiles = []
            for redrockfile in redrockfiles:
                outfile = redrockfile.replace(specprod_dir, outdir).replace('redrock-', f'{outprefix}-')
                if gzip:
                    outfile = outfile.replace('.fits', '.fits.gz')
                outfiles.append(outfile)
            outfiles = np.array(outfiles)

            todo = np.ones(len(redrockfiles), bool)
            for ii, outfile in enumerate(outfiles):
                if os.path.isfile(outfile) and not overwrite:
                    todo[ii] = False
            if np.count_nonzero(todo) > 0:
                redrockfiles = redrockfiles[todo]
                outfiles = outfiles[todo]
                if sample is not None:
                    ntargets = ntargets[todo]
            else: # all done!
                redrockfiles = []
                outfiles = []
                if sample is not None:
                    ntargets = np.array([])

            log.info(f'Found {len(redrockfiles):,d}/{nfile:,d} redrockfiles left.')

            # we already counted ntargets
            if sample is None:
                ntargs = [(redrockfile, None, None, None, False, False, False)
                          for redrockfile in redrockfiles]

    # Count the number of targets in each file. Distribute work to the other
    # ranks, either via MPI or multiprocessing. Note that if `sample` exists,
    # we already counted targets.
    if sample is None:
        if comm:
            if rank == 0:
                ntargs_byrank = np.array_split(ntargs, size)
                for onerank in range(1, size):
                    comm.send(ntargs_byrank[onerank], dest=onerank)
                ntargs_onerank = ntargs_byrank[rank]
            else:
                ntargs_onerank = comm.recv(source=0)

            ntargets = []
            for ntarg_onerank in ntargs_onerank:
                ntargets.append(get_ntargets_one(*ntarg_onerank))

            if rank > 0:
                comm.send(ntargets, dest=0)
            else:
                for onerank in range(1, size):
                    ntargets.extend(comm.recv(source=onerank))
                if len(ntargets) > 0:
                    ntargets = np.hstack(ntargets)
        else:
            if mp > 1:
                with spawn_executor(mp) as P:
                    ntargets = list(P.map(_get_ntargets_one, ntargs, chunksize=max(len(ntargs) // (4 * mp), 1)))
            else:
                ntargets = [get_ntargets_one(*_ntargs) for _ntargs in ntargs]
            ntargets = np.array(ntargets)

        if rank == 0:
            if len(ntargets) == 0:
                if redrockfiles is not None:
                    redrockfiles = []
                if outfiles is not None:
                    outfiles = []
            else:
                iempty = np.where(ntargets == 0)[0]
                if len(iempty) > 0:
                    log.info(f'Skipping {len(iempty):,d} redrockfiles with no targets.')

                itodo = np.where(ntargets > 0)[0]
                if len(itodo) > 0:
                    ntargets = ntargets[itodo]
                    log.info(f'Number of targets left: {np.sum(ntargets):,d}.')
                    if redrockfiles is not None:
                        redrockfiles = redrockfiles[itodo]
                        if coadd_type in ('healpix', 'uniqpix'):
                            maxlen = str(len(max(np.atleast_1d(survey), key=len)) +
                                         len(max(np.atleast_1d(program), key=len)))
                            for onesurvey in np.atleast_1d(survey):
                                for oneprogram in np.atleast_1d(program):
                                    I = np.logical_and(np.char.find(redrockfiles, onesurvey) != -1,
                                                       np.char.find(redrockfiles, oneprogram) != -1)
                                    if np.any(I):
                                        one = f'{onesurvey}:{oneprogram}'
                                        log.info(f' {one:>{maxlen}}: {np.sum(I):,d} ' + \
                                                 f'redrockfiles, {np.sum(ntargets[I]):,d} targets')
                    if outfiles is not None:
                        outfiles = outfiles[itodo]
                else:
                    if redrockfiles is not None:
                        redrockfiles = []
                    if outfiles is not None:
                        outfiles = []

            if len(redrockfiles) == 0:
                log.info('All files have been processed!')
                return '', list(), list(), None

    return outdir, redrockfiles, outfiles, ntargets


def _read_to_merge_one(args):
    return read_to_merge_one(*args)


def read_to_merge_one(filename, mode='fastspec'):
    """Read metadata, specphot, fastfit, and absorption tables from one output file."""
    from fastspecfit.io import read_absorption_table, read_fastspec_table

    info = fitsio.FITS(filename)
    meta = Table(info['METADATA'].read())
    specphot = Table(info['SPECPHOT'].read())
    # NB: read_fastspec_table only supports the FASTSPEC HDU
    fastfit = None if get_mode(mode).hdu is None else read_fastspec_table(info)
    return meta, specphot, fastfit, read_absorption_table(info)


def _read_header_options(filename):
    """Get the arguments of :func:`fastspecfit.io.create_output_header` from the
    primary header of a catalog, except for ``specprod``, ``coadd_type``, and
    ``mode``."""
    from desiutil.depend import getdep, hasdep
    from fastspecfit.templates import VDISP_NOMINAL, VDISP_BOUNDS, TAUV_BOUNDS, DUST_SLOPE

    hdr = fitsio.read_header(filename)

    # sensible defaults
    deps = {}
    deps['INPUTZ'] = False
    deps['INPUTS'] = False
    deps['CONSAGE'] = False
    deps['USEQNET'] = True
    deps['NMONTE'] = 50
    deps['SEED'] = 1
    deps['NOSCORR'] = False
    deps['SMKNOTS'] = SMOOTH_KNOT_SPACING
    deps['NOPHOTO'] = False
    deps['BRDLFIT'] = True
    deps['OPTLINES'] = True
    deps['UFLOOR'] = 0.01
    deps['FLUXCAL'] = 0. # not in older catalogs
    deps['VDISPNOM'] = VDISP_NOMINAL
    deps['COSMO'] = None
    deps['OMEGAM'] = None
    deps['FETEMPL'] = None # only for modes which fit quasars
    for key in deps.keys():
        if key in hdr:
            deps[key] = hdr[key]

    # bounds are stored as comma-separated strings
    bounds = {'VDISPBND': VDISP_BOUNDS, 'TAUVBND': TAUV_BOUNDS,
              'SLOPEBND': (DUST_SLOPE, DUST_SLOPE)}
    for key in bounds.keys():
        if key in hdr:
            bounds[key] = tuple(float(val) for val in hdr[key].split(','))

    deps2 = {}
    deps2['FPHOTO_FILE'] = None
    deps2['FTEMPLATES_FILE'] = None
    deps2['EMLINES_FILE'] = None
    deps2['CONSTRAINTS_FILE'] = None
    for key in deps2.keys():
        if hasdep(hdr, key):
            deps2[key] = getdep(hdr, key)

    return {
        'fphotofile': deps2['FPHOTO_FILE'], 'template_file': deps2['FTEMPLATES_FILE'],
        'emlinesfile': deps2['EMLINES_FILE'], 'constraintsfile': deps2['CONSTRAINTS_FILE'],
        'inputz': deps['INPUTZ'], 'inputseeds': deps['INPUTS'],
        'nmonte': deps['NMONTE'], 'seed': deps['SEED'],
        'uncertainty_floor': deps['UFLOOR'],
        'fluxcal_uncertainty': deps['FLUXCAL'],
        'vdisp_nominal': deps['VDISPNOM'],
        'vdisp_bounds': bounds['VDISPBND'], 'tauv_bounds': bounds['TAUVBND'],
        'dust_slope_bounds': bounds['SLOPEBND'],
        'ignore_photometry': deps['NOPHOTO'], 'broadlinefit': deps['BRDLFIT'],
        'optional_lines': deps['OPTLINES'],
        'constrain_age': deps['CONSAGE'], 'use_quasarnet': deps['USEQNET'],
        'no_smooth_continuum': deps['NOSCORR'], 'smooth_knot_spacing': deps['SMKNOTS'],
        'cosmology': deps['COSMO'], 'omega_m': deps['OMEGAM'],
        'iron_template': deps['FETEMPL'],
    }


def _read_to_merge_batch(filenames, mode):
    """Read and concatenate the tables from several output files."""
    from fastspecfit.hdf5 import concatenate_tables

    tables = zip(*[read_to_merge_one(filename, mode) for filename in filenames])
    return [None if tables1[0] is None else concatenate_tables(tables1, name)
            for name, tables1 in zip(('METADATA', 'SPECPHOT', mode.hdu, 'ABSORPTION'), tables)]


def _map_in_order(func, args, mp):
    """Like ``executor.map`` but with a limited number of results in memory,
    since the workers can be faster than whatever uses the results."""
    with spawn_executor(mp) as executor:
        pending = deque()
        for args1 in args:
            pending.append(executor.submit(func, *args1))
            if len(pending) >= 2 * mp:
                yield pending.popleft().result()
        while pending:
            yield pending.popleft().result()


def _domerge_hdf5(outfiles, mergefile, specprod=None, coadd_type=None,
                  mode='fastspec', mp=1, nbatch=8):
    """Merge output files into an HDF5 catalog without holding all of it in
    memory. There are ``mp`` processes, each of which reads ``nbatch`` files at
    a time, and ``mp`` threads to compress the merged data."""
    from fastspecfit.hdf5 import CatalogWriter
    from fastspecfit.io import create_output_header, read_units

    t0 = time.time()
    mode = get_mode(mode)
    nfiles = len(outfiles)
    log.info(f'Merging {nfiles:,d} files into {mergefile} with {mp} worker(s).')

    header = create_output_header(specprod=specprod, coadd_type=coadd_type, mode=mode,
                                  **_read_header_options(outfiles[0]))

    args = [(outfiles[ii:ii+nbatch], mode) for ii in range(0, nfiles, nbatch)]
    if mp > 1:
        batches = _map_in_order(_read_to_merge_batch, args, mp)
    else:
        batches = (_read_to_merge_batch(*args1) for args1 in args)

    nlog = max(len(args) // 10, 1) # report every 10%
    with CatalogWriter(mergefile, header, mode=mode, units=read_units(outfiles[0]), nthreads=mp) as writer:
        for ibatch, tables in enumerate(batches, start=1):
            writer.append(*tables)
            if ibatch % nlog == 0 and ibatch < len(args):
                dt = time.time() - t0
                log.info(f'Merged {writer.nobj:,d} objects ({100.*ibatch/len(args):.0f}% of the files) in '
                         f'{dt/60.:.1f} min; about {dt*(len(args)-ibatch)/ibatch/60.:.1f} min left.')

    log.info(fsftime('merge_catalogs', time.time()-t0,
                     context=f'nobj={writer.nobj:,d}, nfiles={nfiles}, file={os.path.basename(mergefile)}'))


def _domerge(outfiles, outprefix=None, specprod=None, coadd_type=None,
             mergefile=None, mode='fastspec', nside=None, mp=1):
    """Read and concatenate a set of per-healpix/tile output files into one
    catalog, which is HDF5 or FITS depending on the name of ``mergefile``."""
    from fastspecfit.hdf5 import is_hdf5, match_targeting_columns
    from fastspecfit.io import write_fastspecfit

    if is_hdf5(mergefile):
        return _domerge_hdf5(outfiles, mergefile, specprod=specprod,
                             coadd_type=coadd_type, mode=mode, mp=mp)

    mode = get_mode(mode)

    t0 = time.time()
    fastfit, absorption = None, None

    nfiles = len(outfiles)
    nlog = max(nfiles // 10, 100) # report every 10% (but no more often than every 100 files)
    log.info(f'Reading {nfiles:,d} files with {mp} worker(s).')

    def _read_all(results):
        # gather the (ordered) results, reporting our progress
        out = []
        for ifile, result in enumerate(results, start=1):
            out.append(result)
            if ifile % nlog == 0 and ifile < nfiles:
                dt = time.time() - t0
                log.info(f'Read {ifile:,d}/{nfiles:,d} files ({100.*ifile/nfiles:.0f}%) in '
                         f'{dt/60.:.1f} min; about {dt*(nfiles-ifile)/ifile/60.:.1f} min left.')
        return out

    mpargs = [[outfile, mode] for outfile in outfiles]
    if mp > 1:
        chunksize = max(nfiles // (4 * mp), 1)
        with spawn_executor(mp) as P:
            out = _read_all(P.map(_read_to_merge_one, mpargs, chunksize=chunksize))
    else:
        out = _read_all(read_to_merge_one(*mparg) for mparg in mpargs)
    out = list(zip(*out))

    t1 = time.time()
    log.info(f'Read {nfiles:,d} files in {(t1-t0)/60.:.1f} min; stacking the tables.')

    meta = vstack(match_targeting_columns(out[0]))
    specphot = vstack(out[1])
    if mode.hdu is not None:
        fastfit = vstack(out[2])
    if out[3][0] is not None:
        absorption = vstack(out[3], metadata_conflicts='silent')
    del out

    log.info(f'Stacked {len(meta):,d} objects in {(time.time()-t1)/60.:.1f} min.')

    _ctx = f'nobj={len(meta):,d}, nfiles={len(outfiles)}'
    if outprefix:
        _ctx += f', prefix={outprefix}'
    log.info(fsftime('merge_catalogs', time.time()-t0, context=_ctx))

    write_fastspecfit(meta, specphot, fastfit, outfile=mergefile, specprod=specprod,
                      coadd_type=coadd_type, mode=mode, nside=nside,
                      absorption=absorption, **_read_header_options(outfiles[0]))


def merge_groups(surveys, programs, merge_format='hdf5'):
    """Decide which surveys and programs to merge together.

    In HDF5, all the programs of the (relatively small) SV and special surveys
    are merged into ``sv`` (which includes ``cmx``) and ``special``, but only if
    all of them are requested, so that these files are always complete.
    Otherwise, and in FITS, there is one catalog per survey and program.

    Parameters
    ----------
    surveys, programs : :class:`list` of :class:`str`
        Requested surveys and programs.
    merge_format : :class:`str`, optional
        ``'hdf5'`` or ``'fits'``.

    Returns
    -------
    :class:`list` of :class:`tuple`
        Name (e.g., ``'main-dark'``), surveys, and programs of each catalog.

    """
    surveys, programs = list(surveys), list(programs)
    groups = []
    if merge_format == 'hdf5' and set(PROGRAMS) <= set(programs):
        for name, members in (('sv', SV_SURVEYS), ('special', ('special',))):
            if set(members) <= set(surveys):
                groups.append((name, list(members), programs))
                surveys = [survey for survey in surveys if survey not in members]
    groups += [(f'{survey}-{program}', [survey], [program])
               for survey in surveys for program in programs]
    return groups


def merge_fastspecfit(specprod=None, coadd_type=None, survey=None, program=None,
                      healpix=None, tile=None, night=None, sample=None,
                      mode='fastspec', specprod_dir=None, outdir_data='.',
                      merge_suffix=None, mergedir=None, overwrite=False, mp=1,
                      merge_format='hdf5', nside=1, nthreads=1):
    """Merge per-healpix or per-tile output catalogs into a single catalog.

    Runs only on MPI rank 0.

    Parameters
    ----------
    specprod : :class:`str` or None, optional
        DESI spectroscopic production name.
    coadd_type : :class:`str` or None, optional
        Coadd type: ``'healpix'``, ``'uniqpix'``, ``'cumulative'``,
        ``'pernight'``, etc.
    survey : :class:`str` or array-like of str, optional
        DESI survey name(s).
    program : :class:`str` or array-like of str, optional
        DESI program name(s).
    healpix : array-like or None, optional
        Specific pixel(s) to merge. Pass healpix values when
        ``coadd_type='healpix'``, or uniqpix values when
        ``coadd_type='uniqpix'``.
    tile : array-like or None, optional
        Specific tile ID(s) to merge.
    night : array-like or None, optional
        Specific observing night(s) to merge.
    sample : :class:`astropy.table.Table` or None, optional
        Input sample catalog; overrides file-system discovery.
    mode : :class:`str` or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode of the catalogs to merge. Defaults to ``'fastspec'``.
    specprod_dir : :class:`str` or None, optional
        Override the standard specprod directory path.
    outdir_data : :class:`str`, optional
        Root output directory. Default is ``'.'``.
    merge_suffix : :class:`str` or None, optional
        Filename suffix for sample-based merges. Default is ``'sample'``.
    mergedir : :class:`str` or None, optional
        Directory for merged output files; defaults to
        ``<outdir_data>/<specprod>/catalogs``.
    overwrite : :class:`bool`, optional
        If ``True``, overwrite existing merged output files. Default is
        ``False``.
    mp : :class:`int`, optional
        Number of multiprocessing workers. Default is 1.
    merge_format : :class:`str`, optional
        ``'hdf5'`` (the default; see :mod:`fastspecfit.hdf5`) or ``'fits'``.
    nside : :class:`int` or None, optional
        Only used if ``merge_format='fits'``: HEALPix nside for dividing the
        main-survey dark and bright catalogs, and any tile-based catalog, into
        multiple files, or 0 or ``None`` to not divide them. Default is 1.
    nthreads : :class:`int`, optional
        Number of threads used to find the files; see :func:`findfiles`.

    """
    if merge_format not in ('hdf5', 'fits'):
        errmsg = f'Unknown merge format {merge_format}; choose hdf5 or fits.'
        log.critical(errmsg)
        raise ValueError(errmsg)

    mode = get_mode(mode)
    outprefix = mode.prefix

    if mergedir is None:
        mergedir = os.path.join(outdir_data, specprod, 'catalogs')
    os.makedirs(mergedir, exist_ok=True)

    # list the catalogs to write: name, arguments of plan, and nside
    if sample is not None:
        catalogs = [(merge_suffix or 'sample', {'sample': sample}, None)]
    elif coadd_type in ('healpix', 'uniqpix'):
        if survey is None or program is None:
            log.warning(f'coadd_type={coadd_type} requires survey and program inputs.')
            return
        catalogs = [(name, {'coadd_type': coadd_type, 'survey': surveys, 'program': programs, 'healpix': healpix},
                     nside if name in ('main-dark', 'main-bright') else None)
                    for name, surveys, programs in merge_groups(survey, program, merge_format)]
    else:
        catalogs = [(coadd_type, {'coadd_type': coadd_type, 'tile': tile, 'night': night}, nside)]

    ext = 'h5' if merge_format == 'hdf5' else 'fits'
    for name, plan_args, nside1 in catalogs:
        mergefile = os.path.join(mergedir, f'{outprefix}-{specprod}-{name}.{ext}')
        if os.path.isfile(mergefile) and not overwrite:
            log.info(f'Merged output file {mergefile} exists!')
            continue
        _, _, outfiles, _ = plan(specprod=specprod, merge=True, mode=mode, specprod_dir=specprod_dir,
                                 outdir_data=outdir_data, overwrite=overwrite, nthreads=nthreads, **plan_args)
        if len(outfiles) > 0:
            _domerge(outfiles, mergefile=mergefile, outprefix=outprefix, specprod=specprod,
                     coadd_type=coadd_type, mode=mode, nside=nside1 or None, mp=mp)


# ---------------------------------------------------------------------------
# build_cmdargs: originally in bin/mpi-fastspecfit, moved here so that the
# per-file worker (_perfile_run) can call it from the fastspecfit.mpi module.
# ---------------------------------------------------------------------------

def _select_sample(sample, filename):
    """Select the objects of a sample which are in one file, given its name."""
    _, survey, program, pixnum = os.path.basename(filename).split('-')
    pixnum = int(pixnum.split('.')[0])
    pixcol = 'UNIQPIX' if 'UNIQPIX' in sample.colnames else 'HEALPIX'
    return sample[(sample['SURVEY'] == survey) & (sample['PROGRAM'] == program) &
                  (sample[pixcol] == pixnum)]


def build_cmdargs(args, redrockfile, outfile, sample=None, mode='fastspec',
                  input_redshifts=False, input_seeds=False):
    """Build the command-line argument string for a fitting mode or fastqa.

    Parameters
    ----------
    args : :class:`argparse.Namespace`
        Parsed command-line arguments.
    redrockfile : :class:`str`
        Path to the input redrock file (or QA output directory for ``--makeqa``).
    outfile : :class:`str`
        Path to the output FITS file (or input file for ``--makeqa``).
    sample : :class:`astropy.table.Table` or None, optional
        Optional target sample table with columns
        ``{SURVEY, PROGRAM, TARGETID}`` and either ``UNIQPIX`` or ``HEALPIX``.
    mode : :class:`str` or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Defaults to ``'fastspec'``.
    input_redshifts : :class:`bool`, optional
        If ``True``, include input redshifts from ``sample['Z']``.
    input_seeds : :class:`bool`, optional
        If ``True``, include input random seeds from ``sample['SEED']``.

    Returns
    -------
    cmd : :class:`str`
        Executable name (the name of the mode, or ``'fastqa'``).
    cmdargs : :class:`str`
        Command-line argument string.
    logfile : :class:`str`
        Path to the log file.

    """
    if args.makeqa:
        cmd = 'fastqa'
        cmdargs = f'{outfile} -o={redrockfile} --mp={args.mp}'

        if sample is not None:
            targetids = ','.join(_select_sample(sample, outfile)['TARGETID'].astype(str))
            cmdargs += f' --targetids={targetids}'

        options = format_options(args, add_model_options)
    else:
        cmd = get_mode(mode).name
        cmdargs = f'{redrockfile} -o={outfile} --mp={args.mp}'

        options = format_options(args, add_fitting_options)

        if sample is not None:
            sample1 = _select_sample(sample, redrockfile)
            targetids = ','.join(sample1['TARGETID'].astype(str))
            cmdargs += f' --targetids={targetids}'
            if input_redshifts:
                inputz = ','.join(sample1['Z'].astype(str))
                cmdargs += f' --input-redshifts={inputz}'
            if input_seeds:
                seeds = ','.join(sample1['SEED'].astype(str))
                cmdargs += f' --input-seeds={seeds}'
        else:
            if args.targetids is not None:
                cmdargs += f' --targetids={args.targetids}'

    if options:
        cmdargs += ' ' + ' '.join(options)
    if args.verbose:
        cmdargs += ' --verbose'
    if args.ntargets is not None:
        cmdargs += f' --ntargets={args.ntargets}'
    if args.firsttarget is not None:
        cmdargs += f' --firsttarget={args.firsttarget}'

    if args.makeqa:
        logfile = os.path.join(redrockfile, os.path.basename(outfile).replace('.gz', '').replace('.fits', '.log'))
    else:
        logfile = outfile.replace('.gz', '').replace('.fits', '.log')

    return cmd, cmdargs, logfile


# ---------------------------------------------------------------------------
# Per-file parallel worker state and functions (used by MPPool when
# --mp-per-file is set).  Placing these in the fastspecfit.mpi module (rather
# than in bin/mpi-fastspecfit) makes them picklable by fully-qualified name,
# which is required when multiprocessing uses the 'spawn' start method.
#
# _perfile_init() is the pool initializer: called once per worker at startup.
# _perfile_run()  is the per-task function: called once per healpix file.
# ---------------------------------------------------------------------------

_perfile_sample = None
_perfile_rank = None
_perfile_mode = 'fastspec'
_perfile_input_redshifts = False
_perfile_input_seeds = False


def _perfile_init(init_sc_args, sample, rank, mode, input_redshifts, input_seeds):
    """Pool initializer for --mp-per-file mode.

    Loads sc_data once per worker process and stores per-run state in
    module-level globals so that _perfile_run() can access them without
    per-task pickling overhead.
    """
    global _perfile_sample, _perfile_rank, _perfile_mode, _perfile_input_redshifts, _perfile_input_seeds
    from fastspecfit.singlecopy import sc_data
    sc_data.initialize(**init_sc_args)
    _perfile_sample = sample
    _perfile_rank = rank
    _perfile_mode = mode
    _perfile_input_redshifts = input_redshifts
    _perfile_input_seeds = input_seeds


def _perfile_run(redrockfile, outfile, ntarget, args):
    """Per-file worker task for --mp-per-file mode.

    Reads worker state from module-level globals set by _perfile_init(),
    builds per-file command args (forcing --mp=1 so no inner pool is
    created), and calls the driver of the fitting mode for this file.
    """
    import copy
    import fastspecfit.mpi as _mpi
    from desispec.parallel import stdouterr_redirected

    fitmode = get_mode(_mpi._perfile_mode)
    fast = fitmode.get_qa() if args.makeqa else fitmode.get_driver()

    # Force mp=1: all parallelism is at the file level; no inner pool needed.
    args_inner = copy.copy(args)
    args_inner.mp = 1

    cmd, cmdargs, logfile = build_cmdargs(
        args_inner, redrockfile, outfile,
        sample=_mpi._perfile_sample,
        mode=_mpi._perfile_mode,
        input_redshifts=_mpi._perfile_input_redshifts,
        input_seeds=_mpi._perfile_input_seeds,
    )

    if _mpi._perfile_rank == 0:
        log.info(f'Rank {_mpi._perfile_rank}: ntargets={ntarget}: {cmd} {cmdargs}')

    if getattr(args, 'dry_run', False):
        return

    try:
        t1 = time.time()
        outdir = os.path.dirname(logfile)
        if not os.path.isdir(outdir):
            os.makedirs(outdir, exist_ok=True)

        if getattr(args, 'nolog', False):
            err = fast(args=cmdargs.split(), comm=None)
        else:
            with stdouterr_redirected(to=logfile, overwrite=args.overwrite, comm=None):
                err = fast(args=cmdargs.split(), comm=None)

        log.info(fsftime('process_file', time.time()-t1,
                         context=f'rank={_mpi._perfile_rank}'))
        if err != 0:
            if not os.path.exists(outfile):
                log.warning(f'Rank {_mpi._perfile_rank} missing {outfile}')
                raise IOError
    except:
        log.warning(f'Rank {_mpi._perfile_rank} raised an exception')
        import traceback
        traceback.print_exc()
