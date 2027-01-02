"""
fastspecfit.qa
==============

"""
import os, re, sys, time
import numpy as np

from fastspecfit.components import QuasarContinuum
from fastspecfit.logger import log
from fastspecfit.modes import get_mode
from fastspecfit.options import add_model_options, add_version_option, infer_model_options
from fastspecfit.singlecopy import sc_data
from fastspecfit.util import MPPool, SMOOTH_KNOT_SPACING
from fastspecfit.cosmo import build_cosmology
from fastspecfit.templates import VDISP_NOMINAL

# Sticky per-process flag: once the Legacy Survey viewer is found
# unreachable, stop retrying it for every subsequent object in this process
# (see _fetch_cutout). Seeded once per fastqa() call by _probe_cutout_host()
# and propagated to multiprocessing workers via their pool initializer, so
# a single probe covers the whole call regardless of --mp.
_cutout_unreachable = False


def _probe_cutout_host(timeout=5):
    """One-shot reachability check for the Legacy Survey viewer host.

    Cheap up-front alternative to letting every worker separately discover
    an outage via _fetch_cutout()'s multi-attempt retry/backoff loop. Unlike
    socket.create_connection(), which tries *every* address getaddrinfo
    returns (this host round-robins across several backend IPs, so that can
    multiply the effective timeout severalfold), this only ever attempts the
    first resolved address, so the wall-clock cost is bounded by `timeout`.
    """
    import socket
    host, port = 'www.legacysurvey.org', 443
    try:
        family, socktype, proto, _, sockaddr = socket.getaddrinfo(
            host, port, socket.AF_UNSPEC, socket.SOCK_STREAM)[0]
        with socket.socket(family, socktype, proto) as sock:
            sock.settimeout(timeout)
            sock.connect(sockaddr)
        return True
    except OSError as e:
        log.warning(f'Legacy Survey viewer unreachable ({e}); skipping image cutouts for this run.')
        return False


def _qa_worker_init(cutout_unreachable=False, **init_sc_args):
    """Pool initializer: seed this worker's cutout-reachability state, then
    initialize the single-copy objects as usual."""
    global _cutout_unreachable
    _cutout_unreachable = cutout_unreachable
    sc_data.initialize(**init_sc_args)


def _corner_plot(plotdata, bins, ranges, labels, titles, truths, sigmas,
                 suptitle, pngfile, subplots_adjust=None):
    """Minimal corner-style N×N plot: histograms on the diagonal, scatter on the lower triangle.

    Parameters
    ----------
    plotdata : array_like, shape (nsamples, ndim)
        Monte Carlo samples, one column per parameter.
    bins : int
        Number of histogram bins.
    ranges : list of (lo, hi) tuples
        Axis limits for each parameter.
    labels : list of str
        Axis labels, one per parameter.
    titles : list of str
        Titles shown above each diagonal histogram (typically best-fit ± sigma).
    truths : list of float
        Best-fit values; drawn as solid vertical/horizontal lines.
    sigmas : list of float
        1σ uncertainties; drawn as dashed lines on diagonal histograms.
    suptitle : str
        Figure suptitle.
    pngfile : str
        Output PNG filename.
    subplots_adjust : dict or None, optional
        Keyword arguments forwarded to ``fig.subplots_adjust``; if ``None``
        ``tight_layout`` is called instead.
    """
    import matplotlib.pyplot as plt

    ndim = plotdata.shape[1]
    figsize = max(3 * ndim, 6)
    fig, axes = plt.subplots(ndim, ndim, figsize=(figsize, figsize))
    ax = np.array(axes).reshape((ndim, ndim))

    for yi in range(ndim):
        for xi in range(ndim):
            a = ax[yi, xi]
            if xi > yi:
                a.set_visible(False)
                continue

            lo_x, hi_x = ranges[xi]
            lo_y, hi_y = ranges[yi]

            if xi == yi:
                a.hist(plotdata[:, xi], bins=bins, range=(lo_x, hi_x),
                       color='gray', alpha=0.75, edgecolor='k')
                a.axvline(truths[xi], color='C0', lw=2, ls='-')
                a.axvline(truths[xi] + sigmas[xi], color='C0', lw=1, ls='--')
                a.axvline(truths[xi] - sigmas[xi], color='C0', lw=1, ls='--')
                a.set_title(titles[xi], fontsize=8)
                a.set_xlim(lo_x, hi_x)
                if xi == 0:
                    a.set_ylabel('Number of\nRealizations')
                else:
                    twin = a.twinx()
                    twin.set_yticklabels([])
                    twin.set_ylabel('Number of\nRealizations')
                    twin.tick_params(right=False)
                    a.tick_params(labelleft=False)
            else:
                a.scatter(plotdata[:, xi], plotdata[:, yi],
                          color='C1', s=10, alpha=0.75,
                          edgecolors='k', linewidths=0.5)
                a.axvline(truths[xi], color='C0', lw=1, ls='-', alpha=0.75)
                a.axhline(truths[yi], color='C0', lw=1, ls='-', alpha=0.75)
                a.set_xlim(lo_x, hi_x)
                a.set_ylim(lo_y, hi_y)
                if xi == 0:
                    a.set_ylabel(labels[yi])
                else:
                    a.tick_params(labelleft=False)

            if yi == ndim - 1:
                a.set_xlabel(labels[xi])
            else:
                a.tick_params(labelbottom=False)

    fig.suptitle(suptitle)
    if subplots_adjust:
        fig.subplots_adjust(**subplots_adjust)
    else:
        fig.tight_layout()
    fig.savefig(pngfile)
    plt.close()
    log.info(f'Wrote {pngfile}')


def format_niceline(line):
    """Simple function to nicely format the name of a line."""
    match line:
        case 'lyalpha':
            return r'Ly$\alpha$'
        case 'nv_1240':
            return r'NV $\lambda1240$'
        case 'oi_1304':
            return r'OI $\lambda1304$'
        case 'siliv_1396':
            return r'SiIV $\lambda1396$'
        case 'siliv_oiv_1399':
            return r'SiIV/OIV] $\lambda1399$'
        case 'civ_1549':
            return r'CIV $\lambda1549$'
        case 'heii_1640':
            return r'HeII $\lambda1640$'
        case 'aliii_1857':
            return r'AlIII $\lambda1857$'
        case 'siliii_1892':
            return r'SiIII] $\lambda1892$'
        case 'ciii_1908':
            return r'CIII] $\lambda1908$'
        case 'ciii_siliii_1908':
            return r'CIII]/SiIII] $\lambda1908$'
        case 'mgii_2796':
            return r'MgII $\lambda2796$'
        case 'mgii_2803':
            return r'MgII $\lambda2803$'
        case 'nev_3346':
            return r'[NeV] $\lambda3346$'
        case 'nev_3426':
            return r'[NeV] $\lambda3426$'
        case 'oii_3726':
            return r'[OII] $\lambda3726$'
        case 'oii_3729':
            return r'[OII] $\lambda3729$'
        case 'neiii_3869':
            return r'[NeIII] $\lambda3869$'
        case 'h8':
            return r'H$8$'
        case 'h8_broad':
            return r'H$8_{b}$'
        case 'hepsilon':
            return r'H$\epsilon$'
        case 'hepsilon_broad':
            return r'H$\epsilon_{b}$'
        case 'hdelta':
            return r'H$\delta$'
        case 'hdelta_broad':
            return r'H$\delta_{b}$'
        case 'hgamma':
            return r'H$\gamma$'
        case 'hgamma_broad':
            return r'H$\gamma_{b}$'
        case 'oiii_4363':
            return r'[OIII] $\lambda4363$'
        case 'hei_4471':
            return r'HeI $\lambda4471$'
        case 'heii_4686':
            return r'HeII $\lambda4686$'
        case 'heii_4686_broad':
            return r'HeII $\lambda4686_{b}$'
        case 'hbeta':
            return r'H$\beta$'
        case 'hbeta_broad':
            return r'H$\beta_{b}$'
        case 'oiii_4959':
            return r'[OIII] $\lambda4959$'
        case 'oiii_5007':
            return r'[OIII] $\lambda5007$'
        case 'nii_5755':
            return r'[NII] $\lambda5755$'
        case 'hei_5876':
            return r'HeI $\lambda5876$'
        case 'oi_6300':
            return r'[OI] $\lambda6300$'
        case 'siii_6312':
            return r'[SIII] $\lambda6312$'
        case 'nii_6548':
            return r'[NII] $\lambda6548$'
        case 'halpha':
            return r'H$\alpha$'
        case 'halpha_broad':
            return r'H$\alpha_{b}$'
        case 'nii_6584':
            return r'[NII] $\lambda6584$'
        case 'sii_6716':
            return r'[SII] $\lambda6716$'
        case 'sii_6731':
            return r'[SII] $\lambda6731$'
        case 'siii_9069':
            return r'[SIII] $\lambda9069$'
        case 'siii_9532':
            return r'[SIII] $\lambda9532$'
        case _:
            # additional component of a line, e.g., oiii_5007_wing
            base, _, suffix = line.rpartition('_')
            if base and format_niceline(base) != base:
                return f'{format_niceline(base)} ({suffix})'
            return line


def _target_label(metadata, coadd_type, uniqueid_col=None):
    """Build target identification strings for the QA figure legend.

    Parameters
    ----------
    metadata : :class:`astropy.table.Row`
        Object metadata.
    coadd_type : :class:`str`
        Coadd type (e.g., ``'healpix'``).
    uniqueid_col : :class:`str` or None, optional
        Column name identifying each target, used only when
        ``coadd_type='external'`` (non-DESI samples with no
        SURVEY/PROGRAM/HEALPIX/TARGETID structure). Defaults to
        ``sc_data.photometry.uniqueid_col`` when ``None``.

    Returns
    -------
    :class:`list` of :class:`str`
        Two or three strings identifying the target for display.

    Raises
    ------
    ValueError
        If ``coadd_type`` is not recognized.

    """
    if coadd_type == 'uniqpix':
        return [
            'Survey/Program/Uniqpix: {}/{}/{}'.format(
                metadata['SURVEY'], metadata['PROGRAM'], metadata['UNIQPIX']),
            'TargetID: {}'.format(metadata['TARGETID']),
        ]
    elif coadd_type in ('healpix', 'custom'):
        return [
            'Survey/Program/Healpix: {}/{}/{}'.format(
                metadata['SURVEY'], metadata['PROGRAM'], metadata['HEALPIX']),
            'TargetID: {}'.format(metadata['TARGETID']),
        ]
    elif coadd_type in ('cumulative', 'pernight'):
        return [
            'Tile/Night/Fiber: {}/{}/{}'.format(
                metadata['TILEID'], metadata['NIGHT'], metadata['FIBER']),
            'TargetID: {}'.format(metadata['TARGETID']),
        ]
    elif coadd_type == 'perexp':
        return [
            'Tile/Night/Fiber: {}/{}/{}'.format(
                metadata['TILEID'], metadata['NIGHT'], metadata['FIBER']),
            'Night/Fiber: {}/{}'.format(metadata['NIGHT'], metadata['FIBER']),
            'TargetID: {}'.format(metadata['TARGETID']),
        ]
    elif coadd_type == 'stacked':
        return ['StackID: {}'.format(metadata['STACKID']), '']
    elif coadd_type == 'external':
        if uniqueid_col is None:
            uniqueid_col = sc_data.photometry.uniqueid_col
        return [f'{uniqueid_col}: {metadata[uniqueid_col]}', '']
    else:
        errmsg = 'Unrecognized coadd_type {}!'.format(coadd_type)
        log.critical(errmsg)
        raise ValueError(errmsg)


def _compute_line_stats(EMFit, fastspec, data, redshift, snrcut=1.5):
    """Compute per-group kinematics for in-range emission lines.

    Calls :meth:`EMFit.compute_inrange_lines` and collects sigma and redshift
    statistics for narrow, broad Balmer, and UV lines detected above
    ``snrcut``.

    Parameters
    ----------
    EMFit : :class:`fastspecfit.emlines.EMFitTools`
        Emission-line fitting tools instance.
    fastspec : :class:`astropy.table.Row`
        Best-fit emission-line parameters.
    data : :class:`dict`
        Spectral data dictionary containing a ``wave`` key.
    redshift : :class:`float`
        Object redshift.
    snrcut : :class:`float`, optional
        Minimum amplitude S/N to include a line. Default is 1.5.

    Returns
    -------
    linetable : :class:`astropy.table.Table`
        Emission lines falling within the observed wavelength range.
    line_stats : :class:`astropy.table.Table`
        Mean sigma and redshift for NARROW, BROAD, and UV line groups.

    """
    from astropy.table import Table
    from fastspecfit.util import C_LIGHT

    fullwave = np.hstack(data['wave'])
    EMFit.compute_inrange_lines(redshift, wavelims=(np.min(fullwave), np.max(fullwave)))
    linetable = EMFit.line_table[EMFit.line_in_range]

    narrow_stats, broad_stats, uv_stats = [], [], []
    for name, role in linetable.iterrows('name', 'role'):
        linesnr = fastspec[f'{name.upper()}_AMP'] * np.sqrt(fastspec[f'{name.upper()}_AMP_IVAR'])
        linez = (1. + redshift) * (1. + fastspec[f'{name.upper()}_VSHIFT'] / C_LIGHT) - 1.
        linesigma = fastspec[f'{name.upper()}_SIGMA']
        if linesnr > snrcut and name not in EMFit.constraints.components:
            stats = {'narrow': narrow_stats, 'broad': uv_stats, 'broad_balmer': broad_stats}[role]
            stats.append((linesigma, linez))

    line_stats = Table()
    for groupname, stats in zip(['NARROW', 'BROAD', 'UV'],
                                [narrow_stats, broad_stats, uv_stats]):
        if len(stats) > 0:
            stats = np.array(stats)
            sigmas, redshifts = stats[:, 0], stats[:, 1]
            line_stats[f'{groupname}_SIGMA'] = [np.mean(sigmas)]
            line_stats[f'{groupname}_SIGMARMS'] = [np.std(sigmas)]
            line_stats[f'{groupname}_Z'] = [np.mean(redshifts)]
            line_stats[f'{groupname}_ZRMS'] = [np.std(redshifts)]
        else:
            line_stats[f'{groupname}_SIGMA'] = [0.]
            line_stats[f'{groupname}_SIGMARMS'] = [0.]
            line_stats[f'{groupname}_Z'] = [redshift]
            line_stats[f'{groupname}_ZRMS'] = [0.]

    return linetable, line_stats


def _format_value(specphot, label, col, fmt, units='', scale=1.):
    """Label, value, and (if measured) uncertainty of one parameter."""
    val, val_ivar = specphot[col] * scale, specphot[f'{col}_IVAR'] / scale**2
    if val_ivar > 0.:
        val_sig = 1. / np.sqrt(val_ivar)
        return label + '=$' + fmt.format(val) + r'\pm' + fmt.format(val_sig) + '$' + units
    return label + '=' + fmt.format(val)


def _stellar_legend(specphot, fastphot):
    """Parameters of the stellar continuum; see :data:`COMPONENT_LEGENDS`."""
    leg = {}
    for key, label, col, fmt, units in zip(
            ['age', 'tauv', 'mstar', 'sfr', 'zzsun'],
            ['Age', r'$\tau_{V}$', r'$\log_{10}(M/M_{\odot})$', r'$\mathrm{SFR}$', r'$Z/Z_{\odot}$'],
            ['AGE', 'TAUV', 'LOGMSTAR', 'SFR', 'ZZSUN'],
            ['{:.2f}', '{:.2f}', '{:.2f}', '{:.1f}', '{:.1f}'],
            [' Gyr', '', '', r' $M_{\odot}/\mathrm{yr}$', '']):
        leg[key] = _format_value(specphot, label, col, fmt, units)

    if 'DUST_SLOPE' in specphot.colnames and specphot['DUST_SLOPE_IVAR'] > 0.:
        leg['tauv'] += r', slope $={:.2f}\pm{:.2f}$'.format(
            specphot['DUST_SLOPE'], 1. / np.sqrt(specphot['DUST_SLOPE_IVAR']))

    if fastphot:
        vdisp = r'$\sigma_{star}=$'+'{:.0f}'.format(specphot['VDISP'])+' km/s'
    elif specphot['VDISP_IVAR'] > 0:
        vdisp = r'$\sigma_{{star}}={:.0f}\pm{:.0f}$ km/s'.format(
            specphot['VDISP'], 1./np.sqrt(specphot['VDISP_IVAR']))
    else:
        vdisp = r'$\sigma_{{star}}={:.0f}$ km/s'.format(specphot['VDISP'])

    breaks = [r'$D_{n}(4000)_{\mathrm{model}}=$'+r'${:.3f}$'.format(specphot['DN4000_MODEL'])]
    if not fastphot and specphot['DN4000_IVAR'] > 0:
        breaks += [r'$D_{n}(4000)_{\mathrm{data}}=$'+r'${:.3f}$'.format(specphot['DN4000'])]

    return {'sed': [leg[key] for key in ('zzsun', 'tauv', 'sfr', 'age', 'mstar')],
            'width': [vdisp], 'spectrum': breaks}


def _quasar_legend(specphot, fastphot):
    """Parameters of the continuum of a quasar; see :data:`COMPONENT_LEGENDS`."""
    solarlum = np.log10(3.846e33) + 10. # LOGL is in units of 1e10 Lsun

    sed = [_format_value(specphot, r'$\alpha_{\nu}$', 'PL_SLOPE', '{:.2f}')]
    if specphot['TAUV'] > 0.:
        sed += [_format_value(specphot, r'$\tau_{V}$', 'TAUV', '{:.2f}')]
    if specphot['HOTDUST_FLUX'] > 0.:
        sed += [r'Warm / hot dust $={:.2f}$'.format(specphot['WARMDUST_FLUX'] / specphot['HOTDUST_FLUX'])]

    # do not list the luminosities if there is no fit
    lums = []
    for wave in ('1450', '3000', '5100'):
        logl = specphot[f'LOGL_{wave}']
        if specphot['PL_FLUX'] > 0.:
            lums += [r'$\log\,\lambda L_{' + wave + '}' + f'={logl + solarlum:.2f}$ erg/s']

    width = _format_value(specphot, r'$\sigma_{\mathrm{Fe}}$', 'FE_SIGMA', '{:.0f}', ' km/s')
    if specphot['FE_SIGMA_IVAR'] == 0.:
        width += ' km/s' # not measured

    return {'sed': sed, 'width': [width], 'spectrum': lums}


# Text with the parameters of each of the continuum components in
# FitMode.components: 'sed' goes in the panel with the photometry, 'width' with
# the redshift and line widths, and 'spectrum' with the absolute magnitudes.
COMPONENT_LEGENDS = {
    'stellar': _stellar_legend,
    'quasar': _quasar_legend,
}

# Label, color, line style, and spectra to add together, for each part of a continuum
# component which is plotted separately. There are none for the stellar continuum.
COMPONENT_PARTS = {
    'quasar': (('Power law', '#7b2cbf', '--', ('PL', )),
               ('Iron', '#d6006c', '-', ('FE_UV', 'FE_OPT')), # not smooth, so gaps are confusing
               ('Balmer continuum', '#0077b6', ':', ('BALMER', )),
               ('Host galaxy', '#2d6a4f', (0, (4, 1)), ('HOST', )),
               ('Hot dust', '#e85d04', '-.', ('HOT', )),
               ('Warm dust', '#7f5539', (0, (7, 1.5, 1, 1.5, 1, 1.5)), ('WARM', ))),
}


def _build_continuum(CTools, specphot, mode, lines=False):
    """Build the best-fitting continuum of any fitting mode.

    Parameters
    ----------
    CTools : :class:`fastspecfit.continuum.ContinuumTools`
        Continuum fitting tools with data already loaded.
    specphot : :class:`astropy.table.Row`
        Spectrophotometric fit results.
    mode : :class:`~fastspecfit.modes.FitMode`
        Fitting mode, which lists the continuum components.
    lines : :class:`bool`, optional
        Include the emission lines which are part of the model of the
        photometry, if any. Default is ``False``.

    Returns
    -------
    contmodel : :class:`numpy.ndarray` [npix]
        Full-wavelength, observed-frame continuum model.
    parts : :class:`list` of :class:`tuple`
        Label, color, line style, and full-wavelength spectrum of each part of the model
        which should be plotted separately.

    """
    from fastspecfit.models import CONTINUUM_MODELS, _quasar_spectra

    tools = {'templates': CTools.templates, 'igm': CTools.igm, 'cosmology': sc_data.cosmology}
    redshift = CTools.data['redshift']

    contmodel = np.zeros(CTools.templates.npix)
    parts = []
    for name in mode.components:
        contmodel += CONTINUUM_MODELS[name](specphot, redshift, tools, CTools.fluxnorm, lines=lines)[1]
        if name in COMPONENT_PARTS:
            _, spectra = _quasar_spectra(specphot, redshift, tools, CTools.fluxnorm)
            for label, color, ls, keys in COMPONENT_PARTS[name]:
                flux = sum(spectra[key] for key in keys)
                if np.any(flux > 0.):
                    parts.append((label, color, ls, flux))

    return contmodel, parts


def _build_legend(metadata, specphot, fastspec, phot, mode, redshift,
                  line_stats=None, snrcut=1.5):
    """Build legend dictionaries for the QA figure.

    Parameters
    ----------
    metadata : :class:`astropy.table.Row`
        Object metadata.
    specphot : :class:`astropy.table.Row`
        Spectrophotometric measurements.
    fastspec : :class:`astropy.table.Row` or None
        Emission-line fit results; ``None`` for ``fastphot`` mode.
    phot : :class:`fastspecfit.photometry.Photometry`
        Photometry object with absolute magnitude filter definitions.
    mode : :class:`~fastspecfit.modes.FitMode`
        Fitting mode.
    redshift : :class:`float`
        Object redshift.
    line_stats : :class:`astropy.table.Table` or None, optional
        Line kinematics returned by :func:`_compute_line_stats`.
    snrcut : :class:`float`, optional
        Minimum line S/N for emission-line legend entries. Default is 1.5.

    Returns
    -------
    leg : :class:`dict`
        Main legend entries (abs mags, kinematics, and the ``sed``, ``width``, and
        ``spectrum`` parameters of the continuum; see :data:`COMPONENT_LEGENDS`).
    leg_broad : :class:`dict`
        Broad Balmer line entries.
    leg_narrow : :class:`dict`
        Narrow line entries.
    leg_uv : :class:`dict`
        UV line entries.

    """
    from fastspecfit.util import C_LIGHT, reduced_chi2

    leg = {
        'z': '$z={:.7f}$'.format(redshift),
        'rchi2_phot': r'$\chi^{2}_{\nu,\mathrm{phot}}=$'+r'${:.2f}$'.format(reduced_chi2(specphot, 'PHOT')),
    }

    fastphot, fitstack = not mode.fit_spectra, mode.stacked

    for name in mode.components:
        for key, txt in COMPONENT_LEGENDS[name](specphot, fastphot).items():
            leg[key] = leg.get(key, []) + txt

    gindx = np.argmin(np.abs(phot.absmag_filters.effective_wavelengths.value / (1.+phot.band_shift) - 4300))
    rindx = np.argmin(np.abs(phot.absmag_filters.effective_wavelengths.value / (1.+phot.band_shift) - 5600))
    zindx = np.argmin(np.abs(phot.absmag_filters.effective_wavelengths.value / (1.+phot.band_shift) - 8100))
    absmag_gband = phot.absmag_bands[gindx]
    absmag_rband = phot.absmag_bands[rindx]
    absmag_zband = phot.absmag_bands[zindx]
    shift_gband = phot.band_shift[gindx]
    shift_rband = phot.band_shift[rindx]
    shift_zband = phot.band_shift[zindx]

    leg.update({'absmag_r': '$M_{{{}{}}}={:.2f}$'.format(
        str(shift_rband), absmag_rband.lower().replace('decam_', '').replace('sdss_', ''),
        specphot['ABSMAG{:02d}_{}'.format(int(10*shift_rband), absmag_rband.upper())])})
    if gindx != rindx:
        gr = (specphot['ABSMAG{:02d}_{}'.format(int(10*shift_gband), absmag_gband.upper())] -
              specphot['ABSMAG{:02d}_{}'.format(int(10*shift_rband), absmag_rband.upper())])
        leg.update({'absmag_gr': '$M_{{{}{}}}-M_{{{}{}}}={:.3f}$'.format(
            str(shift_gband), absmag_gband.lower(), str(shift_rband), absmag_rband.lower(),
            gr).replace('decam_', '').replace('sdss_', '')})
    if zindx != rindx:
        rz = (specphot['ABSMAG{:02d}_{}'.format(int(10*shift_rband), absmag_rband.upper())] -
              specphot['ABSMAG{:02d}_{}'.format(int(10*shift_zband), absmag_zband.upper())])
        leg.update({'absmag_rz': '$M_{{{}{}}}-M_{{{}{}}}={:.3f}$'.format(
            str(shift_rband), absmag_rband.lower(), str(shift_zband), absmag_zband.lower(),
            rz).replace('decam_', '').replace('sdss_', '')})

    if not fastphot:
        leg['rchi2'] = r'$\chi^{2}_{\nu,\mathrm{specphot}}$='+'{:.2f}'.format(reduced_chi2(specphot))
        leg['rchi2_cont'] = r'$\chi^{2}_{\nu,\mathrm{cont}}$='+'{:.2f}'.format(reduced_chi2(specphot, 'CONT'))

    if not fitstack:
        if redshift != metadata['Z_RR']:
            leg['redshift'] = r'$z_{\mathrm{Redrock}}=$'+r'${:.7f}$'.format(metadata['Z_RR'])

    leg_broad, leg_narrow, leg_uv = {}, {}, {}

    if not fastphot:
        if 'LYALPHA_AMP' in fastspec.colnames and fastspec['LYALPHA_AMP']*np.sqrt(fastspec['LYALPHA_AMP_IVAR']) > snrcut:
            leg_uv['ewlya'] = r'EW(Ly$\alpha$)'+r'$={:.1f}$'.format(fastspec['LYALPHA_EW'])+r' $\AA$'
        if 'CIV_1549_AMP' in fastspec.colnames and fastspec['CIV_1549_AMP']*np.sqrt(fastspec['CIV_1549_AMP_IVAR']) > snrcut:
            leg_uv['ewciv'] = r'EW(CIV)'+r'$={:.1f}$'.format(fastspec['CIV_1549_EW'])+r' $\AA$'
        for line, label in (('CIII_SILIII_1908', 'CIII]/SiIII]'), ('CIII_1908', 'CIII]')):
            if f'{line}_AMP' in fastspec.colnames and fastspec[f'{line}_AMP']*np.sqrt(fastspec[f'{line}_AMP_IVAR']) > snrcut:
                leg_uv['ewciii'] = f'EW({label})'+r'$={:.1f}$'.format(fastspec[f'{line}_EW'])+r' $\AA$'
        if 'MGII_2796_AMP' in fastspec.colnames and (
                fastspec['MGII_2796_AMP']*np.sqrt(fastspec['MGII_2796_AMP_IVAR']) > snrcut or
                fastspec['MGII_2803_AMP']*np.sqrt(fastspec['MGII_2803_AMP_IVAR']) > snrcut):
            leg_uv['ewmgii'] = r'EW(MgII)'+r'$={:.1f}$'.format(fastspec['MGII_2796_EW']+fastspec['MGII_2803_EW'])+r' $\AA$'
            if fastspec['MGII_DOUBLET_RATIO_IVAR'] > 0: # zero if the ratio is fixed
                leg_uv['mgii_doublet'] = r'MgII $\lambda2796/\lambda2803={:.3f}$'.format(fastspec['MGII_DOUBLET_RATIO'])

        leg['rchi2_line'] = r'$\chi^{2}_{\nu,\mathrm{line}}=$'+r'${:.2f}$'.format(reduced_chi2(specphot, 'LINE'))
        if fastspec['DELTA_LINENDOF'] > 0: # zero if not tested
            leg_broad['deltachi2'] = r'$\Delta\chi^{2}_{\mathrm{broad}}=$'+r'${:.0f}\ (\Delta\nu={:.0f})$'.format(
                fastspec['DELTA_LINECHI2'], fastspec['DELTA_LINENDOF'])

        if 'HALPHA_BROAD_AMP' in fastspec.colnames and fastspec['HALPHA_BROAD_AMP']*np.sqrt(fastspec['HALPHA_BROAD_AMP_IVAR']) > snrcut:
            leg_broad['ewbalmer_broad'] = r'EW(H$\alpha)_{\mathrm{broad}}=$'+r'${:.1f}$'.format(fastspec['HALPHA_BROAD_EW'])+r' $\AA$'
        elif 'HBETA_BROAD_AMP' in fastspec.colnames and fastspec['HBETA_BROAD_AMP']*np.sqrt(fastspec['HBETA_BROAD_AMP_IVAR']) > snrcut:
            leg_broad['ewbalmer_broad'] = r'EW(H$\beta)_{\mathrm{broad}}=$'+r'${:.1f}$'.format(fastspec['HBETA_BROAD_EW'])+r' $\AA$'
        elif 'HGAMMA_BROAD_AMP' in fastspec.colnames and fastspec['HGAMMA_BROAD_AMP']*np.sqrt(fastspec['HGAMMA_BROAD_AMP_IVAR']) > snrcut:
            leg_broad['ewbalmer_broad'] = r'EW(H$\gamma)_{\mathrm{broad}}=$'+r'${:.1f}$'.format(fastspec['HGAMMA_BROAD_EW'])+r' $\AA$'

        # Optional kinematic groups which are in the best-fitting model. The
        # kinematics and EW are those of the first line which was measured,
        # starting with the anchor of the group.
        def _value(col):
            value, ivar = fastspec[col], fastspec[f'{col}_IVAR']
            return f'${value:.0f}' + (r'\pm' + f'{1./np.sqrt(ivar):.0f}' if ivar > 0. else '') + '$'

        leg['groups'] = []
        constraints = sc_data.constraints
        for gname in constraints.group_tests:
            chi2col, ndofcol, _ = constraints.get_test_columns(gname)
            lines = [line for line in constraints.group_lines[gname] if
                     f'{line.upper()}_AMP' in fastspec.colnames and fastspec[f'{line.upper()}_AMP'] != 0.]
            if len(lines) == 0 or chi2col not in fastspec.colnames:
                continue
            line = lines[0]
            label = r'_{\mathrm{' + gname.partition('.')[2].replace('_', r'\ ') + r'}}'
            leg['groups'] += [
                r'$\sigma' + label + '=$' + _value(f'{line.upper()}_SIGMA') + ' km/s',
                r'$\Delta v' + label + '=$' + _value(f'{line.upper()}_VSHIFT') + ' km/s']
            if leg_broad:
                leg_broad[f'blank_{gname}'] = ''
            leg_broad[chi2col] = r'$\Delta\chi^{2}' + label + '=$' + \
                f'${fastspec[chi2col]:.0f}' + r'\ (\Delta\nu=' + f'{fastspec[ndofcol]:.0f})$'
            if fastspec[f'{line.upper()}_EW_IVAR'] > 0.: # zero if not measured
                name = format_niceline(constraints.components.get(line, line))
                leg_broad[f'ew_{gname}'] = f'EW({name}' + '$)' + label + '=$' + \
                    f'${fastspec[f"{line.upper()}_EW"]:.1f}$' + r' $\AA$'

        if (fastspec['OII_3726_AMP']*np.sqrt(fastspec['OII_3726_AMP_IVAR']) > snrcut or
                fastspec['OII_3729_AMP']*np.sqrt(fastspec['OII_3729_AMP_IVAR']) > snrcut):
            leg_narrow['ewoii'] = r'EW([OII])'+r'$={:.1f}$'.format(fastspec['OII_3726_EW']+fastspec['OII_3729_EW'])+r' $\AA$'
        if fastspec['OIII_5007_AMP']*np.sqrt(fastspec['OIII_5007_AMP_IVAR']) > snrcut:
            leg_narrow['ewoiii'] = r'EW([OIII])'+r'$={:.1f}$'.format(fastspec['OIII_5007_EW'])+r' $\AA$'
        if fastspec['HALPHA_AMP']*np.sqrt(fastspec['HALPHA_AMP_IVAR']) > snrcut:
            leg_narrow['ewbalmer_narrow'] = r'EW(H$\alpha)=$'+r'${:.1f}$'.format(fastspec['HALPHA_EW'])+r' $\AA$'
        elif fastspec['HBETA_AMP']*np.sqrt(fastspec['HBETA_AMP_IVAR']) > snrcut:
            leg_narrow['ewbalmer_narrow'] = r'EW(H$\beta)=$'+r'${:.1f}$'.format(fastspec['HBETA_EW'])+r' $\AA$'
        elif fastspec['HGAMMA_AMP']*np.sqrt(fastspec['HGAMMA_AMP_IVAR']) > snrcut:
            leg_narrow['ewbalmer_narrow'] = r'EW(H$\gamma)=$'+r'${:.1f}$'.format(fastspec['HGAMMA_EW'])+r' $\AA$'

        if (fastspec['HALPHA_AMP']*np.sqrt(fastspec['HALPHA_AMP_IVAR']) > snrcut and
                fastspec['HBETA_AMP']*np.sqrt(fastspec['HBETA_AMP_IVAR']) > snrcut):
            leg_narrow['hahb'] = r'$\mathrm{H}\alpha/\mathrm{H}\beta=$'+r'${:.3f}$'.format(
                fastspec['HALPHA_FLUX']/fastspec['HBETA_FLUX'])
        if ('hahb' not in leg_narrow.keys() and
                fastspec['HBETA_AMP']*np.sqrt(fastspec['HBETA_AMP_IVAR']) > snrcut and
                fastspec['HGAMMA_AMP']*np.sqrt(fastspec['HGAMMA_AMP_IVAR']) > snrcut):
            leg_narrow['hbhg'] = r'$\mathrm{H}\beta/\mathrm{H}\gamma=$'+r'${:.3f}$'.format(
                fastspec['HBETA_FLUX']/fastspec['HGAMMA_FLUX'])
        if (fastspec['HBETA_AMP']*np.sqrt(fastspec['HBETA_AMP_IVAR']) > snrcut and
                fastspec['OIII_5007_AMP']*np.sqrt(fastspec['OIII_5007_AMP_IVAR']) > snrcut and
                fastspec['HBETA_FLUX'] > 0 and fastspec['OIII_5007_FLUX'] > 0):
            leg_narrow['oiiihb'] = r'$\log_{10}(\mathrm{[OIII]/H}\beta)=$'+r'${:.3f}$'.format(
                np.log10(fastspec['OIII_5007_FLUX']/fastspec['HBETA_FLUX']))
        if (fastspec['HALPHA_AMP']*np.sqrt(fastspec['HALPHA_AMP_IVAR']) > snrcut and
                fastspec['NII_6584_AMP']*np.sqrt(fastspec['NII_6584_AMP_IVAR']) > snrcut and
                fastspec['HALPHA_FLUX'] > 0 and fastspec['NII_6584_FLUX'] > 0):
            leg_narrow['niiha'] = r'$\log_{10}(\mathrm{[NII]/H}\alpha)=$'+r'${:.3f}$'.format(
                np.log10(fastspec['NII_6584_FLUX']/fastspec['HALPHA_FLUX']))
        if (fastspec['OII_3726_AMP']*np.sqrt(fastspec['OII_3726_AMP_IVAR']) > snrcut or
                fastspec['OII_3729_AMP']*np.sqrt(fastspec['OII_3729_AMP_IVAR']) > snrcut):
            leg_narrow['oii_doublet'] = r'[OII] $\lambda3726/\lambda3729={:.3f}$'.format(fastspec['OII_DOUBLET_RATIO'])
        if (fastspec['SII_6716_AMP']*np.sqrt(fastspec['SII_6716_AMP_IVAR']) > snrcut or
                fastspec['SII_6731_AMP']*np.sqrt(fastspec['SII_6731_AMP_IVAR']) > snrcut):
            leg_narrow['sii_doublet'] = r'[SII] $\lambda6731/\lambda6716={:.3f}$'.format(fastspec['SII_DOUBLET_RATIO'])

        if line_stats is not None:
            dvfactor = C_LIGHT / (1. + redshift) # rest-frame velocity [km/s]
            if line_stats['NARROW_Z'][0] != redshift:
                if line_stats['NARROW_ZRMS'][0] > 0:
                    leg['dv_narrow'] = r'$\Delta v_{\mathrm{narrow}}=$'+r'${:.0f}\pm{:.0f}$ km/s'.format(
                        dvfactor*(line_stats['NARROW_Z'][0]-redshift), dvfactor*line_stats['NARROW_ZRMS'][0])
                else:
                    leg['dv_narrow'] = r'$\Delta v_{\mathrm{narrow}}=$'+r'${:.0f}$ km/s'.format(
                        dvfactor*(line_stats['NARROW_Z'][0]-redshift))
            if line_stats['NARROW_SIGMA'][0] != 0.0:
                if line_stats['NARROW_SIGMARMS'][0] > 0:
                    leg['sigma_narrow'] = r'$\sigma_{\mathrm{narrow}}=$'+r'${:.0f}\pm{:.0f}$ km/s'.format(
                        line_stats['NARROW_SIGMA'][0], line_stats['NARROW_SIGMARMS'][0])
                else:
                    leg['sigma_narrow'] = r'$\sigma_{\mathrm{narrow}}=$'+r'${:.0f}$ km/s'.format(
                        line_stats['NARROW_SIGMA'][0])
            if line_stats['UV_Z'][0] != redshift:
                if line_stats['UV_ZRMS'][0] > 0:
                    leg_uv['dv_uv'] = r'$\Delta v_{\mathrm{UV}}=$'+r'${:.0f}\pm{:.0f}$ km/s'.format(
                        dvfactor*(line_stats['UV_Z'][0]-redshift), dvfactor*line_stats['UV_ZRMS'][0])
                else:
                    leg_uv['dv_uv'] = r'$\Delta v_{\mathrm{UV}}=$'+r'${:.0f}$ km/s'.format(
                        dvfactor*(line_stats['UV_Z'][0]-redshift))
            if line_stats['UV_SIGMA'][0] != 0.0:
                if line_stats['UV_SIGMARMS'][0] > 0:
                    leg_uv['sigma_uv'] = r'$\sigma_{\mathrm{UV}}$'+r'$={:.0f}\pm{:.0f}$ km/s'.format(
                        line_stats['UV_SIGMA'][0], line_stats['UV_SIGMARMS'][0])
                else:
                    leg_uv['sigma_uv'] = r'$\sigma_{\mathrm{UV}}=$'+r'${:.0f}$ km/s'.format(
                        line_stats['UV_SIGMA'][0])
            if line_stats['BROAD_Z'][0] != redshift:
                if line_stats['BROAD_ZRMS'][0] > 0:
                    leg_broad['dv_broad'] = r'$\Delta v_{\mathrm{broad}}=$'+r'${:.0f}\pm{:.0f}$ km/s'.format(
                        dvfactor*(line_stats['BROAD_Z'][0]-redshift), dvfactor*line_stats['BROAD_ZRMS'][0])
                else:
                    leg_broad['dv_broad'] = r'$\Delta v_{\mathrm{broad}}=$'+r'${:.0f}$ km/s'.format(
                        dvfactor*(line_stats['BROAD_Z'][0]-redshift))
            if line_stats['BROAD_SIGMA'][0] != 0.0:
                if line_stats['BROAD_SIGMARMS'][0] > 0:
                    leg_broad['sigma_broad'] = r'$\sigma_{\mathrm{broad}}=$'+r'${:.0f}\pm{:.0f}$ km/s'.format(
                        line_stats['BROAD_SIGMA'][0], line_stats['BROAD_SIGMARMS'][0])
                else:
                    leg_broad['sigma_broad'] = r'$\sigma_{\mathrm{broad}}=$'+r'${:.0f}$ km/s'.format(
                        line_stats['BROAD_SIGMA'][0])

    return leg, leg_broad, leg_narrow, leg_uv


def _build_sed_model(CTools, specphot, metadata, phot, mode,
                     phot_wavelims, allfilters):
    """Construct the best-fit broadband SED model and observed photometry.

    Parameters
    ----------
    CTools : :class:`fastspecfit.continuum.ContinuumTools`
        Continuum fitting tools with data already loaded.
    specphot : :class:`astropy.table.Row`
        Spectrophotometric fit results.
    metadata : :class:`astropy.table.Row`
        Object metadata containing flux columns.
    phot : :class:`fastspecfit.photometry.Photometry`
        Photometry object with band definitions.
    mode : :class:`~fastspecfit.modes.FitMode`
        Fitting mode.
    phot_wavelims : tuple of float
        ``(min, max)`` photometric wavelength range in microns.
    allfilters : filter object
        All photometric filters (``phot.filters[photsys]``).

    Returns
    -------
    sedwave : :class:`numpy.ndarray`
        Observed-frame wavelengths (Angstroms), trimmed to ``phot_wavelims``.
    sedmodel : :class:`numpy.ndarray`
        Best-fit SED flux trimmed to ``phot_wavelims``.
    sedphot : :class:`astropy.table.Table`
        Synthesized photometry from the SED model.
    phot_tbl : :class:`astropy.table.Table`
        Observed photometry with AB magnitudes and errors.
    parts : :class:`list` of :class:`tuple`
        Label, color, line style, wavelength, and flux of each part of the model
        which should be plotted separately.

    """
    from fastspecfit.photometry import Photometry

    sedmodel, parts = _build_continuum(CTools, specphot, mode, lines=True)
    sedphot = CTools.continuum_to_photometry(sedmodel, phottable=True, get_abmag=True)
    sedwave = CTools.ztemplatewave

    nband = len(phot.bands)
    maggies = np.zeros(nband)
    ivarmaggies = np.zeros(nband)
    for iband, band in enumerate(phot.bands):
        maggies[iband] = metadata[f'FLUX_{band.upper()}']
        ivarmaggies[iband] = metadata[f'FLUX_IVAR_{band.upper()}']
    phot_tbl = Photometry.parse_photometry(
        phot.bands, maggies=maggies, ivarmaggies=ivarmaggies,
        lambda_eff=allfilters.effective_wavelengths.value,
        min_uncertainty=phot.min_uncertainty, get_abmag=True)

    def trim(flux):
        indx = np.where((flux > 0) * (sedwave/1e4 > phot_wavelims[0]) *
                        (sedwave/1e4 < phot_wavelims[1]))[0]
        return sedwave[indx], flux[indx]

    parts = [(label, color, ls, *trim(flux)) for label, color, ls, flux in parts]
    return *trim(sedmodel), sedphot, phot_tbl, parts


def _smooth_continuum_legacy(wave, flux, ivar, linemask, camerapix,
                              smooth_window=75, smooth_step=125,
                              clip_sigma=2., nminpix=15, nmaskpix=9):
    """Build the smooth continuum using the legacy sliding-window algorithm.

    This is the algorithm used by ``fastspec`` before the fixed-knot spline
    of :meth:`fastspecfit.continuum.ContinuumTools.smooth_continuum`. It is
    only retained so that QA can be generated from older catalogs (i.e.,
    catalogs without the ``SMKNOTS`` primary-header keyword).

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Observed-frame wavelength array in Angstroms.
    flux : :class:`numpy.ndarray`
        Spectrum corresponding to ``wave``.
    ivar : :class:`numpy.ndarray`
        Inverse variance spectrum corresponding to ``flux``.
    linemask : :class:`numpy.ndarray` of bool
        Boolean mask where ``True`` marks pixels possibly affected by
        emission lines.
    camerapix : array-like
        Per-camera start/end pixel index pairs.
    smooth_window : :class:`int`, optional
        Width of the sliding window in pixels. Defaults to 75.
    smooth_step : :class:`int`, optional
        Step size of the sliding window in pixels. Defaults to 125.
    clip_sigma : :class:`float`, optional
        Sigma threshold for iterative clipping. Defaults to 2.
    nminpix : :class:`int`, optional
        Minimum number of unmasked pixels required per window. Defaults to 15.
    nmaskpix : :class:`int`, optional
        Number of pixels to mask at each camera edge. Defaults to 9.

    Returns
    -------
    :class:`numpy.ndarray`
        Smooth continuum spectrum.

    """
    from numpy.lib.stride_tricks import sliding_window_view
    from scipy.interpolate import UnivariateSpline
    from fastspecfit.util import sigmaclip, quantile

    def _smooth_percamera(camwave, camflux, camivar, camlinemask):

        if smooth_window > len(camwave):
            return np.zeros_like(camflux)

        # Mask nmaskpix (presumably noisy) pixels from the edge
        # of each per-camera spectrum.
        cammask = (camlinemask | (camivar <= 0.))
        cammask[:nmaskpix] = True
        cammask[-nmaskpix:] = True

        wave_win = sliding_window_view(camwave, window_shape=smooth_window)
        flux_win = sliding_window_view(camflux, window_shape=smooth_window)
        nomask_win = sliding_window_view(np.logical_not(cammask), window_shape=smooth_window)

        swave, sflux, sisig = [], [], []
        for wwave, wflux, wnomask in zip(
                wave_win[::smooth_step], flux_win[::smooth_step],
                nomask_win[::smooth_step]):

            # If there are fewer than nminpix good pixels after all
            # masking, discard the window.
            umflux = wflux[wnomask]
            if len(umflux) < nminpix:
                continue

            cflux, _ = sigmaclip(umflux, low=clip_sigma, high=clip_sigma)
            if len(cflux) < nminpix:
                continue

            mn, clo, chi = quantile(cflux, (0.5, 0.25, 0.75)) # robust stats
            sig = (chi - clo) / 1.349 # robust sigma

            # One more check for crummy spectral regions.
            if mn == 0. or sig <= 0.:
                continue

            swave.append(np.mean(wwave[wnomask]))
            sflux.append(mn)
            sisig.append(1. / sig) # inverse sigma

        # Note: ext=3 means constant extrapolation.
        if len(swave) > 3:
            spl_flux = UnivariateSpline(swave, sflux, w=sisig, ext=3, k=2)
            smoothflux = spl_flux(camwave)
        else:
            smoothflux = np.zeros_like(camflux)

        # very important!
        smoothflux[(camflux == 0.) & (camivar == 0.)] = 0.

        return smoothflux

    smoothcontinuum = [_smooth_percamera(wave[ss:ee], flux[ss:ee], ivar[ss:ee], linemask[ss:ee])
                       for ss, ee in camerapix]

    return np.hstack(smoothcontinuum)


def _build_spectral_models(CTools, EMFit, data, fastspec, specphot, mode,
                           no_smooth_continuum, emline_snrmin, redshift,
                           smooth_knot_spacing=SMOOTH_KNOT_SPACING, smooth_legacy=None):
    """Reconstruct per-camera continuum and emission-line spectral models.

    Parameters
    ----------
    CTools : :class:`fastspecfit.continuum.ContinuumTools`
        Continuum fitting tools.
    EMFit : :class:`fastspecfit.emlines.EMFitTools`
        Emission-line fitting tools.
    data : :class:`dict`
        Per-camera spectral data.
    fastspec : :class:`astropy.table.Row`
        Best-fit parameters.
    specphot : :class:`astropy.table.Row`
        Spectrophotometric measurements.
    mode : :class:`~fastspecfit.modes.FitMode`
        Fitting mode.
    no_smooth_continuum : :class:`bool`
        If ``True``, skip the smooth continuum component.
    emline_snrmin : :class:`float`
        Minimum line S/N for the emission-line model.
    redshift : :class:`float`
        Object redshift.
    smooth_knot_spacing : :class:`float`, optional
        Approximate knot spacing of the smooth-continuum spline in Angstroms.
    smooth_legacy : :class:`tuple` or None, optional
        If not ``None``, the ``(window, step)`` in pixels of the legacy
        sliding-window smooth-continuum algorithm, which is used in lieu of
        the fixed-knot spline (for catalogs without the ``SMKNOTS``
        primary-header keyword). Default is ``None``.

    Returns
    -------
    :class:`dict`
        Keys: ``fullwave``, ``apercorr``, ``desicontinuum``,
        ``fullcontinuum``, ``desiresiduals``, ``fullsmoothcontinuum``,
        ``desismoothcontinuum``, ``desiemlines``, ``parts`` (label, color, line
        style, and spectrum of each part of the continuum which is plotted separately).

    """
    from fastspecfit.continuum import eval_smooth_continuum
    from fastspecfit.models import _get_smooth_splines

    apercorr = fastspec['APERCORR']
    fullwave = np.hstack(data['wave'])

    contmodel, parts = _build_continuum(CTools, specphot, mode)
    parts = [(label, color, ls, CTools.continuum_to_spectroscopy(flux, interp=True) / apercorr)
             for label, color, ls, flux in parts]
    _desicontinuum = CTools.continuum_to_spectroscopy(contmodel, interp=True)
    desicontinuum = [_desicontinuum[campix[0]:campix[1]] / apercorr
                     for campix in data['camerapix']]
    fullcontinuum = np.hstack(desicontinuum)

    desiresiduals = []
    for icam in range(len(data['cameras'])):
        resid = data['flux'][icam] - desicontinuum[icam]
        I = (data['flux'][icam] == 0.) * (data['ivar'][icam] == 0.)
        resid[I] = 0.
        desiresiduals.append(resid)

    if not np.any(contmodel > 0.) or no_smooth_continuum:
        fullsmoothcontinuum = np.zeros_like(fullwave)
    elif all(f'SMOOTHKNOTS_{cam.upper()}' in fastspec.colnames for cam in data['cameras']):
        # use the original fit
        splines = _get_smooth_splines(fastspec, data['cameras'])
        fullsmoothcontinuum = np.hstack([
            eval_smooth_continuum(wave, *splines[cam.upper()]) if cam.upper() in splines else np.zeros_like(wave)
            for cam, wave in zip(data['cameras'], data['wave'])])
    elif smooth_legacy is not None:
        smooth_window, smooth_step = smooth_legacy
        fullsmoothcontinuum = _smooth_continuum_legacy(
            fullwave, np.hstack(desiresiduals), np.hstack(data['ivar']),
            np.hstack(data['linemask']), camerapix=data['camerapix'],
            smooth_window=smooth_window, smooth_step=smooth_step)
    else:
        fullsmoothcontinuum = CTools.smooth_continuum(
            fullwave, np.hstack(desiresiduals), np.hstack(data['ivar']),
            np.hstack(data['linemask']), camerapix=data['camerapix'],
            smooth_knot_spacing=smooth_knot_spacing)

    desismoothcontinuum = [fullsmoothcontinuum[campix[0]:campix[1]]
                           for campix in data['camerapix']]

    _desiemlines = EMFit.emlinemodel_bestfit(
        fastspec, redshift, fullwave, data['res'],
        data['camerapix'], snrcut=emline_snrmin)
    desiemlines = [_desiemlines[campix[0]:campix[1]] for campix in data['camerapix']]

    return {
        'fullwave':            fullwave,
        'apercorr':            apercorr,
        'desicontinuum':       desicontinuum,
        'fullcontinuum':       fullcontinuum,
        'desiresiduals':       desiresiduals,
        'fullsmoothcontinuum': fullsmoothcontinuum,
        'desismoothcontinuum': desismoothcontinuum,
        'desiemlines':         desiemlines,
        'parts':               parts,
    }


def _fetch_cutout(metadata, outdir, pngfile, layer, pixscale, width_arcsec=30.):
    """Download and load a Legacy Survey viewer cutout image.

    Parameters
    ----------
    metadata : :class:`astropy.table.Row`
        Object metadata with ``RA``, ``DEC``, and ``TARGETID`` columns.
    outdir : :class:`str`
        Output directory for the temporary JPEG file.
    pngfile : :class:`str`
        Output PNG path (used to name the temp JPEG).
    layer : :class:`str`
        Legacy Survey viewer layer (e.g. ``'ls-dr9'``).
    pixscale : :class:`float`
        Pixel scale in arcsec per pixel.
    width_arcsec : :class:`float`, optional
        Cutout width in arcsec. Default is 30.

    Returns
    -------
    img : :class:`numpy.ndarray`
        RGB image array of shape ``(height, width, 3)``.
    wcs : :class:`astropy.wcs.WCS`
        WCS object for the cutout image geometry.
    width : :class:`int`
        Cutout width in pixels.
    height : :class:`int`
        Cutout height in pixels.

    """
    from astropy.io import fits
    from astropy.wcs import WCS
    import matplotlib.image as mpimg

    width = int(width_arcsec / pixscale)
    height = int(width / 1.3)

    hdr = fits.Header()
    hdr['NAXIS'] = 2
    hdr['NAXIS1'] = width
    hdr['NAXIS2'] = height
    hdr['CTYPE1'] = 'RA---TAN'
    hdr['CTYPE2'] = 'DEC--TAN'
    hdr['CRVAL1'] = metadata['RA']
    hdr['CRVAL2'] = metadata['DEC']
    hdr['CRPIX1'] = width/2+0.5
    hdr['CRPIX2'] = height/2+0.5
    hdr['CD1_1'] = -pixscale/3600
    hdr['CD1_2'] = 0.0
    hdr['CD2_1'] = 0.0
    hdr['CD2_2'] = +pixscale/3600
    wcs = WCS(hdr)

    global _cutout_unreachable

    cutoutjpeg = os.path.join(outdir, 'tmp.'+os.path.basename(pngfile.replace('.png', '.jpeg')))
    if not os.path.isfile(cutoutjpeg) and not _cutout_unreachable:
        import random
        import time
        import urllib.request
        import urllib.error

        # Spread concurrent workers so they don't all hit the server at once.
        time.sleep(random.uniform(0, 2))

        url = ('https://www.legacysurvey.org/viewer/jpeg-cutout?ra=' +
               f'{metadata["RA"]}&dec={metadata["DEC"]}&width={width}&height={height}'
               f'&pixscale={pixscale}&layer={layer}')
        log.info(url)

        timeout = 15
        max_retries = 3
        for attempt in range(max_retries):
            try:
                with urllib.request.urlopen(url, timeout=timeout) as response:
                    if response.status == 200:
                        with open(cutoutjpeg, 'wb') as f:
                            f.write(response.read())
                        break
                    else:
                        log.warning(f'Viewer cutout returned HTTP {response.status} '
                                    f'(attempt {attempt+1}/{max_retries}).')
            except Exception as e:
                if attempt < max_retries - 1:
                    backoff = 2**attempt + random.uniform(0, 1)
                    log.warning(f'Viewer cutout failed (attempt {attempt+1}/{max_retries}): {e}. '
                                f'Retrying in {backoff:.1f}s.')
                    time.sleep(backoff)
                else:
                    log.warning(f'No viewer cutout retrieved after {max_retries} attempts: {e}. '
                                f'Skipping further cutout fetches for the remainder of this run.')
                    _cutout_unreachable = True
    try:
        img = mpimg.imread(cutoutjpeg)
    except:
        log.warning(f'Problem reading cutout for {sc_data.photometry.uniqueid_col.lower()} '
                   f'{metadata[sc_data.photometry.uniqueid_col]}.')
        img = np.zeros((height, width, 3))

    if os.path.isfile(cutoutjpeg):
        os.remove(cutoutjpeg)

    return img, wcs, width, height


def _wrap_title(title, maxlen=24):
    """Split the title of an emission-line panel into lines which fit."""
    lines, length = [''], 0
    labels = title.split('+')
    for ilabel, label in enumerate(labels):
        if ilabel < len(labels) - 1:
            label += '+'
        # count each symbol, e.g., \lambda, as one character
        n = len(re.sub(r'\\[a-z]+', 'x', label).replace('$', ''))
        if length > 0 and length + n > maxlen:
            lines.append('')
            length = 0
        lines[-1] += label
        length += n
    return '\n'.join(lines)


def _spread_labels(pos, minsep):
    """Shift label positions, as little as possible, so they do not overlap.

    Parameters
    ----------
    pos : array-like
        Label positions.
    minsep : :class:`float`
        Minimum separation, in the units of ``pos``.

    Returns
    -------
    :class:`numpy.ndarray`
        Shifted positions, in the order of ``pos``.

    """
    pos = np.asarray(pos, dtype=float)
    order = np.argsort(pos, kind='stable')

    # Merge overlapping labels into evenly spaced blocks, each centered on the
    # mean position of its labels.
    blocks = [] # [center, number of labels]
    for x in pos[order]:
        blocks.append([x, 1])
        while len(blocks) > 1:
            (x1, n1), (x2, n2) = blocks[-2:]
            if x2 - x1 >= minsep * (n1 + n2) / 2:
                break
            blocks[-2:] = [[(n1 * x1 + n2 * x2) / (n1 + n2), n1 + n2]]

    newpos = np.empty_like(pos)
    newpos[order] = [x + (i - (n - 1) / 2) * minsep for x, n in blocks for i in range(n)]
    return newpos


def _setup_figure(fastphot, fitstack, wcs, nline=0):
    """Create the QA figure and gridspec layout.

    Parameters
    ----------
    fastphot : :class:`bool`
        If ``True``, use the photometry-only layout.
    fitstack : :class:`bool`
        If ``True``, use the stacked-spectrum layout.
    wcs : :class:`astropy.wcs.WCS` or None
        WCS projection for the cutout axes; ``None`` when ``fitstack`` is
        ``True``.
    nline : :class:`int`, optional
        Number of emission-line panels; rows are added if there are many.

    Returns
    -------
    fig : :class:`matplotlib.figure.Figure`
    gs : :class:`matplotlib.gridspec.GridSpec`
    cutax : axis or None
        Cutout image axes; ``None`` for ``fitstack``.
    sedax : axis or None
        SED axes; ``None`` for ``fitstack``.
    specax : axis or None
        Full-spectrum axes; ``None`` for ``fastphot``.
    nlinecols : :class:`int`
        Number of emission-line panel columns in the gridspec.

    """
    import matplotlib.pyplot as plt

    if fastphot:
        fig = plt.figure(figsize=(18, 9))
        gs = fig.add_gridspec(3, 8)
        cutax = fig.add_subplot(gs[0:2, 5:8], projection=wcs)
        sedax = fig.add_subplot(gs[0:3, 0:5])
        specax = None
        nlinecols = 0
    elif fitstack:
        nlinecols = 4
        nrows = max(6, int(np.ceil(nline / nlinecols)))
        fig = plt.figure(figsize=(24, 14 * nrows / 6))
        gs = fig.add_gridspec(nrows, 9)
        cutax = None
        sedax = None
        specax = fig.add_subplot(gs[0:4, 0:5])
    else:
        nlinecols = 3
        nrows = max(6, int(np.ceil(nline / nlinecols)))
        height_ratios = np.hstack(([1.0]*3, 0.25, [1.0]*nrows))
        fig = plt.figure(figsize=(24, 18 * (nrows + 3.25) / 9.25))
        gs = fig.add_gridspec(nrows + 4, 8, height_ratios=height_ratios)
        cutax = fig.add_subplot(gs[0:3, 5:8], projection=wcs)
        sedax = fig.add_subplot(gs[0:3, 0:5])
        specax = fig.add_subplot(gs[4:8, 0:5])

    return fig, gs, cutax, sedax, specax, nlinecols


def desiqa_one(data, metadata, specphot, coadd_type, fastfit=None,
               minspecwave=3500., maxspecwave=9900., minphotwave=0.1,
               maxphotwave=35., emline_snrmin=0.0, nsmoothspec=1,
               init_sigma_uv=None, init_sigma_narrow=None, init_sigma_balmer=None,
               init_vshift_uv=None, init_vshift_narrow=None,
               init_vshift_balmer=None, refit_linemask=True, uncertainty_floor=0.01,
               mode='fastspec', inputz=False, no_smooth_continuum=False,
               smooth_knot_spacing=SMOOTH_KNOT_SPACING,
               smooth_legacy=None, outdir=None, outprefix=None,
               cutout_width=30., cutout_layer=None, cutout_pixscale=None,
               absorption=None):
    """Generate a QA figure for a single object.

    Prepares the spectrum data and then calls :func:`qa_fastspec` to produce
    the figure.

    Parameters
    ----------
    data : :class:`dict`
        Spectral data dictionary for one object.
    metadata : :class:`astropy.table.Row`
        Metadata row for the object.
    specphot : :class:`astropy.table.Row`
        Spectrophotometric measurements row.
    coadd_type : :class:`str`
        Coadd type (e.g. ``'healpix'``).
    fastfit : :class:`astropy.table.Row` or None, optional
        Emission-line fit results; ``None`` for ``fastphot`` mode.
    minspecwave : :class:`float`, optional
        Minimum wavelength displayed in the spectral panel (Angstroms).
    maxspecwave : :class:`float`, optional
        Maximum wavelength displayed in the spectral panel (Angstroms).
    minphotwave : :class:`float`, optional
        Minimum wavelength displayed in the photometric panel (microns).
    maxphotwave : :class:`float`, optional
        Maximum wavelength displayed in the photometric panel (microns).
    emline_snrmin : :class:`float`, optional
        Minimum emission-line S/N for display. Default is 0.
    nsmoothspec : :class:`int`, optional
        Boxcar smoothing width for the displayed spectrum. Default is 1.
    init_sigma_uv, init_sigma_narrow, init_sigma_balmer : :class:`float` or None, optional
        Line-widths in km/s adopted by the emission-line mask of the original
        fit; only used if ``refit_linemask=False``.
    init_vshift_uv, init_vshift_narrow, init_vshift_balmer : :class:`float` or None, optional
        Corresponding velocity shifts in km/s.
    refit_linemask : :class:`bool`, optional
        If ``True``, rebuild the emission-line mask exactly as in the original
        fit, by refitting the lines from the default initial line-widths. If
        ``False``, build the mask from the six ``init_*`` values without
        refitting, which is faster but only approximately reproduces the
        original mask. Default is ``True``.
    uncertainty_floor : :class:`float`, optional
        Minimum fractional uncertainty used in the original fit. Default is
        0.01.
    mode : :class:`str` or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Default is ``'fastspec'``.
    inputz : :class:`bool`, optional
        If ``True``, use the input redshift. Default is ``False``.
    no_smooth_continuum : :class:`bool`, optional
        If ``True``, do not smooth the continuum model. Default is ``False``.
    smooth_knot_spacing : :class:`float`, optional
        Approximate knot spacing of the smooth-continuum spline in Angstroms.
    smooth_legacy : :class:`tuple` or None, optional
        If not ``None``, the ``(window, step)`` in pixels of the legacy
        sliding-window smooth-continuum algorithm, which is used in lieu of
        the fixed-knot spline (for catalogs without the ``SMKNOTS``
        primary-header keyword). Default is ``None``.
    outdir : :class:`str` or None, optional
        Output directory for the PNG figure.
    outprefix : :class:`str` or None, optional
        Optional filename prefix.
    cutout_width : :class:`float`, optional
        Width of the image cutout in arcsec. Default is 30.
    cutout_layer : :class:`str` or None, optional
        Legacy Survey viewer layer; ``None`` uses the layer from the
        photometric information file.
    cutout_pixscale : :class:`float` or None, optional
        Cutout pixel scale in arcsec per pixel; ``None`` uses the pixel scale
        from the photometric information file.
    absorption : :class:`astropy.table.Table` or None, optional
        Absorption of this object which was masked when fitting it.

    """
    from fastspecfit.io import one_spectrum, one_stacked_spectrum

    mode = get_mode(mode)
    fastphot = not mode.fit_spectra

    if mode.stacked:
        one_stacked_spectrum(data, metadata)
    else:
        # To reproduce the emission-line mask (and, therefore, the smooth
        # continuum) of the original fit, refit the lines from the default
        # initial line-widths, just like fastspec; do not start from the
        # final line-widths of the original fit, which leads to a different
        # mask.
        if refit_linemask:
            one_spectrum(data, metadata, fastphot=fastphot,
                         uncertainty_floor=uncertainty_floor)
        else:
            one_spectrum(data, metadata, fastphot=fastphot,
                         uncertainty_floor=uncertainty_floor,
                         refit_linemask=False,
                         init_sigma_uv=init_sigma_uv,
                         init_sigma_narrow=init_sigma_narrow,
                         init_sigma_balmer=init_sigma_balmer,
                         init_vshift_uv=init_vshift_uv,
                         init_vshift_narrow=init_vshift_narrow,
                         init_vshift_balmer=init_vshift_balmer)

    qa_fastspec(data, sc_data.templates, metadata, specphot,
                fastfit, coadd_type=coadd_type,
                spec_wavelims=(minspecwave, maxspecwave),
                phot_wavelims=(minphotwave, maxphotwave),
                no_smooth_continuum=no_smooth_continuum,
                smooth_knot_spacing=smooth_knot_spacing,
                smooth_legacy=smooth_legacy,
                emline_snrmin=emline_snrmin, nsmoothspec=nsmoothspec,
                mode=mode, outprefix=outprefix, outdir=outdir, inputz=inputz,
                cutout_width=cutout_width, cutout_layer=cutout_layer,
                cutout_pixscale=cutout_pixscale, absorption=absorption)


def qa_fastspec(data, templates, metadata, specphot, fastspec=None,
                coadd_type='healpix', spec_wavelims=(3550, 9900),
                phot_wavelims=(0.1, 35), mode='fastspec',
                outprefix=None, no_smooth_continuum=False, smooth_knot_spacing=SMOOTH_KNOT_SPACING,
                smooth_legacy=None, emline_snrmin=0.0,
                nsmoothspec=1, outdir=None, inputz=None, cutout_width=30.,
                cutout_layer=None, cutout_pixscale=None, absorption=None):
    """Generate and write a QA figure for one fitted object.

    Produces a multi-panel PNG showing the observed spectrum, best-fit
    continuum and emission-line model, broadband photometry, and key derived
    quantities.

    Parameters
    ----------
    data : :class:`dict`
        Spectral data dictionary for one object.
    templates : :class:`fastspecfit.templates.Templates`
        Stellar population synthesis templates.
    metadata : :class:`astropy.table.Row`
        Targeting and redshift metadata for the object.
    specphot : :class:`astropy.table.Row`
        Spectrophotometric measurements row.
    fastspec : :class:`astropy.table.Row` or None, optional
        Emission-line and continuum fit results; ``None`` for ``fastphot``
        mode.
    coadd_type : :class:`str`, optional
        Coadd type (e.g. ``'healpix'``). Default is ``'healpix'``.
    spec_wavelims : tuple of float, optional
        ``(min, max)`` spectral wavelength range in Angstroms. Default is
        ``(3550, 9900)``.
    phot_wavelims : tuple of float, optional
        ``(min, max)`` photometric wavelength range in microns. Default is
        ``(0.1, 35)``.
    mode : :class:`str` or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Default is ``'fastspec'``.
    outprefix : :class:`str` or None, optional
        Optional prefix for the output filename.
    no_smooth_continuum : :class:`bool`, optional
        If ``True``, do not smooth the continuum model. Default is ``False``.
    smooth_knot_spacing : :class:`float`, optional
        Approximate knot spacing of the smooth-continuum spline in Angstroms.
    smooth_legacy : :class:`tuple` or None, optional
        If not ``None``, the ``(window, step)`` in pixels of the legacy
        sliding-window smooth-continuum algorithm, which is used in lieu of
        the fixed-knot spline (for catalogs without the ``SMKNOTS``
        primary-header keyword). Default is ``None``.
    emline_snrmin : :class:`float`, optional
        Minimum emission-line S/N ratio for display. Default is 0.
    nsmoothspec : :class:`int`, optional
        Boxcar smoothing width applied to the displayed spectrum. Default is
        1.
    outdir : :class:`str` or None, optional
        Output directory; defaults to the current directory.
    inputz : :class:`bool` or None, optional
        If ``True``, use the input redshift rather than the fitted one.
    cutout_width : :class:`float`, optional
        Width of the image cutout in arcsec. Default is 30.
    cutout_layer : :class:`str` or None, optional
        Legacy Survey viewer layer; ``None`` uses the layer from the
        photometric information file.
    cutout_pixscale : :class:`float` or None, optional
        Cutout pixel scale in arcsec per pixel; ``None`` uses the pixel scale
        from the photometric information file.
    absorption : :class:`astropy.table.Table` or None, optional
        Absorption of this object which was masked when fitting it, which is
        shaded in the figure.

    """
    from scipy.ndimage import median_filter

    import matplotlib.pyplot as plt
    import matplotlib.ticker as ticker
    from matplotlib import colors
    from matplotlib.patches import Circle, ConnectionPatch
    from matplotlib.lines import Line2D

    from fastspecfit.util import ivar2var, C_LIGHT, FLUXNORM, median
    from fastspecfit.io import get_qa_filename
    from fastspecfit.continuum import ContinuumTools
    from fastspecfit.emlines import EMFitTools
    from fastspecfit.emline_fit import EMLine_MultiLines
    from fastspecfit.photometry import unpack_fitbits

    import seaborn as sns
    sns.set(context='talk', style='ticks', font_scale=1.3)#, rc=rc)

    mode = get_mode(mode)
    fastphot, fitstack = not mode.fit_spectra, mode.stacked

    if fitstack:
        col2 = [colors.to_hex(col) for col in ['purple']]
        col1 = [colors.to_hex(col) for col in ['violet']]
    else:
        # https://xkcd.com/color/rgb/
        col2 = ["#003f91", "#007f5f", "#9b2226"]
        col1 = ["#468fcc", "#4caf81", "#e07a75"]

    photcol1 = colors.to_hex('darkorange') # navy

    @ticker.FuncFormatter
    def major_formatter(x, pos):
        if (x >= 0.01) and (x < 0.1):
            return f'{x:.2f}'
        elif (x >= 0.1) and (x < 1):
            return f'{x:.1f}'
        else:
            return f'{x:.0f}'

    def shade_absorption(ax):
        for lo, hi in [] if absorption is None else absorption.iterrows('WAVEMIN', 'WAVEMAX'):
            ax.axvspan(lo/1e4, hi/1e4, color='gray', alpha=0.25, lw=0, zorder=0)

    phot = sc_data.photometry
    igm = sc_data.igm
    cosmo = sc_data.cosmology
    templates = sc_data.templates

    CTools = ContinuumTools(data, templates, phot, igm, fastphot=fastphot,
                            fluxnorm=1. if fitstack else FLUXNORM)
    if not fastphot:
        EMFit = EMFitTools(emline_table=sc_data.emlines.table, constraints=sc_data.constraints)

    filters = phot.synth_filters[metadata['PHOTSYS']]
    allfilters = phot.filters[metadata['PHOTSYS']]
    redshift = metadata['Z']

    if inputz is not None:
        dlum = cosmo.luminosity_distance(redshift)
    else:
        dlum = data['dluminosity']

    pngfile = get_qa_filename(metadata, coadd_type, outprefix=outprefix,
                              outdir=outdir, mode=mode)

    if cutout_layer is not None:
        layer = cutout_layer
    elif hasattr(phot, 'viewer_layer'):
        layer = phot.viewer_layer
    elif hasattr(phot, 'legacysurveydr'):
        layer = f'ls-{phot.legacysurveydr}'
    else:
        layer = 'ls-dr9'

    if cutout_pixscale is not None:
        pixscale = cutout_pixscale
    elif hasattr(phot, 'viewer_pixscale'):
        pixscale = phot.viewer_pixscale
    else:
        pixscale = 0.262 # [arcsec/pixel]

    # Build data products for the figure
    target = _target_label(metadata, coadd_type)

    if not fitstack:
        sedwave, sedmodel, sedphot, phot_tbl, sedparts = _build_sed_model(
            CTools, specphot, metadata, phot, mode, phot_wavelims, allfilters)

    linetable, line_stats = None, None
    if not fastphot:
        linetable, line_stats = _compute_line_stats(EMFit, fastspec, data, redshift)

    leg, leg_broad, leg_narrow, leg_uv = _build_legend(
        metadata, specphot, fastspec, phot, mode, redshift, line_stats=line_stats)

    specmodels = None
    if not fastphot:
        specmodels = _build_spectral_models(
            CTools, EMFit, data, fastspec, specphot, mode,
            no_smooth_continuum, emline_snrmin, redshift,
            smooth_knot_spacing=smooth_knot_spacing,
            smooth_legacy=smooth_legacy)
        fullwave = specmodels['fullwave']
        apercorr = specmodels['apercorr']

    if not fitstack:
        img, wcs, width, height = _fetch_cutout(
            metadata, outdir, pngfile, layer, pixscale, width_arcsec=cutout_width)
    else:
        wcs = None

    # Font sizes
    if fastphot or fitstack:
        fontsize1, fontsize2 = 16, 22
    else:
        fontsize1, fontsize2 = 18, 24

    legxpos, legypos, legypos2, legfntsz1, legfntsz = 0.98, 0.94, 0.05, 16, 18
    bbox = dict(boxstyle='round', facecolor='lightgray', alpha=0.15)
    bbox2 = dict(boxstyle='round', facecolor='lightgray', alpha=0.7)

    # Set up the figure
    fig, gs, cutax, sedax, specax, nlinecols = _setup_figure(
        fastphot, fitstack, wcs, nline=0 if fastphot else len(set(linetable['plotgroup'])))

    # ---- Viewer cutout panel ----
    if not fitstack:
        cutax.imshow(img, origin='lower')
        cutax.set_xlabel('RA [J2000]')
        cutax.set_ylabel('Dec [J2000]')
        cutax.invert_yaxis()
        cutax.coords[1].set_ticks_position('r')
        cutax.coords[1].set_ticklabel_position('r')
        cutax.coords[1].set_axislabel_position('r')
        sgn = '+' if metadata['DEC'] > 0 else ''
        cutax.text(0.04, 0.95,
                   '$(\\alpha,\\delta)$=({:.7f}, {}{:.6f})'.format(
                       metadata['RA'], sgn, metadata['DEC']),
                   ha='left', va='top', color='k', fontsize=fontsize1, bbox=bbox2,
                   transform=cutax.transAxes)
        sz = img.shape
        cutax.add_artist(Circle((sz[1]/2, sz[0]/2), radius=1.5/2/pixscale,
                                facecolor='none', edgecolor='yellow', ls='-', alpha=0.8))
        cutax.add_artist(Circle((sz[1]/2, sz[0]/2), radius=10/2/pixscale,
                                facecolor='none', edgecolor='yellow', ls='--', alpha=0.8))
        handles = [Line2D([0], [0], color='yellow', lw=2, ls='-', label='1.5 arcsec'),
                   Line2D([0], [0], color='yellow', lw=2, ls='--', label='10 arcsec')]
        cutax.legend(handles=handles, loc='lower left', fontsize=fontsize1,
                     facecolor='lightgray')

    # ---- Spectrum panel ----
    if not fastphot:
        specax.plot(fullwave/1e4, specmodels['fullsmoothcontinuum'], color='gray', alpha=0.4)
        specax.plot(fullwave/1e4, specmodels['fullcontinuum'], color='k', alpha=0.6)
        for icam, (ss, ee) in enumerate(data['camerapix']):
            for label, color, ls, flux in specmodels['parts']:
                # skip the ones which are negligible, e.g., dust at most redshifts
                if np.max(flux) < 0.01 * np.max(specmodels['fullcontinuum']):
                    continue
                specax.plot(fullwave[ss:ee]/1e4, flux[ss:ee], color=color, lw=2, ls=ls, alpha=0.8, zorder=3)

        spec_ymin, spec_ymax = 1e6, -1e6
        desimodelspec = []
        for icam in range(len(data['cameras'])):
            wave = data['wave'][icam]
            flux = data['flux'][icam]
            modelflux = (specmodels['desiemlines'][icam] +
                         specmodels['desicontinuum'][icam] +
                         specmodels['desismoothcontinuum'][icam])

            sigma, camgood = ivar2var(data['ivar'][icam], sigma=True, allmasked_ok=True, clip=0)
            wave = wave[camgood]
            flux = flux[camgood]
            sigma = sigma[camgood]
            modelflux = modelflux[camgood]

            desimodelspec.append(apercorr * (specmodels['desicontinuum'][icam] +
                                             specmodels['desiemlines'][icam]))

            # get the robust range
            filtflux = median_filter(flux, 51, mode='nearest')
            if np.sum(camgood) > 0:
                sigflux = np.diff(np.percentile(flux - modelflux, [25, 75]))[0] / 1.349 # robust
                if -2 * sigflux < spec_ymin:
                    spec_ymin = -2 * sigflux
                if 6 * sigflux > spec_ymax:
                    spec_ymax = 6 * sigflux
                if np.max(filtflux) > spec_ymax:
                    #print(icam, spec_ymax, np.max(filtflux), np.max(filtflux) * 1.2)
                    spec_ymax = np.max(filtflux) * 1.25
                if np.max(modelflux) > spec_ymax:
                    spec_ymax = np.max(modelflux) * 1.25
                #print(spec_ymin, spec_ymax)

            if nsmoothspec > 1:
                from scipy.ndimage import gaussian_filter
                specax.plot(wave/1e4, gaussian_filter(flux, nsmoothspec), color=col1[icam], lw=1,
                            alpha=0.7, drawstyle='steps-mid')
                specax.plot(wave/1e4, gaussian_filter(modelflux, nsmoothspec), color=col2[icam],
                            lw=2, alpha=0.9)
            else:
                specax.plot(wave/1e4, flux, color=col1[icam], lw=1, alpha=0.7, drawstyle='steps-mid')
                specax.plot(wave/1e4, modelflux, color=col2[icam], lw=2, alpha=0.9)

        shade_absorption(specax)
        fullmodelspec = np.hstack(desimodelspec)

        if fitstack:
            specax_twin = specax.twiny()
            specax_twin.set_xlim(spec_wavelims[0]/(1+redshift)/1e4, spec_wavelims[1]/(1+redshift)/1e4)
            specax_twin.xaxis.set_major_formatter(major_formatter)
            restticks = np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1])
            restticks = restticks[(restticks >= spec_wavelims[0]/(1+redshift)/1e4) * (restticks <= spec_wavelims[1]/(1+redshift)/1e4)]
            specax_twin.set_xticks(restticks)
        else:
            specax.spines[['top']].set_visible(False)

        specax.set_xlim(spec_wavelims[0]/1e4, spec_wavelims[1]/1e4)
        specax.set_ylim(spec_ymin, spec_ymax)
        specax.set_xlabel(r'Observed-frame Wavelength ($\mu$m)')
        #specax.set_xlabel(r'Observed-frame Wavelength ($\AA$)')
        specax.set_ylabel(r'$F_{\lambda}\ (10^{-17}~{\rm erg}~{\rm s}^{-1}~{\rm cm}^{-2}~\AA^{-1})$')

    # photometric SED
    if not fitstack:
        abmag_good = phot_tbl['abmag_ivar'] > 0
        abmag_goodlim = phot_tbl['abmag_limit'] > 0

        if len(sedmodel) == 0:
            log.warning('Best-fitting photometric continuum is all zeros or negative!')
            if np.sum(abmag_good) > 0:
                medmag = median(phot_tbl['abmag'][abmag_good])
            elif np.sum(abmag_goodlim) > 0:
                medmag = median(phot_tbl['abmag_limit'][abmag_goodlim])
            else:
                medmag = 0.0
            sedmodel_abmag = np.zeros_like(templates.wave) + medmag
        else:
            def flam2abmag(wave, flam):
                # [erg/s/cm2/A --> maggies]
                return -2.5*np.log10(flam * 10**(0.4 * 48.6) * wave**2 / (C_LIGHT * 1e13) / FLUXNORM)

            sedmodel_abmag = flam2abmag(sedwave, sedmodel)
            for label, color, ls, partwave, partflux in sedparts:
                sedax.plot(partwave / 1e4, flam2abmag(partwave, partflux), color=color,
                           lw=2, ls=ls, alpha=0.8, zorder=1, label=label)
            sedax.plot(sedwave / 1e4, sedmodel_abmag, color='grey', # ='~tan'
                       alpha=0.9, zorder=1)

        sedax.scatter(sedphot['lambda_eff']/1e4, sedphot['abmag'], marker='D',
                      s=450, color='k', facecolor='none', linewidth=2, alpha=1.0, zorder=2)

        if not fastphot:
            #factor = 10**(0.4 * 48.6) * fullwave**2 / (C_LIGHT * 1e13) / FLUXNORM # [erg/s/cm2/A --> maggies]
            #good = fullmodelspec > 0
            #sedax.plot(fullwave[good]/1e4, -2.5*np.log10(fullmodelspec[good]*factor[good]), color='purple', alpha=0.8)
            for icam in range(len(data['cameras'])):
                factor = 10**(0.4 * 48.6) * data['wave'][icam]**2 / (C_LIGHT * 1e13) / FLUXNORM # [erg/s/cm2/A --> maggies]
                good = desimodelspec[icam] > 0
                _wave = data['wave'][icam][good]/1e4
                _flux = -2.5*np.log10(desimodelspec[icam][good]*factor[good])
                sedax.plot(_wave, _flux, color=col2[icam], alpha=0.8)

        # we have to set the limits *before* we call errorbar, below!
        dm = 1.5
        sed_ymin = np.nanmax(sedmodel_abmag) + dm
        sed_ymax = np.nanmin(sedmodel_abmag) - dm
        if np.sum(abmag_good) > 0 and np.sum(abmag_goodlim) > 0:
            sed_ymin = np.max((np.nanmax(phot_tbl['abmag'][abmag_good]), np.nanmax(phot_tbl['abmag_limit'][abmag_goodlim]), np.nanmax(sedmodel_abmag))) + dm
            sed_ymax = np.min((np.nanmin(phot_tbl['abmag'][abmag_good]), np.nanmin(phot_tbl['abmag_limit'][abmag_goodlim]), np.nanmin(sedmodel_abmag))) - dm
        elif np.sum(abmag_good) > 0 and np.sum(abmag_goodlim) == 0:
            sed_ymin = np.max((np.nanmax(phot_tbl['abmag'][abmag_good]), np.nanmax(sedmodel_abmag))) + dm
            sed_ymax = np.min((np.nanmin(phot_tbl['abmag'][abmag_good]), np.nanmin(sedmodel_abmag))) - dm
        elif np.sum(abmag_good) == 0 and np.sum(abmag_goodlim) > 0:
            sed_ymin = np.max((np.nanmax(phot_tbl['abmag_limit'][abmag_goodlim]), np.nanmax(sedmodel_abmag))) + dm
            sed_ymax = np.min((np.nanmin(phot_tbl['abmag_limit'][abmag_goodlim]), np.nanmin(sedmodel_abmag))) - dm
        else:
            abmag_good = phot_tbl['abmag'] > 0
            abmag_goodlim = phot_tbl['abmag_limit'] > 0
            if np.sum(abmag_good) > 0 and np.sum(abmag_goodlim) > 0:
                sed_ymin = np.max((np.nanmax(phot_tbl['abmag'][abmag_good]), np.nanmax(phot_tbl['abmag_limit'][abmag_goodlim]))) + dm
                sed_ymax = np.min((np.nanmin(phot_tbl['abmag'][abmag_good]), np.nanmin(phot_tbl['abmag_limit'][abmag_goodlim]))) - dm
            elif np.sum(abmag_good) > 0 and np.sum(abmag_goodlim) == 0:
                sed_ymin = np.nanmax(phot_tbl['abmag'][abmag_good]) + dm
                sed_ymax = np.nanmin(phot_tbl['abmag'][abmag_good]) - dm
            elif np.sum(abmag_good) == 0 and np.sum(abmag_goodlim) > 0:
                sed_ymin = np.nanmax(phot_tbl['abmag_limit'][abmag_goodlim]) + dm
                sed_ymax = np.nanmin(phot_tbl['abmag_limit'][abmag_goodlim]) - dm
            #else:
            #    sed_ymin, sed_ymax = [30, 20]

        if sed_ymin > 30:
            sed_ymin = 30
        if np.isnan(sed_ymin) or np.isnan(sed_ymax):
            raise('Problem here!')
        #print(sed_ymin, sed_ymax)

        #sedax.set_xlabel(r'Observed-frame Wavelength ($\mu$m)')
        sedax.set_xlim(phot_wavelims[0], phot_wavelims[1])
        sedax.set_xscale('log')
        sedax.set_ylabel('AB mag')
        #sedax.set_ylabel(r'Apparent Brightness (AB mag)')
        sedax.set_ylim(sed_ymin, sed_ymax)

        sedax.xaxis.set_major_formatter(major_formatter)
        obsticks = np.array([0.1, 0.2, 0.5, 1.0, 1.5, 3.0, 5.0, 10.0, 20.0])
        obsticks = obsticks[(obsticks >= phot_wavelims[0]) * (obsticks <= phot_wavelims[1])]
        sedax.set_xticks(obsticks)

        if fastphot:
            sedax.set_xlabel(r'Observed-frame Wavelength ($\mu$m)')

        sedax_twin = sedax.twiny()
        sedax_twin.set_xlim(phot_wavelims[0]/(1+redshift), phot_wavelims[1]/(1+redshift))
        sedax_twin.set_xscale('log')
        #sedax_twin.set_xlabel(r'Rest-frame Wavelength ($\mu$m)')

        sedax_twin.xaxis.set_major_formatter(major_formatter)
        restticks = np.array([0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 1.5, 3.0, 5.0, 10.0, 15.0, 20.0])
        restticks = restticks[(restticks >= phot_wavelims[0]/(1+redshift)) * (restticks <= phot_wavelims[1]/(1+redshift))]
        sedax_twin.set_xticks(restticks)

        # integrated flux / photometry
        abmag = np.squeeze(phot_tbl['abmag'])
        abmag_limit = np.squeeze(phot_tbl['abmag_limit'])
        abmag_fainterr = np.squeeze(phot_tbl['abmag_fainterr'])
        abmag_brighterr = np.squeeze(phot_tbl['abmag_brighterr'])
        yerr = np.squeeze([abmag_brighterr, abmag_fainterr])

        markersize = 14

        # Which bands were fit, and which were excluded because of FRACFLUX?
        # Older catalogs do not have this information.
        if 'PHOT_FITBITS' in specphot.colnames:
            bands_fit = np.array(list(unpack_fitbits(specphot['PHOT_FITBITS'], phot.bands).values()))
            excluded = (np.any(bands_fit) & ~bands_fit & phot.bands_to_fit &
                        (np.squeeze(phot_tbl['nanomaggies_ivar']) > 0.))
            if 'quasar' in mode.components: # the optical bands are never fit
                excluded &= np.squeeze(phot_tbl['lambda_eff']) > QuasarContinuum.MIN_PHOTWAVE
        else:
            bands_fit = phot.bands_to_fit
            excluded = np.zeros(len(phot.bands), dtype=bool)

        dofit = np.where(bands_fit)[0]
        if len(dofit) > 0:
            good = np.where((abmag[dofit] > 0) * (abmag_limit[dofit] == 0))[0]
            upper = np.where(abmag_limit[dofit] > 0)[0]
            if len(good) > 0:
                sedax.errorbar(phot_tbl['lambda_eff'][dofit][good]/1e4, abmag[dofit][good],
                               yerr=yerr[:, dofit[good]],
                               fmt='o', markersize=markersize, markeredgewidth=1, markeredgecolor='k',
                               markerfacecolor=photcol1, elinewidth=3, ecolor=photcol1, capsize=4,
                               label=r'$grz\,W_{1}W_{2}W_{3}W_{4}$', zorder=2, alpha=1.0)
            if len(upper) > 0:
                sedax.errorbar(phot_tbl['lambda_eff'][dofit][upper]/1e4, abmag_limit[dofit][upper],
                               lolims=True, yerr=0.75,
                               fmt='o', markersize=markersize, markeredgewidth=3, markeredgecolor='k',
                               markerfacecolor=photcol1, elinewidth=3, ecolor=photcol1, capsize=4, alpha=0.7)

        ignorefit = np.where(~bands_fit)[0]
        if len(ignorefit) > 0:
            good = np.where((abmag[ignorefit] > 0) * (abmag_limit[ignorefit] == 0))[0]
            upper = np.where(abmag_limit[ignorefit] > 0)[0]
            if len(good) > 0:
                sedax.errorbar(phot_tbl['lambda_eff'][ignorefit][good]/1e4, abmag[ignorefit][good],
                               yerr=yerr[:, ignorefit[good]],
                               fmt='o', markersize=markersize, markeredgewidth=3, markeredgecolor='k',
                               markerfacecolor='none', elinewidth=3, ecolor=photcol1, capsize=4, alpha=0.7)
            if len(upper) > 0:
                sedax.errorbar(phot_tbl['lambda_eff'][ignorefit][upper]/1e4, abmag_limit[ignorefit][upper],
                               lolims=True, yerr=0.75, fmt='o', markersize=markersize, markeredgewidth=3,
                               markeredgecolor='k', markerfacecolor='none', elinewidth=3,
                               ecolor=photcol1, capsize=5, alpha=0.7)

        # draw a cross through the excluded bands
        if np.any(excluded):
            mag = np.where(abmag_limit > 0, abmag_limit, abmag)
            I = excluded & (mag > 0)
            sedax.plot(phot_tbl['lambda_eff'][I]/1e4, mag[I], 'x', markersize=markersize,
                       markeredgewidth=3, color='k', alpha=0.7)

        if fastphot:
            txt = leg['rchi2_phot']
        else:
            # Label the DESI wavelength range and the aperture correction.
            sedax.plot([np.min(fullwave)/1e4, np.max(fullwave)/1e4], [sed_ymin-1, sed_ymin-1],
                       lw=2, ls='-', color='gray', marker='s')#, alpha=0.5)
            sedax.text(((np.max(fullwave)-np.min(fullwave))/2+np.min(fullwave)*0.8)/1e4, sed_ymin-1.7,
                       'DESI x {:.2f}'.format(apercorr), ha='center', va='center', fontsize=16,
                       color='k')

            txt = '\n'.join((leg['rchi2_cont'], leg['rchi2_phot'], leg['rchi2']))

        sedax.text(0.02, 0.94, txt, ha='left', va='top',
                   transform=sedax.transAxes, fontsize=legfntsz)#, bbox=bbox)

        txt = '\n'.join(leg['sed'])
        sedax.text(legxpos, legypos2, txt, ha='right', va='bottom',
                    transform=sedax.transAxes, fontsize=legfntsz1, bbox=bbox)

        if sedparts:
            handles = [Line2D([0], [0], color=color, lw=2, ls=ls, label=label)
                       for label, color, ls, _, _ in sedparts]
            sedax.legend(handles=handles, loc='upper center', ncol=2, fontsize=legfntsz1, framealpha=0.5)

        if not fastphot:
            # draw lines connecting the SED and spectral plots
            sedax.add_artist(ConnectionPatch(xyA=(spec_wavelims[0]/1e4, sed_ymin),
                                             xyB=(spec_wavelims[0]/1e4, spec_ymax),
                                             coordsA='data', coordsB='data',
                                             axesA=sedax, axesB=specax, color='k'))
            sedax.add_artist(ConnectionPatch(xyA=(spec_wavelims[1]/1e4, sed_ymin),
                                             xyB=(spec_wavelims[1]/1e4, spec_ymax),
                                             coordsA='data', coordsB='data',
                                             axesA=sedax, axesB=specax, color='k'))

    # zoom in on individual emission lines - use linetable!
    if not fastphot:
        nline = len(set(linetable['plotgroup']))

        plotsig_default = 200. # [km/s]
        plotsig_default_balmer = 500. # [km/s]
        plotsig_default_broad = 2000. # [km/s]

        minwaves, maxwaves, meanwaves, deltawaves, sigmas, linenames, _linenames = [], [], [], [], [], [], []
        for plotgroup in set(linetable['plotgroup']):
            I = np.where(plotgroup == linetable['plotgroup'])[0]
            linename = linetable['nicename'][I[0]].replace('-$', ' $')
            linenames.append(linename)
            _linenames.append(linetable['nicename'][I[0]])
            minwaves.append(np.min(linetable['restwave'][I]))
            maxwaves.append(np.max(linetable['restwave'][I]))
            meanwaves.append(np.mean(linetable['restwave'][I]))
            deltawaves.append((np.max(linetable['restwave'][I]) - np.min(linetable['restwave'][I])) / 2)

            sigmas1 = np.array([fastspec['{}_SIGMA'.format(line.upper())] for line in linetable[I]['name']])
            sigmas1 = sigmas1[sigmas1 > 0]
            if len(sigmas1) > 0:
                plotsig = 1.5*np.mean(sigmas1)
                if plotsig < 50:
                    plotsig = 50.
            else:
                if 'broad_balmer' in linetable['role'][I]:
                    plotsig = line_stats['BROAD_SIGMA']
                    if plotsig < 50:
                        plotsig = line_stats['NARROW_SIGMA']
                        if plotsig < 50:
                            plotsig = plotsig_default
                            #plotsig = plotsig_default_broad
                elif 'broad' in linetable['role'][I]:
                    plotsig = line_stats['UV_SIGMA']
                    if plotsig < 50:
                        plotsig = plotsig_default_broad
                else:
                    plotsig = line_stats['NARROW_SIGMA']
                    if plotsig < 50:
                        plotsig = plotsig_default
            sigmas.append(plotsig)

        if len(linetable) == 0:
            ax = []
        else:
            srt = np.argsort(meanwaves)
            minwaves = np.hstack(minwaves)[srt]
            maxwaves = np.hstack(maxwaves)[srt]
            meanwaves = np.hstack(meanwaves)[srt]
            deltawaves = np.hstack(deltawaves)[srt]
            sigmas = np.hstack(sigmas)[srt]
            linenames = np.hstack(linenames)[srt]
            _linenames = np.hstack(_linenames)[srt]

            # Add the linenames to the spectrum plot.
            speclabels = []
            for meanwave, linename, _linename in zip(meanwaves*(1+redshift), linenames, _linenames):
                #print(meanwave, ymax_spec)
                if meanwave > spec_wavelims[0] and meanwave < spec_wavelims[1]:
                    if '1640' in linename or 'AlIII' in linename:
                        # separate HeII 1640 from CIV 1549 and AlIII 1857 from CIII]/SiIII] 1908
                        # (once, if a line has more than one component)
                        lines = linetable[linetable['nicename'] == _linename]
                        for restwave, label in sorted(set(lines.iterrows('restwave', 'label'))):
                            speclabels.append((restwave*(1+redshift), label.replace('-$', ' $')))
                    else:
                        speclabels.append((meanwave, linename))

            if speclabels:
                labelwaves, labels = zip(*speclabels)
                minsep = 0.014 * (spec_wavelims[1] - spec_wavelims[0]) # roughly the height of the text
                for labelwave, label in zip(_spread_labels(labelwaves, minsep), labels):
                    specax.text(labelwave/1e4, spec_ymax*0.97, label.replace('--', '\u2013'), ha='center',
                                va='top', rotation=270, fontsize=12, alpha=0.5)

            removelabels = np.ones(nline, bool)
            line_ymin, line_ymax = np.zeros(nline)+1e6, np.zeros(nline)-1e6

            if fitstack:
                ax, irow, colshift = [], 0, 5
            else:
                ax, irow, colshift = [], 4, 5 # skip the gap row

            # instantiate the individual line-profiles
            parameters = np.array([fastspec[param] for param in EMFit.param_table['modelname'] ])
            parameters[EMFit.doublet_idx] *= parameters[EMFit.doublet_src]
            lineprofiles = EMLine_MultiLines(parameters, np.hstack(data['wave']), redshift,
                                             EMFit.line_table['restwave'].value,
                                             data['res'], data['camerapix'])

            for iax, (minwave, maxwave, meanwave, deltawave, sig, linename, _linename) in enumerate(
                    zip(minwaves, maxwaves, meanwaves, deltawaves, sigmas, linenames, _linenames)):
                icol = iax % nlinecols
                icol += colshift
                if iax > 0 and iax % nlinecols == 0:
                    irow += 1
                #print(iax, irow, icol)

                xx = fig.add_subplot(gs[irow, icol])
                ax.append(xx)

                wmin = (minwave - deltawave) * (1+redshift) - 5 * sig * minwave * (1.+redshift) / C_LIGHT
                wmax = (maxwave + deltawave) * (1+redshift) + 5 * sig * maxwave * (1.+redshift) / C_LIGHT

                # Set the flux range using the pixels near these lines, not
                # those of a stronger line at the edge of the panel.
                ywmin = minwave * (1+redshift) * (1. - 3 * sig / C_LIGHT)
                ywmax = maxwave * (1+redshift) * (1. + 3 * sig / C_LIGHT)

                title = _wrap_title(linename.replace('--', '\u2013'), maxlen=20 if fitstack else 24) # narrower panels

                # iterate over cameras
                for icam in range(len(data['cameras'])): # iterate over cameras
                    emlinewave = data['wave'][icam]
                    emlineflux = data['flux'][icam] - specmodels['desicontinuum'][icam] - specmodels['desismoothcontinuum'][icam]
                    emlinemodel = specmodels['desiemlines'][icam]

                    emlinesigma, good = ivar2var(data['ivar'][icam], sigma=True, allmasked_ok=True, clip=0)
                    emlinewave = emlinewave[good]
                    emlineflux = emlineflux[good]
                    emlinesigma = emlinesigma[good]
                    emlinemodel = emlinemodel[good]

                    indx = np.where((emlinewave > wmin) * (emlinewave < wmax))[0]
                    if len(indx) > 1:
                        removelabels[iax] = False
                        xx.plot(emlinewave[indx]/1e4, emlineflux[indx], color=col1[icam], lw=1,
                                alpha=0.7, drawstyle='steps-mid')
                        #if nsmoothspec > 1:
                        #    xx.plot(emlinewave[indx]/1e4, gaussian_filter(emlineflux[indx], nsmoothspec), color=col1[icam], alpha=0.5)
                        #else:
                        #    xx.plot(emlinewave[indx]/1e4, emlineflux[indx], color=col1[icam], alpha=0.5)

                        for thisline in linetable[linetable['nicename'] == _linename]['name']:
                            (s, e), oneline = lineprofiles.getLine(EMFit.line_map[thisline])
                            if (s != e): # s==e should never happen
                                plotline = fullwave * 0.
                                plotline[s:e] = oneline
                                # stupid hack; where cameras overlap (e.g.,
                                # Halpha on sv1-bright-22923-39627731570268174),
                                # the wavelengths are out of order.
                                srt = np.argsort(fullwave)
                                xx.plot(fullwave[srt] / 1e4, plotline[srt], lw=1, alpha=0.9, color=col2[icam])

                        xx.plot(emlinewave[indx]/1e4, emlinemodel[indx], color=col2[icam], lw=2, alpha=0.9)
                        #if nsmoothspec > 1:
                        #    xx.plot(emlinewave[indx]/1e4, emlinemodel[indx], color=col2[icam], lw=2, alpha=0.8)
                        #else:
                        #    xx.plot(emlinewave[indx]/1e4, gaussian_filter(emlinemodel[indx], nsmoothspec), color=col2[icam], lw=2, alpha=0.8)

                        #xx.plot(emlinewave[indx], emlineflux[indx]-emlinemodel[indx], color='gray', alpha=0.3)
                        #xx.axhline(y=0, color='gray', ls='--')

                        # get the robust range
                        yindx = indx[(emlinewave[indx] > ywmin) * (emlinewave[indx] < ywmax)]
                        if len(yindx) > 1:
                            indx = yindx
                        sigflux = np.std(emlineflux[indx])
                        filtflux = median_filter(emlineflux[indx], 3, mode='nearest')

                        #_line_ymin, _line_ymax = -1.5 * sigflux, 4 * sigflux
                        #if np.max(emlinemodel[indx]) > _line_ymax:
                        #    _line_ymax = np.max(emlinemodel[indx]) * 1.3
                        _line_ymin, _line_ymax = -1.5 * sigflux, np.max(emlinemodel[indx]) * 1.4
                        if 4 * sigflux > _line_ymax:
                            _line_ymax = 4 * sigflux
                        if np.max(filtflux) > _line_ymax:
                            _line_ymax = np.max(filtflux)
                        if np.min(emlinemodel[indx]) < _line_ymin:
                            _line_ymin = 1.4 * np.min(emlinemodel[indx])
                        if _line_ymax > line_ymax[iax]:
                            line_ymax[iax] = _line_ymax
                        if _line_ymin < line_ymin[iax]:
                            line_ymin[iax] = _line_ymin
                        #print(linename, line_ymin[iax], line_ymax[iax])

                        xx.set_xlim(wmin/1e4, wmax/1e4)

                    if icam == 0: # only label once
                        shade_absorption(xx)
                        xx.text(0.03, 0.94, title, ha='left', va='top',
                                transform=xx.transAxes, fontsize=11)
                        # mark the position of each line
                        for restwave in set(linetable['restwave'][linetable['nicename'] == _linename]):
                            xx.axvline(restwave * (1+redshift) / 1e4, ymin=0.03, ymax=0.11, color='k', lw=1, alpha=0.7)

                    xx.tick_params(axis='x', labelsize=16)
                    xx.tick_params(axis='y', labelsize=16)

                # make room for the title
                line_ymax[iax] += 0.15 * title.count('\n') * (line_ymax[iax] - line_ymin[iax])

            for iax, xx in enumerate(ax):
                if removelabels[iax]:
                    xx.set_ylim(0, 1)
                    xx.set_xticklabels([])
                    xx.set_yticklabels([])
                else:
                    xx.set_yticklabels([])
                    xx.set_ylim(line_ymin[iax], line_ymax[iax])
                    xx_twin = xx.twinx()
                    xx_twin.set_ylim(line_ymin[iax], line_ymax[iax])
                    xlim = xx.get_xlim()
                    xx.xaxis.set_major_locator(ticker.MaxNLocator(2))

    if fastphot:
        plt.subplots_adjust(wspace=0.6, top=0.85, bottom=0.13, left=0.07, right=0.86)

    else:
        plt.subplots_adjust(wspace=0.4, top=0.9, bottom=0.1, left=0.07, right=0.92, hspace=0.33)

        # common axis labels
        if len(ax) > 0:
            if len(ax) == 2:
                xx = fig.add_subplot(gs[irow, icol+1])
                xx.axis('off')
                ax.append(xx)
            elif len(ax) == 1:
                xx = fig.add_subplot(gs[irow, icol+1])
                xx.axis('off')
                ax.append(xx)
                xx = fig.add_subplot(gs[irow, icol+2])
                xx.axis('off')
                ax.append(xx)

            ulpos = ax[0].get_position()
            lpos = ax[nline-1].get_position()
            urpos = ax[min(nlinecols, len(ax))-1].get_position()
            xpos = (urpos.x1 - ulpos.x0) / 2 + ulpos.x0# + 0.03

            ypos = lpos.y0 - 0.04
            fig.text(xpos, ypos, r'Observed-frame Wavelength ($\mu$m)',
                     ha='center', va='center', fontsize=fontsize2)

            xpos = urpos.x1 + 0.05
            ypos = (urpos.y1 - lpos.y0) / 2 + lpos.y0# + 0.03
            fig.text(xpos, ypos,
                     r'$F_{\lambda}\ (10^{-17}~{\rm erg}~{\rm s}^{-1}~{\rm cm}^{-2}~\AA^{-1})$',
                     ha='center', va='center', rotation=270, fontsize=fontsize2)

    legkeys = leg.keys()
    legfntsz = 17

    # rest wavelength plus targeting information
    if fastphot:
        ppos = sedax.get_position()
        xpos = (ppos.x1 - ppos.x0) / 2 + ppos.x0
        ypos = ppos.y1 + 0.07

        fig.text(xpos, ypos, r'Rest-frame Wavelength ($\mu$m)',
                 ha='center', va='bottom', fontsize=fontsize2)
        fig.text(0.58, 0.87, '\n'.join(target), ha='left', va='bottom',
                 fontsize=fontsize2, linespacing=1.4)

        toppos, leftpos = 0.25, 0.59

        txt = [
            r'{}'.format(leg['z']),
        ]
        if 'redshift' in legkeys:
            txt += [r'{}'.format(leg['redshift'])]
        txt += [
            #r'{}'.format(leg['zwarn']),
            #'',
            *leg['width'],
            '',
            *leg['spectrum'],
        ]

        fig.text(leftpos, toppos, '\n'.join(txt), ha='left', va='top', fontsize=legfntsz,
                 bbox=bbox, linespacing=1.4)

        txt = [r'{}'.format(leg['absmag_r'])]
        if 'absmag_gr' in legkeys:
            txt += [r'{}'.format(leg['absmag_gr'])]
        if 'absmag_rz' in legkeys:
            txt += [r'{}'.format(leg['absmag_rz'])]

        fig.text(leftpos+0.18, toppos, '\n'.join(txt), ha='left', va='top', fontsize=legfntsz,
                 bbox=bbox, linespacing=1.4)

    else:
        if fitstack:
            ppos = specax.get_position()
            xpos = (ppos.x1 - ppos.x0) / 2 + ppos.x0
            ypos = ppos.y1 + 0.05

            fig.text(xpos, ypos, r'Rest-frame Wavelength ($\mu$m)',
                     ha='center', va='bottom', fontsize=fontsize2)
            fig.text(0.62, 0.91, '\n'.join(target), ha='left', va='bottom',
                     fontsize=fontsize2, linespacing=1.4)
        else:
            ppos = sedax.get_position()
            xpos = (ppos.x1 - ppos.x0) / 2 + ppos.x0
            ypos = ppos.y1 + 0.03

            fig.text(xpos, ypos, r'Rest-frame Wavelength ($\mu$m)',
                     ha='center', va='bottom', fontsize=fontsize2)
            fig.text(0.647, 0.925, '\n'.join(target), ha='left', va='bottom',
                     fontsize=fontsize2, linespacing=1.4)

        # Add some key results about the object a fixed distance (in inches)
        # below the spectrum; the figure height depends on the number of
        # emission-line panels.
        if fitstack:
            offset, leftpos, rightpos, adjust = 1.51, 0.05, 0.62, 0.01
        else:
            offset, leftpos, rightpos, adjust = 1.15, 0.03, 0.62, 0.01
        toppos = specax.get_position().y0 - offset / fig.get_figheight()

        nbox = 4
        boxpos = np.arange(nbox) * (rightpos - leftpos)/nbox + leftpos

        txt = [
            r'{}'.format(leg['z']),
        ]
        if 'redshift' in legkeys:
            txt += [r'{}'.format(leg['redshift'])]

        txt += [
            #r'{}'.format(leg['zwarn']),
            *leg['width'],
        ]
        if 'dv_narrow' in legkeys or 'dv_uv' in leg_uv.keys() or 'dv_broad' in leg_broad.keys():
            txt += ['']

        if 'dv_narrow' in legkeys:
            txt += [
                r'{}'.format(leg['sigma_narrow']),
                r'{}'.format(leg['dv_narrow']),
            ]
        if 'dv_uv' in leg_uv.keys():
            txt += [
                r'{}'.format(leg_uv['sigma_uv']),
                r'{}'.format(leg_uv['dv_uv']),
            ]
            _ = leg_uv.pop('sigma_uv')
            _ = leg_uv.pop('dv_uv')
        if 'dv_broad' in leg_broad.keys():
            txt += [
                r'{}'.format(leg_broad['sigma_broad']),
                r'{}'.format(leg_broad['dv_broad']),
            ]
            _ = leg_broad.pop('sigma_broad')
            _ = leg_broad.pop('dv_broad')
        if leg.get('groups'):
            txt += ([] if '' in txt else ['']) + leg['groups']

        ibox, boxes = 0, []
        #fig.text(startpos, toppos, '\n'.join(txt), ha='left', va='top', fontsize=legfntsz,
        boxes += [fig.text(boxpos[ibox], toppos, '\n'.join(txt), ha='left', va='top', fontsize=legfntsz,
                 bbox=bbox, linespacing=1.4)]
        ibox += 1

        txt = [r'{}'.format(leg['absmag_r'])]
        if 'absmag_gr' in legkeys:
            txt += [r'{}'.format(leg['absmag_gr'])]
        if 'absmag_rz' in legkeys:
            txt += [r'{}'.format(leg['absmag_rz'])]
        txt += [''] + leg['spectrum']

        #fig.text(startpos+deltapos, toppos, '\n'.join(txt), ha='left', va='top',
        boxes += [fig.text(boxpos[ibox], toppos, '\n'.join(txt), ha='left', va='top',
                 fontsize=legfntsz, bbox=bbox, linespacing=1.4)]
        ibox += 1

        # equivalent widths and line ratios
        lines = {**leg_uv, **leg_narrow}
        ews = [value for key, value in lines.items() if key.startswith('ew')]
        ratios = [value for key, value in lines.items() if not key.startswith('ew')]
        txt = ews + ([''] if ews and ratios else []) + ratios
        if txt:
            boxes += [fig.text(boxpos[ibox]-adjust*2, toppos, '\n'.join(txt), ha='left', va='top',
                               fontsize=legfntsz, bbox=bbox, linespacing=1.4)]
        ibox += 1

        # chi2 of the emission-line fit, and the tests of the broad Balmer lines
        # and any optional kinematic groups
        txt = [leg['rchi2_line']]
        if leg_broad:
            txt += [''] + list(leg_broad.values())
        boxes += [fig.text(boxpos[ibox]-adjust*1, toppos, '\n'.join(txt), ha='left', va='top',
                           fontsize=legfntsz, bbox=bbox, linespacing=1.4)]

        # use a smaller font if the text does not fit, e.g., with several
        # optional kinematic groups
        renderer = fig.canvas.get_renderer()
        top = toppos * fig.bbox.height
        bottom = min(box.get_window_extent(renderer).y0 for box in boxes)
        margin = 0.015 * fig.bbox.height # includes the edge of the box
        if bottom < margin:
            for box in boxes:
                box.set_fontsize(legfntsz * (top - margin) / (top - bottom))

    log.info('Writing {}'.format(pngfile))
    fig.savefig(pngfile)#, dpi=150)
    plt.close()


def parse(options=None):
    """Parse input arguments for the ``fastqa`` command."""
    import argparse

    parser = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    add_version_option(parser)

    io_group = parser.add_argument_group('Positional arguments and output')
    io_group.add_argument('fastfitfile', nargs=1, help='Full path to fastspec or fastphot fitting results.')
    io_group.add_argument('-o', '--outdir', default='.', type=str, help='Full path to desired output directory.')
    io_group.add_argument('--outprefix', default=None, type=str, help='Optional prefix for output filename.')
    io_group.add_argument('--overwrite', action='store_true', help='Overwrite existing files.')

    target_group = parser.add_argument_group('Target selection')
    target_group.add_argument('--targetids', type=str, default=None, help='Comma-separated list of target IDs to process.')
    target_group.add_argument('-n', '--ntargets', type=int, help='Number of targets to process in each file.')
    target_group.add_argument('--firsttarget', type=int, default=0, help='Index of first object to to process in each file (0-indexed).')
    target_group.add_argument('--stackfit', action='store_true', help='Generate QA for stacked spectra.')

    file_group = parser.add_argument_group('File selection')
    file_group.add_argument('--healpix', default=None, type=str, help="""Comma-separated list of healpix
        pixels to generate QA for (healpix values for coadd-type 'healpix', uniqpix values for 'uniqpix').""")
    file_group.add_argument('--tile', default=None, type=str, nargs='*', help='Space-separated list of tile(s) to generate QA for.')
    file_group.add_argument('--night', default=None, type=str, nargs='*', help="""Space-separated list of night(s) to generate QA for
        (only defined for coadd-type 'pernight' and 'perexp').""")
    file_group.add_argument('--redrockfiles', type=str, nargs='*', help='Space-separated list of full path(s) to redrock file(s).')
    file_group.add_argument('--redrockfile-prefix', type=str, default='redrock-', help='Prefix of the input Redrock file name(s).')
    file_group.add_argument('--specfile-prefix', type=str, default='coadd-', help='Prefix of the spectral file(s).')
    file_group.add_argument('--qnfile-prefix', type=str, default='qso_qn-', help='Prefix of the QuasarNet afterburner file(s).')

    data_group = parser.add_argument_group('Data locations')
    data_group.add_argument('--redux_dir', type=str, default=None, help='Optional full path $DESI_SPECTRO_REDUX.')
    data_group.add_argument('--specprod', type=str, default=None, help="""Optional override of the on-disk spectroscopic
        production directory name under --redux_dir, when it differs from the SPECPROD recorded in the fastspecfit
        output file (e.g., a relocated or "mini" production tree).""")

    # By default, use the same model as the fitting; see infer_model_options.
    add_model_options(parser)
    parser.set_defaults(templateversion=None, imf=None, omega_m=None)

    plot_group = parser.add_argument_group('Plot options')
    plot_group.add_argument('--emline-snrmin', type=float, default=0.0, help='Minimum emission-line S/N to be displayed.')
    plot_group.add_argument('--nsmoothspec', type=int, default=0, help='Smoothing pixel value.')
    plot_group.add_argument('--minspecwave', type=float, default=3500., help='Minimum spectral wavelength (Angstrom).')
    plot_group.add_argument('--maxspecwave', type=float, default=9900., help='Maximum spectral wavelength (Angstrom).')
    plot_group.add_argument('--minphotwave', type=float, default=0.1, help='Minimum photometric wavelength (micron).')
    plot_group.add_argument('--maxphotwave', type=float, default=35., help='Maximum photometric wavelength (micron).')
    plot_group.add_argument('--cutout-width', type=float, default=30., help='Width of the image cutout (arcsec).')
    plot_group.add_argument('--cutout-layer', type=str, default=None, help="""Legacy Survey viewer layer for the image cutout
        (default: taken from the photometric information file).""")
    plot_group.add_argument('--cutout-pixscale', type=float, default=None, help="""Pixel scale of the image cutout (arcsec/pixel;
        default: taken from the photometric information file).""")

    parallel_group = parser.add_argument_group('Parallelism')
    parallel_group.add_argument('--mp', type=int, default=1, help='Number of multiprocessing processes per MPI rank or node.')

    if options is None:
        args = parser.parse_args()
        log.info(' '.join(sys.argv))
    else:
        args = parser.parse_args(options)
        log.info('fastspecfit-qa {}'.format(' '.join(options)))

    return args

def _get_redrockfile(meta, coadd_type, redux_dir, specprod=None):
    """Build the full path to the redrock file of one object.

    Parameters
    ----------
    meta : :class:`astropy.table.Row`
        Row of the METADATA table.
    coadd_type : str
        Type of coadd.
    redux_dir : str
        Full path to the DESI spectroscopic reduction outputs.
    specprod : str or None, optional
        Production directory name, if different from ``meta['SPECPROD']``.

    Returns
    -------
    str
        Full path to the redrock file.

    """
    proddir = os.path.join(redux_dir, specprod or meta['SPECPROD'])

    if coadd_type in ('healpix', 'uniqpix'):
        subdir, col = ('healpix', 'HEALPIX') if coadd_type == 'healpix' else ('spectra', 'UNIQPIX')
        survey, program, pixel = meta['SURVEY'], meta['PROGRAM'], meta[col]
        return os.path.join(proddir, subdir, survey, program, str(pixel // 100), str(pixel),
                            f'redrock-{survey}-{program}-{pixel}.fits')

    tile, night, petal = str(meta['TILEID']), str(meta['NIGHT']), meta['FIBER'] // 500
    if coadd_type == 'perexp':
        subdir, suffix = f'{meta["EXPID"]:08d}', f'exp{meta["EXPID"]:08d}'
    elif coadd_type == 'cumulative':
        subdir, suffix = night, f'thru{night}'
    else:
        subdir, suffix = night, night
    return os.path.join(proddir, 'tiles', coadd_type, tile, subdir,
                        f'redrock-{petal}-{tile}-{suffix}.fits')


def fastqa(args=None, comm=None):
    """Entry point for the ``fastqa`` CLI: read fitting results and generate QA figures.

    Parameters
    ----------
    args : :class:`list` or None, optional
        Command-line argument list; parsed from ``sys.argv`` when ``None``.
    comm : MPI communicator or None, optional
        MPI communicator for parallel execution.

    """
    from astropy.table import Table
    from fastspecfit.io import (DESISpectra, get_qa_filename,
                                read_fastspecfit, select, select_absorption)

    if isinstance(args, (list, tuple, type(None))):
        args = parse(args)

    if args.redux_dir is None:
        if args.redrockfiles is None and 'DESI_SPECTRO_REDUX' not in os.environ:
            errmsg = ("'DESI_SPECTRO_REDUX' environment variable or --redux_dir must be "
                      "set when --redrockfiles is not provided.")
            log.critical(errmsg)
            raise KeyError(errmsg)
        if 'DESI_SPECTRO_REDUX' in os.environ:
            args.redux_dir = os.path.expandvars(os.environ.get('DESI_SPECTRO_REDUX'))
    else:
        args.redux_dir = os.path.expandvars(args.redux_dir)

    # Read the fitting results.
    if not os.path.isfile(args.fastfitfile[0]):
        log.warning(f'File {args.fastfitfile[0]} not found.')
        return 0

    # NB: read_fastspecfit does not use any of the single-copy structures
    # allocated below.
    try:
        catalog = read_fastspecfit(args.fastfitfile[0], read_absorption=True)
    except OSError as err:
        log.critical(f'{args.fastfitfile[0]} is not a FastSpecFit catalog ({err}). '
                     'To fit a Redrock file, use, e.g., fastspec or fastphot.')
        sys.exit(1) # exit without a traceback
    metadata, specphot, fastfit = catalog.meta, catalog.specphot, catalog.fastfit
    coadd_type, mode = catalog.coadd_type, catalog.mode
    fastphot = fastfit is None

    if coadd_type in ('custom', 'stacked') and args.redrockfiles is None:
        log.critical(f'--redrockfiles is required if coadd_type=={coadd_type}')
        sys.exit(1)

    # parse the targetids optional input
    if args.targetids:
        targetids = [int(x) for x in args.targetids.split(',')]
        keep = np.isin(specphot['TARGETID'], targetids)
        if not np.any(keep):
            log.warning('No matching targetids found!')
            return 0
        specphot = specphot[keep]
        metadata = metadata[keep]
        if not fastphot:
            fastfit = fastfit[keep]

    if args.ntargets is not None:
        keep = np.arange(args.firsttarget,
                         args.firsttarget + args.ntargets)
        log.info(f'Keeping {args.ntargets} targets.')
        specphot = specphot[keep]
        metadata = metadata[keep]
        if not fastphot:
            fastfit = fastfit[keep]

    healpixels = args.healpix.split(',') if args.healpix else None
    metadata, specphot, fastfit = select(
        metadata, specphot, fastfit=fastfit, coadd_type=coadd_type,
        healpixels=healpixels, tiles=args.tile, nights=args.night)

    pngfile = get_qa_filename(metadata, coadd_type, outprefix=args.outprefix,
                              outdir=args.outdir, mode=mode)

    if args.outdir:
        if not os.path.isdir(args.outdir):
            os.makedirs(args.outdir, exist_ok=True)

    # are we overwriting?
    if args.overwrite is False:
        I = np.array([not os.path.isfile(_pngfile) for _pngfile in pngfile])
        J = ~I
        if np.sum(J) > 0:
            log.info(f'Skipping {np.sum(J)} existing QA files.')
            metadata = metadata[I]
            specphot = specphot[I]
            if not fastphot:
                fastfit = fastfit[I]

        if len(metadata) == 0:
            log.info('Done making all QA files!')
            return 0

    # Make sure all the redrock files exist before doing any work.
    if args.redrockfiles is not None:
        redrockfiles = {redrockfile: None for redrockfile in args.redrockfiles}
    else:
        allfiles = np.array([_get_redrockfile(meta, coadd_type, args.redux_dir, args.specprod)
                             for meta in metadata])
        redrockfiles = {redrockfile: np.where(allfiles == redrockfile)[0]
                        for redrockfile in np.unique(allfiles)}

    missing = [redrockfile for redrockfile in redrockfiles if not os.path.isfile(redrockfile)]
    if missing:
        log.critical(f'{len(missing)}/{len(redrockfiles)} redrock file(s) not found, e.g., {missing[0]}; '
                     'set the correct path via --redrockfiles, --redux_dir, or the '
                     '$DESI_SPECTRO_REDUX environment variable.')
        sys.exit(1)

    log.info(f'Building QA for {len(metadata)} objects.')

    # Unless specified, get the templates, cosmology, etc., from the header.
    hdr = catalog.header
    try:
        infer_model_options(args, hdr)
    except FileNotFoundError:
        sys.exit(1) # exit without a traceback

    # check for various header cards
    inputz = False
    no_smooth_continuum = False
    ignore_photometry = False
    # Catalogs without SMKNOTS predate the fixed-knot smooth continuum; use
    # the legacy sliding-window algorithm (and its parameters) for those.
    if 'SMKNOTS' in hdr:
        smooth_knot_spacing = hdr['SMKNOTS']
        smooth_legacy = None
    else:
        smooth_knot_spacing = SMOOTH_KNOT_SPACING
        smooth_legacy = (hdr['SMWINDOW'] if 'SMWINDOW' in hdr else 75,
                         hdr['SMSTEP'] if 'SMSTEP' in hdr else 125)
        if 'NOSCORR' in hdr and not hdr['NOSCORR']:
            log.info(f'Using the legacy smooth-continuum algorithm (window, step)={smooth_legacy}.')

    uncertainty_floor = hdr['UFLOOR'] if 'UFLOOR' in hdr else 0.01
    vdisp_nominal = hdr['VDISPNOM'] if 'VDISPNOM' in hdr else VDISP_NOMINAL
    use_quasarnet = bool(hdr['USEQNET']) if 'USEQNET' in hdr else True

    if 'INPUTZ' in hdr and hdr['INPUTZ']:
        inputz = True
    if 'NOSCORR' in hdr and hdr['NOSCORR']:
        no_smooth_continuum = True
    if 'NOPHOTO' in hdr and hdr['NOPHOTO']:
        ignore_photometry = True

    # initialize single-copy objects im main process
    init_sc_args = {
        'emlines_file':      args.emlinesfile,
        'constraints_file':  args.constraintsfile,
        'fphotofile':        args.fphotofile,
        'mode':              mode,
        'ignore_photometry': ignore_photometry,
        'template_file':     args.templates,
        'template_version':  args.templateversion,
        'template_imf':      args.imf,
        'log_verbose':       False,
        'mapdir':            args.mapdir,
        'cosmology':         build_cosmology(args.cosmology, args),
        'vdisp_nominal':     vdisp_nominal,
        'iron_template':     hdr['FETEMPL'] if 'FETEMPL' in hdr else None,
        'catalog_columns':   None if fastphot else tuple(fastfit.colnames),
    }

    sc_data.initialize(**init_sc_args)

    # Probe the Legacy Survey viewer once for this call and seed the
    # (per-process) cutout-reachability flag, both here in the main process
    # (covers the args.mp<=1 case) and via the pool initializer below (covers
    # each multiprocessing worker).
    global _cutout_unreachable
    _cutout_unreachable = not _probe_cutout_host()

    # if multiprocessing, create a pool of worker processes
    # and initialize single-copy objects in each worker
    mp_pool = MPPool(args.mp,
                     initializer=_qa_worker_init,
                     init_argdict=dict(cutout_unreachable=_cutout_unreachable, **init_sc_args))

    log.info(f'Cached stellar templates {sc_data.templates.file}')
    log.info(f'Cached emission-line table {sc_data.emlines.file}')
    log.info(f'Cached photometric filters and parameters {sc_data.photometry.fphotofile}')
    log.info(f'Cached cosmology {sc_data.cosmology!r}')
    log.info(f'Cached {sc_data.igm.reference} IGM attenuation parameters.')

    # Initialize the I/O class.
    Spec = DESISpectra(phot=sc_data.photometry, cosmo=sc_data.cosmology,
                       redux_dir=args.redux_dir, fphotodir=args.fphotodir)

    def _wrap_qa(redrockfile, indx=None):
        if indx is None:
            indx = np.arange(len(metadata))

        if mode.stacked:
            stackids = metadata['STACKID'][indx]
            data, meta = Spec.read_stacked([redrockfile, ], stackids=stackids)

            minspecwave = np.min(data[0]['coadd_wave']) - 20.
            maxspecwave = np.max(data[0]['coadd_wave']) + 20.
        else:
            targetids = metadata['TARGETID'][indx]
            if inputz:
                input_redshifts = metadata['Z'][indx]
            else:
                input_redshifts = None

            try:
                # do not drop any objects (e.g., if they were fit using --zmin)
                zmin = min(1e-3, np.min(metadata['Z'][indx]) - 1e-6)
                Spec.gather_metadata(redrockfiles=[redrockfile, ], targetids=targetids,
                                     input_redshifts=input_redshifts, zmin=zmin,
                                     use_quasarnet=use_quasarnet,
                                     redrockfile_prefix=args.redrockfile_prefix,
                                     specfile_prefix=args.specfile_prefix,
                                     qnfile_prefix=args.qnfile_prefix)
            except FileNotFoundError as err:
                log.critical(err)
                sys.exit(1) # exit without a traceback
            if len(Spec.specfiles) == 0:
                log.critical(f'No spectra found for the objects in {args.fastfitfile[0]} using {redrockfile}')
                sys.exit(1)
            data, meta = Spec.read(sc_data.photometry, fastphot=fastphot)

            minspecwave = args.minspecwave
            maxspecwave = args.maxspecwave

            if fastphot:
                nindx = len(indx)
                init_sigma_uv = [None] * nindx
                init_sigma_narrow = [None] * nindx
                init_sigma_balmer = [None] * nindx
                init_vshift_uv = [None] * nindx
                init_vshift_narrow = [None] * nindx
                init_vshift_balmer = [None] * nindx

        qaargs = []
        for igal in range(len(indx)):
            qaargs1 = {
                'data':                data[igal],
                'metadata':            metadata[indx[igal]],
                'specphot':            specphot[indx[igal]],
                'coadd_type':          coadd_type,
                'minspecwave':         minspecwave,
                'maxspecwave':         maxspecwave,
                'minphotwave':         args.minphotwave,
                'maxphotwave':         args.maxphotwave,
                'emline_snrmin':       args.emline_snrmin,
                'nsmoothspec':         args.nsmoothspec,
                'mode':                mode,
                'inputz':              inputz,
                'uncertainty_floor':   uncertainty_floor,
                'no_smooth_continuum': no_smooth_continuum,
                'smooth_knot_spacing': smooth_knot_spacing,
                'smooth_legacy':       smooth_legacy,
                'outdir':              args.outdir,
                'outprefix':           args.outprefix,
                'cutout_width':        args.cutout_width,
                'cutout_layer':        args.cutout_layer,
                'cutout_pixscale':     args.cutout_pixscale,
            }
            if catalog.absorption is not None:
                qaargs1['absorption'] = select_absorption(catalog.absorption, metadata[indx[igal]])
            if not fastphot:
                qaargs1.update({'fastfit': fastfit[indx[igal]]})
                if 'INIT_SIGMA_UV' in fastfit.columns:
                    qaargs1.update({
                        'init_sigma_uv':      fastfit['INIT_SIGMA_UV'][indx[igal]],
                        'init_sigma_narrow':  fastfit['INIT_SIGMA_NARROW'][indx[igal]],
                        'init_sigma_balmer':  fastfit['INIT_SIGMA_BALMER'][indx[igal]],
                        'init_vshift_uv':     fastfit['INIT_VSHIFT_UV'][indx[igal]],
                        'init_vshift_narrow': fastfit['INIT_VSHIFT_NARROW'][indx[igal]],
                        'init_vshift_balmer': fastfit['INIT_VSHIFT_BALMER'][indx[igal]],
                        })
            qaargs.append(qaargs1)

        # desiqa_one has no return value, but we need
        # to step through its output iterator so that
        # the work for each input is actually done.
        for _ in mp_pool.starmap(desiqa_one, qaargs): pass

    t0 = time.time()
    for redrockfile, indx in redrockfiles.items():
        _wrap_qa(redrockfile, indx)

    log.debug('QA for everything took: {:.2f} sec'.format(time.time()-t0))

    # if multiprocessing, clean up workers
    mp_pool.close()

    return 0
