"""
fastspecfit.models
==================

Reconstruct the best-fitting model spectra from a fastspecfit catalog.

"""
import os
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from fastspecfit.logger import log
from fastspecfit.util import FLUXNORM

# wavelength range of each DESI camera [Angstrom]
CAMERA_WAVE = {'B': (3600., 5800.), 'R': (5760., 7620.), 'Z': (7520., 9824.)}

# default pixel size of the full-resolution models [Angstrom]
MODEL_DWAVE = 0.2


@dataclass(frozen=True, eq=False)
class ModelSpectra:
    """Best-fitting model spectra of one object; see :func:`build_models`.

    The spectra are in the observed frame, corrected for Galactic extinction,
    and scaled to the DESI spectrum (i.e., divided by the aperture correction),
    in units of 1e-17 erg/s/cm2/Angstrom.

    Parameters
    ----------
    wave : :class:`numpy.ndarray`
        Observed-frame vacuum wavelengths in Angstroms.
    components : :class:`dict`
        Spectrum of each continuum component of the fitting mode (e.g.,
        ``'stellar'``; see :class:`fastspecfit.modes.FitMode`).
    smooth : :class:`numpy.ndarray`
        Smooth continuum correction.
    lines : :class:`numpy.ndarray`
        Emission lines.

    """
    wave: np.ndarray
    components: dict[str, np.ndarray]
    smooth: np.ndarray
    lines: np.ndarray

    @property
    def continuum(self):
        """Sum of the continuum components, without the smooth continuum."""
        return sum(self.components.values(), np.zeros_like(self.wave))

    @property
    def total(self):
        """Sum of the continuum, smooth continuum, and emission lines."""
        return self.continuum + self.smooth + self.lines


def _stellar_continuum(specphot, redshift, tools, fluxnorm, lines=False):
    from fastspecfit.continuum import build_stellar_continuum
    from fastspecfit.io import get_dust_slope

    templates = tools['templates']
    return build_stellar_continuum(
        np.asarray(specphot['COEFF'], dtype='f8'), specphot['TAUV'], redshift,
        templates, tools['cosmology'], tools['igm'], fluxnorm=fluxnorm,
        vdisp=templates.vdisp_kernel(specphot['VDISP']), nebular=lines,
        dust_slope=get_dust_slope(specphot))


def _quasar_spectra(specphot, redshift, tools, fluxnorm):
    """Spectrum of each component of :class:`fastspecfit.components.QuasarContinuum`."""
    from fastspecfit.continuum import build_quasar_component

    templates = tools['templates']
    hostcoeff = np.asarray(specphot['HOST_COEFF'], dtype='f8')
    hostweights = hostcoeff / np.sum(hostcoeff) if np.any(hostcoeff > 0.) else None
    component = build_quasar_component(templates, redshift, tools['igm'],
                                       dust_slope=float(specphot['DUST_SLOPE']),
                                       hostweights=hostweights)
    coeff = np.array([specphot[component.COLUMNS[name]] for name in component.names], dtype='f8')
    columns = component.columns(float(specphot['PL_SLOPE']), float(specphot['TAUV']),
                                float(specphot['FE_SIGMA']))
    spectra = columns * coeff[:, np.newaxis] * (fluxnorm / FLUXNORM)
    return templates.wave * (1. + redshift), dict(zip(component.names, spectra))


def _quasar_continuum(specphot, redshift, tools, fluxnorm, lines=False):
    # the emission lines are never part of this model
    wave, spectra = _quasar_spectra(specphot, redshift, tools, fluxnorm)
    return wave, sum(spectra.values())


# Functions which build each of the continuum components in FitMode.components
# from the SPECPHOT columns of one object. They return the observed-frame
# wavelengths (which can be different for each component) and flux, without the
# aperture correction or the DESI resolution. With lines=True, they include the
# emission lines which are part of the model of the photometry, if any.
CONTINUUM_MODELS = {
    'stellar': _stellar_continuum,
    'quasar': _quasar_continuum,
}


def build_models(cat, row=0, wave=None, coadd=None, templates=None):
    """Build the best-fitting model spectra of one object in a catalog.

    By default, the models are at the resolution of the templates and are
    not convolved with the DESI resolution, so only the catalog and the
    templates are needed. If ``coadd`` is given, the models are instead
    convolved with the resolution matrix of the spectrum and have the same
    wavelengths as the ``MODELS`` extension. They reproduce ``MODELS`` except
    for the stellar continuum in masked pixels, which ``MODELS`` interpolates
    over.

    The templates, line list, constraints, and cosmology are the ones listed
    in the header of the catalog.

    Catalogs generated before version 4.0.0 (e.g., Iron and Loa) do not have
    everything needed to rebuild the models, so their ``MODELS`` extension is
    returned instead. It is in the catalogs of individual healpixels and
    tiles, not the merged ones, and must be read using ``read_models=True``.

    Parameters
    ----------
    cat : :class:`~fastspecfit.io.FastSpecFitCatalog`
        Catalog from :func:`fastspecfit.io.read_fastspecfit`.
    row : :class:`int`, optional
        Row of the object in the catalog. Defaults to 0.
    wave : :class:`numpy.ndarray` or None, optional
        Increasing observed-frame wavelengths in Angstroms, which can extend
        beyond the DESI spectrum. Defaults to 3600-9824 Angstroms in steps of
        0.2 Angstroms. Not used if ``coadd`` is given.
    coadd : :class:`desispec.spectra.Spectra` or dict or None, optional
        DESI spectra (not coadded across cameras) which include this object.
        Alternatively, a dictionary with the ``(wave, resolution)`` of each
        camera, e.g., ``{'brz': (wave, res[row])}`` for a stacked spectrum.
    templates : :class:`str` or None, optional
        Full path to the templates; needed if ``$FTEMPLATES_DIR`` is not set.

    Returns
    -------
    :class:`ModelSpectra`
        Wavelengths and model spectra. Without ``coadd``, the smooth continuum
        is zero outside the wavelength range of the DESI spectra (or, for a
        stacked spectrum, beyond the first and last knot).

    """
    from fastspecfit.util import trapz_rebin

    mode = cat.mode
    if mode.fit_spectra and 'FITMODE' not in cat.header:
        if wave is not None or coadd is not None:
            _raise('The models of catalogs generated before version 4.0.0 cannot be rebuilt; '
                   'do not use wave or coadd.')
        return _read_models(cat, row)

    missing = [name for name in mode.components if name not in CONTINUUM_MODELS]
    if len(mode.components) == 0 or missing:
        _raise(f'Building the models of the {mode.name} mode is not supported.')

    if mode.fit_spectra and (cat.fastfit is None or 'APERCORR' not in cat.fastfit.colnames):
        _raise(f'All the columns of the {mode.hdu} table are needed to build the models.')

    tools = _load_tools(cat.header, templates, columns=None if cat.fastfit is None else cat.fastfit.colnames)

    specphot = cat.specphot[row]
    fastfit = None if cat.fastfit is None else cat.fastfit[row]
    redshift = max(cat.meta['Z'][row], 1e-8) # same as in io.DESISpectra
    fluxnorm = 1. if mode.stacked else FLUXNORM
    if fastfit is not None:
        fluxnorm /= float(fastfit['APERCORR'])

    continuum = {name: CONTINUUM_MODELS[name](specphot, redshift, tools, fluxnorm)
                 for name in mode.components}

    if coadd is not None:
        if fastfit is None:
            _raise(f'The {mode.name} mode does not fit spectra, so coadd cannot be used.')
        if not isinstance(coadd, dict):
            coadd = _get_resolution(coadd, cat.meta['TARGETID'][row])
        return _build_coadd_models(coadd, continuum, fastfit, redshift, tools['emfit'])

    if wave is None:
        lo, hi = CAMERA_WAVE['B'][0], CAMERA_WAVE['Z'][1]
        wave = lo + MODEL_DWAVE * np.arange(int(np.round((hi - lo) / MODEL_DWAVE)) + 1)
    else:
        wave = np.asarray(wave, dtype='f8')

    components = {name: trapz_rebin(fullwave, fullflux, wave)
                  for name, (fullwave, fullflux) in continuum.items()}
    if fastfit is None:
        smooth, lines = np.zeros_like(wave), np.zeros_like(wave)
    else:
        smooth = _blend_smooth_continuum(wave, fastfit)
        lines = tools['emfit'].emlinemodel_bestfit(fastfit, redshift, wave, None, None)

    return ModelSpectra(wave, components, smooth, lines)


def _raise(errmsg, exception=ValueError):
    log.critical(errmsg)
    raise exception(errmsg)


def _read_models(cat, row):
    """Get the models from the ``MODELS`` extension."""
    if cat.models is None:
        _raise('Catalogs generated before version 4.0.0 require the MODELS extension; read '
               'the catalog of an individual healpixel or tile using read_models=True.')
    stellar, smooth, lines = cat.models[row].astype('f8')
    return ModelSpectra(cat.models_wave, {'stellar': stellar}, smooth, lines)


def _load_tools(header, templates=None, columns=None):
    """Load everything needed to build the models from the catalog header and,
    if the lines were fit, the columns of the table with their measurements."""
    from types import SimpleNamespace
    from fastspecfit.options import infer_model_options

    args = SimpleNamespace(templates=templates, templateversion=None, imf=None, emlinesfile=None,
                           constraintsfile=None, fphotofile='', cosmology=None, omega_m=None)
    if columns is None:
        args.emlinesfile, args.constraintsfile = '', '' # not needed
    infer_model_options(args, header)

    return _cached_tools(args.templates, args.emlinesfile, args.constraintsfile,
                         args.cosmology, args.omega_m, None if columns is None else tuple(columns),
                         header['FETEMPL'] if 'FETEMPL' in header else None)


@lru_cache(maxsize=2)
def _cached_tools(template_file, emlines_file, constraints_file, cosmology, omega_m, columns,
                  iron_template=None):
    from types import SimpleNamespace
    from fastspecfit.cosmo import TabulatedDESI, build_cosmology
    from fastspecfit.emlines import EmlineConstraints, EMFitTools
    from fastspecfit.igm import Inoue14
    from fastspecfit.linetable import LineTable
    from fastspecfit.templates import Templates

    emfit = None
    if columns is not None:
        constraints = EmlineConstraints(constraints_file)
        emfit = EMFitTools(constraints.select_lines(LineTable(emlines_file).table, columns), constraints)

    return {
        'templates': Templates(template_file=template_file, iron_template=iron_template),
        'emfit': emfit,
        'cosmology': build_cosmology(cosmology, SimpleNamespace(omega_m=omega_m)) or TabulatedDESI(),
        'igm': Inoue14(),
    }


def _get_smooth_splines(fastfit, cameras=None):
    """Return the knots (without padding) and coefficients of each camera with
    a smooth continuum."""
    if cameras is None:
        cameras = [col.removeprefix('SNR_') for col in fastfit.colnames if col.startswith('SNR_')]
    cameras = [camera.upper() for camera in cameras]

    if not all(f'SMOOTHKNOTS_{camera}' in fastfit.colnames for camera in cameras):
        _raise('The catalog does not have (all) the SMOOTHKNOTS and SMOOTHCOEFF columns.')

    splines = {}
    for camera in cameras:
        knots = np.asarray(fastfit[f'SMOOTHKNOTS_{camera}'])
        knots = knots[knots > 0.]
        if len(knots) > 0:
            splines[camera] = (knots, np.asarray(fastfit[f'SMOOTHCOEFF_{camera}'])[:len(knots) + 2])
    return splines


def _blend_smooth_continuum(wave, fastfit):
    """Combine the smooth continuum of all the cameras.

    As in the fit, the model is constant from the first and last knot to the
    ends of the camera (or, for a stacked spectrum, zero beyond them). The
    cameras are fit independently, so use a weighted average where they
    overlap, with weights that decrease toward the end of each camera.

    """
    from fastspecfit.continuum import eval_smooth_continuum

    smooth, weight = np.zeros_like(wave), np.zeros_like(wave)
    for camera, (knots, coeff) in _get_smooth_splines(fastfit).items():
        lo, hi = CAMERA_WAVE.get(camera, (knots[0], knots[-1]))
        I = (wave >= lo) & (wave <= hi)
        # the small constant ensures a non-zero weight at the ends
        camweight = np.minimum(wave[I] - lo, hi - wave[I]) + 1e-3
        smooth[I] += camweight * eval_smooth_continuum(wave[I], knots, coeff)
        weight[I] += camweight

    I = weight > 0.
    smooth[I] /= weight[I]

    return smooth


def _get_resolution(spectra, targetid):
    """Get the wavelengths and resolution matrix of one object in each camera."""
    if spectra.resolution_data is None:
        _raise('The spectra do not have resolution matrices.')

    indx = np.flatnonzero(spectra.fibermap['TARGETID'] == targetid)
    if len(indx) != 1:
        _raise(f'Expected one spectrum of TARGETID {targetid} but found {len(indx)}.')

    return {camera: (spectra.wave[camera], spectra.resolution_data[camera][indx[0]])
            for camera in spectra.bands}


def _build_coadd_models(coadd, continuum, fastfit, redshift, emfit):
    """Build the models at the resolution and wavelengths of the coadd, as in
    :func:`fastspecfit.emlines.emline_specfit`."""
    from fastspecfit.continuum import eval_smooth_continuum
    from fastspecfit.emlines import coadded_wavelengths
    from fastspecfit.resolution import Resolution
    from fastspecfit.util import trapz_rebin

    splines = _get_smooth_splines(fastfit, coadd.keys())

    waves, resolution, smooth = [], [], []
    components = {name: [] for name in continuum}
    for camera, (wave, res) in coadd.items():
        # fill in the pixels without resolution data; skip empty cameras
        res = Resolution(res).interpolate_gaps()
        if np.all(res.gaps()):
            continue
        waves.append(wave)
        resolution.append(res)
        for name, (fullwave, fullflux) in continuum.items():
            components[name].append(res.dot(trapz_rebin(fullwave, fullflux, wave)))
        if camera.upper() in splines:
            smooth.append(eval_smooth_continuum(wave, *splines[camera.upper()]))
        else:
            smooth.append(np.zeros_like(wave))

    if len(waves) == 0:
        _raise('The spectrum has no resolution data.')

    ends = np.cumsum([len(wave) for wave in waves])
    camerapix = np.column_stack((np.hstack((0, ends[:-1])), ends))
    allwave = np.hstack(waves)
    lines = emfit.emlinemodel_bestfit(fastfit, redshift, allwave, tuple(resolution), camerapix)

    # the coadd includes the wavelengths of all the cameras
    wave_out = coadded_wavelengths(np.unique(np.hstack([wave for wave, _ in coadd.values()]).round(3)))
    srt = np.argsort(allwave)

    def interp(flux):
        return np.interp(wave_out, allwave[srt], np.hstack(flux)[srt])

    return ModelSpectra(wave_out, {name: interp(flux) for name, flux in components.items()},
                        interp(smooth), interp(lines))
