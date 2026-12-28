"""
fastspecfit.stacking
====================

Tools for stacking DESI spectra into the format expected by ``stackfit``.

The steps are :func:`prepare_spectra` (camera coaddition, Galactic extinction,
and de-redshifting), :func:`stack_spectra` (normalization, coaddition, and
bootstrap uncertainties), and :func:`write_stacks`.

The coaddition itself is done by a class with the interface of
:class:`MeanCoadd`, so other algorithms can be used by passing a different
``coadder`` to :func:`stack_spectra`.

"""
import numpy as np
import scipy.sparse as sp
from collections import namedtuple
from copy import copy

from fastspecfit.logger import log
from fastspecfit.resolution import PIX_SIZE_ANGSTROM, _NDIAG
from fastspecfit.util import centers2edges


# number of pixels to mask at each end of each camera
NEDGE = 3

# One spectrum on its native pixels, shifted to the redshift of the stack. The
# resolution matrix, res, is in the (ndiag, npix) DESI diagonal-storage format.
StackSpectrum = namedtuple('StackSpectrum', ('wave', 'flux', 'ivar', 'res'))


def prepare_spectra(spectra, redshift, stack_redshift=0., ebv=None):
    """Prepare DESI spectra for stacking.

    Mask the edges of each camera, coadd across cameras, correct for Galactic
    extinction, and shift each spectrum to the redshift of the stack. The
    spectra are not resampled.

    Parameters
    ----------
    spectra : :class:`desispec.spectra.Spectra`
        Input spectra, including their resolution matrices.
    redshift : :class:`numpy.ndarray`, shape (nobj,)
        Redshift of each object.
    stack_redshift : :class:`float`, optional
        Redshift of the stack. Defaults to 0.
    ebv : :class:`numpy.ndarray`, shape (nobj,), optional
        Galactic color excess of each object. If ``None``, use the SFD dust
        maps in ``$DUST_DIR``.

    Returns
    -------
    :class:`list` of :class:`StackSpectrum`
        Prepared spectrum of each object.

    """
    from desispec.coaddition import coadd_cameras
    from desiutil.dust import SFDMap, dust_transmission

    if spectra.resolution_data is None:
        errmsg = 'Resolution matrices are required to stack spectra.'
        log.critical(errmsg)
        raise ValueError(errmsg)

    if len(redshift) != spectra.num_spectra():
        errmsg = f'Number of redshifts ({len(redshift)}) and spectra ({spectra.num_spectra()}) do not match.'
        log.critical(errmsg)
        raise ValueError(errmsg)

    if ebv is None:
        ebv = SFDMap().ebv(spectra.fibermap['TARGET_RA'], spectra.fibermap['TARGET_DEC'])

    # Mask the edges of each camera, where the resolution matrix is truncated,
    # as in fastspec. Also apply the mask here because coadd_cameras unmasks
    # pixels with ivar>0.
    spectra = copy(spectra)
    spectra.ivar = {band: ivar.copy() for band, ivar in spectra.ivar.items()}
    for band, ivar in spectra.ivar.items():
        ivar[:, :NEDGE] = 0.
        ivar[:, -NEDGE:] = 0.
        if spectra.mask is not None:
            ivar[spectra.mask[band] != 0] = 0.

    coadd = coadd_cameras(spectra)
    band = coadd.bands[0]
    wave = coadd.wave[band]

    prepared = []
    for iobj in range(len(redshift)):
        ivar = coadd.ivar[band][iobj].astype('f8')
        flux = np.where(ivar > 0., coadd.flux[band][iobj], 0.)

        # observed-frame flux --> dereddened flux density at stack_redshift
        shift = (1. + stack_redshift) / (1. + redshift[iobj])
        factor = 1. / (shift * dust_transmission(wave, ebv[iobj]))
        prepared.append(StackSpectrum(
            wave * shift, flux * factor, ivar / factor**2,
            coadd.resolution_data[band][iobj]))

    return prepared


def _rebin_matrix(wave, stackwave):
    """Fraction of each native pixel which falls in each stacked pixel.

    Parameters
    ----------
    wave, stackwave : :class:`numpy.ndarray`
        Native and stacked pixel centers.

    Returns
    -------
    :class:`scipy.sparse.csr_matrix`, shape (nstackpix, npix)
        Overlap fractions.

    """
    edges, stackedges = centers2edges(wave), centers2edges(stackwave)

    # Every segment between consecutive edges belongs to at most one native
    # and one stacked pixel.
    alledges = np.unique(np.hstack((edges, stackedges)))
    mid = 0.5 * (alledges[:-1] + alledges[1:])
    cols = np.searchsorted(edges, mid) - 1
    rows = np.searchsorted(stackedges, mid) - 1
    good = (cols >= 0) & (cols < len(wave)) & (rows >= 0) & (rows < len(stackwave))

    frac = np.diff(alledges)[good] / np.diff(edges)[cols[good]]
    return sp.csr_matrix((frac, (rows[good], cols[good])), shape=(len(stackwave), len(wave)))


def _interp_matrix(wave, stackwave):
    """Matrix which linearly interpolates from ``stackwave`` to ``wave``.

    Parameters
    ----------
    wave, stackwave : :class:`numpy.ndarray`
        Native and stacked pixel centers.

    Returns
    -------
    :class:`scipy.sparse.csr_matrix`, shape (npix, nstackpix)
        Interpolation matrix; zero for pixels outside the range of
        ``stackwave``.

    """
    rows = np.where((wave >= stackwave[0]) & (wave <= stackwave[-1]))[0]
    lo = np.clip(np.searchsorted(stackwave, wave[rows]) - 1, 0, len(stackwave) - 2)
    alpha = (wave[rows] - stackwave[lo]) / (stackwave[lo+1] - stackwave[lo])

    return sp.csr_matrix((np.hstack((1. - alpha, alpha)),
                          (np.hstack((rows, rows)), np.hstack((lo, lo + 1)))),
                         shape=(len(wave), len(stackwave)))


class MeanCoadd(object):
    """Weighted-mean coaddition.

    Each spectrum is rebinned onto the stacked pixels (conserving the total
    inverse variance) and averaged. Since every step is linear, the same
    operations applied to the individual resolution matrices give the
    resolution matrix of the stack, under the assumption that the objects have
    the same intrinsic spectrum.

    Alternative coaddition classes must have the same constructor arguments,
    ``spectra`` and ``stackwave``, and the same :meth:`coadd` method.

    Parameters
    ----------
    spectra : :class:`list` of :class:`StackSpectrum`
        Input spectra.
    stackwave : :class:`numpy.ndarray`, shape (npix,)
        Pixel centers of the stack.
    weighting : :class:`str`, optional
        Weight each pixel by its inverse variance (``'ivar'``, the default) or
        equally (``'uniform'``).

    Notes
    -----
    Rebinning correlates the noise in adjacent pixels (by 10-25%), which is not
    recorded in the output. Because the total inverse variance is conserved,
    the uncertainties of quantities measured over several pixels, like line
    fluxes, are correct, but the variance of a single pixel is overestimated
    by 20-50%. Consequently, the expected reduced chi2 of a perfect model is
    approximately 0.7-0.8, not unity.

    All the spectra are held in memory, roughly 1 MB per object. Since the
    flux, inverse variance, and resolution matrix are ratios of sums over
    objects, much larger samples could be stacked by accumulating the sums
    from subsets of the objects (e.g., healpixels), which could also be the
    units of the bootstrap.

    """
    # minimum unmasked fraction of a stacked pixel
    MIN_COVERAGE = 0.5

    def __init__(self, spectra, stackwave, weighting='ivar'):
        if weighting not in ('ivar', 'uniform'):
            errmsg = f"Unrecognized weighting {weighting}; must be 'ivar' or 'uniform'."
            log.critical(errmsg)
            raise ValueError(errmsg)

        self.spectra = spectra
        self.stackwave = stackwave

        self.flux = np.zeros((len(spectra), len(stackwave)))
        self.ivar = np.zeros_like(self.flux)

        stackwidth = np.diff(centers2edges(stackwave))
        for iobj, spec in enumerate(spectra):
            rebin = _rebin_matrix(spec.wave, stackwave)
            width = np.diff(centers2edges(spec.wave))
            coverage = rebin.dot(width * (spec.ivar > 0.)) / stackwidth
            good = coverage >= self.MIN_COVERAGE

            self.ivar[iobj, good] = rebin.dot(spec.ivar)[good]
            self.flux[iobj, good] = rebin.dot(spec.ivar * spec.flux)[good] / self.ivar[iobj, good]

        self.pixweights = self.ivar if weighting == 'ivar' else (self.ivar > 0.).astype('f8')


    def coadd(self, weights, resolution=True):
        """Coadd the spectra.

        Parameters
        ----------
        weights : :class:`numpy.ndarray`, shape (nobj,)
            Relative weight of each object.
        resolution : :class:`bool`, optional
            If ``False``, do not compute the resolution matrix. Defaults to
            ``True``.

        Returns
        -------
        flux, ivar : :class:`numpy.ndarray`, shape (npix,)
            Stacked spectrum and formal inverse variance; both are zero in
            pixels with no data.
        res : :class:`numpy.ndarray`, shape (ndiag, npix), or None
            Resolution matrix of the stack in the DESI diagonal-storage
            format, or ``None`` if ``resolution`` is ``False``.

        """
        wts = weights[:, np.newaxis] * self.pixweights
        norm = np.sum(wts, axis=0)
        wts = np.divide(wts, norm, out=np.zeros_like(wts), where=norm > 0.)

        flux = np.sum(wts * self.flux, axis=0)
        var = np.sum(np.divide(wts**2, self.ivar, out=np.zeros_like(wts), where=self.ivar > 0.), axis=0)
        ivar = np.divide(1., var, out=np.zeros_like(var), where=var > 0.)

        res = self._resolution(wts) if resolution else None

        return flux, ivar, res


    def _resolution(self, wts):
        """Resolution matrix of the stack given the normalized pixel weights."""
        npix = len(self.stackwave)
        stackres = sp.csr_matrix((npix, npix))
        for spec, wt, ivar in zip(self.spectra, wts, self.ivar):
            if not np.any(wt > 0.):
                continue
            ndiag, nwave = spec.res.shape
            offsets = ndiag // 2 - np.arange(ndiag)
            res = sp.dia_matrix((spec.res, offsets), shape=(nwave, nwave))

            # the rebinning weights used for the flux
            scale = np.divide(wt, ivar, out=np.zeros_like(wt), where=ivar > 0.)
            rebin = sp.diags(scale) @ _rebin_matrix(spec.wave, self.stackwave) @ sp.diags(spec.ivar)

            stackres = stackres + rebin @ res.tocsr() @ _interp_matrix(spec.wave, self.stackwave)

        # convert to diagonal storage
        res = np.zeros((_NDIAG, npix))
        for idiag in range(_NDIAG):
            offset = _NDIAG // 2 - idiag
            res[idiag, max(offset, 0):npix+min(offset, 0)] = stackres.diagonal(offset)

        return res


def _normalize(spectra, normwave):
    """Divide each spectrum by its median flux in a wavelength window.

    Parameters
    ----------
    spectra : :class:`list` of :class:`StackSpectrum`
        Input spectra.
    normwave : :class:`tuple` of :class:`float`
        Minimum and maximum wavelength of the window.

    Returns
    -------
    normed : :class:`list` of :class:`StackSpectrum`
        Normalized spectra, without the rejected objects.
    keep : :class:`numpy.ndarray` of :class:`int`
        Indices of the objects which could be normalized, i.e., with at least
        half the window unmasked and a positive median flux.

    """
    normed, keep = [], []
    for iobj, spec in enumerate(spectra):
        inwindow = (spec.wave >= normwave[0]) & (spec.wave <= normwave[1])
        good = inwindow & (spec.ivar > 0.)
        covered = spec.wave[0] <= normwave[0] and spec.wave[-1] >= normwave[1]
        if not covered or np.sum(good) == 0 or np.sum(good) < 0.5 * np.sum(inwindow):
            continue
        norm = np.median(spec.flux[good])
        if norm <= 0.:
            continue
        normed.append(spec._replace(flux=spec.flux / norm, ivar=spec.ivar * norm**2))
        keep.append(iobj)

    if len(keep) < len(spectra):
        log.warning(f'Rejecting {len(spectra)-len(keep)}/{len(spectra)} spectra which cannot be ' + \
                    f'normalized between {normwave[0]:g} and {normwave[1]:g} Angstrom.')

    return normed, np.array(keep, dtype=int)


def stack_spectra(spectra, stackwave=None, weights=None, normwave=None, nboot=0,
                  seed=1, coadder=MeanCoadd, **kwargs):
    """Stack spectra.

    Parameters
    ----------
    spectra : :class:`list` of :class:`StackSpectrum`
        Input spectra from :func:`prepare_spectra`.
    stackwave : :class:`numpy.ndarray`, shape (npix,), optional
        Pixel centers of the stack. If ``None``, cover the full range of the
        data with 0.8 Angstrom pixels, which is also the pixel size assumed by
        the emission-line fitting.
    weights : :class:`numpy.ndarray`, shape (nobj,), optional
        Relative weight of each object. Defaults to equal weights.
    normwave : :class:`tuple` of :class:`float`, optional
        Normalize each spectrum by its median flux between these two
        wavelengths (at the redshift of the stack). Objects which cannot be
        normalized are rejected. If ``None``, do not normalize.
    nboot : :class:`int`, optional
        Number of bootstrap samples of the objects used to estimate the
        uncertainties, which then include the object-to-object scatter. If
        zero (the default), use the formal uncertainties. Note that the
        scatter can be strongly correlated with wavelength (e.g., differences
        in continuum shape), which a per-pixel inverse variance cannot
        represent.
    seed : :class:`int`, optional
        Random seed for the bootstrap. Defaults to 1.
    coadder : :class:`type`, optional
        Coaddition class. Defaults to :class:`MeanCoadd`.
    **kwargs
        Additional arguments for ``coadder``, e.g., ``weighting``.

    Returns
    -------
    :class:`dict`
        Stacked ``wave``, ``flux``, ``ivar``, and ``res`` (resolution matrix),
        and the number of objects used, ``nobj``.

    """
    weights = np.ones(len(spectra)) if weights is None else np.asarray(weights, dtype='f8')

    if normwave is not None:
        spectra, keep = _normalize(spectra, normwave)
        weights = weights[keep]

    if len(spectra) == 0:
        errmsg = 'No spectra to stack.'
        log.critical(errmsg)
        raise ValueError(errmsg)

    if stackwave is None:
        stackwave = np.arange(min(spec.wave[0] for spec in spectra),
                              max(spec.wave[-1] for spec in spectra), PIX_SIZE_ANGSTROM)

    C = coadder(spectra, stackwave, **kwargs)
    flux, ivar, res = C.coadd(weights)

    if nboot > 0:
        rng = np.random.default_rng(seed)
        nobj = len(spectra)
        bootflux = np.full((nboot, len(stackwave)), np.nan)
        for iboot in range(nboot):
            counts = rng.multinomial(nobj, np.full(nobj, 1. / nobj))
            oneflux, oneivar, _ = C.coadd(weights * counts, resolution=False)
            good = oneivar > 0.
            bootflux[iboot, good] = oneflux[good]

        # The bootstrap underestimates the variance of pixels with very few
        # objects, so never go below the formal variance.
        good = (ivar > 0.) & (np.sum(np.isfinite(bootflux), axis=0) > 1)
        bootvar = np.nanvar(bootflux[:, good], axis=0)
        ivar[good] = 1. / np.maximum(bootvar, 1. / ivar[good])

    return {'wave': stackwave, 'flux': flux, 'ivar': ivar, 'res': res, 'nobj': len(spectra)}


def write_stacks(stackfile, stacks, stackinfo):
    """Write one or more stacks to a file which can be read by ``stackfit``.

    Parameters
    ----------
    stackfile : :class:`str`
        Output filename, which is overwritten if it exists.
    stacks : :class:`list` of :class:`dict`
        Stacks from :func:`stack_spectra`, all with the same wavelengths.
    stackinfo : :class:`astropy.table.Table`
        Table with one row per stack. Must include a unique ``STACKID`` and
        the redshift of the stack, ``Z``; additional columns are optional.

    """
    import fitsio

    for col in ('STACKID', 'Z'):
        if col not in stackinfo.colnames:
            errmsg = f'Missing required column {col} in stackinfo table.'
            log.critical(errmsg)
            raise ValueError(errmsg)

    if len(stackinfo) != len(stacks):
        errmsg = f'Number of stackinfo rows ({len(stackinfo)}) and stacks ({len(stacks)}) do not match.'
        log.critical(errmsg)
        raise ValueError(errmsg)

    wave = stacks[0]['wave']
    if not all(np.array_equal(stack['wave'], wave) for stack in stacks):
        errmsg = 'All stacks must have the same wavelengths.'
        log.critical(errmsg)
        raise ValueError(errmsg)

    with fitsio.FITS(stackfile, 'rw', clobber=True) as F:
        F.write(None)
        for key in ('flux', 'ivar', 'res'):
            F.write(np.stack([stack[key] for stack in stacks]).astype('f4'), extname=key.upper())
        F.write(wave.astype('f8'), extname='WAVE')
        F.write(stackinfo.as_array(), extname='STACKINFO')

    log.info(f'Wrote {len(stacks)} stack(s) to {stackfile}')
