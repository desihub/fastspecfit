"""
fastspecfit.photometry
======================

Tools for handling filters and photometry calculations.

"""
import os
import re
import numpy as np
import fitsio
from astropy.table import Table

from fastspecfit.logger import log
from fastspecfit.util import simpson, trapz, read_table, C_LIGHT, FLUXNORM

# Ported from desitarget.io (see https://github.com/desihub/desitarget/issues/893)
# to avoid desitarget.io's module-level desimodel import.
releasedict = {3000: 'S', 4000: 'N', 5000: 'S', 6000: 'N', 7000: 'S', 7999: 'S',
               8000: 'S', 8001: 'N', 9000: 'S', 9001: 'N', 9002: 'S', 9003: 'N',
               9004: 'S', 9005: 'N', 9006: 'S', 9007: 'N', 9008: 'S', 9009: 'N',
               9010: 'S', 9011: 'N', 9012: 'S', 9013: 'N', 10000: 'S', 10099: 'S',
               11000: 'S', 11001: 'N', 11010: 'S', 11011: 'N'}


# Default rest-frame vacuum wavelengths (Angstrom) of prominent emission
# lines used by Photometry.line_crossing_redshifts to identify redshifts
# where a line sweeps across a bandpass edge (see build_adaptive_redshift_grid).
DEFAULT_ZGRID_LINES = {
    'lya':       1215.67,
    'oii':       3727.42,
    'hbeta':     4861.35,
    'oiii_5007': 5006.84,
    'halpha':    6564.61,
}


def desitarget_resolve_dec():
    """Default Dec cut to separate targets in BASS/MzLS from DECaLS."""
    return 32.375


def release_to_photsys(release):
    """Convert RELEASE to PHOTSYS using the releasedict lookup table."""
    releasenums = np.array(list(releasedict.keys()))
    photstrings = np.array(list(releasedict.values()))

    unknown = set(release) - set(releasenums)
    if bool(unknown):
        errmsg = 'Unknown release number {}'.format(unknown)
        log.critical(errmsg)
        raise ValueError(errmsg)

    r2p = np.empty(np.max(releasenums)+1, dtype='|S1')
    r2p[releasenums] = photstrings

    return r2p[release]


def unpack_fitbits(fitbits, bands):
    """Unpack the ``PHOT_FITBITS`` column into one Boolean array per band.

    Parameters
    ----------
    fitbits : :class:`int` or :class:`numpy.ndarray`
        ``PHOT_FITBITS`` of one object or of a full catalog.
    bands : :class:`list` or :class:`numpy.ndarray` of str
        All the bands in the photometry file used for the fits, in the same
        order, e.g., ``Photometry().bands`` for the default (DR9) file.

    Returns
    -------
    :class:`dict`
        Whether each band was fit, with the band names as the keys and the same
        shape as ``fitbits``.

    Examples
    --------
    >>> fit = unpack_fitbits(cat.specphot['PHOT_FITBITS'], Photometry().bands)
    >>> cat.specphot[fit['W1'] & fit['W2']]

    """
    fitbits = np.asarray(fitbits)
    return {str(band): (fitbits >> iband) & 1 == 1 for iband, band in enumerate(bands)}


class Photometry(object):
    """Load filter curves and provide photometric synthesis methods.

    Parameters
    ----------
    fphotofile : :class:`str` or None, optional
        Path to the YAML file defining filter names, bands, and column
        mappings. Defaults to the bundled DR9 configuration.
    fitstack : :class:`bool`, optional
        If ``True``, load the stacked-spectra photometry configuration
        instead of the default DR9 one. Default is ``False``.
    ignore_photometry : :class:`bool`, optional
        If ``True``, set all photometric bands to not be fit. Default is
        ``False``.

    """
    def __init__(self, fphotofile=None, fitstack=False, ignore_photometry=False):
        from speclite import filters
        import yaml

        if fphotofile is None:
            from importlib import resources
            if fitstack:
                fphotofile = resources.files('fastspecfit').joinpath('data/stacked-phot.yaml')
            else:
                fphotofile = resources.files('fastspecfit').joinpath('data/legacysurvey-dr9.yaml')
        self.fphotofile = fphotofile

        try:
            with open(fphotofile, 'r') as F:
                fphoto = yaml.safe_load(F)
        except:
            errmsg = f'Unable to read parameter file {fphotofile}'
            log.critical(errmsg)
            raise IOError(errmsg)

        self.uniqueid_col = fphoto['uniqueid']
        self.photounits = fphoto['photounits']

        if 'readcols' in fphoto:
            self.readcols = np.array(fphoto['readcols'])
        if 'dropcols' in fphoto:
            self.dropcols = np.array(fphoto['dropcols'])
        if 'outcols' in fphoto:
            self.outcols = np.array(fphoto['outcols'])

        self.bands = np.array(fphoto['bands'])
        self.bands_to_fit = np.array(fphoto['bands_to_fit'])
        self.fluxcols = np.array(fphoto['fluxcols'])
        self.fluxivarcols = np.array(fphoto['fluxivarcols'])
        self.min_uncertainty = np.array(fphoto['min_uncertainty'])

        # Optional column with the relative flux from neighboring sources in
        # each band; empty if not available.
        self.fracfluxcols = np.array(fphoto.get('fracfluxcols', []), dtype=str)
        if len(self.fracfluxcols) not in (0, len(self.bands)):
            errmsg = 'fracfluxcols and bands must have the same number of elements.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        # Optional upper limit on fracfluxcols for a band to be fit; None (null)
        # means no limit.
        self.max_fracflux = np.array([np.inf if limit is None else limit for limit in
                                      fphoto.get('max_fracflux', [None] * len(self.bands))], dtype='f8')
        if len(self.max_fracflux) != len(self.bands):
            errmsg = 'max_fracflux and bands must have the same number of elements.'
            log.critical(errmsg)
            raise ValueError(errmsg)
        if np.any(np.isfinite(self.max_fracflux)) and len(self.fracfluxcols) == 0:
            errmsg = 'max_fracflux requires fracfluxcols.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        if 'legacysurveydr' in fphoto:
            self.legacysurveydr = fphoto['legacysurveydr']
        if 'viewer_layer' in fphoto:
            self.viewer_layer = fphoto['viewer_layer']
        if 'viewer_pixscale' in fphoto:
            self.viewer_pixscale = fphoto['viewer_pixscale']
        if 'synth_bands' in fphoto:
            self.synth_bands = np.array(fphoto['synth_bands'])
        if 'fiber_bands' in fphoto:
            self.fiber_bands = np.array(fphoto['fiber_bands'])

        self.absmag_bands = np.array(fphoto['absmag_bands'])
        self.band_shift = np.array(fphoto['band_shift'])

        # Deprecated - trim excessive filter wavelengths where the response is
        # effectively ~zero.
        #trim = {
        #    'decam2014-u': [None, 4100.],
        #    'decam2014-g': [3850., 5700.],
        #    'decam2014-r': [5500., 7300.],
        #    'decam2014-i': [6750., 8750.],
        #    'decam2014-z': [8200., 10200.],
        #    'decam2014-Y': [9300., 10800.],
        #    'BASS-g': [None, 5750.],
        #    'BASS-r': [None, None],
        #    'MzLS-z': [8200., 10300.],
        #}
        #
        #def trim_filter(filt):
        #    """Trim a filter."""
        #    lo, hi = 0, filt.wavelength.size
        #    if trim[filtname][0] is not None:
        #        lo = np.searchsorted(filt.wavelength, trim[filtname][0], 'left')
        #    if trim[filtname][1] is not None:
        #        hi = np.searchsorted(filt.wavelength, trim[filtname][1], 'left')
        #    filtwave = filt.wavelength[lo:hi]
        #    filtresp = filt.response[lo:hi]
        #    # response has to go to zero
        #    filtwave = np.hstack((filtwave[0]-0.1, filtwave, filtwave[-1]+0.1))
        #    filtresp = np.hstack((0., filtresp, 0.))
        #    return filters.FilterResponse(filtwave, filtresp, filt.meta)


        # If fphoto['filters'] is a dictionary, then assume that there
        # are N/S filters (as indicated by photsys).
        self.filters = {}
        for key in fphoto['filters']:
            filts = []
            for filtname in fphoto['filters'][key]:
                filt = filters.load_filter(filtname)
                #if filtname in trim.keys():
                #    filt = trim_filter(filt)
                filts.append(filt)
            self.filters[key] = filters.FilterSequence(filts)

        self.synth_filters = {}
        for key in fphoto['synth_filters']:
            self.synth_filters[key] = filters.FilterSequence([filters.load_filter(filtname)
                                                              for filtname in fphoto['synth_filters'][key]])
        if 'fiber_bands' in fphoto:
            self.fiber_filters = {}
            for key in fphoto['fiber_filters']:
                self.fiber_filters[key] = filters.FilterSequence([filters.load_filter(filtname)
                                                                  for filtname in fphoto['fiber_filters'][key]])

        # absmag filters
        self.absmag_filters = filters.FilterSequence([filters.load_filter(filtname) for filtname in fphoto['absmag_filters']])

        # shifted absmag filters for use in kcorr_and_absmag
        self.filters_out = \
            filters.FilterSequence( [ f.create_shifted(band_shift=bs) for f, bs in zip(self.absmag_filters, self.band_shift) ])


        if len(self.absmag_bands) != len(self.band_shift):
            errmsg = 'absmag_bands and band_shift must have the same number of elements.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        if self.photounits != 'nanomaggies':
            errmsg = 'nanomaggies is the only currently supported photometric unit!'
            log.critical(errmsg)
            raise ValueError(errmsg)

        # Do not fit the photometry.
        if ignore_photometry:
            self.bands_to_fit *= [False]


    def select_bands(self, meta):
        """Select the bands to fit for one object.

        These are the bands in ``self.bands_to_fit`` for which the relative
        flux from neighboring sources is less than ``self.max_fracflux``.

        Parameters
        ----------
        meta : :class:`astropy.table.Row`
            Metadata of the object, including ``self.fracfluxcols``.

        Returns
        -------
        :class:`numpy.ndarray`
            Boolean array with one element per band.

        """
        bands_to_fit = self.bands_to_fit.astype(bool)
        for iband in np.where(np.isfinite(self.max_fracflux))[0]:
            # there was no limit in the older catalogs without these columns
            if self.fracfluxcols[iband] in meta.colnames:
                bands_to_fit[iband] &= bool(meta[self.fracfluxcols[iband]] < self.max_fracflux[iband])
        return bands_to_fit


    def synth_absmag(self, redshift, dmod, zmodelwave, zmodelflux,
                     filters_out=None):
        """Synthesize absolute magnitudes from the best-fitting SED.

        Parameters
        ----------
        redshift : :class:`float`
            Galaxy or QSO redshift.
        dmod : :class:`float`
            Distance modulus corresponding to ``redshift``.
        zmodelwave : :class:`numpy.ndarray`
            Observed-frame (redshifted) model wavelength array in Angstroms.
        zmodelflux : :class:`numpy.ndarray`
            Observed-frame (redshifted) model spectrum in erg/s/cm2/A.
        filters_out : :class:`speclite.filters.FilterSequence` or None, optional
            Rest-frame output filter set used to synthesize absolute magnitudes.
            Defaults to ``self.filters_out``.

        Returns
        -------
        synth_absmag : :class:`numpy.ndarray`
            Absolute magnitudes synthesized from the model SED.
        synth_maggies_rest : :class:`numpy.ndarray`
            Synthesized rest-frame photometry in maggies.

        """
        if filters_out is None:
            filters_out = self.filters_out

        if redshift <= 0.:
            log.warning('Input redshift not defined, zero, or negative!')
            nabs = len(filters_out)
            synth_absmag = np.zeros(nabs, dtype='f8')
            synth_maggies_rest = np.zeros(nabs, dtype='f8')
            return synth_absmag, synth_maggies_rest

        # Multiply by (1+z) to convert the best-fitting model to the "rest frame".
        synth_maggies_rest = self.get_ab_maggies_unchecked(
            filters_out, zmodelflux * (1. + redshift) / FLUXNORM,
            zmodelwave / (1. + redshift))
        with np.errstate(divide='ignore', invalid='ignore'):
            synth_absmag = -2.5 * np.log10(synth_maggies_rest) - dmod

        return synth_absmag, synth_maggies_rest


    def kcorr_and_absmag(self, nanomaggies, ivar_nanomaggies, redshift, dmod,
                         photsys, zmodelwave, zmodelflux, synth_absmag,
                         synth_maggies_rest, snrmin=2., filters_obs=None,
                         filters_out=None, bands_to_fit=None):
        """Compute K-corrected rest-frame photometry.

        Parameters
        ----------
        nanomaggies : :class:`numpy.ndarray`
            Input photometric fluxes in the observed-frame bandpasses, in
            nanomaggies.
        ivar_nanomaggies : :class:`numpy.ndarray`
            Inverse variance photometry corresponding to ``nanomaggies``.
        redshift : :class:`float`
            Galaxy or QSO redshift.
        dmod : :class:`float`
            Distance modulus corresponding to ``redshift``.
        photsys : :class:`str`
            Photometric system (e.g. ``'N'`` or ``'S'``) selecting the
            appropriate observed-frame filter set.
        zmodelwave : :class:`numpy.ndarray`
            Observed-frame (redshifted) model wavelength array in Angstroms.
        zmodelflux : :class:`numpy.ndarray`
            Observed-frame (redshifted) model spectrum in erg/s/cm2/A.
        synth_absmag : :class:`numpy.ndarray`
            Absolute magnitudes synthesized from the model SED.
        synth_maggies_rest : :class:`numpy.ndarray`
            Synthesized rest-frame photometry in maggies.
        snrmin : :class:`float`, optional
            Minimum S/N in an observed bandpass for it to contribute to the
            K-correction. Default is 2.
        filters_obs : :class:`speclite.filters.FilterSequence` or None, optional
            Observed-frame filter set. Defaults to ``self.filters[photsys]``.
        filters_out : :class:`speclite.filters.FilterSequence` or None, optional
            Rest-frame output filter set. Defaults to ``self.filters_out``.
        bands_to_fit : :class:`numpy.ndarray` or None, optional
            Boolean or integer mask selecting which photometric bands are used
            in the fit and can be used for the K-corrections. Defaults to
            ``self.bands_to_fit``.

        Returns
        -------
        kcorr : :class:`numpy.ndarray`
            K-corrections for each bandpass in ``absmag_filters``.
        absmag : :class:`numpy.ndarray`
            Band-shifted absolute magnitudes for each bandpass in
            ``absmag_filters``.
        ivarabsmag : :class:`numpy.ndarray`
            Inverse variance corresponding to ``absmag``; zero when derived
            from synthesized photometry.
        synth_maggies_obs : :class:`numpy.ndarray`
            Synthesized observed-frame photometry in maggies.
        obsband : :class:`numpy.ndarray`
            Index (into ``filters_obs``) of the observed-frame bandpass used to
            derive each value of ``absmag``, or -1 if it was synthesized.

        Notes
        -----
        The K-correction uses the observed-frame bandpass whose rest-frame
        effective wavelength most closely matches the desired band-shifted
        absolute-magnitude band (and which meets the ``snrmin`` threshold),
        minimizing the K-correction. When no qualifying bandpass is available,
        ``ivarabsmag`` is set to zero, ``absmag`` falls back to
        ``synth_absmag``, ``obsband`` is -1, and ``kcorr`` is relative to the
        bandpass which is nearest in wavelength.

        """
        if filters_obs is None:
            filters_obs = self.filters[photsys]
        if filters_out is None:
            filters_out = self.filters_out
        if bands_to_fit is None:
            bands_to_fit = self.bands_to_fit

        nabs = len(filters_out)
        if redshift <= 0.:
            log.warning('Input redshift not defined, zero, or negative!')
            kcorr = np.zeros(nabs, dtype='f8')
            absmag = np.zeros(nabs, dtype='f8')
            ivarabsmag = np.zeros(nabs, dtype='f8')
            synth_maggies_obs = np.zeros(len(nanomaggies))
            obsband = np.full(nabs, -1, dtype=np.int16)
            return kcorr, absmag, ivarabsmag, synth_maggies_obs, obsband

        maggies = nanomaggies * 1e-9
        ivarmaggies = (ivar_nanomaggies / 1e-9**2) * bands_to_fit

        # Input bandpasses, observed frame; maggies and synth_maggies_obs
        # should be very close.
        lambda_obs = filters_obs.effective_wavelengths.value
        lambda_out = filters_out.effective_wavelengths.value

        # Synthesize observed-frame photometry (should be close to maggies).
        synth_maggies_obs = self.get_ab_maggies_unchecked(
            filters_obs, zmodelflux / FLUXNORM, zmodelwave)

        # K-correct from the nearest "good" bandpass (to minimizes the K-correction)
        oband = np.empty(nabs, dtype=np.int16)
        for jj in range(nabs):
            lambdadist = np.abs(lambda_obs / (1. + redshift) - lambda_out[jj])
            oband[jj] = np.argmin(lambdadist + (maggies * np.sqrt(ivarmaggies) < snrmin) * 1e10)

        with np.errstate(divide='ignore', invalid='ignore'):
            kcorr = + 2.5 * np.log10(synth_maggies_rest / synth_maggies_obs[oband])

        # m_R = M_Q + DM(z) + K_QR(z) or
        # M_Q = m_R - DM(z) - K_QR(z)
        absmag = np.copy(synth_absmag)
        ivarabsmag = np.zeros_like(absmag)

        # if we use synthesized photometry then ivarabsmag is zero
        # (which should never happen?)
        I = (maggies[oband] * np.sqrt(ivarmaggies[oband]) > snrmin)
        if np.any(I):
            C = 0.8483036976765437 # (0.4 * np.log(10.))**2
            absmag[I] = -2.5 * np.log10(maggies[oband[I]]) - dmod - kcorr[I]
            ivarabsmag[I] = maggies[oband[I]]**2 * ivarmaggies[oband[I]] * C

        obsband = np.where(I, oband, -1).astype(np.int16)

        return kcorr, absmag, ivarabsmag, synth_maggies_obs, obsband


    @staticmethod
    def get_ab_maggies_pre(filters, wave):
        """Precompute filter-interpolation data for :meth:`get_ab_maggies_unchecked`.

        Parameters
        ----------
        filters : :class:`speclite.filters.FilterSequence`
            Filter sequence whose response functions lie strictly within
            ``wave``.
        wave : :class:`numpy.ndarray`
            Wavelength array in Angstroms.

        Returns
        -------
        pre : :class:`tuple`
            Tuple of ``(lo, hi, resp, idenom)`` per filter, where ``lo`` and
            ``hi`` are the slice indices into ``wave``, ``resp`` is the
            interpolated response times wavelength, and ``idenom`` is the
            reciprocal of the AB-reference normalization integral.

        """
        # AB reference spctrum in erg/s/cm2/Hz times the speed of light in A/s
        # and converted to erg/s/cm2/A.
        abflam = 3.631e-20 * C_LIGHT * 1e13 / wave**2

        pre = []
        for ifilt, filt in enumerate(filters):
            if wave[0] > filt.wavelength[0] or filt.wavelength[-1] > wave[-1]:
                #print(filt.name, wave[0], wave[-1], filt.wavelength[0], filt.wavelength[-1])
                raise RuntimeError('Filter boundaries exceed wavelength array')

            # NB: if we assume that no padding is needed, wave extends
            # strictly past filt_wavelength, so this is safe
            lo = np.searchsorted(wave, filt.wavelength[ 0], 'right')
            hi = np.searchsorted(wave, filt.wavelength[-1], 'left') + 1
            resp = np.interp(wave[lo:hi], filt.wavelength, filt.response, left=0., right=0.) * wave[lo:hi]
            idenom = 1. / trapz(resp * abflam[lo:hi], x=wave[lo:hi])

            pre.append((lo, hi, resp, idenom))

        return tuple(pre)


    @staticmethod
    def get_ab_maggies_unchecked(filters, flux, wave, pre=None):
        """Synthesize AB maggies without speclite's padding or interpolation.

        Assumes all filter response functions lie strictly within ``wave``.
        Use :meth:`get_ab_maggies` when wavelength coverage may be
        insufficient.

        Parameters
        ----------
        filters : :class:`speclite.filters.FilterSequence`
            Filter sequence.
        flux : :class:`numpy.ndarray`
            Spectrum in erg/s/cm2/A.
        wave : :class:`numpy.ndarray`
            Wavelength array in Angstroms.
        pre : :class:`tuple` or None, optional
            Precomputed interpolation data from :meth:`get_ab_maggies_pre`;
            computed on the fly if ``None``.

        Returns
        -------
        maggies : :class:`numpy.ndarray`
            Synthesized flux in maggies, one value per filter.

        """
        if pre == None:
            pre = Photometry.get_ab_maggies_pre(filters, wave)

        maggies = np.empty(len(pre))

        for ifilt, filtpre in enumerate(pre):
            lo, hi, resp, idenom = filtpre
            numer = trapz(resp * flux[lo:hi], x=wave[lo:hi])
            maggies[ifilt] = numer * idenom

        return maggies


    @staticmethod
    def get_ab_maggies(filters, flux, wave):
        """Synthesize AB maggies, padding the spectrum when wavelength coverage is insufficient.

        Parameters
        ----------
        filters : :class:`speclite.filters.FilterSequence`
            Filter sequence.
        flux : :class:`numpy.ndarray`
            Spectrum (or array of spectra) in erg/s/cm2/A.
        wave : :class:`numpy.ndarray`
            Wavelength array in Angstroms.

        Returns
        -------
        maggies : :class:`numpy.ndarray`
            Synthesized flux in maggies, shape ``(nfilters,)`` or
            ``(nspectra, nfilters)``.

        """
        try:
            if flux.ndim > 1:
                nflux = flux.shape[0]
                maggies = np.empty((nflux, len(filters)))
                for ii in range(nflux):
                    maggies[ii, :] = Photometry.get_ab_maggies_unchecked(filters, flux[ii, :], wave)
            else:
                maggies = Photometry.get_ab_maggies_unchecked(filters, flux, wave)
        except:
            # pad in case of an object at very high redshift (z > 5.5)
            log.debug('Padding input spectrum due to insufficient wavelength coverage to synthesize photometry.')
            padflux, padwave = filters.pad_spectrum(flux, wave, axis=0, method='edge')

            if flux.ndim > 1:
                nflux = padflux.shape[0]
                maggies = np.empty((nflux, len(filters)))

                for ii in range(nflux):
                    maggies[ii, :] = Photometry.get_ab_maggies_unchecked(filters, padflux[ii, :], padwave)
            else:
                maggies = Photometry.get_ab_maggies_unchecked(filters, padflux, padwave)

        return maggies


    @staticmethod
    def to_nanomaggies(maggies):
        """Convert maggies to nanomaggies (multiply by 1e9)."""
        return maggies * 1e9


    @staticmethod
    def get_photflam(maggies, lambda_eff):
        """Convert maggies to erg/s/cm2/A at the given effective wavelength."""
        factor = 10.**(-0.4 * 48.6) * C_LIGHT * 1e13 / lambda_eff**2 # [maggies-->erg/s/cm2/A]
        return maggies * factor


    @staticmethod
    def parse_photometry(bands, maggies, lambda_eff, ivarmaggies=None,
                         nanomaggies=True, nsigma=2., min_uncertainty=None,
                         get_abmag=False):
        """Parse (nano)maggies into a photometric table with flux-density and magnitude columns.

        Parameters
        ----------
        bands : :class:`numpy.ndarray` of str
            Photometric band names.
        maggies : :class:`numpy.ndarray`
            Photometric fluxes; interpreted as nanomaggies when
            ``nanomaggies=True``.
        lambda_eff : :class:`numpy.ndarray`
            Effective wavelengths of each band in Angstroms.
        ivarmaggies : :class:`numpy.ndarray` or None, optional
            Inverse variance; zeros assumed if ``None``.
        nanomaggies : :class:`bool`, optional
            If ``True``, treat ``maggies`` as nanomaggies. Default is
            ``True``.
        nsigma : :class:`float`, optional
            S/N threshold for computing magnitude upper limits. Default is 2.
        min_uncertainty : :class:`numpy.ndarray` or None, optional
            Minimum magnitude uncertainty per band, added in quadrature to
            ``ivarmaggies`` before computing ``flam_ivar``.
        get_abmag : :class:`bool`, optional
            If ``True``, also compute AB-magnitude columns needed by
            ``fastqa``. Default is ``False``.

        Returns
        -------
        phot : :class:`astropy.table.Table`
            Table with columns ``band``, ``lambda_eff``, ``nanomaggies``,
            ``nanomaggies_ivar``, ``flam``, and ``flam_ivar``. When
            ``get_abmag=True``, also includes ``abmag``, ``abmag_ivar``,
            ``abmag_brighterr``, ``abmag_fainterr``, and ``abmag_limit``.

        """
        if ivarmaggies is None:
            ivarmaggies = np.zeros_like(maggies)

        # Gaia-only targets can sometimes have grz=-99.
        if np.any(ivarmaggies < 0.) or np.any(maggies == -99.):
            errmsg = 'All ivarmaggies must be zero or positive!'
            log.critical(errmsg)
            raise ValueError(errmsg)

        if nanomaggies:
            nanofactor = 1e-9 # [nanomaggies-->maggies]
            nmg = maggies
            nmg_ivar = ivarmaggies.copy()
        else:
            nanofactor = 1.
            nmg = maggies * 1e9
            nmg_ivar = ivarmaggies * 1e-18

        if get_abmag:
            # compute columns used only by fastqa
            abmag           = np.zeros_like(maggies)
            abmag_limit     = np.zeros_like(maggies)
            abmag_brighterr = np.zeros_like(maggies)
            abmag_fainterr  = np.zeros_like(maggies)
            abmag_ivar      = np.zeros_like(maggies)

            # deal with measurements
            good = (maggies > 0.)
            abmag[good] = -2.5 * np.log10(nanofactor * maggies[good])

            # deal with upper limits
            snr = maggies * np.sqrt(ivarmaggies)
            upper = ((ivarmaggies > 0.) & (snr <= nsigma))
            abmag_limit[upper] = - 2.5 * np.log10(nanofactor * nsigma / np.sqrt(ivarmaggies[upper]))

            # significant detections
            C = 0.4 * np.log(10.)
            good = (snr > nsigma)
            maggies_good = maggies[good]
            ivarmaggies_good = ivarmaggies[good]
            errmaggies = 1. / np.sqrt(ivarmaggies_good)
            abmag_brighterr[good] = errmaggies / (C * (maggies_good + errmaggies)) # bright end (flux upper limit)
            abmag_fainterr[good]  = errmaggies / (C * (maggies_good - errmaggies)) # faint end (flux lower limit)
            abmag_ivar[good]      = ivarmaggies_good * (C * maggies_good)**2

        # Add a minimum uncertainty in quadrature **but only for flam**, which
        # is used in the fitting.
        if min_uncertainty is not None:
            log.debug('Propagating minimum photometric uncertainties (mag): [{}]'.format(
                ' '.join(min_uncertainty.astype(str))))
            good = ((maggies != 0.) & (ivarmaggies > 0.))
            maggies_good = maggies[good]
            factor = 2.5 / np.log(10.)
            magerr = factor / (np.sqrt(ivarmaggies[good]) * maggies_good)
            magerr2 = magerr**2 + min_uncertainty[good]**2
            ivarmaggies[good] = factor**2 / (maggies_good**2 * magerr2)

        factor = nanofactor * 10**(-0.4 * 48.6) * C_LIGHT * 1e13 / lambda_eff**2 # [maggies-->erg/s/cm2/A]

        ngal = 1 if maggies.ndim == 1 else maggies.shape[1]
        if ngal > 1:
            factor = factor[:, None] # broadcast for the models
        flam = maggies * factor
        flam_ivar = ivarmaggies / factor**2

        data = {
            'band':             bands,
            'lambda_eff':       lambda_eff,
            'nanomaggies':      nmg,
            'nanomaggies_ivar': nmg_ivar,
            'flam':             flam,
            'flam_ivar':        flam_ivar,
        }
        dtypes = [
            bands.dtype,
            'f4',
            'f4',
            'f4',
            'f8', # flam
            'f8', # flam_ivar
        ]

        if get_abmag:
            # add columns used only by fastqa
            data_qa = {
                'abmag':            abmag,
                'abmag_ivar':       abmag_ivar,
                'abmag_brighterr':  abmag_brighterr,
                'abmag_fainterr':   abmag_fainterr,
                'abmag_limit':      abmag_limit,
            }
            data |= data_qa

            dtypes_qa = [
                'f4',
                'f4',
                'f4',
                'f4',
                'f4',
            ]
            dtypes.extend(dtypes_qa)

        phot = Table(data=data, dtype=dtypes)

        return phot


    @staticmethod
    def get_dn4000(wave, flam, flam_ivar=None, redshift=None, rest=True, uniqueid=''):
        """Compute the Dn(4000) spectral break index and its inverse variance.

        Parameters
        ----------
        wave : :class:`numpy.ndarray`
            Wavelength array in Angstroms.
        flam : :class:`numpy.ndarray`
            Flux density in erg/s/cm2/A.
        flam_ivar : :class:`numpy.ndarray` or None, optional
            Inverse variance of ``flam``; uniform weights assumed if ``None``.
        redshift : :class:`float` or None, optional
            Object redshift; required when ``rest=False``.
        rest : :class:`bool`, optional
            If ``True``, ``wave`` is already in the rest frame. Default is
            ``True``.

        Returns
        -------
        dn4000 : :class:`float`
            Dn(4000) index (0 if coverage is insufficient or computation
            fails).
        dn4000_ivar : :class:`float`
            Inverse variance of ``dn4000``; 0 when ``flam_ivar`` is
            ``None``.

        Notes
        -----
        Uses the narrow-band definition of Balogh et al. (1999): the ratio
        of mean flux density in 4000–4100 Å to that in 3850–3950 Å (rest
        frame), following eq. 11 of Bruzual (1983). Returns zeros when
        wavelength coverage is insufficient or integration fails.

        ``wave`` does not have to be sorted (e.g., the concatenated camera
        spectra); pixels at the same wavelength are combined with
        inverse-variance weights.

        """
        dn4000, dn4000_ivar = 0., 0.

        if rest is False or redshift is not None:
            restwave = wave / (1. + redshift) # [Angstrom]
            flam2fnu = (1. + redshift) * restwave**2 / (C_LIGHT * 1e5) # [erg/s/cm2/A-->erg/s/cm2/Hz, rest]
        else:
            restwave = wave
            flam2fnu =  restwave**2 / (C_LIGHT * 1e5) # [erg/s/cm2/A-->erg/s/cm2/Hz, rest]

        # Require a 2-Angstrom pad around the break definition.
        wpad = 2.
        if np.min(restwave) > (3850.-wpad) or np.max(restwave) < (4100.+wpad):
            log.debug('Too little wavelength coverage to compute Dn(4000).')
            return dn4000, dn4000_ivar

        # trim for speed
        I = (restwave > 3850.-wpad) & (restwave < 4100.+wpad)
        restwave, flam, flam2fnu = restwave[I], flam[I], flam2fnu[I]

        fnu = flam * flam2fnu # [erg/s/cm2/Hz]

        if flam_ivar is not None:
            fnu_ivar = flam_ivar[I] / flam2fnu**2
        else:
            fnu_ivar = np.ones_like(flam) # uniform weights

        dwavemin = 1e-4  # minimum separation of distinct pixels [Angstrom]

        def _integrate(wave, flux, ivar, w1, w2):
            I = ((wave > w1-wpad) & (wave < w2+wpad))
            J = np.logical_and(I, ivar > 0.)
            if np.sum(I) == 0:
                return 0., 0.
            if np.sum(J) / np.sum(I) < 0.9:
                return 0., 0.
            wave = wave[J]
            flux = flux[J]
            ivar = ivar[J]
            # Sort, and combine pixels at the same wavelength (to within
            # round-off), as in the camera overlaps.
            if np.any(np.diff(wave) < dwavemin):
                srt = np.argsort(wave)
                wave, flux, ivar = wave[srt], flux[srt], ivar[srt]
                group = np.hstack((0, np.cumsum(np.diff(wave) > dwavemin)))
                wave = np.bincount(group, weights=wave) / np.bincount(group)
                fluxivar = np.bincount(group, weights=flux*ivar)
                ivar = np.bincount(group, weights=ivar)
                flux = fluxivar / ivar
            # should never have to extrapolate
            f1, f2 = np.interp((w1, w2), wave, flux)
            i1, i2 = np.interp((w1, w2), wave, ivar)
            # insert the boundary wavelengths then integrate
            I = ((wave > w1) & (wave < w2))
            wave = np.hstack((w1, wave[I], w2))
            flux = np.hstack((f1, flux[I], f2))
            ivar = np.hstack((i1, ivar[I], i2))
            index_var = 1. / simpson(ivar, wave)
            index = simpson(flux*ivar, wave) * index_var
            # variance of the weighted mean: 1/sum(ivar), not 1/integral(ivar)
            index_var *= (w2 - w1) / np.sum(I)  # mean pixel width
            return index, index_var

        blufactor = 3950. - 3850.
        redfactor = 4100. - 4000.

        try:
            # yes, blue wavelength go with red integral bounds
            numer, numer_var = _integrate(restwave, fnu, fnu_ivar, 4000., 4100.)
            denom, denom_var = _integrate(restwave, fnu, fnu_ivar, 3850., 3950.)
        except:
            log.warning('Integration failed when computing DN(4000).')
            return dn4000, dn4000_ivar

        if denom == 0. or numer == 0.:
            if uniqueid:
                log.warning(f'Dn(4000) could not be computed [{uniqueid}].')
            return dn4000, dn4000_ivar

        dn4000 = (blufactor / redfactor) * numer / denom
        if flam_ivar is not None:
            dn4000_ivar = (1. / (dn4000**2)) / (denom_var / (denom**2) + numer_var / (numer**2))

        return dn4000, dn4000_ivar


    @staticmethod
    def build_uniform_redshift_grid(zmin, zmax, nz, logspace=True):
        """Build a uniform redshift grid spanning ``[zmin, zmax]``.

        Parameters
        ----------
        zmin : :class:`float`
            Minimum redshift. Must be greater than zero, since downstream
            luminosity-distance normalizations (e.g. in
            ``bin/build-bayesian-photometry``) are singular at z=0.
        zmax : :class:`float`
            Maximum redshift.
        nz : :class:`int`
            Number of grid points.
        logspace : :class:`bool`, optional
            If ``True`` (default), space grid points uniformly in
            log10(1+z) instead of linearly in z.

        Returns
        -------
        zgrid : :class:`numpy.ndarray`
            Redshift grid of length ``nz``.

        """
        if zmin <= 0.:
            errmsg = 'zmin must be > 0 (the 10pc-normalized flux scaling is singular at z=0).'
            log.critical(errmsg)
            raise ValueError(errmsg)

        if logspace:
            zgrid = np.geomspace(1. + zmin, 1. + zmax, nz) - 1.
        else:
            zgrid = np.linspace(zmin, zmax, nz)

        return zgrid


    @staticmethod
    def _edge_transition(filt, side, lo_frac=0.1, hi_frac=0.9):
        """Locate one blue or red transmission edge of a filter response.

        Parameters
        ----------
        filt : :class:`speclite.filters.FilterResponse`
            Single filter response curve.
        side : :class:`str`
            ``'blue'`` for the low-wavelength edge, ``'red'`` for the
            high-wavelength edge.
        lo_frac, hi_frac : :class:`float`, optional
            Fractional-of-peak response thresholds bracketing the edge.
            Defaults are 0.1 and 0.9 (a "10-90%" transition).

        Returns
        -------
        midpoint : :class:`float`
            Wavelength (Angstrom) midway between the ``lo_frac`` and
            ``hi_frac`` crossings.
        width : :class:`float`
            Wavelength span (Angstrom) between those two crossings.

        """
        wave, resp = filt.wavelength, filt.response
        rmax = resp.max()
        if side == 'blue':
            ilo = np.argmax(resp >= lo_frac * rmax)
            ihi = np.argmax(resp >= hi_frac * rmax)
        else:
            ilo = len(resp) - 1 - np.argmax(resp[::-1] >= lo_frac * rmax)
            ihi = len(resp) - 1 - np.argmax(resp[::-1] >= hi_frac * rmax)
        lo, hi = sorted((wave[ilo], wave[ihi]))
        return 0.5 * (lo + hi), abs(hi - lo)


    def line_crossing_redshifts(self, zmin, zmax, lines=None, bands=None,
                                lo_frac=0.1, hi_frac=0.9):
        """Redshifts where prominent emission lines cross a bandpass edge.

        For every photometric system in :attr:`filters` and every
        requested band, finds the redshift at which each rest-frame line
        in ``lines`` falls on the blue or red transmission edge of that
        bandpass (the midpoint between the wavelengths where the
        response first/last rises above ``lo_frac`` and ``hi_frac`` of
        its peak; see :meth:`_edge_transition`). These are the redshifts
        at which synthesized broadband colors change most rapidly with
        z, since a strong, narrow emission line is sweeping in or out of
        a filter -- exactly where a pre-computed redshift grid used for
        linear interpolation needs the most resolution (see
        :meth:`build_adaptive_redshift_grid`).

        Parameters
        ----------
        zmin, zmax : :class:`float`
            Redshift range of interest; crossings outside this range are
            discarded.
        lines : :class:`dict` or None, optional
            Mapping of line name to rest-frame vacuum wavelength in
            Angstroms. Defaults to :data:`DEFAULT_ZGRID_LINES` (Lyman-alpha,
            [OII], H-beta, [OIII] 5007, H-alpha).
        bands : iterable of :class:`str` or None, optional
            Bandpasses to consider (matched against :attr:`bands`).
            Defaults to all bands in :attr:`bands`.
        lo_frac, hi_frac : :class:`float`, optional
            Passed to :meth:`_edge_transition`.

        Returns
        -------
        crossings : :class:`list` of (float, float)
            ``(z_cross, dz_width)`` pairs, one per (line, band edge,
            photsys) combination that falls inside ``[zmin, zmax]``.
            ``dz_width`` is the edge's transition width converted from
            wavelength to redshift via the line's rest wavelength, i.e.
            the characteristic width, in z, of the color feature caused
            by that crossing.

        """
        if lines is None:
            lines = DEFAULT_ZGRID_LINES
        if bands is None:
            bands = list(self.bands)

        crossings = []
        for filts in self.filters.values():
            for band, filt in zip(self.bands, filts):
                if band not in bands:
                    continue
                for side in ('blue', 'red'):
                    mid, width = self._edge_transition(filt, side, lo_frac, hi_frac)
                    for lam in lines.values():
                        z_cross = mid / lam - 1.
                        if zmin <= z_cross <= zmax:
                            crossings.append((z_cross, width / lam))

        return crossings


    def build_adaptive_redshift_grid(self, zmin, zmax, nz, lines=None, bands=None,
                                     nbase_weight=40., npts_local=3.,
                                     lo_frac=0.1, hi_frac=0.9, nsample=200_000):
        """Emission-line-aware redshift grid with a fixed point budget.

        Builds an ``nz``-point grid concentrated at the redshifts found
        by :meth:`line_crossing_redshifts`, rather than spread uniformly,
        so that a fixed, modest grid size (e.g. ``nz=100``) still
        resolves the rapid broadband-color changes caused by strong
        emission lines sweeping across bandpass edges -- the dominant
        source of linear-interpolation error in a pre-computed grid of
        synthesized photometry (see ``bin/build-bayesian-photometry``).

        The construction defines a target point-density function in
        linear redshift: a flat baseline term (``nbase_weight``, spread
        uniformly over ``[zmin, zmax]``, covering slowly-varying trends
        like dust reddening and the 4000-A break) plus one Gaussian bump
        per line crossing, centered at that crossing's redshift, with
        width set by the bandpass edge's own transition width (converted
        from wavelength to redshift via the line's rest wavelength) and
        amplitude normalized so each crossing contributes roughly
        ``npts_local`` points to the final grid regardless of whether its
        edge is sharp or gradual. The cumulative density is then inverted
        to place exactly ``nz`` points -- overlapping crossings (e.g. the
        same line/band edge in the ``N``/``S`` photometric systems)
        simply add in density space, so no explicit window-merging is
        needed.

        Parameters
        ----------
        zmin, zmax : :class:`float`
            Redshift range of the grid.
        nz : :class:`int`
            Total number of grid points (the full point budget).
        lines, bands, lo_frac, hi_frac
            Passed to :meth:`line_crossing_redshifts`.
        nbase_weight : :class:`float`, optional
            Relative weight of the flat baseline term, in the same units
            as ``npts_local`` (i.e., an equivalent point count spread
            uniformly over ``[zmin, zmax]``). Default is 40.
        npts_local : :class:`float`, optional
            Relative weight (equivalent point count) contributed by each
            individual line crossing. Default is 3.
        nsample : :class:`int`, optional
            Number of samples used to evaluate/integrate the density
            function before inverting its cumulative distribution.
            Default is 200,000.

        Returns
        -------
        zgrid : :class:`numpy.ndarray`
            Redshift grid of length ``nz``, sorted ascending.

        Notes
        -----
        Unlike :meth:`build_uniform_redshift_grid`, this grid is built
        directly in linear z (not log10(1+z)): the line crossings
        themselves already cluster at low-to-intermediate z for the
        rest-frame lines and optical bandpasses used here, which
        concentrates the resulting grid there without a log transform,
        and building the underlying density/CDF in log-space was found
        empirically to starve resolution near ``zmax``.

        """
        if zmin <= 0.:
            errmsg = 'zmin must be > 0 (the 10pc-normalized flux scaling is singular at z=0).'
            log.critical(errmsg)
            raise ValueError(errmsg)

        crossings = self.line_crossing_redshifts(
            zmin, zmax, lines=lines, bands=bands, lo_frac=lo_frac, hi_frac=hi_frac)

        z = np.linspace(zmin, zmax, nsample)
        rho = np.full_like(z, nbase_weight / (zmax - zmin))
        for z_cross, dz_width in crossings:
            sigma = max(dz_width, (zmax - zmin) / nsample * 3.)
            amp = npts_local / (np.sqrt(2. * np.pi) * sigma)
            rho += amp * np.exp(-0.5 * ((z - z_cross) / sigma)**2)

        cdf = np.concatenate([[0.], np.cumsum(0.5 * (rho[1:] + rho[:-1]) * np.diff(z))])
        targets = np.linspace(0., cdf[-1], nz)
        zgrid = np.interp(targets, cdf, z)

        return zgrid


    def build_redshift_grid(self, zmin, zmax, nz, logspace=True, adaptive=False, **kwargs):
        """Build the fixed redshift grid used for pre-computed model photometry.

        Thin dispatcher between :meth:`build_uniform_redshift_grid` and
        :meth:`build_adaptive_redshift_grid`.

        Parameters
        ----------
        zmin, zmax : :class:`float`
            Redshift range.
        nz : :class:`int`
            Number of grid points.
        logspace : :class:`bool`, optional
            Passed to :meth:`build_uniform_redshift_grid` when
            ``adaptive=False``. Ignored when ``adaptive=True`` (see that
            method's Notes).
        adaptive : :class:`bool`, optional
            If ``True``, build an emission-line-aware grid via
            :meth:`build_adaptive_redshift_grid` instead of a uniform
            one. Default is ``False``.
        **kwargs
            Extra keywords forwarded to
            :meth:`build_adaptive_redshift_grid` (``lines``, ``bands``,
            ``nbase_weight``, ``npts_local``, ``lo_frac``, ``hi_frac``);
            ignored when ``adaptive=False``.

        Returns
        -------
        zgrid : :class:`numpy.ndarray`
            Redshift grid of length ``nz``.

        """
        if adaptive:
            return self.build_adaptive_redshift_grid(zmin, zmax, nz, **kwargs)
        return self.build_uniform_redshift_grid(zmin, zmax, nz, logspace=logspace)


def tractorphot_datamodel(from_file=False, datarelease='dr9'):
    """Return a zero-filled table matching the Tractor catalog data model.

    Parameters
    ----------
    from_file : :class:`bool`, optional
        If ``True``, read the data model from an actual Tractor catalog on
        disk. Default is ``False``.
    datarelease : :class:`str`, optional
        Legacy Surveys data release; ``'dr9'``, ``'dr10'``, and ``'dr11'`` are
        supported. Default is ``'dr9'``.

    Returns
    -------
    datamodel : :class:`astropy.table.Table`
        Single-row table with the Tractor catalog column names and dtypes,
        all values set to zero.

    """
    if from_file:
        from desispec.io.meta import get_desi_root_readonly
        desi_root = get_desi_root_readonly()

        datamodel_file = f'{desi_root}/external/legacysurvey/{datarelease}/south/tractor/000/tractor-0001m002.fits'
        datamodel = Table(fitsio.read(datamodel_file, rows=0, upper=True))
        for col in datamodel.colnames:
            datamodel[col] = np.zeros(datamodel[col].shape, dtype=datamodel[col].dtype)

        #for col in datamodel.colnames:
        #   print("('{}', {}, '{}'),".format(col, datamodel[col].shape, datamodel[col].dtype))
    else:
        if datarelease.lower() == 'dr9':
            COLS = [
                ('RELEASE', (1,), '>i2'),
                ('BRICKID', (1,), '>i4'),
                ('BRICKNAME', (1,), '<U8'),
                ('OBJID', (1,), '>i4'),
                ('BRICK_PRIMARY', (1,), 'bool'),
                ('MASKBITS', (1,), '>i2'),
                ('FITBITS', (1,), '>i2'),
                ('TYPE', (1,), '<U3'),
                ('RA', (1,), '>f8'),
                ('DEC', (1,), '>f8'),
                ('RA_IVAR', (1,), '>f4'),
                ('DEC_IVAR', (1,), '>f4'),
                ('BX', (1,), '>f4'),
                ('BY', (1,), '>f4'),
                ('DCHISQ', (1, 5), '>f4'),
                ('EBV', (1,), '>f4'),
                ('MJD_MIN', (1,), '>f8'),
                ('MJD_MAX', (1,), '>f8'),
                ('REF_CAT', (1,), '<U2'),
                ('REF_ID', (1,), '>i8'),
                ('PMRA', (1,), '>f4'),
                ('PMDEC', (1,), '>f4'),
                ('PARALLAX', (1,), '>f4'),
                ('PMRA_IVAR', (1,), '>f4'),
                ('PMDEC_IVAR', (1,), '>f4'),
                ('PARALLAX_IVAR', (1,), '>f4'),
                ('REF_EPOCH', (1,), '>f4'),
                ('GAIA_PHOT_G_MEAN_MAG', (1,), '>f4'),
                ('GAIA_PHOT_G_MEAN_FLUX_OVER_ERROR', (1,), '>f4'),
                ('GAIA_PHOT_G_N_OBS', (1,), '>i2'),
                ('GAIA_PHOT_BP_MEAN_MAG', (1,), '>f4'),
                ('GAIA_PHOT_BP_MEAN_FLUX_OVER_ERROR', (1,), '>f4'),
                ('GAIA_PHOT_BP_N_OBS', (1,), '>i2'),
                ('GAIA_PHOT_RP_MEAN_MAG', (1,), '>f4'),
                ('GAIA_PHOT_RP_MEAN_FLUX_OVER_ERROR', (1,), '>f4'),
                ('GAIA_PHOT_RP_N_OBS', (1,), '>i2'),
                ('GAIA_PHOT_VARIABLE_FLAG', (1,), 'bool'),
                ('GAIA_ASTROMETRIC_EXCESS_NOISE', (1,), '>f4'),
                ('GAIA_ASTROMETRIC_EXCESS_NOISE_SIG', (1,), '>f4'),
                ('GAIA_ASTROMETRIC_N_OBS_AL', (1,), '>i2'),
                ('GAIA_ASTROMETRIC_N_GOOD_OBS_AL', (1,), '>i2'),
                ('GAIA_ASTROMETRIC_WEIGHT_AL', (1,), '>f4'),
                ('GAIA_DUPLICATED_SOURCE', (1,), 'bool'),
                ('GAIA_A_G_VAL', (1,), '>f4'),
                ('GAIA_E_BP_MIN_RP_VAL', (1,), '>f4'),
                ('GAIA_PHOT_BP_RP_EXCESS_FACTOR', (1,), '>f4'),
                ('GAIA_ASTROMETRIC_SIGMA5D_MAX', (1,), '>f4'),
                ('GAIA_ASTROMETRIC_PARAMS_SOLVED', (1,), 'uint8'),
                ('FLUX_G', (1,), '>f4'),
                ('FLUX_R', (1,), '>f4'),
                ('FLUX_Z', (1,), '>f4'),
                ('FLUX_W1', (1,), '>f4'),
                ('FLUX_W2', (1,), '>f4'),
                ('FLUX_W3', (1,), '>f4'),
                ('FLUX_W4', (1,), '>f4'),
                ('FLUX_IVAR_G', (1,), '>f4'),
                ('FLUX_IVAR_R', (1,), '>f4'),
                ('FLUX_IVAR_Z', (1,), '>f4'),
                ('FLUX_IVAR_W1', (1,), '>f4'),
                ('FLUX_IVAR_W2', (1,), '>f4'),
                ('FLUX_IVAR_W3', (1,), '>f4'),
                ('FLUX_IVAR_W4', (1,), '>f4'),
                ('FIBERFLUX_G', (1,), '>f4'),
                ('FIBERFLUX_R', (1,), '>f4'),
                ('FIBERFLUX_Z', (1,), '>f4'),
                ('FIBERTOTFLUX_G', (1,), '>f4'),
                ('FIBERTOTFLUX_R', (1,), '>f4'),
                ('FIBERTOTFLUX_Z', (1,), '>f4'),
                ('APFLUX_G', (1, 8), '>f4'),
                ('APFLUX_R', (1, 8), '>f4'),
                ('APFLUX_Z', (1, 8), '>f4'),
                ('APFLUX_RESID_G', (1, 8), '>f4'),
                ('APFLUX_RESID_R', (1, 8), '>f4'),
                ('APFLUX_RESID_Z', (1, 8), '>f4'),
                ('APFLUX_BLOBRESID_G', (1, 8), '>f4'),
                ('APFLUX_BLOBRESID_R', (1, 8), '>f4'),
                ('APFLUX_BLOBRESID_Z', (1, 8), '>f4'),
                ('APFLUX_IVAR_G', (1, 8), '>f4'),
                ('APFLUX_IVAR_R', (1, 8), '>f4'),
                ('APFLUX_IVAR_Z', (1, 8), '>f4'),
                ('APFLUX_MASKED_G', (1, 8), '>f4'),
                ('APFLUX_MASKED_R', (1, 8), '>f4'),
                ('APFLUX_MASKED_Z', (1, 8), '>f4'),
                ('APFLUX_W1', (1, 5), '>f4'),
                ('APFLUX_W2', (1, 5), '>f4'),
                ('APFLUX_W3', (1, 5), '>f4'),
                ('APFLUX_W4', (1, 5), '>f4'),
                ('APFLUX_RESID_W1', (1, 5), '>f4'),
                ('APFLUX_RESID_W2', (1, 5), '>f4'),
                ('APFLUX_RESID_W3', (1, 5), '>f4'),
                ('APFLUX_RESID_W4', (1, 5), '>f4'),
                ('APFLUX_IVAR_W1', (1, 5), '>f4'),
                ('APFLUX_IVAR_W2', (1, 5), '>f4'),
                ('APFLUX_IVAR_W3', (1, 5), '>f4'),
                ('APFLUX_IVAR_W4', (1, 5), '>f4'),
                ('MW_TRANSMISSION_G', (1,), '>f4'),
                ('MW_TRANSMISSION_R', (1,), '>f4'),
                ('MW_TRANSMISSION_Z', (1,), '>f4'),
                ('MW_TRANSMISSION_W1', (1,), '>f4'),
                ('MW_TRANSMISSION_W2', (1,), '>f4'),
                ('MW_TRANSMISSION_W3', (1,), '>f4'),
                ('MW_TRANSMISSION_W4', (1,), '>f4'),
                ('NOBS_G', (1,), '>i2'),
                ('NOBS_R', (1,), '>i2'),
                ('NOBS_Z', (1,), '>i2'),
                ('NOBS_W1', (1,), '>i2'),
                ('NOBS_W2', (1,), '>i2'),
                ('NOBS_W3', (1,), '>i2'),
                ('NOBS_W4', (1,), '>i2'),
                ('RCHISQ_G', (1,), '>f4'),
                ('RCHISQ_R', (1,), '>f4'),
                ('RCHISQ_Z', (1,), '>f4'),
                ('RCHISQ_W1', (1,), '>f4'),
                ('RCHISQ_W2', (1,), '>f4'),
                ('RCHISQ_W3', (1,), '>f4'),
                ('RCHISQ_W4', (1,), '>f4'),
                ('FRACFLUX_G', (1,), '>f4'),
                ('FRACFLUX_R', (1,), '>f4'),
                ('FRACFLUX_Z', (1,), '>f4'),
                ('FRACFLUX_W1', (1,), '>f4'),
                ('FRACFLUX_W2', (1,), '>f4'),
                ('FRACFLUX_W3', (1,), '>f4'),
                ('FRACFLUX_W4', (1,), '>f4'),
                ('FRACMASKED_G', (1,), '>f4'),
                ('FRACMASKED_R', (1,), '>f4'),
                ('FRACMASKED_Z', (1,), '>f4'),
                ('FRACIN_G', (1,), '>f4'),
                ('FRACIN_R', (1,), '>f4'),
                ('FRACIN_Z', (1,), '>f4'),
                ('ANYMASK_G', (1,), '>i2'),
                ('ANYMASK_R', (1,), '>i2'),
                ('ANYMASK_Z', (1,), '>i2'),
                ('ALLMASK_G', (1,), '>i2'),
                ('ALLMASK_R', (1,), '>i2'),
                ('ALLMASK_Z', (1,), '>i2'),
                ('WISEMASK_W1', (1,), 'uint8'),
                ('WISEMASK_W2', (1,), 'uint8'),
                ('PSFSIZE_G', (1,), '>f4'),
                ('PSFSIZE_R', (1,), '>f4'),
                ('PSFSIZE_Z', (1,), '>f4'),
                ('PSFDEPTH_G', (1,), '>f4'),
                ('PSFDEPTH_R', (1,), '>f4'),
                ('PSFDEPTH_Z', (1,), '>f4'),
                ('GALDEPTH_G', (1,), '>f4'),
                ('GALDEPTH_R', (1,), '>f4'),
                ('GALDEPTH_Z', (1,), '>f4'),
                ('NEA_G', (1,), '>f4'),
                ('NEA_R', (1,), '>f4'),
                ('NEA_Z', (1,), '>f4'),
                ('BLOB_NEA_G', (1,), '>f4'),
                ('BLOB_NEA_R', (1,), '>f4'),
                ('BLOB_NEA_Z', (1,), '>f4'),
                ('PSFDEPTH_W1', (1,), '>f4'),
                ('PSFDEPTH_W2', (1,), '>f4'),
                ('PSFDEPTH_W3', (1,), '>f4'),
                ('PSFDEPTH_W4', (1,), '>f4'),
                ('WISE_COADD_ID', (1,), '<U8'),
                ('WISE_X', (1,), '>f4'),
                ('WISE_Y', (1,), '>f4'),
                ('LC_FLUX_W1', (1, 15), '>f4'),
                ('LC_FLUX_W2', (1, 15), '>f4'),
                ('LC_FLUX_IVAR_W1', (1, 15), '>f4'),
                ('LC_FLUX_IVAR_W2', (1, 15), '>f4'),
                ('LC_NOBS_W1', (1, 15), '>i2'),
                ('LC_NOBS_W2', (1, 15), '>i2'),
                ('LC_FRACFLUX_W1', (1, 15), '>f4'),
                ('LC_FRACFLUX_W2', (1, 15), '>f4'),
                ('LC_RCHISQ_W1', (1, 15), '>f4'),
                ('LC_RCHISQ_W2', (1, 15), '>f4'),
                ('LC_MJD_W1', (1, 15), '>f8'),
                ('LC_MJD_W2', (1, 15), '>f8'),
                ('LC_EPOCH_INDEX_W1', (1, 15), '>i2'),
                ('LC_EPOCH_INDEX_W2', (1, 15), '>i2'),
                ('SERSIC', (1,), '>f4'),
                ('SERSIC_IVAR', (1,), '>f4'),
                ('SHAPE_R', (1,), '>f4'),
                ('SHAPE_R_IVAR', (1,), '>f4'),
                ('SHAPE_E1', (1,), '>f4'),
                ('SHAPE_E1_IVAR', (1,), '>f4'),
                ('SHAPE_E2', (1,), '>f4'),
                ('SHAPE_E2_IVAR', (1,), '>f4'),
                # added columns
                ('LS_ID', (1,), '>i8'),
                ('TARGETID', (1,), '>i8'),
                ]
        elif datarelease.lower() in ('dr10', 'dr11'):
            COLS = [
                ('RELEASE', (1,), '>i2'),
                ('BRICKID', (1,), '>i4'),
                ('BRICKNAME', (1,), '<U8'),
                ('OBJID', (1,), '>i4'),
                ('BRICK_PRIMARY', (1,), 'bool'),
                ('MASKBITS', (1,), '>i2'),
                ('FITBITS', (1,), '>i2'),
                ('TYPE', (1,), '<U3'),
                ('RA', (1,), '>f8'),
                ('DEC', (1,), '>f8'),
                ('RA_IVAR', (1,), '>f4'),
                ('DEC_IVAR', (1,), '>f4'),
                ('BX', (1,), '>f4'),
                ('BY', (1,), '>f4'),
                ('DCHISQ', (1, 5), '>f4'),
                ('EBV', (1,), '>f4'),
                ('MJD_MIN', (1,), '>f8'),
                ('MJD_MAX', (1,), '>f8'),
                ('REF_CAT', (1,), '<U2'),
                ('REF_ID', (1,), '>i8'),
                ('PMRA', (1,), '>f4'),
                ('PMDEC', (1,), '>f4'),
                ('PARALLAX', (1,), '>f4'),
                ('PMRA_IVAR', (1,), '>f4'),
                ('PMDEC_IVAR', (1,), '>f4'),
                ('PARALLAX_IVAR', (1,), '>f4'),
                ('REF_EPOCH', (1,), '>f4'),
                ('GAIA_PHOT_G_MEAN_MAG', (1,), '>f4'),
                ('GAIA_PHOT_G_MEAN_FLUX_OVER_ERROR', (1,), '>f4'),
                ('GAIA_PHOT_G_N_OBS', (1,), '>i2'),
                ('GAIA_PHOT_BP_MEAN_MAG', (1,), '>f4'),
                ('GAIA_PHOT_BP_MEAN_FLUX_OVER_ERROR', (1,), '>f4'),
                ('GAIA_PHOT_BP_N_OBS', (1,), '>i2'),
                ('GAIA_PHOT_RP_MEAN_MAG', (1,), '>f4'),
                ('GAIA_PHOT_RP_MEAN_FLUX_OVER_ERROR', (1,), '>f4'),
                ('GAIA_PHOT_RP_N_OBS', (1,), '>i2'),
                ('GAIA_PHOT_VARIABLE_FLAG', (1,), 'bool'),
                ('GAIA_ASTROMETRIC_EXCESS_NOISE', (1,), '>f4'),
                ('GAIA_ASTROMETRIC_EXCESS_NOISE_SIG', (1,), '>f4'),
                ('GAIA_ASTROMETRIC_N_OBS_AL', (1,), '>i2'),
                ('GAIA_ASTROMETRIC_N_GOOD_OBS_AL', (1,), '>i2'),
                ('GAIA_ASTROMETRIC_WEIGHT_AL', (1,), '>f4'),
                ('GAIA_DUPLICATED_SOURCE', (1,), 'bool'),
                ('GAIA_A_G_VAL', (1,), '>f4'),
                ('GAIA_E_BP_MIN_RP_VAL', (1,), '>f4'),
                ('GAIA_PHOT_BP_RP_EXCESS_FACTOR', (1,), '>f4'),
                ('GAIA_ASTROMETRIC_SIGMA5D_MAX', (1,), '>f4'),
                ('GAIA_ASTROMETRIC_PARAMS_SOLVED', (1,), 'uint8'),
                ('FLUX_G', (1,), '>f4'),
                ('FLUX_R', (1,), '>f4'),
                ('FLUX_I', (1,), '>f4'),
                ('FLUX_Z', (1,), '>f4'),
                ('FLUX_W1', (1,), '>f4'),
                ('FLUX_W2', (1,), '>f4'),
                ('FLUX_W3', (1,), '>f4'),
                ('FLUX_W4', (1,), '>f4'),
                ('FLUX_IVAR_G', (1,), '>f4'),
                ('FLUX_IVAR_R', (1,), '>f4'),
                ('FLUX_IVAR_I', (1,), '>f4'),
                ('FLUX_IVAR_Z', (1,), '>f4'),
                ('FLUX_IVAR_W1', (1,), '>f4'),
                ('FLUX_IVAR_W2', (1,), '>f4'),
                ('FLUX_IVAR_W3', (1,), '>f4'),
                ('FLUX_IVAR_W4', (1,), '>f4'),
                ('FIBERFLUX_G', (1,), '>f4'),
                ('FIBERFLUX_R', (1,), '>f4'),
                ('FIBERFLUX_I', (1,), '>f4'),
                ('FIBERFLUX_Z', (1,), '>f4'),
                ('FIBERTOTFLUX_G', (1,), '>f4'),
                ('FIBERTOTFLUX_R', (1,), '>f4'),
                ('FIBERTOTFLUX_I', (1,), '>f4'),
                ('FIBERTOTFLUX_Z', (1,), '>f4'),
                ('APFLUX_G', (1, 8), '>f4'),
                ('APFLUX_R', (1, 8), '>f4'),
                ('APFLUX_I', (1, 8), '>f4'),
                ('APFLUX_Z', (1, 8), '>f4'),
                ('APFLUX_RESID_G', (1, 8), '>f4'),
                ('APFLUX_RESID_R', (1, 8), '>f4'),
                ('APFLUX_RESID_I', (1, 8), '>f4'),
                ('APFLUX_RESID_Z', (1, 8), '>f4'),
                ('APFLUX_BLOBRESID_G', (1, 8), '>f4'),
                ('APFLUX_BLOBRESID_R', (1, 8), '>f4'),
                ('APFLUX_BLOBRESID_I', (1, 8), '>f4'),
                ('APFLUX_BLOBRESID_Z', (1, 8), '>f4'),
                ('APFLUX_IVAR_G', (1, 8), '>f4'),
                ('APFLUX_IVAR_R', (1, 8), '>f4'),
                ('APFLUX_IVAR_I', (1, 8), '>f4'),
                ('APFLUX_IVAR_Z', (1, 8), '>f4'),
                ('APFLUX_MASKED_G', (1, 8), '>f4'),
                ('APFLUX_MASKED_R', (1, 8), '>f4'),
                ('APFLUX_MASKED_I', (1, 8), '>f4'),
                ('APFLUX_MASKED_Z', (1, 8), '>f4'),
                ('APFLUX_W1', (1, 5), '>f4'),
                ('APFLUX_W2', (1, 5), '>f4'),
                ('APFLUX_W3', (1, 5), '>f4'),
                ('APFLUX_W4', (1, 5), '>f4'),
                ('APFLUX_RESID_W1', (1, 5), '>f4'),
                ('APFLUX_RESID_W2', (1, 5), '>f4'),
                ('APFLUX_RESID_W3', (1, 5), '>f4'),
                ('APFLUX_RESID_W4', (1, 5), '>f4'),
                ('APFLUX_IVAR_W1', (1, 5), '>f4'),
                ('APFLUX_IVAR_W2', (1, 5), '>f4'),
                ('APFLUX_IVAR_W3', (1, 5), '>f4'),
                ('APFLUX_IVAR_W4', (1, 5), '>f4'),
                ('MW_TRANSMISSION_G', (1,), '>f4'),
                ('MW_TRANSMISSION_R', (1,), '>f4'),
                ('MW_TRANSMISSION_I', (1,), '>f4'),
                ('MW_TRANSMISSION_Z', (1,), '>f4'),
                ('MW_TRANSMISSION_W1', (1,), '>f4'),
                ('MW_TRANSMISSION_W2', (1,), '>f4'),
                ('MW_TRANSMISSION_W3', (1,), '>f4'),
                ('MW_TRANSMISSION_W4', (1,), '>f4'),
                ('NOBS_G', (1,), '>i2'),
                ('NOBS_R', (1,), '>i2'),
                ('NOBS_I', (1,), '>i2'),
                ('NOBS_Z', (1,), '>i2'),
                ('NOBS_W1', (1,), '>i2'),
                ('NOBS_W2', (1,), '>i2'),
                ('NOBS_W3', (1,), '>i2'),
                ('NOBS_W4', (1,), '>i2'),
                ('RCHISQ_G', (1,), '>f4'),
                ('RCHISQ_R', (1,), '>f4'),
                ('RCHISQ_I', (1,), '>f4'),
                ('RCHISQ_Z', (1,), '>f4'),
                ('RCHISQ_W1', (1,), '>f4'),
                ('RCHISQ_W2', (1,), '>f4'),
                ('RCHISQ_W3', (1,), '>f4'),
                ('RCHISQ_W4', (1,), '>f4'),
                ('FRACFLUX_G', (1,), '>f4'),
                ('FRACFLUX_R', (1,), '>f4'),
                ('FRACFLUX_I', (1,), '>f4'),
                ('FRACFLUX_Z', (1,), '>f4'),
                ('FRACFLUX_W1', (1,), '>f4'),
                ('FRACFLUX_W2', (1,), '>f4'),
                ('FRACFLUX_W3', (1,), '>f4'),
                ('FRACFLUX_W4', (1,), '>f4'),
                ('FRACMASKED_G', (1,), '>f4'),
                ('FRACMASKED_R', (1,), '>f4'),
                ('FRACMASKED_I', (1,), '>f4'),
                ('FRACMASKED_Z', (1,), '>f4'),
                ('FRACIN_G', (1,), '>f4'),
                ('FRACIN_R', (1,), '>f4'),
                ('FRACIN_I', (1,), '>f4'),
                ('FRACIN_Z', (1,), '>f4'),
                ('NGOOD_G', (1,), '>i2'),
                ('NGOOD_R', (1,), '>i2'),
                ('NGOOD_I', (1,), '>i2'),
                ('NGOOD_Z', (1,), '>i2'),
                ('ANYMASK_G', (1,), '>i2'),
                ('ANYMASK_R', (1,), '>i2'),
                ('ANYMASK_I', (1,), '>i2'),
                ('ANYMASK_Z', (1,), '>i2'),
                ('ALLMASK_G', (1,), '>i2'),
                ('ALLMASK_R', (1,), '>i2'),
                ('ALLMASK_I', (1,), '>i2'),
                ('ALLMASK_Z', (1,), '>i2'),
                ('WISEMASK_W1', (1,), 'uint8'),
                ('WISEMASK_W2', (1,), 'uint8'),
                ('PSFSIZE_G', (1,), '>f4'),
                ('PSFSIZE_R', (1,), '>f4'),
                ('PSFSIZE_I', (1,), '>f4'),
                ('PSFSIZE_Z', (1,), '>f4'),
                ('PSFDEPTH_G', (1,), '>f4'),
                ('PSFDEPTH_R', (1,), '>f4'),
                ('PSFDEPTH_I', (1,), '>f4'),
                ('PSFDEPTH_Z', (1,), '>f4'),
                ('GALDEPTH_G', (1,), '>f4'),
                ('GALDEPTH_R', (1,), '>f4'),
                ('GALDEPTH_I', (1,), '>f4'),
                ('GALDEPTH_Z', (1,), '>f4'),
                ('NEA_G', (1,), '>f4'),
                ('NEA_R', (1,), '>f4'),
                ('NEA_I', (1,), '>f4'),
                ('NEA_Z', (1,), '>f4'),
                ('BLOB_NEA_G', (1,), '>f4'),
                ('BLOB_NEA_R', (1,), '>f4'),
                ('BLOB_NEA_I', (1,), '>f4'),
                ('BLOB_NEA_Z', (1,), '>f4'),
                ('PSFDEPTH_W1', (1,), '>f4'),
                ('PSFDEPTH_W2', (1,), '>f4'),
                ('PSFDEPTH_W3', (1,), '>f4'),
                ('PSFDEPTH_W4', (1,), '>f4'),
                ('WISE_COADD_ID', (1,), '<U8'),
                ('WISE_X', (1,), '>f4'),
                ('WISE_Y', (1,), '>f4'),
                ('LC_FLUX_W1', (1, 17), '>f4'),
                ('LC_FLUX_W2', (1, 17), '>f4'),
                ('LC_FLUX_IVAR_W1', (1, 17), '>f4'),
                ('LC_FLUX_IVAR_W2', (1, 17), '>f4'),
                ('LC_NOBS_W1', (1, 17), '>i2'),
                ('LC_NOBS_W2', (1, 17), '>i2'),
                ('LC_FRACFLUX_W1', (1, 17), '>f4'),
                ('LC_FRACFLUX_W2', (1, 17), '>f4'),
                ('LC_RCHISQ_W1', (1, 17), '>f4'),
                ('LC_RCHISQ_W2', (1, 17), '>f4'),
                ('LC_MJD_W1', (1, 17), '>f8'),
                ('LC_MJD_W2', (1, 17), '>f8'),
                ('LC_EPOCH_INDEX_W1', (1, 17), '>i2'),
                ('LC_EPOCH_INDEX_W2', (1, 17), '>i2'),
                ('SERSIC', (1,), '>f4'),
                ('SERSIC_IVAR', (1,), '>f4'),
                ('SHAPE_R', (1,), '>f4'),
                ('SHAPE_R_IVAR', (1,), '>f4'),
                ('SHAPE_E1', (1,), '>f4'),
                ('SHAPE_E1_IVAR', (1,), '>f4'),
                ('SHAPE_E2', (1,), '>f4'),
                ('SHAPE_E2_IVAR', (1,), '>f4'),
                # added columns
                ('LS_ID', (1,), '>i8'),
                ('TARGETID', (1,), '>i8'),
                ]
        else:
            errmsg = f'Unrecognized data release {datarelease}; only dr9, dr10, and dr11 currently supported.'
            log.critical(errmsg)
            raise IOError(errmsg)

        if datarelease.lower() == 'dr11':
            # Like DR10 but with more epochs of WISE light curves, larger
            # integers, and two new columns. (The northern catalogs do not have
            # any of the i-band columns.)
            newtype = {'MASKBITS': '>i4', 'GAIA_PHOT_G_N_OBS': '>i4',
                       'GAIA_PHOT_BP_N_OBS': '>i4', 'GAIA_PHOT_RP_N_OBS': '>i4'}
            COLS = [(name, (1, 25) if name.startswith('LC_') else shape, newtype.get(name, dtype))
                    for name, shape, dtype in COLS]
            names = [col[0] for col in COLS]
            COLS.insert(names.index('MJD_MAX') + 1, ('NEAREST_NEIGHBOR', (1,), '>f4'))
            COLS.insert(names.index('LS_ID') + 1, ('LS_ID_DR11', (1,), '>i8'))

        datamodel = Table()
        for col in COLS:
            datamodel[col[0]] = np.zeros(shape=col[1], dtype=col[2])

    return datamodel


def _infer_datarelease(legacysurveydir):
    """Supported data release in a path (e.g., ``'dr9'``), or ``None``."""
    match = re.findall(r'(?<![a-zA-Z0-9])dr(?:9|10|11)(?![0-9])', legacysurveydir)
    return match[-1] if match else None


def _copy_tractor(out, rows, tractor, tractorfile):
    """Copy Tractor sources into rows of the output table, by column name.

    The *i*-band columns stay at zero (i.e., no data) if they are not in the
    catalog, as in the north; any other missing column is an error.

    """
    missing = [col for col in out.colnames if col not in tractor.colnames]
    unexpected = [col for col in missing if not col.endswith('_I')]
    if unexpected:
        errmsg = f"Missing column(s) {', '.join(unexpected)} in {tractorfile}."
        log.critical(errmsg)
        raise ValueError(errmsg)

    for col in out.colnames:
        if col not in missing:
            out[col][rows] = tractor[col]


def _has_tractor_ids(cat):
    """Do the identifiers of each target refer to a Tractor source?

    Targets from other surveys (e.g., around M31) have ``PHOTSYS = 'P'`` or
    ``'G'``, and identifiers which are not from Tractor.

    """
    return np.asarray((cat['RELEASE'] > 0) & (cat['BRICKID'] > 0) & (cat['BRICK_OBJID'] > 0) &
                      ((cat['PHOTSYS'] == 'N') | (cat['PHOTSYS'] == 'S')))


def _gather_tractorphot_onebrick(input_cat, legacysurveydir, radius_match, racolumn, deccolumn,
                                 datamodel, restrict_region):
    """Retrieve Tractor photometry for targets sharing a single brick."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from desitarget.geomask import match_to

    assert(np.all(input_cat['BRICKNAME'] == input_cat['BRICKNAME'][0]))
    brick = input_cat['BRICKNAME'][0]

    # match the other targets by position
    has_ids = _has_tractor_ids(input_cat)
    idr9, ipos = np.where(has_ids)[0], np.where(~has_ids)[0]

    out = Table(np.hstack(np.repeat(datamodel, len(np.atleast_1d(input_cat)))))
    out['TARGETID'] = input_cat['TARGETID']

    # DR9 targeting photometry exists
    if len(idr9) > 0:
        assert(np.all(input_cat['PHOTSYS'][idr9] == input_cat['PHOTSYS'][idr9][0]))

        # find the catalog
        region = 'south' if input_cat['PHOTSYS'][idr9][0] == 'S' else 'north'

        #raslice = np.array(['{:06d}'.format(int(ra*1000))[:3] for ra in input_cat['RA']])
        tractorfile = os.path.join(legacysurveydir, region, 'tractor', brick[:3], f'tractor-{brick}.fits')

        if not os.path.isfile(tractorfile):
            errmsg = (f'Tractor catalog {tractorfile} not found; set the correct '
                      f'path via --fphotodir or the $FPHOTO_DIR environment variable.')
            raise FileNotFoundError(errmsg) # logged by the calling driver

        # Some commissioning and SV targets can have brick_primary==False, so don't require it here.
        #<Table length=1>
        #     TARGETID     BRICKNAME BRICKID BRICK_OBJID RELEASE CMX_TARGET DESI_TARGET   SV1_DESI_TARGET   SV2_DESI_TARGET SV3_DESI_TARGET SCND_TARGET
        #      int64          str8    int32     int32     int16    int64       int64           int64             int64           int64         int64
        #----------------- --------- ------- ----------- ------- ---------- ----------- ------------------- --------------- --------------- -----------
        #39628509856927757  0352p315  503252        4109    9010          0           0 2305843009213693952               0               0           0
        #<Table length=1>
        #     TARGETID         TARGET_RA          TARGET_DEC     TILEID SURVEY PROGRAM
        #      int64            float64            float64       int32   str7    str6
        #----------------- ------------------ ------------------ ------ ------ -------
        #39628509856927757 35.333944142134406 31.496490061792002  80611    sv1  bright

        _tractor = read_table(tractorfile, upper=True)
        #I = np.where(_tractor['BRICK_PRIMARY'] * np.isin(_tractor['OBJID'], input_cat['BRICK_OBJID']))[0]
        I = np.where(np.isin(_tractor['OBJID'], input_cat['BRICK_OBJID'][idr9]))[0]

        ## Some secondary programs have BRICKNAME!='' and BRICK_OBJID==0 (i.e.,
        ## not populated). However, there should always be a match here because
        ## we "repair" brick_objid in the main function.
        #if len(I) == 0:
        #    return Table()

        tractor_dr9 = Table(_tractor[I])

        # Sort explicitly in order to ensure order. Several input rows (e.g.,
        # per-exposure spectra) can share one Tractor source, so match on the
        # unique BRICK_OBJID values and broadcast.
        uobjid, inv = np.unique(input_cat['BRICK_OBJID'][idr9], return_inverse=True)
        srt = match_to(tractor_dr9['OBJID'], uobjid)
        tractor_dr9 = tractor_dr9[srt][inv]
        assert(np.all((tractor_dr9['BRICKID'] == input_cat['BRICKID'][idr9])*(tractor_dr9['OBJID'] == input_cat['BRICK_OBJID'][idr9])))

        tractor_dr9['LS_ID'] = np.int64(0) # will be filled in at the end
        tractor_dr9['TARGETID'] = input_cat['TARGETID'][idr9]

        _copy_tractor(out, idr9, tractor_dr9, tractorfile)
        del tractor_dr9

    # use positional matching
    if len(ipos) > 0:
        rad = radius_match * u.arcsec

        # resolve north/south unless restrict region is set
        if restrict_region is not None:
            tractorfile = os.path.join(legacysurveydir, restrict_region, 'tractor', brick[:3], f'tractor-{brick}.fits')
            if not os.path.isfile(tractorfile):
                log.warning(f'No Tractor catalog for brick {brick} in {legacysurveydir}; '
                            f'no photometry for {len(ipos)} object(s).')
                return out
        else:
            tractorfile_north = os.path.join(legacysurveydir, 'north', 'tractor', brick[:3], f'tractor-{brick}.fits')
            tractorfile_south = os.path.join(legacysurveydir, 'south', 'tractor', brick[:3], f'tractor-{brick}.fits')
            if os.path.isfile(tractorfile_north) and not os.path.isfile(tractorfile_south):
                tractorfile = tractorfile_north
            elif not os.path.isfile(tractorfile_north) and os.path.isfile(tractorfile_south):
                tractorfile = tractorfile_south
            elif os.path.isfile(tractorfile_north) and os.path.isfile(tractorfile_south):
                if np.median(input_cat[deccolumn][ipos]) < desitarget_resolve_dec():
                    tractorfile = tractorfile_south
                else:
                    tractorfile = tractorfile_north
            elif not os.path.isfile(tractorfile_north) and not os.path.isfile(tractorfile_south):
                log.warning(f'No Tractor catalog for brick {brick} in {legacysurveydir}; '
                            f'no photometry for {len(ipos)} object(s).')
                return out

        _tractor = read_table(tractorfile, upper=True)
        iprimary = np.where(_tractor['BRICK_PRIMARY'])[0] # only primary targets
        if len(iprimary) == 0:
            log.warning(f'No primary photometric targets on brick {brick}.')
        else:
            _tractor = _tractor[iprimary]
            coord_tractor = SkyCoord(ra=_tractor['RA']*u.deg, dec=_tractor['DEC']*u.deg)
            # Find the nearest source to each target. Some targets can appear
            # twice (with different targetids), so more than one target can
            # match the same source. Example:
            #
            #     TARGETID    SURVEY PROGRAM     TARGET_RA          TARGET_DEC    OBJID BRICKID RELEASE  SKY  GAIADR    RA     DEC   GROUP BRICKNAME
            #      int64       str7    str6       float64            float64      int64  int64   int64  int64 int64  float64 float64 int64    str8
            # --------------- ------ ------- ------------------ ----------------- ----- ------- ------- ----- ------ ------- ------- ----- ---------
            # 234545047666699    sv1   other 150.31145983340912 2.587887211205909    11  345369      53     0      0     0.0     0.0     0  1503p025
            # 243341140688909    sv1   other 150.31145983340912 2.587887211205909    13  345369      55     0      0     0.0     0.0     0  1503p025
            coord_cat = SkyCoord(ra=np.asarray(input_cat[racolumn][ipos])*u.deg,
                                 dec=np.asarray(input_cat[deccolumn][ipos])*u.deg)
            indx_tractor, d2d, _ = coord_cat.match_to_catalog_sky(coord_tractor)
            imatch = np.where(d2d < rad)[0]
            if len(imatch) > 0:
                _tractor = Table(_tractor[indx_tractor[imatch]])
                _tractor['LS_ID'] = np.int64(0) # will be filled in at the end
                _tractor['TARGETID'] = input_cat['TARGETID'][ipos[imatch]]
                _copy_tractor(out, ipos[imatch], _tractor, tractorfile)

    # Add a unique identifier. In DR11, use the official one, which has more bits
    # for OBJID because some bricks have more than 2**16 sources.
    if 'LS_ID_DR11' in out.colnames:
        out['LS_ID'] = out['LS_ID_DR11']
    else:
        out['LS_ID'] = (out['RELEASE'].astype(np.int64) << 40) | (out['BRICKID'].astype(np.int64) << 16) | (out['OBJID'].astype(np.int64))

    assert(np.all(input_cat['TARGETID'] == out['TARGETID']))

    return out


def gather_tractorphot(input_cat, racolumn='TARGET_RA', deccolumn='TARGET_DEC',
                       legacysurveydir=None, dr9dir=None, radius_match=1.0,
                       restrict_region=None, columns=None, datarelease=None):
    """Retrieve Tractor photometry for all objects in an input catalog.

    Matches using ``BRICKID``/``BRICK_OBJID`` when available; falls back to
    positional matching within ``radius_match`` arcseconds, including for
    targets whose ``PHOTSYS`` is not ``'N'`` or ``'S'``.

    Parameters
    ----------
    input_cat : :class:`astropy.table.Table`
        Input catalog with required columns ``TARGETID``, ``TARGET_RA``, and
        ``TARGET_DEC``. Optional columns ``BRICKNAME``, ``RELEASE``,
        ``PHOTSYS``, ``BRICKID``, and ``BRICK_OBJID`` improve matching.
    racolumn : :class:`str`, optional
        Name of the RA column. Default is ``'TARGET_RA'``.
    deccolumn : :class:`str`, optional
        Name of the Dec column. Default is ``'TARGET_DEC'``.
    legacysurveydir : :class:`str` or None, optional
        Path to the Legacy Surveys Tractor catalog directory tree.
    dr9dir : :class:`str` or None, optional
        Deprecated alias for ``legacysurveydir``.
    radius_match : :class:`float`, optional
        Positional matching radius in arcseconds. Default is 1.0.
    restrict_region : :class:`str` or None, optional
        Restrict positional matching to ``'north'`` or ``'south'``;
        both are checked by default.
    columns : array-like or None, optional
        If provided, return only this subset of columns.
    datarelease : :class:`str` or None, optional
        Legacy Surveys data release (e.g., ``'dr11'``). By default, infer it
        from ``legacysurveydir``.

    Returns
    -------
    out : :class:`astropy.table.Table`
        Tractor photometry matched to ``input_cat``, in the same row order.

    """
    from desitarget.targets import decode_targetid
    from desiutil.brick import brickname

    if len(input_cat) == 0:
        log.warning('No objects in input catalog.')
        return Table()

    for col in ['TARGETID', racolumn, deccolumn]:
        if col not in input_cat.colnames:
            errmsg = f'Missing required input column {col}'
            log.critical(errmsg)
            raise ValueError(errmsg)

    # If these columns don't exist, add them with blank entries:
    has_release = 'RELEASE' in input_cat.colnames
    COLS = [('RELEASE', (1,), '>i2'), ('BRICKID', (1,), '>i4'),
            ('BRICKNAME', (1,), '<U8'), ('BRICK_OBJID', (1,), '>i4'),
            ('PHOTSYS', (1,), '<U1')]
    for col in COLS:
        if col[0] not in input_cat.colnames:
            input_cat[col[0]] = np.zeros(col[1], dtype=col[2])

    if dr9dir is not None:
        log.warning('Keyword dr9dir is relegated; please use legacysurveydir.')
        legacysurveydir = dr9dir

    if legacysurveydir is None:
        from desispec.io.meta import get_desi_root_readonly
        desi_root = get_desi_root_readonly()
        legacysurveydir = os.path.join(desi_root, 'external', 'legacysurvey', (datarelease or 'dr9').lower())

    if not any(os.path.isdir(os.path.join(legacysurveydir, region)) for region in ('north', 'south')):
        errmsg = (f'No north or south Tractor catalogs found in {legacysurveydir}; set the correct '
                  f'path via --fphotodir or the $FPHOTO_DIR environment variable.')
        raise FileNotFoundError(errmsg) # logged by the calling driver

    dir_datarelease = _infer_datarelease(legacysurveydir)
    if datarelease is None:
        datarelease = dir_datarelease
        if datarelease is None:
            log.warning(f'Unable to determine data release from {legacysurveydir}; falling back to DR9.')
            datarelease = 'dr9'
    elif dir_datarelease is not None and dir_datarelease != datarelease.lower():
        errmsg = (f'Expected {datarelease.upper()} photometry but {legacysurveydir} is '
                  f'{dir_datarelease.upper()}; use the correct combination of --fphotofile and '
                  '--fphotodir (or $FPHOTO_DIR).')
        log.critical(errmsg)
        raise ValueError(errmsg)

    if restrict_region is not None:
        if restrict_region not in ['north', 'south']:
            errmsg = f"Optional input restrict_region must be either 'north' or 'south'."
            log.critical(errmsg)
            raise ValueError(errmsg)

    ## Some secondary programs (e.g., 39632961435338613, 39632966921487347)
    ## have BRICKNAME!='' & BRICKID!=0, but BRICK_OBJID==0. Unpack those here
    ## using decode_targetid.
    #idecode = np.where((input_cat['BRICKNAME'] != '') * (input_cat['BRICK_OBJID'] == 0))[0]
    #if len(idecode) > 0:
    #    log.debug('Inferring BRICK_OBJID for {} objects using decode_targetid'.format(len(idecode)))
    #    new_objid, new_brickid, _, _, _, _ = decode_targetid(input_cat['TARGETID'][idecode])
    #    assert(np.all(new_brickid == input_cat['BRICKID'][idecode]))
    #    input_cat['BRICK_OBJID'][idecode] = new_objid

    # BRICKNAME can sometimes be blank; fix that here. NB: this step has to come
    # *after* the decode step, above!
    inobrickname = np.where(input_cat['BRICKNAME'] == '')[0]
    if len(inobrickname) > 0:
        log.debug(f'Inferring brickname for {len(inobrickname):,d} objects')
        input_cat['BRICKNAME'][inobrickname] = brickname(input_cat[racolumn][inobrickname],
                                                         input_cat[deccolumn][inobrickname])

    # Split into unique brickname(s) and initialize the data model.
    bricknames = input_cat['BRICKNAME']
    datamodel = tractorphot_datamodel(datarelease=datarelease)

    out = Table(np.hstack(np.repeat(datamodel, len(np.atleast_1d(input_cat)))))
    for onebrickname in set(bricknames):
        I = np.where(onebrickname == bricknames)[0]
        out[I] = _gather_tractorphot_onebrick(input_cat[I], legacysurveydir, radius_match, racolumn,
                                              deccolumn, datamodel, restrict_region)

    if has_release:
        _, _, check_release, _, _, _ = decode_targetid(input_cat['TARGETID'])
        # nothing would change for targets already matched by position on the same brick
        newbrick = input_cat['BRICKNAME'] != brickname(input_cat[racolumn], input_cat[deccolumn])
        bug = np.where((out['RELEASE'] != check_release) & (_has_tractor_ids(input_cat) | newbrick))[0]
        if len(bug) > 0:
            input_cat['BRICKNAME'][bug] = brickname(input_cat[racolumn][bug], input_cat[deccolumn][bug])
            input_cat['RELEASE'][bug] = 0
            input_cat['BRICKID'][bug] = 0
            input_cat['BRICK_OBJID'][bug] = 0
            input_cat['PHOTSYS'][bug] = ''

            bugout = Table(np.hstack(np.repeat(datamodel, len(bug))))
            for onebrickname in set(input_cat['BRICKNAME'][bug]):
                I = np.where(onebrickname == input_cat['BRICKNAME'][bug])[0]
                bugout[I] = _gather_tractorphot_onebrick(input_cat[bug][I], legacysurveydir, radius_match, racolumn, deccolumn,
                                                         datamodel, restrict_region)
            out[bug] = bugout

    if columns is not None:
        if type(columns) is not list:
            columns = columns.tolist()
        out = out[columns]

    return out
