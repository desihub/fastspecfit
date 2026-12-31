"""
fastspecfit.io
==============

Tools for reading DESI spectra and reading and writing fastspecfit files.

"""
import os, time
import numpy as np
from dataclasses import dataclass

import fitsio
import astropy.units as u
from astropy.table import Column, Table

from fastspecfit.hdf5 import ID_COLUMNS, CatalogWriter, is_hdf5, read_absorption_hdf5, read_catalog, read_header
from fastspecfit.logger import log
from fastspecfit.modes import FitMode, get_mode
from fastspecfit.singlecopy import sc_data
from fastspecfit.photometry import Photometry, release_to_photsys, desitarget_resolve_dec, releasedict
from fastspecfit.cosmo import DEFAULT_COSMOLOGY
from fastspecfit.util import (
    FLUXCAL_UNCERTAINTY, SMOOTH_KNOT_SPACING, ZWarningMask, fsftime, read_table,
    round_mantissa, _uid)
from fastspecfit.templates import VDISP_NOMINAL, VDISP_BOUNDS, TAUV_BOUNDS, DUST_SLOPE


# list of all possible targeting bit columns
TARGETINGBITS = {
    'all': ('CMX_TARGET', 'DESI_TARGET', 'BGS_TARGET', 'MWS_TARGET', 'SCND_TARGET',
             'SV1_DESI_TARGET', 'SV1_BGS_TARGET', 'SV1_MWS_TARGET',
             'SV2_DESI_TARGET', 'SV2_BGS_TARGET', 'SV2_MWS_TARGET',
             'SV3_DESI_TARGET', 'SV3_BGS_TARGET', 'SV3_MWS_TARGET',
             'SV1_SCND_TARGET', 'SV2_SCND_TARGET', 'SV3_SCND_TARGET'),
    'fuji': ('CMX_TARGET', 'DESI_TARGET', 'BGS_TARGET', 'MWS_TARGET', 'SCND_TARGET',
             'SV1_DESI_TARGET', 'SV1_BGS_TARGET', 'SV1_MWS_TARGET',
             'SV2_DESI_TARGET', 'SV2_BGS_TARGET', 'SV2_MWS_TARGET',
             'SV3_DESI_TARGET', 'SV3_BGS_TARGET', 'SV3_MWS_TARGET',
             'SV1_SCND_TARGET', 'SV2_SCND_TARGET', 'SV3_SCND_TARGET'),
    'default': ('DESI_TARGET', 'BGS_TARGET', 'MWS_TARGET', 'SCND_TARGET'),
    }

# fibermap and exp_fibermap columns to read
FMCOLS = ('TARGETID', 'TARGET_RA', 'TARGET_DEC', 'COADD_FIBERSTATUS', 'OBJTYPE',
          'PHOTSYS', 'RELEASE', 'BRICKNAME', 'BRICKID', 'BRICK_OBJID')

EXPFMCOLS = {
    'perexp':     ('TARGETID', 'TILEID', 'FIBER', 'EXPID'),
    'pernight':   ('TARGETID', 'TILEID', 'FIBER'),
    'cumulative': ('TARGETID', 'TILEID', 'FIBER'),
    'healpix':    ('TARGETID', 'TILEID'), # tileid will be an array
    'uniqpix':    ('TARGETID', 'TILEID'), # tileid will be an array
    'custom':     ('TARGETID', 'TILEID'), # tileid will be an array
    }

# redshift columns to read
REDSHIFTCOLS = ('TARGETID', 'Z', 'ZWARN', 'SPECTYPE', 'SUBTYPE', 'DELTACHI2')

# tsnr columns to read
TSNR2COLS = ('TSNR2_BGS', 'TSNR2_LRG', 'TSNR2_ELG', 'TSNR2_QSO', 'TSNR2_LYA')

# quasarnet afterburner columns to read
QNLINES = ['C_LYA', 'C_CIV', 'C_CIII', 'C_MgII', 'C_Hbeta', 'C_Halpha', ]

# FITS binary tables cap out at 999 columns (TFIELDS). Past that, per-line
# columns for isstrong=False lines move from FASTSPEC into a MORELINES HDU
# (see write_fastspecfit/read_fastspecfit). Must match the per-line fields
# added in get_output_dtype's line loop.
MAX_FASTSPEC_COLUMNS = 999
LINE_COLUMN_SUFFIXES = ('_MODELAMP', '_AMP', '_AMP_IVAR', '_FLUX', '_FLUX_IVAR',
                        '_BOXFLUX', '_BOXFLUX_IVAR', '_VSHIFT', '_VSHIFT_IVAR',
                        '_SIGMA', '_SIGMA_IVAR', '_CONT', '_CONT_IVAR', '_EW',
                        '_EW_IVAR', '_CHI2', '_NPIX')

# identifying columns copied into MORELINES so it can be read/verified
# independently of FASTSPEC/METADATA row order
MORELINES_IDCOLS = ('TARGETID', 'STACKID', 'SURVEY', 'PROGRAM', 'TILEID',
                    'NIGHT', 'FIBER', 'EXPID')

# Columns which identify an object in the ABSORPTION table, and its other columns
# (type and units). TYPEBITS is fastspecfit.continuum.ABSORPTION_BITS.
ABSORPTION_IDCOLS = ('TARGETID', 'SURVEY', 'PROGRAM', 'HEALPIX', 'UNIQPIX', 'TILEID',
                     'NIGHT', 'EXPID')
ABSORPTION_COLUMNS = {
    'WAVEMIN': ('f8', u.Angstrom),
    'WAVEMAX': ('f8', u.Angstrom),
    'TYPEBITS': ('i2', None),
    'EW': ('f4', u.Angstrom),
    'EW_IVAR': ('f4', u.Angstrom**(-2)),
}

# Number of mantissa bits kept in the output measurements, since random
# low-order bits do not compress. The largest rounding errors are 0.006%, 0.2%,
# ~0.0001 mag or dex, 0.004 Angstroms, and 3e-8 (relative), respectively. See
# get_output_dtype.
NBITS_DEFAULT = 13 # most measurements
NBITS_IVAR = 8     # inverse variances
NBITS_LOG = 16     # magnitudes and logarithmic quantities
NBITS_WAVE = 20    # observed-frame wavelengths
NBITS_CHI2 = 24    # chi2, which must be precise enough for differences

# Older catalogs mislabeled the H8 (3890 A) Balmer line as H6. On read, the
# legacy column-name prefix (which also covers H6_BROAD_) is silently mapped
# onto the current one (see read_fastspec_table).
LEGACY_LINE_PREFIXES = {'H6_': 'H8_'}

def one_spectrum(specdata, meta, uncertainty_floor=0.01, RV=3.1,
                 init_sigma_uv=None, init_sigma_narrow=None,
                 init_sigma_balmer=None, init_vshift_uv=None,
                 init_vshift_narrow=None, init_vshift_balmer=None,
                 refit_linemask=True, fastphot=False,
                 debug_plots=False):
    """Pre-process a single DESI spectrum for fitting.

    Applies MW dust corrections to photometry, processes per-camera spectra
    (masking, uncertainty floor, dust correction), and builds the emission-line
    mask. Modifies ``specdata`` in-place.

    Parameters
    ----------
    specdata : dict
        Per-object data dictionary. Modified in-place with processed arrays.
    meta : :class:`astropy.table.Row`
        Metadata row for this object.
    uncertainty_floor : float, optional
        Minimum fractional uncertainty added in quadrature to the formal
        inverse variance. Defaults to 0.01.
    RV : float, optional
        Total-to-selective extinction ratio. Defaults to 3.1.
    init_sigma_uv : float or None, optional
        Initial UV line-width guess in km/s for emission-line masking.
    init_sigma_narrow : float or None, optional
        Initial narrow line-width guess in km/s for emission-line masking.
    init_sigma_balmer : float or None, optional
        Initial broad Balmer line-width guess in km/s for emission-line masking.
    init_vshift_uv : float or None, optional
        Initial UV velocity shift in km/s for emission-line masking.
    init_vshift_narrow : float or None, optional
        Initial narrow-line velocity shift in km/s for emission-line masking.
    init_vshift_balmer : float or None, optional
        Initial broad Balmer velocity shift in km/s for emission-line masking.
    refit_linemask : bool, optional
        If ``False``, build the emission-line mask from the six ``init_*``
        values (all required) without refitting the lines; see
        :meth:`fastspecfit.linemasker.LineMasker.build_linemask`. Defaults to
        ``True``.
    fastphot : bool, optional
        If ``True``, skip spectroscopic processing. Defaults to ``False``.
    debug_plots : bool, optional
        Write diagnostic plots to the working directory. Defaults to ``False``.

    Returns
    -------
    specdata : dict
        The input dictionary updated with processed spectroscopic and
        photometric data.

    """
    from fastspecfit.util import mwdust_transmission

    phot = sc_data.photometry
    filters = phot.filters[specdata['photsys']]

    # Process the total fluxes, correcting for MW dust.
    maggies = np.zeros(len(phot.bands))
    ivarmaggies = np.zeros(len(phot.bands))
    for iband, (band, fluxcol, ivarcol) in enumerate(zip(phot.bands, phot.fluxcols, phot.fluxivarcols)):
        transmission = meta[f'MW_TRANSMISSION_{band.upper()}']
        maggies[iband] = meta[fluxcol.upper()] / transmission
        ivarmaggies[iband] = meta[ivarcol.upper()] * transmission**2

    if not np.all(ivarmaggies >= 0.):
        errmsg = 'Some ivarmaggies are negative!'
        log.critical(errmsg)
        raise ValueError(errmsg)

    specdata['photometry'] = Photometry.parse_photometry(
        phot.bands, maggies=maggies, ivarmaggies=ivarmaggies,
        nanomaggies=True, lambda_eff=filters.effective_wavelengths.value,
        min_uncertainty=phot.min_uncertainty)
    specdata['bands_to_fit'] = phot.select_bands(meta)

    # Optionally add the fiber photometry; MW extinction correction already
    # applied in-place to meta by DESISpectra.read.
    if hasattr(phot, 'fiber_filters'):
        fiber_filters = phot.fiber_filters[specdata['photsys']]

        fibermaggies = np.zeros(len(phot.fiber_bands))
        fibertotmaggies = np.zeros(len(phot.fiber_bands))
        #ivarfibermaggies = np.zeros(len(phot.fiber_bands))

        for iband, band in enumerate(phot.fiber_bands):
            band = band.upper()
            fibermaggies[iband] = meta[f'FIBERFLUX_{band}']
            fibertotmaggies[iband] = meta[f'FIBERTOTFLUX_{band}']

        lambda_eff=fiber_filters.effective_wavelengths.value
        specdata['fiberphot'] = Photometry.parse_photometry(phot.fiber_bands,
                                                            maggies=fibermaggies,
                                                            nanomaggies=True,
                                                            lambda_eff=lambda_eff)
        specdata['fibertotphot'] = Photometry.parse_photometry(phot.fiber_bands,
                                                               maggies=fibertotmaggies,
                                                               nanomaggies=True,
                                                               lambda_eff=lambda_eff)

    if not fastphot:
        from desiutil.dust import dust_transmission
        from fastspecfit.util import median, ivar2var
        from fastspecfit.resolution import Resolution
        from fastspecfit.linemasker import LineMasker

        # now process the spectroscopy
        specdata.update({
            'wave': [],
            'flux': [],
            'ivar': [],
            'mask': [],
            'res': [],
            'snr': np.zeros(len(np.atleast_1d(specdata['cameras'])), 'f4'),
            'linemask': [],
            'linepix': [],
        })

        cameras, npixpercamera = [], []
        for icam, camera in enumerate(specdata['cameras']):
            # Check whether the camera is fully masked.
            if np.sum(specdata['ivar0'][icam]) == 0:
                log.warning(f'Dropping fully masked camera {camera} [{_uid(specdata)}].')
            else:
                ivar = specdata['ivar0'][icam]
                mask = specdata['mask0'][icam].astype(bool)

                # always mask the first and last XX pixels
                mask[:3] = True
                mask[-3:] = True

                # In the pipeline, if mask!=0 that does not mean ivar==0, but we
                # want to be more aggressive about masking here.
                ivar[mask] = 0.

                if np.all(ivar == 0.):
                    log.warning(f'Dropping fully masked camera {camera} [{_uid(specdata)}].')
                else:
                    res = specdata['res0'][icam]
                    ## interpolate over pixels where the resolution matrix is masked
                    #if np.any(mask):
                    #    J = np.where(np.logical_not(mask))[0]
                    #    I = np.where(mask)[0]
                    #    for irow in range(res.shape[0]):
                    #        res[irow, I] = np.interp(I, J, res[irow, J])

                    # should we also interpolate over the coadded resolution matrix??

                    # include the minimum uncertainty in quadrature with the input ivar
                    minvar = (uncertainty_floor * specdata['flux0'][icam])**2
                    var, I = ivar2var(ivar)
                    newivar = np.zeros_like(ivar)
                    newivar[I] = 1. / (minvar[I] + var[I])
                    ivar = newivar

                    cameras.append(camera)
                    npixpercamera.append(len(specdata['wave0'][icam])) # number of pixels in this camera

                    # Compute the SNR before we correct for dust.
                    specdata['snr'][icam] = median(specdata['flux0'][icam] * np.sqrt(ivar))

                    #mw_transmission_spec = 10**(-0.4 * ebv * RV * ext_odonnell(wave[camera], Rv=RV))
                    mw_transmission_spec = dust_transmission(specdata['wave0'][icam], meta['EBV'], Rv=RV)
                    specdata['flux'].append(specdata['flux0'][icam] / mw_transmission_spec)
                    specdata['ivar'].append(ivar * mw_transmission_spec**2)
                    specdata['wave'].append(specdata['wave0'][icam])
                    specdata['mask'].append(mask)
                    specdata['res'].append(Resolution(res))

        if len(cameras) == 0:
            errmsg = 'No good data, which should never happen.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        # correct the camera-coadded spectrum for Galactic extinction, too
        mw_transmission_coadd = dust_transmission(specdata['coadd_wave'], meta['EBV'], Rv=RV)
        specdata['coadd_flux'] = specdata['coadd_flux'] / mw_transmission_coadd
        specdata['coadd_ivar'] = specdata['coadd_ivar'] * mw_transmission_coadd**2

        # clean up unused items in data dictionary and
        # freeze lists that will not be further modified
        for key in ('wave', 'flux', 'ivar', 'mask', 'res'):
            del specdata[key + '0']
            specdata[key] = tuple(specdata[key])

        # Pre-compute some convenience variables for "un-hstacking"
        # an "hstacked" spectrum.
        specdata['cameras'] = np.array(cameras)
        specdata['npixpercamera'] = np.array(npixpercamera)

        ncam = len(specdata['cameras'])
        c_ends   = np.cumsum(specdata['npixpercamera'])
        c_starts = c_ends - specdata['npixpercamera']
        specdata['camerapix'] = np.zeros((ncam, 2), np.int32)
        specdata['camerapix'][:, 0] = c_starts
        specdata['camerapix'][:, 1] = c_ends

        # use the coadded spectrum to build a robust emission-line mask
        LM = LineMasker(sc_data.emlines.table, sc_data.constraints)
        pix = LM.build_linemask(
            specdata['coadd_wave'], specdata['coadd_flux'],
            specdata['coadd_ivar'], specdata['coadd_res'],
            uniqueid=specdata['uniqueid'], redshift=specdata['redshift'],
            initsigma_broad=init_sigma_uv,
            initsigma_narrow=init_sigma_narrow,
            initsigma_balmer_broad=init_sigma_balmer,
            initvshift_broad=init_vshift_uv,
            initvshift_narrow=init_vshift_narrow,
            initvshift_balmer_broad=init_vshift_balmer,
            refit=refit_linemask, debug_plots=debug_plots)

        # Map the pixels belonging to individual emission lines onto the
        # original per-camera spectra. This works, but maybe there's a better
        # way to do it?
        for icam in range(ncam):
            camlinepix = {}
            camlinemask = np.zeros(specdata['npixpercamera'][icam], bool)
            for linename in pix['coadd_linepix']:
                linepix = pix['coadd_linepix'][linename]
                # if the line is entirely off this camera, skip it
                oncam = ((specdata["coadd_wave"][linepix] >= np.min(specdata['wave'][icam])) &
                         (specdata["coadd_wave"][linepix] <= np.max(specdata['wave'][icam])))
                if not np.any(oncam):
                    continue
                I = np.searchsorted(specdata['wave'][icam], specdata['coadd_wave'][linepix[oncam]])
                #print(f'Line {linename:20}: adding {len(I):02d} pixels to camera {icam}')
                camlinemask[I] = True
                camlinepix[linename] = I
            #print()
            specdata['linemask'].append(camlinemask)
            specdata['linepix'].append(camlinepix)

        specdata.update(pix)
        del pix

    return specdata


def one_stacked_spectrum(specdata, meta, debug_plots=False):
    """Pre-process a single stacked DESI spectrum for fitting.

    Similar to :func:`one_spectrum` but for stacked spectra: uses dummy
    photometry and skips MW dust correction. Modifies ``specdata`` in-place.

    Parameters
    ----------
    specdata : dict
        Per-object data dictionary. Modified in-place with processed arrays.
    meta : :class:`astropy.table.Row`
        Metadata row for this object.
    debug_plots : bool, optional
        Write diagnostic plots to the working directory. Defaults to ``False``.

    Returns
    -------
    specdata : dict
        The input dictionary updated with processed spectroscopic data.

    """
    from fastspecfit.linemasker import LineMasker
    from fastspecfit.util import median

    phot = sc_data.photometry

    filters = phot.filters[specdata['photsys']]

    # Dummy imaging photometry.
    maggies = np.zeros(len(phot.bands))
    ivarmaggies = np.zeros(len(phot.bands))

    specdata['photometry'] = Photometry.parse_photometry(
        phot.bands, maggies=maggies, ivarmaggies=ivarmaggies,
        nanomaggies=True, lambda_eff=filters.effective_wavelengths.value,
        min_uncertainty=phot.min_uncertainty)
    specdata['bands_to_fit'] = np.zeros(len(phot.bands), dtype=bool)

    specdata.update({
        'wave': [],
        'flux': [],
        'ivar': [],
        'mask': [],
        'res': [],
        'snr': np.zeros(1, 'f4'),
        'linemask': [],
        'linepix': [],
    })

    cameras, npixpercamera = [], []
    for icam, camera in enumerate(specdata['cameras']):
        # Check whether the camera is fully masked.
        if np.sum(specdata['ivar0'][icam]) == 0:
            log.warning(f'Dropping fully masked camera {camera} [{_uid(specdata)}].')
        else:
            ivar = specdata['ivar0'][icam]
            mask = specdata['mask0'][icam]

            # always mask the first and last XX pixels
            mask[:3] = True
            mask[-3:] = True

            # In the pipeline, if mask!=0 that does not mean ivar==0, but we
            # want to be more aggressive about masking here.
            ivar[mask] = 0.

            if np.all(ivar == 0.):
                log.warning(f'Dropping fully masked camera {camera} [{_uid(specdata)}].')
            else:
                cameras.append(camera)
                npixpercamera.append(len(specdata['wave0'][icam])) # number of pixels in this camera

                specdata['snr'][icam] = median(specdata['flux0'][icam] * np.sqrt(ivar))
                specdata['flux'].append(specdata['flux0'][icam])
                specdata['ivar'].append(ivar)
                specdata['wave'].append(specdata['wave0'][icam])
                specdata['mask'].append(mask)
                specdata['res'].append(specdata['res0'][icam])

    if len(cameras) == 0:
        errmsg = 'No good data, which should never happen.'
        log.critical(errmsg)
        raise ValueError(errmsg)

    # clean up unused items in data dictionary and
    # freeze lists that will not be further modified
    for key in ('wave', 'flux', 'ivar', 'mask', 'res'):
        del specdata[key + '0']
        specdata[key] = tuple(specdata[key])

    # Pre-compute some convenience variables for "un-hstacking"
    # an "hstacked" spectrum.
    specdata['cameras'] = np.array(cameras)
    specdata['npixpercamera'] = np.array(npixpercamera)

    ncam = len(specdata['cameras'])
    c_ends   = np.cumsum(specdata['npixpercamera'])
    c_starts = c_ends - specdata['npixpercamera']
    specdata['camerapix'] = np.zeros((ncam, 2), np.int32)
    specdata['camerapix'][:, 0] = c_starts
    specdata['camerapix'][:, 1] = c_ends

    LM = LineMasker(sc_data.emlines.table, sc_data.constraints)
    pix = LM.build_linemask(
        specdata['coadd_wave'], specdata['coadd_flux'],
        specdata['coadd_ivar'], specdata['coadd_res'],
        uniqueid=specdata['uniqueid'], redshift=specdata['redshift'],
        debug_plots=debug_plots)

    # Map the pixels belonging to individual emission lines onto the
    # original per-camera spectra. This works, but maybe there's a better
    # way to do it?
    for icam in range(ncam):
        camlinepix = {}
        camlinemask = np.zeros(specdata['npixpercamera'][icam], bool)
        for linename in pix['coadd_linepix']:
            linepix = pix['coadd_linepix'][linename]
            # if the line is entirely off this camera, skip it
            oncam = ((specdata["coadd_wave"][linepix] >= np.min(specdata['wave'][icam])) &
                     (specdata["coadd_wave"][linepix] <= np.max(specdata['wave'][icam])))
            if not np.any(oncam):
                continue
            I = np.searchsorted(specdata['wave'][icam], specdata['coadd_wave'][linepix[oncam]])
            #print(f'Line {linename:20}: adding {len(I):02d} pixels to camera {icam}')
            camlinemask[I] = True
            camlinepix[linename] = I
        #print()
        specdata['linemask'].append(camlinemask)
        specdata['linepix'].append(camlinepix)

    specdata.update(pix)
    del pix

    return specdata


class DESISpectra(object):
    """Reader for DESI spectra and associated metadata.

    Parameters
    ----------
    phot : :class:`fastspecfit.photometry.Photometry`
        Photometry configuration object.
    cosmo : :class:`fastspecfit.cosmo.TabulatedDESI`
        Tabulated cosmology object.
    redux_dir : str or None, optional
        Full path to the DESI spectroscopic reduction outputs. Defaults to
        ``$DESI_SPECTRO_REDUX``.
    fphotodir : str or None, optional
        Top-level directory of the source photometry (Legacy Survey). Defaults
        to ``$FPHOTO_DIR``.

    """

    def __init__(self, phot, cosmo, redux_dir=None, fphotodir=None):
        if redux_dir is None:
            redux_env = os.environ.get('DESI_SPECTRO_REDUX')
            self.redux_dir = os.path.expandvars(redux_env) if redux_env else None
        else:
            self.redux_dir = os.path.expandvars(redux_dir)

        if fphotodir is None:
            self.fphotoext = None
            fphoto_env = os.environ.get('FPHOTO_DIR')
            self.fphotodir = os.path.expandvars(fphoto_env) if fphoto_env else None
            self.fphotodir_default = True
        else:
            # parse the extension name, if any
            fphotoext = None
            self.fphotodir_default = False
            photodir = os.path.dirname(fphotodir)
            photobase = os.path.basename(fphotodir)
            if '[' in photobase and ']' in photobase:
                try:
                    fphotoext = photobase[photobase.find('[')+1:photobase.find(']')]
                    if fphotoext.isdigit(): # extension number, not name
                        fphotoext = int(fphotoext)
                    fphotodir = os.path.join(photodir, photobase[:photobase.find('[')])
                except:
                    pass
            self.fphotoext = fphotoext
            self.fphotodir = fphotodir

        self.phot = phot
        self.cosmo = cosmo


    @staticmethod
    def resolve(targets):
        """Resolve which targets are primary in imaging overlap regions.

        Parameters
        ----------
        targets : :class:`~numpy.ndarray`
            Rec array of targets. Must have columns "RA" and "DEC" and
            either "RELEASE" or "PHOTSYS" or "TARGETID".

        Returns
        -------
        :class:`~numpy.ndarray`
            The original target list trimmed to only objects from the "northern"
            photometry in the northern imaging area and objects from "southern"
            photometry in the southern imaging area.

        """
        import healpy as hp

        def _isonnorthphotsys(photsys):
            """ If the object is from the northen photometric system """
            # ADM explicitly checking for NoneType. In the past we have had bugs
            # ADM where we forgot to populate variables before passing them.
            if photsys is None:
                msg = "NoneType submitted to _isonnorthphotsys function"
                log.critical(msg)
                raise ValueError(msg)

            # ADM in Python3 these string literals become byte-like
            # ADM so to retain Python2 compatibility we need to check
            # ADM against both bytes and unicode.
            northern = ((photsys == 'N') | (photsys == b'N'))

            return northern

        # ADM retrieve the photometric system from the RELEASE.
        if 'PHOTSYS' in targets.dtype.names:
            photsys = targets["PHOTSYS"]
        else:
            if 'RELEASE' in targets.dtype.names:
                photsys = release_to_photsys(targets["RELEASE"])
            else:
                _, _, release, _, _, _ = decode_targetid(targets["TARGETID"])
                photsys = release_to_photsys(release)

        # ADM a flag of which targets are from the 'N' photometry.
        photn = _isonnorthphotsys(photsys)

        # ADM grab the declination used to resolve targets.
        split = desitarget_resolve_dec()

        # ADM determine which targets are north of the Galactic plane. As
        # ADM a speed-up, bin in ~1 sq.deg. HEALPixels and determine
        # ADM which of those pixels are north of the Galactic plane.
        # ADM We should never be as close as ~1o to the plane.
        from desitarget.geomask import is_in_gal_box, pixarea2nside
        nside = pixarea2nside(1)
        theta, phi = np.radians(90-targets["DEC"]), np.radians(targets["RA"])
        pixnum = hp.ang2pix(nside, theta, phi, nest=True)
        # ADM find the pixels north of the Galactic plane...
        allpix = np.arange(hp.nside2npix(nside))
        theta, phi = hp.pix2ang(nside, allpix, nest=True)
        ra, dec = np.degrees(phi), 90-np.degrees(theta)
        pixn = is_in_gal_box([ra, dec], [0., 360., 0., 90.], radec=True)
        # ADM which targets are in pixels north of the Galactic plane.
        galn = pixn[pixnum]

        # ADM which targets are in the northern imaging area.
        arean = ((targets["DEC"] >= split) & galn)

        # ADM retain 'N' targets in 'N' area and 'S' in 'S' area.
        #keep = (photn & arean) | (~photn & ~arean)
        #return targets[keep]

        inorth = (photn & arean)
        newphotsys = np.array(['S'] * len(targets))
        newphotsys[inorth] = 'N'

        return newphotsys


    def gather_metadata(self, redrockfiles, zmin=None, zmax=None, zwarnmax=None,
                        targetids=None, firsttarget=0, ntargets=None,
                        input_redshifts=None, specprod=None, use_quasarnet=True,
                        redrockfile_prefix='redrock-', specfile_prefix='coadd-',
                        qnfile_prefix='qso_qn-'):
        """Select targets for fitting and gather spectroscopic metadata.

        Parameters
        ----------
        redrockfiles : str or array-like
            Full path to one or more input Redrock file(s).
        zmin : float or None, optional
            Minimum redshift of targets to select. Defaults to 0.001.
        zmax : float or None, optional
            Maximum redshift of targets to select. ``None`` imposes no upper
            limit.
        zwarnmax : int or None, optional
            Maximum Redrock ``ZWARN`` value for selected targets. ``None``
            imposes no cut.
        targetids : int or array-like or None, optional
            Restrict to these TARGETIDs. If ``None``, select all targets
            satisfying the other criteria.
        firsttarget : int, optional
            Index of the first object to consider in each file. Defaults to 0.
        ntargets : int or None, optional
            Number of objects to analyze per file. If ``None``, select all
            passing targets.
        input_redshifts : float or array-like or None, optional
            Override redshifts for each entry in ``targetids``. If ``None``,
            use Redrock (or QuasarNet) redshifts.
        specprod : str or None, optional
            Override the on-disk spectroscopic production *directory name*
            under ``redux_dir``, for cases where it differs from the
            ``SPECPROD`` dependency recorded in the Redrock/coadd file
            headers (e.g., a relocated or "mini" production tree). This is
            independent of the instance attribute ``self.specprod``, which
            is always read from the file headers and used to pick the
            correct QuasarNet-afterburner column schema; this parameter only
            affects where the ``tiles-{specprod}.csv`` file is looked up.
        use_quasarnet : bool, optional
            Use QuasarNet afterburner redshifts for QSOs when available.
            Defaults to ``True``.
        redrockfile_prefix : str, optional
            Filename prefix of the Redrock files. Defaults to ``'redrock-'``.
        specfile_prefix : str, optional
            Filename prefix of the spectroscopic coadds. Defaults to
            ``'coadd-'``.
        qnfile_prefix : str, optional
            Filename prefix of the QuasarNet afterburner file. Defaults to
            ``'qso_qn-'``.

        Notes
        -----
        Sets the following instance attributes: ``coadd_type``, ``meta``,
        ``redrockfiles``, ``specfiles``, and ``specprod``.  The ``specprod``
        is read from the header of the first Redrock file only.

        """
        from astropy.table import vstack, hstack
        from desiutil.depend import getdep
        from desitarget.geomask import match_to

        if zmin is None:
            zmin = 1e-3

        if zmin <= 0.0:
            errmsg = 'zmin should generally be >= 0; proceed with caution!'
            log.warning(errmsg)

        if zmax is None:
            zmax = 99.0

        if zwarnmax is None:
            zwarnmax = 99999

        if zmin >= zmax:
            errmsg = 'zmin must be <= zmax.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        if redrockfiles is None:
            errmsg = 'At least one redrockfiles file is required.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        if len(np.atleast_1d(redrockfiles)) == 0:
            errmsg = 'No redrockfiles found!'
            log.warning(errmsg)
            raise ValueError(errmsg)

        redrockfiles = set(redrockfiles)
        #log.info(f'Reading and parsing {len(redrockfiles)} unique redrockfile(s).')

        alltiles = []
        self.redrockfiles, self.specfiles, self.meta, self.surveys = [], [], [], []

        t0 = time.time()
        for ired, redrockfile in enumerate(redrockfiles):
            if not os.path.isfile(redrockfile):
                log.warning(f'File {redrockfile} not found!')
                continue

            if not redrockfile_prefix in redrockfile:
                errmsg = f'Redrockfile {redrockfile} missing standard prefix {redrockfile_prefix}; ' + \
                    'please specify redrockfile_prefix argument.'
                log.critical(errmsg)
                raise ValueError(errmsg)

            specfile = os.path.join(os.path.dirname(redrockfile), os.path.basename(redrockfile).replace(redrockfile_prefix, specfile_prefix))
            if not os.path.isfile(specfile):
                log.warning(f'File {specfile} not found!')
                continue

            # Can we use the quasarnet afterburner file to improve QSO redshifts?
            qnfile = redrockfile.replace(redrockfile_prefix, qnfile_prefix)
            if os.path.isfile(qnfile) and use_quasarnet and input_redshifts is None:
                use_qn = True
            else:
                use_qn = False

            # Gather some coadd information from the header. Note: this code is
            # only compatible with Fuji & Guadalupe headers and later.
            hdr = fitsio.read_header(specfile, ext=0)

            file_specprod = getdep(hdr, 'SPECPROD')
            if hasattr(self, 'specprod'):
                if self.specprod != file_specprod:
                    errmsg = f'specprod must be the same for all input redrock files! {file_specprod}!={self.specprod}'
                    log.critical(errmsg)
                    raise ValueError(errmsg)

            self.specprod = file_specprod

            if 'SPGRP' in hdr:
                self.coadd_type = hdr['SPGRP']
            else:
                errmsg = f'SPGRP header card missing from spectral file {specfile}'
                log.warning(errmsg)
                self.coadd_type = 'custom'

            if self.coadd_type == 'healpix':
                survey = hdr['SURVEY']
                program = hdr['PROGRAM']
                healpix = np.int32(hdr['SPGRPVAL'])
                # uniqpix = np.int32(healpix + 4 * nside**2), where
                # nside = np.int32(hdr['HPXNSIDE']) if 'HPXNSIDE' in hdr else np.int32(64)
                thrunight = None
                log.info('specprod={}, coadd_type={}, survey={}, program={}, healpix={}'.format(
                    self.specprod, self.coadd_type, survey, program, healpix))
            elif self.coadd_type == 'uniqpix':
                survey = hdr['SURVEY']
                program = hdr['PROGRAM']
                uniqpix = np.int32(hdr['SPGRPVAL'])
                # healpix = np.int32(uniqpix - 4 * nside**2), where
                # nside = 2**int(np.log2(np.sqrt(uniqpix / 4))) (i.e., uniqpix is self-decoding)
                thrunight = None
                log.info('specprod={}, coadd_type={}, survey={}, program={}, uniqpix={}'.format(
                    self.specprod, self.coadd_type, survey, program, uniqpix))
            elif self.coadd_type == 'custom':
                survey = 'custom'
                program = 'custom'
                healpix = np.int32(0)
                thrunight = None
                log.info('specprod={}, coadd_type={}, survey={}, program={}, healpix={}'.format(
                    self.specprod, self.coadd_type, survey, program, healpix))
            else:
                tileid = np.int32(hdr['TILEID'])
                petal = np.int16(hdr['PETAL'])
                night = np.int32(hdr['NIGHT']) # thrunight for coadd_type==cumulative
                if self.coadd_type == 'perexp':
                    expid = np.int32(hdr['EXPID'])
                    log.info('specprod={}, coadd_type={}, tileid={}, petal={}, night={}, expid={}'.format(
                        self.specprod, self.coadd_type, tileid, petal, night, expid))
                else:
                    expid = None
                    log.info('specprod={}, coadd_type={}, tileid={}, petal={}, night={}'.format(
                        self.specprod, self.coadd_type, tileid, petal, night))

                # cache the tiles file so we can grab the survey and program name
                # appropriate for this tile; silently skip if redux_dir is unavailable
                if not hasattr(self, 'tileinfo') and self.redux_dir is not None:
                    # NB: the on-disk directory name (specprod, an optional
                    # override) can differ from self.specprod, the "real"
                    # production name recorded in the file headers (e.g., a
                    # relocated or "mini" production tree); the CSV filename
                    # always uses the latter.
                    specprod_dir = os.path.join(self.redux_dir, specprod if specprod else self.specprod)
                    infofile = os.path.join(specprod_dir, f'tiles-{self.specprod}.csv')
                    if os.path.isfile(infofile):
                        self.tileinfo = Table.read(infofile)

                if hasattr(self, 'tileinfo'):
                    tileinfo = self.tileinfo[self.tileinfo['TILEID'] == tileid]
                    survey = tileinfo['SURVEY'][0]
                    program = tileinfo['PROGRAM'][0]
                else:
                    survey, program = '', ''

            if survey == 'main' or survey == 'special':
                TARGETINGCOLS = TARGETINGBITS['default']
            else:
                TARGETINGCOLS = TARGETINGBITS['all']

            # add targeting columns
            allfmcols = set(fitsio.FITS(specfile)['FIBERMAP'].get_colnames())

            # COADD_FIBERSTATUS is always present in standard productions
            # (stamped by desi_coadd_spectra) but can be missing from
            # non-standard, custom-built FIBERMAPs (coadd_type == 'custom');
            # treat it as optional there, consistent with how it is already
            # treated as optional when writing the output METADATA table.
            _fmcols = list(FMCOLS)
            if 'COADD_FIBERSTATUS' not in allfmcols:
                log.warning(f'COADD_FIBERSTATUS not found in FIBERMAP of {specfile}; omitting from metadata.')
                _fmcols.remove('COADD_FIBERSTATUS')

            READFMCOLS = _fmcols + [col for col in TARGETINGCOLS if col in allfmcols]

            # If targetids is *not* given we have to choose "good" objects
            # before subselecting (e.g., we don't want sky spectra).
            if targetids is None:
                zb = read_table(redrockfile, 'REDSHIFTS', columns=REDSHIFTCOLS)
                # Are we reading individual exposures or coadds?
                meta = read_table(specfile, 'FIBERMAP', columns=READFMCOLS)
                # Check for uniqueness.
                uu, cc = np.unique(meta['TARGETID'], return_counts=True)
                if np.any(cc > 1):
                    errmsg = 'Found {} duplicate TARGETIDs in {}: {}'.format(
                        np.sum(cc>1), specfile, ' '.join(uu[cc > 1].astype(str)))
                    log.critical(errmsg)
                    raise ValueError(errmsg)
                assert(np.all(zb['TARGETID'] == meta['TARGETID']))
                # need to also update mpi.get_ntargets_one
                if use_qn:
                    # If using QuasarNet, it can happen that zb['Z']<zmin and
                    # therefore the object falls out of the sample before we
                    # have a chance to even read it. So apply the minimum
                    # redshift cut below, after we correct the redshift.
                    fitindx = np.where((zb['Z'] < zmax) &
                                       (meta['OBJTYPE'] == 'TGT') & (zb['ZWARN'] <= zwarnmax) &
                                       (zb['ZWARN'] & ZWarningMask.NODATA == 0))[0]
                else:
                    fitindx = np.where((zb['Z'] > zmin) & (zb['Z'] < zmax) &
                                       (meta['OBJTYPE'] == 'TGT') & (zb['ZWARN'] <= zwarnmax) &
                                       (zb['ZWARN'] & ZWarningMask.NODATA == 0))[0]
            else:
                # We already know we like the input targetids, so no selection
                # needed. But make sure there are no duplicates.
                uu, cc = np.unique(targetids, return_counts=True)
                if np.any(cc > 1):
                    errmsg = 'Found {} duplicate TARGETIDs in {}: {}'.format(
                        np.sum(cc>1), specfile, ' '.join(uu[cc > 1].astype(str)))
                    log.critical(errmsg)
                    raise ValueError(errmsg)

                alltargetids = read_table(redrockfile, 'REDSHIFTS')['TARGETID']
                fitindx = np.where(np.isin(alltargetids, targetids))[0]

            if len(fitindx) == 0:
                log.info(f'No requested targets found in redrockfile {redrockfile}')
                continue

            # Do we want just a subset of the available objects?
            if ntargets is None:
                _ntargets = len(fitindx)
            else:
                _ntargets = ntargets
            if _ntargets > len(fitindx):
                log.warning(f'Number of requested ntargets exceeds the number of targets on {redrockfile}; reading all of them.')

            __ntargets = len(fitindx)
            fitindx = fitindx[firsttarget:firsttarget+_ntargets]
            if len(fitindx) == 0:
                log.info('All {} targets in redrockfile {} have been dropped (firsttarget={}, ntargets={}).'.format(
                    __ntargets, redrockfile, firsttarget, _ntargets))
                continue

            # If firsttarget is a large index then the set can become empty.
            if targetids is None:
                zb = Table(zb[fitindx])
                meta = Table(meta[fitindx])
            else:
                zb = Table(read_table(redrockfile, 'REDSHIFTS', rows=fitindx, columns=REDSHIFTCOLS))
                meta = Table(read_table(specfile, 'FIBERMAP', rows=fitindx, columns=READFMCOLS))
                if input_redshifts is not None:
                    log.info(f'Applying {len(input_redshifts)} input_redshifts.')
                    # fitsio doesn't preserve order, so make sure targetids and
                    # input_redshifts are matched
                    srt = np.hstack([np.where(targetids == tid)[0] for tid in zb['TARGETID']])
                    targetids = np.array(targetids)[srt]
                    input_redshifts = np.array(input_redshifts)[srt]
                    assert(np.all(zb['TARGETID'] == targetids))
                    zb['Z'] = input_redshifts

            # Update the redrock redshift when quasarnet disagrees **but only
            # for QSO targets**.
            zb['Z_RR'] = zb['Z'] # add it at the end
            #zb['ZERR_RR'] = zb['ZERR']
            zb['ZWARN_RR'] = zb['ZWARN']
            if use_qn:
                self.update_qso_redshifts(zb, meta, qnfile, fitindx, self.specprod)
                # now apply zmin
                keep = (zb['Z'] > zmin)
                if not np.any(keep):
                    log.info(f'No requested targets found in redrockfile {redrockfile}')
                    continue
                zb = zb[keep]
                meta = meta[keep]
                fitindx = fitindx[keep]

            tsnr2 = Table(read_table(redrockfile, 'TSNR2', rows=fitindx, columns=TSNR2COLS))
            assert(np.all(zb['TARGETID'] == meta['TARGETID']))

            # astropy 5.0 "feature" -- join no longer preserves order, ugh.
            zb.remove_column('TARGETID')
            meta = hstack((zb, meta, tsnr2))
            #meta = join(zb, meta, keys='TARGETID')
            del zb, tsnr2

            # make sure we're sorted
            if targetids is not None:
                srt = match_to(meta['TARGETID'], targetids)
                meta = meta[srt]
                assert(np.all(meta['TARGETID'] == targetids))

            # Get the unique set of tiles contributing to the coadded spectra
            # from EXP_FIBERMAP. Uncoadded custom files have no EXP_FIBERMAP,
            # but their FIBERMAP has one row per exposure, including TILEID.
            expext = 'EXP_FIBERMAP'
            if self.coadd_type == 'custom':
                with fitsio.FITS(specfile) as F:
                    if expext not in F:
                        expext = 'FIBERMAP'
            expmeta = read_table(specfile, expext, columns=EXPFMCOLS[self.coadd_type])
            I = np.isin(expmeta['TARGETID'], meta['TARGETID'])
            if not np.any(I):
                errmsg = 'No matching targets in exposure table.'
                log.critical(errmsg)
                raise ValueError(errmsg)
            expmeta = Table(expmeta[I])

            # build the list of tiles that went into each unique target / coadd
            tileid_list = [] # variable length, so need to build the array first
            for tid in meta['TARGETID']:
                I = (tid == expmeta['TARGETID'])
                tileid_list.append(' '.join(np.unique(expmeta['TILEID'][I]).astype(str)))
                #meta['TILEID_LIST'][M] = ' '.join(np.unique(expmeta['TILEID'][I]).astype(str))
                # store just the zeroth tile for gather_targetphot, below
                if self.coadd_type in ('healpix', 'uniqpix', 'custom'):
                    alltiles.append(expmeta['TILEID'][I][0])
                else:
                    alltiles.append(tileid)

            if self.coadd_type in ('healpix', 'uniqpix', 'custom'):
                meta['TILEID_LIST'] = tileid_list

            # Gather additional info about this pixel.
            if self.coadd_type in ('healpix', 'uniqpix', 'custom'):
                meta['SURVEY'] = survey
                meta['PROGRAM'] = program
                if self.coadd_type == 'uniqpix':
                    meta['UNIQPIX'] = uniqpix
                else:
                    meta['HEALPIX'] = healpix
            else:
                if hasattr(self, 'tileinfo'):
                    meta['SURVEY'] = survey
                    meta['PROGRAM'] = program
                meta['NIGHT'] = night
                meta['TILEID'] = tileid
                if expid:
                    meta['EXPID'] = expid

                # Get the correct fiber number.
                if 'FIBER' in expmeta.colnames:
                    meta['FIBER'] = np.zeros(len(meta), dtype=expmeta['FIBER'].dtype)
                    _, uindx = np.unique(expmeta['TARGETID'], return_index=True)
                    I = match_to(expmeta[uindx]['TARGETID'], meta['TARGETID'])
                    assert(np.all(expmeta[uindx][I]['TARGETID'] == meta['TARGETID']))
                    meta['FIBER'] = expmeta[uindx[I]]['FIBER']

            self.meta.append(Table(meta))
            self.redrockfiles.append(redrockfile)
            self.specfiles.append(specfile)
            self.surveys.append(survey)

        if len(self.meta) == 0:
            log.warning('No targets read!')
            return

        # Use the metadata in the fibermap to retrieve the LS-DR9 source
        # photometry. Note that we have to make a copy of the input_meta table
        # because otherwise BRICKNAME gets "repaired!"
        #t1 = time.time()
        metas = self._gather_photometry(specprod=specprod, alltiles=alltiles)
        self.meta = metas # update
        #log.info(f'Gathered photometric metadata in {time.time()-t1:.2f} seconds.')
        log.info(fsftime('gather_metadata', time.time()-t0,
                         context=f'nfiles={len(redrockfiles)}'))


    @staticmethod
    def update_qso_redshifts(zb, meta, qnfile, fitindx, specprod):
        """Update QSO redshifts using the afterburners.

        Updates Z, ZERR, and (for modern specprods) ZWARN from the QN afterburner
        for QSO-targeted and WISE_VAR_QSO secondary targets, matching the logic of
        qso_catalog_maker in LSS/py/LSS/qso_cat_utils.py.
        """
        from desitarget.targets import main_cmx_or_sv

        if specprod in ['fuji', 'guadalupe', 'himalayas', 'iron']:
            QNthresh = 0.95
            QNCOLS = ['TARGETID', 'Z_NEW', 'IS_QSO_QN_NEW_RR', ] + QNLINES
            #QNCOLS = ['TARGETID', 'Z_NEW', 'ZERR_NEW', 'IS_QSO_QN_NEW_RR', ] + QNLINES
            new_zwarn = False
        else:
            # updated for Jura, Kibo, Loa, ...
            QNthresh = 0.99
            QNCOLS = ['TARGETID', 'Z_NEW', 'ZWARN_NEW', 'IS_QSO_QN_NEW_RR', ] + QNLINES
            #QNCOLS = ['TARGETID', 'Z_NEW', 'ZERR_NEW', 'ZWARN_NEW', 'IS_QSO_QN_NEW_RR', ] + QNLINES
            new_zwarn = True

        surv_target, surv_mask, surv = main_cmx_or_sv(meta, scnd=True)
        if surv == 'cmx':
            desi_target = surv_target[0]
            scnd_target = surv_target[-1]
            desi_mask = surv_mask[0]
            scnd_mask = surv_mask[-1]
            IQSO = ((meta[desi_target] & desi_mask['SV0_QSO'] != 0) |
                    (meta[desi_target] & desi_mask['MINI_SV_QSO'] != 0))
            IWISE_VAR_QSO = np.zeros(len(fitindx), bool)
        else:
            desi_target, bgs_target, mws_target, scnd_target = surv_target
            desi_mask, bgs_mask, mws_mask, scnd_mask = surv_mask
            IQSO = meta[desi_target] & desi_mask['QSO'] != 0
            if 'WISE_VAR_QSO' in scnd_mask.names():
                IWISE_VAR_QSO = meta[scnd_target] & scnd_mask['WISE_VAR_QSO'] != 0
            else:
                IWISE_VAR_QSO = np.zeros(len(meta), bool)
        if np.sum(IQSO) > 0 or np.sum(IWISE_VAR_QSO) > 0:
            qn = Table(read_table(qnfile, 'QN_RR', rows=fitindx, columns=QNCOLS))
            assert(np.all(qn['TARGETID'] == meta['TARGETID']))
            log.debug('Updating QSO redshifts using a QN threshold of 0.99.')
            qn['IS_QSO_QN_099'] = np.max(np.array([qn[name] for name in QNLINES]), axis=0) > QNthresh
            iqso = IQSO * qn['IS_QSO_QN_NEW_RR'] * qn['IS_QSO_QN_099']
            if np.sum(iqso) > 0:
                zb['Z'][iqso] = qn['Z_NEW'][iqso]
                #zb['ZERR'][iqso] = qn['ZERR_NEW'][iqso]
                if new_zwarn:
                    zb['ZWARN'][iqso] = qn['ZWARN_NEW'][iqso]
            if np.sum(IWISE_VAR_QSO) > 0:
                # qso_catalog_maker also requires SPECTYPE=='QSO', IS_QSO_MGII,
                # or IS_QSO_QN_099, which IS_QSO_QN_099 always satisfies.
                iwise_var_qso = IWISE_VAR_QSO & qn['IS_QSO_QN_NEW_RR'] & qn['IS_QSO_QN_099']
                if np.sum(iwise_var_qso) > 0:
                    zb['Z'][iwise_var_qso] = qn['Z_NEW'][iwise_var_qso]
                    #zb['ZERR'][iwise_var_qso] = qn['ZERR_NEW'][iwise_var_qso]
                    if new_zwarn:
                        zb['ZWARN'][iwise_var_qso] = qn['ZWARN_NEW'][iwise_var_qso]
            del qn


    def read(self, photometry, fastphot=False, constrain_age=False):
        """Read selected spectra and photometry for all gathered targets.

        Reads DESI coadded spectra from disk, gathers Tractor photometry, and
        calls :func:`one_spectrum` for each object to produce the per-object
        data dictionaries used by the fitting routines.

        Parameters
        ----------
        photometry : :class:`fastspecfit.photometry.Photometry`
            Photometry configuration object.
        fastphot : bool, optional
            If ``True``, read photometry only (no spectra). Defaults to
            ``False``.
        constrain_age : bool, optional
            If ``True``, pass age-constraint information to the per-object
            processor. Defaults to ``False``.

        Returns
        -------
        data : list of dict
            Per-object data dictionaries (one per target), each containing
            wavelength, flux, inverse variance, resolution matrices, emission-line
            masks, photometry, and coadded spectra.
        meta : list of :class:`astropy.table.Table`
            Updated metadata tables with photometry and dust-transmission columns
            populated.

        """
        from astropy.table import vstack
        from desitarget.geomask import match_to
        from desispec.coaddition import coadd_cameras
        from desispec.io import read_spectra
        from fastspecfit.resolution import Resolution
        from fastspecfit.util import mwdust_transmission

        t0 = time.time()

        uniqueid_col = self.phot.uniqueid_col

        alldata, allmeta = [], []
        for ispecfile, (specfile, meta) in enumerate(zip(self.specfiles, self.meta)):
            nobj = len(meta)
            if nobj == 1:
                log.info(f'Reading {nobj} spectrum from {specfile}')
            else:
                log.info(f'Reading {nobj} spectra from {specfile}')

            # Pre-compute the luminosity distance, distance modulus, and age of
            # the universe.
            redshift = meta['Z'].value
            neg = (redshift <= 0.)
            if np.any(neg):
                errmsg = f'{np.sum(neg)}/{len(redshift)} input redshifts are zero or negative; setting to 1e-8!'
                log.warning(errmsg)
                redshift[neg] = 1e-8

            dlum = self.cosmo.luminosity_distance(redshift)
            dmod = self.cosmo.distance_modulus(redshift)
            if constrain_age:
                tuniv = self.cosmo.universe_age(redshift)
            else:
                tuniv = np.full_like(redshift, 100.)

            # Populate 'meta' with dust and filter-related quantities.
            ebv = sc_data.sfdmap.ebv(meta['RA'], meta['DEC'])
            meta['EBV'] = ebv

            if 'PHOTSYS' in meta.colnames:
                photsys = meta['PHOTSYS'].value
            else:
                photsys = [''] * nobj

            if hasattr(photometry, 'fiber_filters'):
                mw_transmission_fiberflux = np.ones((nobj, len(photometry.fiber_bands)))

            for onephotsys in set(photsys):
                I = np.where(onephotsys == photsys)[0]

                filters = photometry.filters[onephotsys]
                for band, filt in zip(photometry.bands, filters.names):
                    meta[f'MW_TRANSMISSION_{band.upper()}'][I] = mwdust_transmission(ebv[I], filt)

                if hasattr(photometry, 'fiber_filters'):
                    for iband, filt in enumerate(photometry.fiber_filters[onephotsys].names):
                        mw_transmission_fiberflux[I, iband] = mwdust_transmission(ebv[I], filt)
                else:
                    mw_transmission_fiberflux = None

            if mw_transmission_fiberflux is not None:
                for iband, band in enumerate(photometry.fiber_bands):
                    meta[f'FIBERFLUX_{band.upper()}'] /= mw_transmission_fiberflux[:, iband]
                    meta[f'FIBERTOTFLUX_{band.upper()}'] /= mw_transmission_fiberflux[:, iband]

            if fastphot:
                for iobj in range(nobj):
                    specdata = {
                        'uniqueid': meta[uniqueid_col][iobj],
                        'redshift': redshift[iobj],
                        'photsys': photsys[iobj],
                        'dluminosity': dlum[iobj],
                        'dmodulus': dmod[iobj],
                        'tuniv': tuniv[iobj],
                        }
                    alldata.append(specdata)
            else:
                # Only keep the requested targets in memory (the full coadd of
                # one healpix can be several GB), and sort them ourselves,
                # since read_spectra returns them in the order of the file.
                os.environ['DESI_LOGLEVEL'] = 'warning'
                spec = read_spectra(specfile, targetids=meta['TARGETID'].value)

                srt = match_to(spec.fibermap[uniqueid_col], meta['TARGETID'])
                spec = spec[srt]
                assert(np.all(spec.fibermap[uniqueid_col] == meta[uniqueid_col]))

                # Coadd across cameras.
                t0 = time.time()
                coadd_spec = coadd_cameras(spec)
                os.environ['DESI_LOGLEVEL'] = 'info'
                log.debug(fsftime('coadd_cameras', time.time()-t0))

                # unpack the desispec.spectra.Spectra objects into simple arrays
                cams = spec.bands
                coadd_cams = coadd_spec.bands[0]
                for iobj in range(nobj):
                    specdata = {
                        'uniqueid': meta[uniqueid_col][iobj],
                        'redshift': redshift[iobj],
                        'photsys': photsys[iobj],
                        'cameras': cams,
                        'dluminosity': dlum[iobj],
                        'dmodulus': dmod[iobj],
                        'tuniv': tuniv[iobj],
                        'ebv': ebv[iobj],
                        'wave0': [spec.wave[cam] for cam in cams],
                        'flux0': [spec.flux[cam][iobj, :] for cam in cams],
                        'ivar0': [spec.ivar[cam][iobj, :] for cam in cams],
                        # Also track the mask---see https://github.com/desihub/desispec/issues/1389
                        'mask0': [spec.mask[cam][iobj, :] for cam in cams],
                        'res0': [spec.resolution_data[cam][iobj, :, :] for cam in cams],
                        'coadd_wave': coadd_spec.wave[coadd_cams],
                        'coadd_flux': coadd_spec.flux[coadd_cams][iobj, :],
                        'coadd_ivar': coadd_spec.ivar[coadd_cams][iobj, :],
                        'coadd_res': [Resolution(coadd_spec.resolution_data[coadd_cams][iobj, :])],
                    }
                    alldata.append(specdata)

            allmeta.append(meta)

        allmeta = vstack(allmeta)

        log.info(fsftime('read_spectra', time.time()-t0,
                         context=f'nobj={len(allmeta)}, nfiles={len(self.specfiles)}'))

        return alldata, allmeta


    def read_stacked(self, stackfiles, firsttarget=0, ntargets=None,
                     stackids=None, synthphot=True, constrain_age=False):
        """Read one or more stacked DESI spectra.

        Each file must contain ``FLUX``, ``IVAR``, ``WAVE``, ``RES``, and
        ``STACKINFO`` extensions. The resolution matrix, ``RES``, has shape
        (nspec, ndiag, npix) in the DESI diagonal-storage format, with at
        least 11 diagonals. The fitted line-widths are only corrected for the
        instrumental broadening represented by ``RES``. Pixels with no
        information should have ``IVAR=0``; non-finite values are not allowed.

        Parameters
        ----------
        stackfiles : str or array-like
            Full path to one or more stacked-spectra FITS file(s).
        firsttarget : int, optional
            Index of the first object to consider in each file. Defaults to 0.
        ntargets : int or None, optional
            Number of objects to read per file. If ``None``, read all.
        stackids : int or array-like or None, optional
            Restrict to these stack IDs. If ``None``, read all.
        synthphot : bool, optional
            Synthesize photometry from the coadded spectrum. Defaults to
            ``True``.
        constrain_age : bool, optional
            Pass age-constraint information to the per-object processor.
            Defaults to ``False``.

        Returns
        -------
        data : list of dict
            Per-object data dictionaries.
        meta : list of :class:`astropy.table.Table`
            Metadata tables.

        """
        from astropy.table import vstack
        from fastspecfit.resolution import Resolution, _NDIAG as MIN_NDIAG

        if stackfiles is None:
            errmsg = 'At least one stackfiles file is required.'
            log.critical(errmsg)
            raise ValueError(errmsg)

        if len(stackfiles) == 0:
            errmsg = 'No stackfiles found!'
            log.warning(errmsg)
            raise ValueError(errmsg)

        t0 = time.time()

        stackfiles = sorted(set(stackfiles))
        log.debug(f'Reading and parsing {len(stackfiles)} unique stackfile(s).')

        self.specprod = 'stacked'
        self.coadd_type = 'stacked'
        survey = 'stacked'
        program = 'stacked'
        healpix = np.int32(0)

        READCOLS = ('STACKID', 'Z')
        uniqueid_col = self.phot.uniqueid_col

        alldata, allmeta = [], []
        for stackfile in stackfiles:
            if not os.path.isfile(stackfile):
                log.warning(f'File {stackfile} not found!')
                continue

            # Gather some coadd information from the header.
            log.info('specprod={}, coadd_type={}, survey={}, program={}, healpix={}'.format(
                self.specprod, self.coadd_type, survey, program, healpix))

            # If stackids is *not* given, read everything.
            if stackids is None:
                fitindx = np.arange(fitsio.FITS(stackfile)['STACKINFO'].get_nrows())
            else:
                # We already know we like the input stackids, so no selection
                # needed.
                allstackids = fitsio.read(stackfile, 'STACKINFO', columns='STACKID')
                fitindx = np.where([tid in stackids for tid in allstackids])[0]

            if len(fitindx) == 0:
                log.info(f'No requested targets found in stackfile {stackfile}')
                continue

            # Do we want just a subset of the available objects?
            if ntargets is None:
                _ntargets = len(fitindx)
            else:
                _ntargets = ntargets
            if _ntargets > len(fitindx):
                log.warning('Number of requested ntargets exceeds the number ' + \
                            f'of targets on {stackfile}; reading all of them.')

            __ntargets = len(fitindx)
            fitindx = fitindx[firsttarget:firsttarget+_ntargets]
            if len(fitindx) == 0:
                log.info(f'All {__ntargets} targets in stackfile {stackfile} have been ' + \
                         f'dropped (firsttarget={firsttarget}, ntargets={_ntargets}).')
                continue

            # If firsttarget is a large index then the set can become empty.
            meta = Table(fitsio.read(stackfile, 'STACKINFO', rows=fitindx, columns=READCOLS))
            nobj = len(meta)
            if nobj == 0:
                log.warning('No targets read!')
                return [], []

            # Check for uniqueness.
            uu, cc = np.unique(meta['STACKID'], return_counts=True)
            if np.any(cc > 1):
                errmsg = 'Found {} duplicate STACKIDs in {}: {}'.format(
                    np.sum(cc>1), stackfile, ' '.join(uu[cc > 1].astype(str)))
                log.critical(errmsg)
                raise ValueError(errmsg)

            # Add some columns and append.
            meta['PHOTSYS'] = ''
            meta['SURVEY'] = survey
            meta['PROGRAM'] = program
            meta['HEALPIX'] = healpix

            # Now read the data as in self.read (for unstacked spectra).
            if nobj == 1:
                log.info(f'Reading 1 spectrum from {stackfile}')
            else:
                log.info(f'Reading {nobj} spectra from {stackfile}')

            # Age of the universe.
            redshift = meta['Z'].value
            neg = (redshift <= 0.)
            if np.any(neg):
                errmsg = f'{np.sum(neg)}/{len(redshift)} input redshifts are zero or negative; setting to 1e-8!'
                log.warning(errmsg)
                redshift[neg] = 1e-8

            dlum = self.cosmo.luminosity_distance(redshift)
            dmod = self.cosmo.distance_modulus(redshift)
            if constrain_age:
                tuniv = self.cosmo.universe_age(redshift)
            else:
                tuniv = np.full_like(redshift, 100.)

            # read the data
            wave = fitsio.read(stackfile, 'WAVE')
            npix = len(wave)

            flux = fitsio.read(stackfile, 'FLUX')
            flux = flux[fitindx, :].astype('f8')

            ivar = fitsio.read(stackfile, 'IVAR')
            ivar = ivar[fitindx, :].astype('f8')

            # A resolution matrix is required.
            if 'RES' not in fitsio.FITS(stackfile):
                errmsg = f'Stackfile {stackfile} has no resolution matrix (RES extension), which is required.'
                log.critical(errmsg)
                raise ValueError(errmsg)

            res = fitsio.read(stackfile, 'RES')
            res = res[fitindx, :, :]

            # With fewer diagonals the deconvolution is inaccurate and the
            # emission-line fluxes are biased.
            ndiag = res.shape[1]
            if ndiag < MIN_NDIAG:
                errmsg = f'Resolution matrix in {stackfile} has {ndiag} diagonal(s); at least {MIN_NDIAG} are required.'
                log.critical(errmsg)
                raise ValueError(errmsg)

            # Pixels with no information should have ivar=0, not NaN.
            for extname, data in zip(('FLUX', 'IVAR', 'RES'), (flux, ivar, res)):
                if not np.all(np.isfinite(data)):
                    errmsg = f'Non-finite values in the {extname} extension of {stackfile}; ' + \
                        'pixels with no information should have FLUX=0 and IVAR=0.'
                    log.critical(errmsg)
                    raise ValueError(errmsg)

            # Ppack the data into a simple dictionary.
            for iobj in range(nobj):
                specdata = {
                    'uniqueid': meta[uniqueid_col][iobj],
                    'redshift': redshift[iobj],
                    'photsys': meta['PHOTSYS'][iobj],
                    'cameras': ['brz'],
                    'dluminosity': dlum[iobj],
                    'dmodulus': dmod[iobj],
                    'tuniv': tuniv[iobj],
                    'wave0': [wave],
                    'flux0': [flux[iobj, :]],
                    'ivar0': [ivar[iobj, :]],
                    'mask0': [np.zeros(npix, bool)],
                    'res0': [Resolution(res[iobj, :, :])],
                }

                specdata.update({
                    'coadd_wave': specdata['wave0'][0],
                    'coadd_flux': specdata['flux0'][0],
                    'coadd_ivar': specdata['ivar0'][0],
                    'coadd_res': specdata['res0'],
                    })
                alldata.append(specdata)

            allmeta.append(meta)

        allmeta = vstack(allmeta)

        return alldata, allmeta


    def _gather_photometry(self, specprod=None, alltiles=None):
        """Gather Tractor photometry from disk and merge into the metadata tables."""
        from astropy.table import vstack
        from desitarget.geomask import match_to
        from fastspecfit.photometry import gather_tractorphot

        input_meta = vstack(self.meta).copy()

        uniqueid_col = self.phot.uniqueid_col
        PHOTCOLS = np.unique(np.hstack((self.phot.readcols, self.phot.fluxcols, self.phot.fluxivarcols,
                                         self.phot.fracfluxcols)))

        # Legacy Surveys
        if hasattr(self.phot, 'legacysurveydr'):
            legacysurveydr = self.phot.legacysurveydr

            # targeting and Tractor columns to read from disk but need to be
            # careful about passing the DR9 values of BRICKID and BRICK_OBJID
            # (from targeting) to another data release, even via $FPHOTO_DIR
            isdr9 = legacysurveydr.lower() == 'dr9'
            if self.fphotodir_default and isdr9:
                tractor = gather_tractorphot(input_meta, columns=PHOTCOLS, legacysurveydir=self.fphotodir,
                                             datarelease=legacysurveydr)
            else:
                _input_meta = input_meta.copy()
                for col in ['RELEASE', 'BRICKID', 'BRICK_OBJID', 'PHOTSYS']:
                    if col in _input_meta.colnames:
                        _input_meta.remove_column(col)
                tractor = gather_tractorphot(_input_meta, columns=PHOTCOLS, legacysurveydir=self.fphotodir,
                                             datarelease=legacysurveydr)

            # Legacy Survey-specific stuff
            if legacysurveydr.lower() in ['dr9', 'dr10', 'dr11']:
                metas = []
                for meta in self.meta:
                    srt = match_to(tractor[uniqueid_col], meta[uniqueid_col])
                    assert(np.all(meta[uniqueid_col] == tractor[uniqueid_col][srt]))

                    # The fibermaps in fuji and guadalupe (plus earlier productions) had a
                    # variety of errors. Fix those here using
                    # desispec.io.photo.gather_targetphot.
                    if specprod == 'fuji' or specprod == 'guadalupe':
                        from desispec.io.photo import gather_targetphot

                        for env in ['DESI_ROOT', 'DESI_TARGET', 'DESI_SURVEYOPS', 'FIBER_ASSIGN_DIR']:
                            if not env in os.environ:
                                errmsg = f'For fuji and guadalupe productions, missing mandatory environment variable {env}'
                                log.critical(errmsg)
                                raise KeyError(errmsg)

                        input_meta = meta[uniqueid_col, 'TARGET_RA', 'TARGET_DEC']
                        input_meta['TILEID'] = alltiles
                        targets = gather_targetphot(input_meta)
                        assert(np.all(input_meta[uniqueid_col] == targets[uniqueid_col]))
                        for col in meta.colnames:
                            if col in targets.colnames:
                                diffcol = (meta[col] != targets[col])
                                if np.any(diffcol):
                                    log.warning('Updating column {} in metadata table: {}-->{}.'.format(
                                        col, meta[col][0], targets[col][0]))
                                    meta[col][diffcol] = targets[col][diffcol]
                    srt = match_to(tractor[uniqueid_col], meta[uniqueid_col])
                    assert(np.all(meta[uniqueid_col] == tractor[uniqueid_col][srt]))

                    # Add the tractor catalog quantities (overwriting columns if necessary).
                    for col in tractor.colnames:
                        meta[col] = tractor[col][srt]

                    # special case for some secondary and ToOs
                    I = ((meta['RA'] == 0) & (meta['DEC'] == 0) &
                         (meta['TARGET_RA'] != 0) & (meta['TARGET_DEC'] != 0))
                    meta['RA'][I]  = meta['TARGET_RA'][I]
                    meta['DEC'][I] = meta['TARGET_DEC'][I]
                    assert(np.all((meta['RA'] != 0) * (meta['DEC'] != 0)))

                    # PHOTSYS is from DR9 targeting, but in other data releases
                    # the matched source can be in the other region
                    if not isdr9:
                        I = np.isin(meta['RELEASE'], list(releasedict))
                        meta['PHOTSYS'][I] = [releasedict[release] for release in meta['RELEASE'][I]]

                    # try to repair PHOTSYS
                    # https://github.com/desihub/fastspecfit/issues/75
                    I = ((meta['PHOTSYS'] != 'N') & (meta['PHOTSYS'] != 'S') & (meta['RELEASE'] >= 9000))
                    meta['PHOTSYS'][I] = [releasedict[release] if release >= 9000 else '' for release in meta['RELEASE'][I]]
                    I = ((meta['PHOTSYS'] != 'N') & (meta['PHOTSYS'] != 'S'))
                    if np.any(I):
                        meta['PHOTSYS'][I] = self.resolve(meta[I])
                    I = ((meta['PHOTSYS'] != 'N') & (meta['PHOTSYS'] != 'S'))
                    if np.any(I):
                        errmsg = 'Unsupported value of PHOTSYS.'
                        log.critical(errmsg)
                        raise ValueError(errmsg)

                    # placeholders (to be added in DESISpectra.read)
                    meta['EBV'] = np.zeros(shape=(1,), dtype='f4')
                    for band in self.phot.bands:
                        meta[f'MW_TRANSMISSION_{band.upper()}'] = np.ones(shape=(1,), dtype='f4')

                    metas.append(meta)
        else:
            if self.fphotodir is None or not os.path.isfile(self.fphotodir):
                errmsg = (f'Photometric catalog {self.fphotodir} not found; set the correct '
                          f'path via --fphotodir or the $FPHOTO_DIR environment variable.')
                raise FileNotFoundError(errmsg) # logged by the calling driver

            phot_tbl = Table(fitsio.read(self.fphotodir, ext=self.fphotoext, columns=PHOTCOLS))
            log.info(f'Read {len(phot_tbl):,d} objects from {self.fphotodir}')

            metas = []
            for meta in self.meta:
                inmask = np.isin(meta[uniqueid_col], phot_tbl[uniqueid_col])
                if not np.all(inmask):
                    log.warning(f'Dropping {np.sum(~inmask):,d} objects with {uniqueid_col} '
                                f'not found in external photometric catalog {self.fphotodir}')
                    meta = meta[inmask]
                if len(meta) == 0:
                    continue
                srt = match_to(phot_tbl[uniqueid_col], meta[uniqueid_col])
                assert(np.all(meta[uniqueid_col] == phot_tbl[uniqueid_col][srt]))
                if hasattr(self.phot, 'dropcols'):
                    meta.remove_columns(self.phot.dropcols)
                for col in phot_tbl.colnames:
                    meta[col] = phot_tbl[col][srt]
                # placeholders (to be added in DESISpectra.read)
                meta['EBV'] = np.zeros(shape=(1,), dtype='f4')
                for band in self.phot.bands:
                    meta[f'MW_TRANSMISSION_{band.upper()}'] = np.ones(shape=(1,), dtype='f4')
                metas.append(meta)

        return metas


@dataclass(eq=False)
class FastSpecFitCatalog:
    """Contents of a fastspecfit catalog; see :func:`read_fastspecfit`.

    This is deliberately not a tuple, so that attributes can be added without
    breaking existing code. All the attributes are ``None`` if the file is not
    found.

    Parameters
    ----------
    meta : :class:`astropy.table.Table`
        Metadata table.
    specphot : :class:`astropy.table.Table`
        Spectrophotometric results table.
    fastfit : :class:`astropy.table.Table` or None
        Results which are specific to the fitting mode (e.g., the emission
        lines), or ``None`` if there are none, as for ``fastphot``.
    coadd_type : str
        Coadd type string from the file header.
    mode : :class:`~fastspecfit.modes.FitMode`
        Fitting mode.
    models : :class:`numpy.ndarray` or None
        Model spectra, or ``None`` if not requested or not available; see also
        :func:`fastspecfit.models.build_models`.
    models_wave : :class:`numpy.ndarray` or None
        Observed-frame wavelengths of ``models`` in Angstroms.
    header : :class:`fitsio.FITSHDR` or dict
        Primary header, or the equivalent keywords of an HDF5 catalog.
    absorption : :class:`astropy.table.Table` or None
        Absorption which was masked, with any number of rows for each object, or
        ``None`` if the mode does not fit quasars; see :func:`select_absorption`.

    """
    meta: Table | None = None
    specphot: Table | None = None
    fastfit: Table | None = None
    coadd_type: str | None = None
    mode: FitMode | None = None
    models: np.ndarray | None = None
    models_wave: np.ndarray | None = None
    header: fitsio.FITSHDR | dict | None = None
    absorption: Table | None = None


def read_fastspec_table(F, rows=None, columns=None):
    """Read the FASTSPEC extension, transparently merging in MORELINES (the
    isstrong=False emission-line columns, split out at write time when
    FASTSPEC would otherwise exceed the FITS 999-column limit) if present.
    Legacy column names (see ``LEGACY_LINE_PREFIXES``) are silently renamed.

    Parameters
    ----------
    F : :class:`fitsio.FITS`
        Open fastspecfit output file.
    rows : array-like or None, optional
        Row indices to read. If ``None``, read all rows.
    columns : list of str or None, optional
        Column names to read (from either FASTSPEC or MORELINES). If
        ``None``, read all columns from both.

    Returns
    -------
    fastfit : :class:`astropy.table.Table`
        FASTSPEC and MORELINES columns merged into a single table.

    """
    fastspec_avail = F['FASTSPEC'].get_colnames()
    morelines_avail = F['MORELINES'].get_colnames() if 'MORELINES' in F else []

    # translate any requested columns onto the legacy names used in older files
    if columns is not None:
        avail = set(fastspec_avail) | set(morelines_avail)
        legacy = {new + col[len(old):]: col for col in avail
                  for old, new in LEGACY_LINE_PREFIXES.items() if col.startswith(old)}
        columns = [legacy[col] if col not in avail and col in legacy else col
                   for col in columns]

    if 'MORELINES' in F:
        if columns is not None:
            fastspec_columns = [col for col in columns if col in fastspec_avail]
            morelines_columns = [col for col in columns if col in morelines_avail
                                 and col not in fastspec_avail]
        else:
            fastspec_columns = None
            morelines_columns = None

        fastfit = Table(F['FASTSPEC'].read(rows=rows, columns=fastspec_columns))
        morelines = Table(F['MORELINES'].read(rows=rows, columns=morelines_columns))
        keep = [col for col in morelines.colnames if col not in MORELINES_IDCOLS]
        if keep:
            from astropy.table import hstack
            fastfit = hstack([fastfit, morelines[keep]], join_type='exact')
    else:
        fastfit = Table(F['FASTSPEC'].read(rows=rows, columns=columns))

    # rename legacy columns
    for col in fastfit.colnames:
        for old, new in LEGACY_LINE_PREFIXES.items():
            newcol = new + col[len(old):]
            if col.startswith(old) and newcol not in fastfit.colnames:
                fastfit.rename_column(col, newcol)

    return fastfit


def read_units(fastfitfile):
    """Read the units of the columns of a FITS catalog.

    Parameters
    ----------
    fastfitfile : str
        Full path to the fastspecfit output FITS file.

    Returns
    -------
    dict
        Units of the columns in all the binary tables, using the current
        column names (see ``LEGACY_LINE_PREFIXES``).

    """
    units = {}
    with fitsio.FITS(fastfitfile) as F:
        for hdu in F:
            if hdu.get_exttype() != 'BINARY_TBL':
                continue
            hdr = hdu.read_header()
            for ii, col in enumerate(hdu.get_colnames(), start=1):
                if f'TUNIT{ii}' in hdr:
                    for old, new in LEGACY_LINE_PREFIXES.items():
                        if col.startswith(old):
                            col = new + col[len(old):]
                    units[col] = hdr[f'TUNIT{ii}'].strip()
    return units


def read_fitmode(fastfitfile):
    """Determine which fitting mode was used to generate a catalog.

    Parameters
    ----------
    fastfitfile : str or :class:`fitsio.FITS`
        Full path to the fastspecfit output FITS or HDF5 file, or the open
        FITS file.

    Returns
    -------
    :class:`~fastspecfit.modes.FitMode`
        Fitting mode. Catalogs generated before version 4.0.0 do not have a
        ``FITMODE`` keyword, so the mode is inferred from the contents.

    """
    if is_hdf5(fastfitfile):
        return get_mode(read_header(fastfitfile)['FITMODE'])

    F = fastfitfile if isinstance(fastfitfile, fitsio.FITS) else fitsio.FITS(fastfitfile)
    hdr = F[0].read_header()
    if 'FITMODE' in hdr:
        return get_mode(hdr['FITMODE'].strip())
    if 'COADDTYP' in hdr and hdr['COADDTYP'].strip() == 'stacked':
        return get_mode('stackfit')
    return get_mode('fastspec' if 'FASTSPEC' in F else 'fastphot')


def read_fastspecfit(fastfitfile, rows=None, metadata_columns=None, specphot_columns=None,
                     fastspec_columns=None, read_models=False, survey=None, program=None,
                     read_absorption=False):
    """Read fastspecfit fitting results from a FITS or HDF5 file.

    Merged HDF5 catalogs have companion files with the emission-line and other
    spectroscopic measurements (see :mod:`fastspecfit.hdf5`), which are only
    read if they are needed. These catalogs can be very large, so specify the
    columns.

    Parameters
    ----------
    fastfitfile : str
        Full path to the fastspecfit output file; for a merged HDF5 catalog,
        the main file, e.g., ``fastspec-loa-main-dark.h5``.
    rows : array-like or None, optional
        Row indices to read. If ``None``, read all rows. Cannot be used with
        ``survey`` or ``program``.
    metadata_columns : list of str or None, optional
        Column names to read from the METADATA extension. If ``None``, read all.
    specphot_columns : list of str or None, optional
        Column names to read from the SPECPHOT extension. If ``None``, read all.
    fastspec_columns : list of str or None, optional
        Column names to read from the FASTSPEC extension. If ``None``, read all;
        if empty, do not read the extension.
    read_models : bool, optional
        If ``True``, also read the MODELS extension, which is only available
        if the fitting used ``--write-models``. Defaults to ``False``.
    survey, program : str or list of str or None, optional
        Only read the objects in these surveys (e.g., ``'sv3'``) and programs
        (e.g., ``'dark'``). If ``None``, read all of them.
    read_absorption : bool, optional
        If ``True``, also read the ABSORPTION extension, which is only available
        for quasars. Defaults to ``False``.

    Returns
    -------
    :class:`FastSpecFitCatalog`
        Object with attributes ``meta``, ``specphot``, ``fastfit``,
        ``coadd_type``, ``mode``, ``models``, ``models_wave``, ``header``, and
        ``absorption``.

    """
    if not os.path.isfile(fastfitfile):
        log.warning(f'File {fastfitfile} not found.')
        return FastSpecFitCatalog()

    if rows is not None and (survey is not None or program is not None):
        errmsg = 'Specify either rows or survey and program.'
        log.critical(errmsg)
        raise ValueError(errmsg)

    models, models_wave, absorption = None, None, None
    if is_hdf5(fastfitfile):
        meta, specphot, fastfit, mode, hdr = read_catalog(
            fastfitfile, rows=rows, survey=survey, program=program, metadata_columns=metadata_columns,
            specphot_columns=specphot_columns, fastspec_columns=fastspec_columns)
        if read_models:
            log.warning('HDF5 catalogs do not have the models; see fastspecfit.models.build_models.')
        if read_absorption:
            absorption = read_absorption_hdf5(fastfitfile)
    else:
        F = fitsio.FITS(fastfitfile)
        hdr = F[0].read_header()
        mode = read_fitmode(F)

        if survey is not None or program is not None:
            ids = F['METADATA'].read(columns=['SURVEY', 'PROGRAM'])
            keep = np.ones(len(ids), bool)
            for col, values in (('SURVEY', survey), ('PROGRAM', program)):
                if values is not None:
                    keep &= np.isin(ids[col], np.atleast_1d(values))
            rows = np.flatnonzero(keep)

        meta = Table(F['METADATA'].read(rows=rows, columns=metadata_columns))
        specphot = Table(F['SPECPHOT'].read(rows=rows, columns=specphot_columns))

        if read_absorption:
            absorption = read_absorption_table(F)

        fastfit = None
        if mode.hdu is not None and mode.hdu in F:
            if fastspec_columns is None or len(fastspec_columns) > 0:
                fastfit = read_fastspec_table(F, rows=rows, columns=fastspec_columns)
            if read_models:
                if 'MODELS' in F:
                    models = F['MODELS'].read()
                    if rows is not None:
                        models = models[rows, :, :]
                    modelhdr = F['MODELS'].read_header()
                    models_wave = modelhdr['CRVAL1'] + modelhdr['CDELT1'] * np.arange(models.shape[2])
                else:
                    log.warning(f'No MODELS extension in {fastfitfile}; see fastspecfit.models.build_models.')

    if absorption is not None and (rows is not None or survey is not None or program is not None):
        absorption = select_absorption(absorption, meta)

    log.info(f'Read {len(specphot):,d} object(s) from {fastfitfile}')

    # Add specprod to the metadata table so that we can stack across
    # productions (e.g., Fuji+Guadalupe).
    if 'SPECPROD' in hdr:
        meta['SPECPROD'] = np.full(len(meta), hdr['SPECPROD']) # works if there are no rows

    if 'COADDTYP' in hdr:
        coadd_type = hdr['COADDTYP']
    else:
        coadd_type = 'healpix' # hack??

    return FastSpecFitCatalog(meta=meta, specphot=specphot, fastfit=fastfit,
                              coadd_type=coadd_type, mode=mode, models=models,
                              models_wave=models_wave, header=hdr, absorption=absorption)


def get_dust_slope(specphot):
    """Slope of the dust attenuation curve of one object, which was always
    :data:`~fastspecfit.templates.DUST_SLOPE` in catalogs without this column.

    Parameters
    ----------
    specphot : :class:`astropy.table.Row`
        Row of the ``SPECPHOT`` table.

    Returns
    -------
    :class:`float`

    """
    return float(specphot['DUST_SLOPE']) if 'DUST_SLOPE' in specphot.colnames else DUST_SLOPE


def create_output_header(specprod=None, coadd_type=None, mode='fastspec', fphotofile=None,
                         template_file=None, emlinesfile=None, constraintsfile=None,
                         inputz=False, inputseeds=None, nmonte=50, vdisp_nominal=VDISP_NOMINAL,
                         vdisp_bounds=VDISP_BOUNDS, tauv_bounds=TAUV_BOUNDS, seed=1,
                         dust_slope_bounds=(DUST_SLOPE, DUST_SLOPE),
                         uncertainty_floor=0.01, nside=None,
                         no_smooth_continuum=False, smooth_knot_spacing=SMOOTH_KNOT_SPACING,
                         fluxcal_uncertainty=FLUXCAL_UNCERTAINTY, ignore_photometry=False,
                         broadlinefit=True, optional_lines=True, use_quasarnet=True, constrain_age=False, cosmology=None, omega_m=None):
    """Create the primary header, which has the fitting options and the code
    versions.

    Returns
    -------
    :class:`astropy.io.fits.Header`

    """
    from desispec.io.util import fitsheader
    from desiutil.depend import add_dependencies, possible_dependencies, setdep

    mode = get_mode(mode)

    # Remember to also update mpi._read_header_options!
    primhdr = []
    if specprod:
        primhdr.append(('EXTNAME', 'PRIMARY'))
        primhdr.append(('SPECPROD', (specprod, 'spectroscopic production name')))
    if coadd_type is not None:
        primhdr.append(('COADDTYP', (coadd_type, 'spectral coadd type')))
    primhdr.append(('FITMODE', (mode.name, 'fitting mode')))
    primhdr.append(('INPUTZ', (inputz is True, 'input redshifts provided')))
    primhdr.append(('INPUTS', (inputseeds is True, 'input seeds provided')))
    primhdr.append(('CONSAGE', (constrain_age is True, 'constrain SPS ages')))
    primhdr.append(('USEQNET', (use_quasarnet is True, 'use QuasarNet redshifts')))
    primhdr.append(('NMONTE', (nmonte, 'number of Monte Carlo realizations')))
    primhdr.append(('VDISPNOM', (vdisp_nominal, 'nominal velocity dispersion (km/s)')))
    primhdr.append(('VDISPBND', (",".join(np.array(vdisp_bounds).astype(str)), 'velocity dispersion bounds (km/s)')))
    primhdr.append(('TAUVBND', (",".join(np.array(tauv_bounds).astype(str)), 'tau(V) bounds')))
    primhdr.append(('SLOPEBND', (",".join(np.array(dust_slope_bounds).astype(str)), 'dust attenuation slope bounds')))
    primhdr.append(('SEED', (seed, 'random seed for Monte Carlo reproducibility')))
    cosmology = cosmology or DEFAULT_COSMOLOGY
    primhdr.append(('COSMO', (cosmology, 'cosmology')))
    if cosmology != DEFAULT_COSMOLOGY:
        primhdr.append(('OMEGAM', (omega_m, 'matter density parameter')))
    if mode.fit_spectra:
        primhdr.append(('NOSCORR', (no_smooth_continuum is True, 'no smooth continuum correction')))
        primhdr.append(('SMKNOTS', (smooth_knot_spacing, 'smooth continuum knot spacing (Angstrom)')))
        primhdr.append(('NOPHOTO', (ignore_photometry is True, 'no fitting to photometry')))
        primhdr.append(('BRDLFIT', (broadlinefit is True, 'carry out broad-line fitting')))
        primhdr.append(('OPTLINES', (optional_lines is True, 'fit the optional emission lines')))
        primhdr.append(('UFLOOR', (uncertainty_floor, 'fractional uncertainty floor')))
        primhdr.append(('FLUXCAL', (fluxcal_uncertainty, 'fractional flux-calibration uncertainty')))

    if nside:
        primhdr.append(('NSIDE', (nside, 'HEALPix nside number')))
        primhdr.append(('NEST', (True, 'HEALPix nested (not ring) ordering')))

    primhdr = fitsheader(primhdr)
    add_dependencies(primhdr, module_names=possible_dependencies+['fastspecfit'],
                     envvar_names=('DESI_SPECTRO_REDUX', 'DUST_DIR', 'FTEMPLATES_DIR', 'FPHOTO_DIR'))
    if fphotofile:
        setdep(primhdr, 'FPHOTO_FILE', str(fphotofile))
    if template_file:
        setdep(primhdr, 'FTEMPLATES_FILE', os.path.basename(template_file))
    if emlinesfile:
        setdep(primhdr, 'EMLINES_FILE', str(emlinesfile))
    if constraintsfile:
        setdep(primhdr, 'CONSTRAINTS_FILE', str(constraintsfile))

    return primhdr


def write_fastspecfit(meta, specphot, fastfit, modelspectra=None, outfile=None,
                      emlinesfile=None, mode='fastspec', nside=None, absorption=None,
                      merged=False, **kwargs):
    """Write fastspecfit results to a multi-extension FITS file or, if the
    name of the output file ends in ``.h5``, a set of HDF5 files.

    Parameters
    ----------
    meta, specphot : :class:`astropy.table.Table`
        Metadata and spectrophotometric tables.
    fastfit : :class:`astropy.table.Table` or None
        Results which are specific to the fitting mode.
    modelspectra : :class:`astropy.table.Table` or None, optional
        Model spectra; not written to HDF5 files.
    outfile : :class:`str`
        Name of the output file; for HDF5, see :mod:`fastspecfit.hdf5`.
    emlinesfile : :class:`str` or None, optional
        Emission-line file.
    mode : :class:`str` or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Defaults to ``'fastspec'``.
    nside : :class:`int` or None, optional
        If set, write one FITS file for each healpixel of this size.
    absorption : :class:`astropy.table.Table` or None, optional
        Absorption which was masked; see :func:`create_output_absorption`.
    merged : :class:`bool`, optional
        ``True`` if this is a merged catalog. Otherwise, the columns of the
        ABSORPTION table which are the same for every object, e.g., SURVEY, are
        written to its header instead.
    **kwargs
        Additional arguments of :func:`create_output_header`.

    """
    import gzip, shutil
    from astropy.io import fits

    mode = get_mode(mode)

    t0 = time.time()
    outdir = os.path.dirname(os.path.abspath(os.path.expanduser(os.path.expandvars(outfile))))
    if not os.path.isdir(outdir):
        os.makedirs(outdir, exist_ok=True)

    # fastfit is an empty list when running fastphot mode
    if fastfit is not None and len(fastfit) == 0:
        fastfit = None

    primhdr = create_output_header(mode=mode, emlinesfile=emlinesfile, nside=nside, **kwargs)

    if is_hdf5(outfile):
        if nside:
            errmsg = 'HDF5 catalogs cannot be divided by healpixel.'
            log.critical(errmsg)
            raise ValueError(errmsg)
        if modelspectra is not None:
            log.warning('Not writing the models, which are not supported in HDF5 files.')
        log.info(f'Writing {len(meta):,d} object(s) to {outfile}')
        with CatalogWriter(outfile, primhdr, mode=mode) as writer:
            writer.append(meta, specphot, fastfit, absorption)
        log.info(fsftime('write_fastspecfit', time.time()-t0,
                         context=f'file={os.path.basename(outfile)}'))
        return

    if outfile.endswith('.gz'):
        tmpfile = outfile[:-3]+'.tmp'
    else:
        tmpfile = outfile+'.tmp'

    meta.meta['EXTNAME'] = 'METADATA'
    specphot.meta['EXTNAME'] = 'SPECPHOT'

    morelines = None
    if fastfit is not None:
        fastfit.meta['EXTNAME'] = 'FASTSPEC'

        if len(fastfit.colnames) > MAX_FASTSPEC_COLUMNS:
            from fastspecfit.linetable import LineTable
            linetable = LineTable(emlines_file=emlinesfile).table

            # The table has all the known lines, not just the ones which are fit,
            # but not their additional components (e.g., HEI_5876_WING), which
            # are kept with the line.
            known = [name.upper() for name in linetable['name']]
            components = {}
            for col in fastfit.colnames:
                name = col.removesuffix('_MODELAMP')
                if name != col and name not in known:
                    components.setdefault(name.rpartition('_')[0], []).append(name)

            weaklines = [name for line, isstrong in zip(known, linetable['isstrong']) if not isstrong
                         for name in [line] + components.get(line, [])
                         if f'{name}_AMP' in fastfit.colnames]

            morelines_cols = [f'{line}{suffix}' for line in weaklines
                              for suffix in LINE_COLUMN_SUFFIXES
                              if f'{line}{suffix}' in fastfit.colnames]

            if morelines_cols:
                idcols = [col for col in MORELINES_IDCOLS if col in meta.colnames]

                # MORELINES has the same limit, so leave the reddest lines in FASTSPEC
                nsuffix = len(LINE_COLUMN_SUFFIXES)
                nmax = (MAX_FASTSPEC_COLUMNS - len(idcols)) // nsuffix
                weaklines, morelines_cols = weaklines[:nmax], morelines_cols[:nmax * nsuffix]

                morelines = Table()
                for col in idcols:
                    morelines[col] = meta[col]
                for col in morelines_cols:
                    morelines[col] = fastfit[col]
                morelines.meta['EXTNAME'] = 'MORELINES'

                # select (not remove_columns), so the caller's fastfit Table
                # is not mutated in place
                keepcols = [col for col in fastfit.colnames if col not in morelines_cols]
                fastfit = fastfit[keepcols]
                fastfit.meta['EXTNAME'] = 'FASTSPEC'

                log.info(f'FASTSPEC would have {len(fastfit.colnames)+len(morelines_cols):,d} columns '
                        f'(>{MAX_FASTSPEC_COLUMNS}); moved {len(morelines_cols):,d} columns for '
                        f'{len(weaklines):,d} weak lines to a MORELINES HDU.')

    hdu_primary = fits.PrimaryHDU(None, primhdr)

    def absorption_to_hdu(absorption, meta):
        table, header = (absorption, {}) if merged else _split_absorption_ids(absorption, meta)
        hdu = fits.convenience.table_to_hdu(table)
        hdu.name = 'ABSORPTION'
        hdu.header.update(header)
        return hdu

    # special case when nside is used so we don't duplicate the data unnecessarily
    if nside is None:
        hdu_meta = fits.convenience.table_to_hdu(meta)
        hdu_specphot = fits.convenience.table_to_hdu(specphot)
        if fastfit is not None:
            hdu_fastfit = fits.convenience.table_to_hdu(fastfit)
        if morelines is not None:
            hdu_morelines = fits.convenience.table_to_hdu(morelines)

        if modelspectra is not None:
            hdu_data = fits.ImageHDU(name='MODELS')
            # [nobj, 3, nwave]
            hdu_data.data = np.swapaxes(np.array([modelspectra['CONTINUUM'].data,
                                                  modelspectra['SMOOTHCONTINUUM'].data,
                                                  modelspectra['EMLINEMODEL'].data]), 0, 1)
            for key in modelspectra.meta:
                hdu_data.header[key] = (modelspectra.meta[key][0], modelspectra.meta[key][1]) # all the spectra are identical, right??


    def write(hdus, tmpfile, outfile):
        nobj = hdus[1].data.size # metadata table
        if nobj == 1:
            log.info(f'Writing 1 object to {outfile}')
        else:
            log.info(f'Writing {nobj:,d} objects to {outfile}')
        hdus.writeto(tmpfile, overwrite=True, checksum=True)
        # compress if needed (via another tempfile), otherwise just rename
        if outfile.endswith('.gz'):
            tmpfilegz = outfile[:-3]+'.tmp.gz'
            with open(tmpfile, 'rb') as f_in:
                with gzip.open(tmpfilegz, 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
            os.rename(tmpfilegz, outfile)
            os.remove(tmpfile)
        else:
            os.rename(tmpfile, outfile)


    # For large merged catalogs (e.g., main/dark), split the data into
    # nside healpixels.
    if nside:
        assert(modelspectra is None) # not supported atm
        from fastspecfit.util import radec2pix
        pixels = radec2pix(nside, meta['RA'].value, meta['DEC'].value)
        for upixel in sorted(set(pixels)):
            I = upixel == pixels
            hdu_meta = fits.convenience.table_to_hdu(meta[I])
            hdu_specphot = fits.convenience.table_to_hdu(specphot[I])
            hdus = fits.HDUList()
            hdus.append(hdu_primary)
            hdus.append(hdu_meta)
            hdus.append(hdu_specphot)
            if fastfit is not None:
                hdu_fastfit = fits.convenience.table_to_hdu(fastfit[I])
                hdus.append(hdu_fastfit)
            if morelines is not None:
                hdu_morelines = fits.convenience.table_to_hdu(morelines[I])
                hdus.append(hdu_morelines)
            if absorption is not None:
                hdus.append(absorption_to_hdu(select_absorption(absorption, meta[I]), meta[I]))
            if outfile.endswith('.gz'):
                outfile_pixel = outfile.replace('.fits.gz', f'-nside{nside}-hp{upixel:02}.fits.gz')
            else:
                outfile_pixel = outfile.replace('.fits', f'-nside{nside}-hp{upixel:02}.fits')
            write(hdus, tmpfile, outfile_pixel)

    else:
        hdus = fits.HDUList()
        hdus.append(hdu_primary)
        hdus.append(hdu_meta)
        hdus.append(hdu_specphot)
        if fastfit is not None:
            hdus.append(hdu_fastfit)
        if morelines is not None:
            hdus.append(hdu_morelines)
        if absorption is not None:
            hdus.append(absorption_to_hdu(absorption, meta))
        if modelspectra is not None:
            hdus.append(hdu_data)
        write(hdus, tmpfile, outfile)


    log.info(fsftime('write_fastspecfit', time.time()-t0,
                     context=f'file={os.path.basename(outfile)}'))


def get_qa_filename(metadata, coadd_type, outprefix=None, outdir=None,
                    mode='fastspec', uniqueid_col=None):
    """Build the QA PNG filename for one or more objects.

    Parameters
    ----------
    metadata : :class:`astropy.table.Table`, :class:`astropy.table.Row`, or :class:`numpy.void`
        Metadata for one or more objects.
    coadd_type : str
        Coadd type: ``'healpix'``, ``'uniqpix'``, ``'cumulative'``,
        ``'pernight'``, ``'perexp'``, ``'custom'``, ``'stacked'``, or
        ``'external'``.
    outprefix : str or None, optional
        Filename prefix. Defaults to the prefix of ``mode``.
    outdir : str or None, optional
        Output directory. Defaults to the current directory.
    mode : str or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Defaults to ``'fastspec'``.
    uniqueid_col : str or None, optional
        Column name identifying each target, used only when
        ``coadd_type='external'`` (non-DESI samples with no
        SURVEY/PROGRAM/HEALPIX/TARGETID structure). Defaults to
        ``sc_data.photometry.uniqueid_col`` when ``None``.

    Returns
    -------
    pngfile : str or list of str
        QA filename(s) for the given object(s).

    """
    import astropy.table.row as row

    if outdir is None:
        outdir = '.'

    if outprefix is None:
        outprefix = get_mode(mode).prefix

    if coadd_type == 'external' and uniqueid_col is None:
        uniqueid_col = sc_data.photometry.uniqueid_col

    def _one_filename(_metadata):
        if coadd_type == 'healpix':
            pngfile = os.path.join(outdir, '{}-{}-{}-{}-{}.png'.format(
                outprefix, _metadata['SURVEY'], _metadata['PROGRAM'],
                _metadata['HEALPIX'], _metadata['TARGETID']))
        elif coadd_type == 'uniqpix':
            pngfile = os.path.join(outdir, '{}-{}-{}-{}-{}.png'.format(
                outprefix, _metadata['SURVEY'], _metadata['PROGRAM'],
                _metadata['UNIQPIX'], _metadata['TARGETID']))
        elif coadd_type == 'cumulative':
            pngfile = os.path.join(outdir, '{}-{}-{}-{}.png'.format(
                outprefix, _metadata['TILEID'], coadd_type, _metadata['TARGETID']))
        elif coadd_type == 'pernight':
            pngfile = os.path.join(outdir, '{}-{}-{}-{}.png'.format(
                outprefix, _metadata['TILEID'], _metadata['NIGHT'], _metadata['TARGETID']))
        elif coadd_type == 'perexp':
            pngfile = os.path.join(outdir, '{}-{}-{}-{}-{}.png'.format(
                outprefix, _metadata['TILEID'], _metadata['NIGHT'],
                _metadata['EXPID'], _metadata['TARGETID']))
        elif coadd_type == 'custom':
            pngfile = os.path.join(outdir, '{}-{}-{}-{}-{}.png'.format(
                outprefix, _metadata['SURVEY'], _metadata['PROGRAM'],
                _metadata['HEALPIX'], _metadata['TARGETID']))
        elif coadd_type == 'stacked':
            pngfile = os.path.join(outdir, '{}-{}-{}.png'.format(
                outprefix, coadd_type, _metadata['STACKID']))
        elif coadd_type == 'external':
            pngfile = os.path.join(outdir, '{}-{}-{}.png'.format(
                outprefix, uniqueid_col.lower(), _metadata[uniqueid_col]))
        else:
            errmsg = 'Unrecognized coadd_type {}!'.format(coadd_type)
            log.critical(errmsg)
            raise ValueError(errmsg)
        return pngfile

    if type(metadata) is row.Row or type(metadata) is np.void:
        pngfile = _one_filename(metadata)
    else:
        pngfile = [_one_filename(_metadata) for _metadata in metadata]

    return pngfile


def one_desi_spectrum(survey, program, healpix, targetid, specprod='fuji',
                      coadd_type='healpix', outdir='.', overwrite=False):
    """Extract and fit a single DESI spectrum from the full production.

    Utility function for generating paper figures or unit tests: reads a
    single target from the full production, writes minimal coadd and redrock
    files, runs ``fastspec``, and generates QA.

    Parameters
    ----------
    survey : str
        Survey name (e.g., ``'main'``, ``'sv3'``).
    program : str
        Program name (e.g., ``'dark'``, ``'bright'``).
    healpix : int
        Pixel number. Pass the healpix value for ``coadd_type='healpix'``
        productions, or the uniqpix value for ``coadd_type='uniqpix'``
        productions.
    targetid : int
        DESI TARGETID.
    specprod : str, optional
        Spectroscopic production name. Defaults to ``'fuji'``.
    coadd_type : str, optional
        Spectral coadd type: ``'healpix'`` (default, uses ``healpix/``
        subdirectory) or ``'uniqpix'`` (uses ``spectra/`` subdirectory).
    outdir : str, optional
        Output directory. Defaults to the current directory.
    overwrite : bool, optional
        Overwrite existing output files. Defaults to ``False``.

    """
    from desispec.io import write_spectra, read_spectra
    from fastspecfit.qa import fastqa
    from fastspecfit.fastspecfit import fastspec

    os.environ['SPECPROD'] = specprod # needed to get write_spectra have the correct dependency

    subdir = 'spectra' if coadd_type == 'uniqpix' else 'healpix'
    specdir = os.path.join(os.environ.get('DESI_SPECTRO_REDUX'), specprod, subdir,
                           survey, program, str(healpix//100), str(healpix))
    coaddfile = os.path.join(specdir, f'coadd-{survey}-{program}-{healpix}.fits')
    redrockfile = os.path.join(specdir, f'redrock-{survey}-{program}-{healpix}.fits')

    out_coaddfile = os.path.join(outdir, f'coadd-{survey}-{program}-{healpix}-{targetid}.fits')
    out_redrockfile = os.path.join(outdir, f'redrock-{survey}-{program}-{healpix}-{targetid}.fits')
    out_fastfile = os.path.join(outdir, f'fastspec-{survey}-{program}-{healpix}-{targetid}.fits')
    if (os.path.isfile(out_coaddfile) or os.path.isfile(out_redrockfile) or os.path.isfile(out_fastfile)) and not overwrite:
        if os.path.isfile(out_coaddfile):
            print(f'Coadd file {out_coaddfile} exists and overwrite is False')
        if os.path.isfile(out_redrockfile):
            print(f'Redrock file {out_redrockfile} exists and overwrite is False')
        if os.path.isfile(out_fastfile):
            print(f'fastspec file {out_fastfile} exists and overwrite is False')
        return

    redhdr = fitsio.read_header(redrockfile)
    zbest = Table.read(redrockfile, 'REDSHIFTS')
    fibermap = Table.read(redrockfile, 'FIBERMAP')
    expfibermap = Table.read(redrockfile, 'EXP_FIBERMAP')
    tsnr2 = Table.read(redrockfile, 'TSNR2')

    zbest = zbest[np.isin(zbest['TARGETID'], targetid)]
    fibermap = fibermap[np.isin(fibermap['TARGETID'], targetid)]
    expfibermap = expfibermap[np.isin(expfibermap['TARGETID'], targetid)]
    tsnr2 = tsnr2[np.isin(tsnr2['TARGETID'], targetid)]

    print(f'Writing {out_redrockfile}')
    with fitsio.FITS(out_redrockfile, 'rw', clobber=True) as ff:
        ff.write(None, header=redhdr)
        ff.write(zbest.as_array(), extname='REDSHIFTS')
        ff.write(fibermap.as_array(), extname='FIBERMAP')
        ff.write(expfibermap.as_array(), extname='EXP_FIBERMAP')
        ff.write(tsnr2.as_array(), extname='TSNR2')

    spec = read_spectra(coaddfile).select(targets=targetid)
    print(f'Writing {out_coaddfile}')
    write_spectra(out_coaddfile, spec)

    fastspec(args=f'{out_redrockfile} -o {out_fastfile}'.split())
    cmdargs = f'{out_fastfile} --redrockfiles {out_redrockfile} -o {outdir}'
    if overwrite:
        cmdargs += '--overwrite'
    fastqa(args=cmdargs.split())


def select(metadata, specphot, fastfit=None, coadd_type='healpix',
           healpixels=None, tiles=None, nights=None, return_index=False):
    """Optionally trim to a particular healpix/uniqpix or tile and/or night."""
    nobj = len(metadata)
    if coadd_type in ('healpix', 'uniqpix'):
        pixcol = 'UNIQPIX' if coadd_type == 'uniqpix' else 'HEALPIX'
        if healpixels is not None:
            strpixels = ','.join(healpixels)
            keep = np.isin(metadata[pixcol].astype(str), healpixels)
            log.info(f'Keeping {np.sum(keep):,d}/{nobj:,d} objects from pixel(s) {strpixels}')
        else:
            keep = np.ones(nobj, bool)
    else:
        if tiles is not None and nights is not None:
            strtiles = ','.join(tiles)
            strnights = ','.join(nights)
            keep = np.isin(metadata['TILEID'].astype(str), tiles) * np.isin(metadata['NIGHT'].astype(str), nights)
            log.info(f'Keeping {np.sum(keep):,d}/{nobj:,d} objects from tile(s) {strtiles} and night(s) {strnights}')
        elif tiles is not None and nights is None:
            strtiles = ','.join(tiles)
            keep = np.isin(metadata['TILEID'].astype(str), tiles)
            log.info(f'Keeping {np.sum(keep):,d}/{nobj:,d} objects from tile(s) {strtiles}')
        elif tiles is None and nights is not None:
            strnights = ','.join(nights)
            keep = np.isin(metadata['NIGHT'].astype(str), nights)
            log.info(f'Keeping {np.sum(keep):,d}/{nobj:,d} objects from night(s) {strnights}')
        else:
            keep = np.ones(nobj, bool) # keep everything

    if return_index:
        return np.where(keep)[0]
    else:
        if fastfit is not None:
            fastfit = fastfit[keep]
        return metadata[keep], specphot[keep], fastfit


def get_output_dtype(specprod, phot, linetable, ncoeff, cameras=['B', 'R', 'Z'],
                     specphot=False, mode='fastspec',
                     constraints=None, nsmoothknots=None):
    """Build the NumPy dtype for one fastspecfit output data record.

    Parameters
    ----------
    specprod : str
        Spectroscopic production name.
    phot : :class:`fastspecfit.photometry.Photometry`
        Photometry object providing band and column information.
    linetable : :class:`astropy.table.Table`
        Emission-line table.
    ncoeff : int
        Number of stellar template coefficients.
    cameras : list of str, optional
        Camera names. Defaults to ``['B', 'R', 'Z']``.
    specphot : bool, optional
        If ``True``, build the SPECPHOT extension dtype. Defaults to
        ``False``.
    mode : str or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode; spectroscopy-only fields are omitted if it does not fit
        spectra, and ``SPECPHOT`` includes a block of columns for each of its
        continuum components. Defaults to ``'fastspec'``.
    constraints : :class:`fastspecfit.emlines.EmlineConstraints` or None, optional
        Emission-line constraints, used to define the amplitude-ratio and
        line-moment columns. Defaults to ``sc_data.constraints``.
    nsmoothknots : list of int or None, optional
        Maximum number of smooth-continuum knots in each camera (see
        :func:`fastspecfit.continuum.n_smooth_knots`). Required for the
        ``FASTSPEC`` table if the mode fits spectra.

    Returns
    -------
    out_dtype : list
        NumPy dtype specification as a list of ``(name, dtype[, shape])``
        tuples.
    out_units : dict
        Mapping from column name to astropy unit.
    out_nbits : dict
        Mapping from column name to the number of mantissa bits to keep (see
        :func:`fastspecfit.util.round_mantissa`), for the columns which are
        rounded.

    """
    import astropy.units as u

    mode = get_mode(mode)

    out_dtype = []
    out_units = {}
    out_nbits = {}

    def add_field(name, dtype, shape=None, unit=None, nbits=NBITS_DEFAULT):
        # Use nbits=None for the exact values. By default, floating-point
        # columns are rounded, and inverse variances never need more than
        # NBITS_IVAR.
        if shape is not None:
            t = (name, dtype, shape) # subarray
        else:
            t = (name, dtype)
        out_dtype.append(t)

        if unit is not None:
            out_units[name] = unit

        if nbits is not None and np.dtype(dtype).kind == 'f':
            out_nbits[name] = NBITS_IVAR if 'IVAR' in name.split('_') else nbits

    if specphot:
        #add_field('Z', dtype='f8') # redshift
        add_field('SEED', dtype=np.int64)

        # chi2, number of data points, and number of free parameters of each fit
        # (for comparing models); CHI2 has the same data points as CHI2_LINE
        if mode.fit_spectra:
            add_field('CHI2', dtype='f8', nbits=NBITS_CHI2)
            add_field('CHI2_LINE', dtype='f8', nbits=NBITS_CHI2)
            add_field('NDATA_LINE', dtype=np.int32)
            add_field('NFREE_LINE', dtype=np.int32)
            add_field('CHI2_CONT', dtype='f8', nbits=NBITS_CHI2)
            add_field('NDATA_CONT', dtype=np.int32)
        add_field('CHI2_PHOT', dtype='f8', nbits=NBITS_CHI2)
        add_field('NDATA_PHOT', dtype=np.int32)
        add_field('PHOT_FITBITS', dtype=np.int32) # bit i is set if phot.bands[i] was fit
        add_field('NFREE_CONT', dtype=np.int32) # also for CHI2_PHOT

        if mode.fit_spectra:
            # observed-frame photometry synthesized from the spectra
            for band in phot.synth_bands:
                add_field(f'FLUX_SYNTH_{band.upper()}', dtype='f4', unit='nanomaggies')
                #add_field(f'FLUX_SYNTH_IVAR_{band.upper()}'), dtype='f4', unit='1/nanomaggies**2')
            # observed-frame photometry synthesized the best-fitting spectroscopic model
            for band in phot.synth_bands:
                add_field(f'FLUX_SYNTH_SPECMODEL_{band.upper()}', dtype='f4', unit='nanomaggies')
        # observed-frame photometry synthesized the best-fitting continuum model
        for band in phot.bands:
            add_field(f'FLUX_SYNTH_PHOTMODEL_{band.upper()}', dtype='f4', unit='nanomaggies')

        for band, shift in zip(phot.absmag_bands, phot.band_shift):
            band = band.upper()
            shift = int(10*shift)
            add_field(f'ABSMAG{shift:02d}_{band}', dtype='f4', nbits=NBITS_LOG, unit=u.mag) # absolute magnitudes
            add_field(f'ABSMAG{shift:02d}_IVAR_{band}', dtype='f4', unit=1/u.mag**2)
            add_field(f'ABSMAG{shift:02d}_SYNTH_{band}', dtype='f4', nbits=NBITS_LOG, unit=u.mag) # absolute magnitudes
            add_field(f'ABSMAG{shift:02d}_SYNTH_IVAR_{band}', dtype='f4', unit=1/u.mag**2)
        for band, shift in zip(phot.absmag_bands, phot.band_shift):
            band = band.upper()
            shift = int(10*shift)
            add_field(f'KCORR{shift:02d}_{band}', dtype='f4', nbits=NBITS_LOG, unit=u.mag)
        # index into phot.bands of the bandpass from which each absolute
        # magnitude was derived, or -1 if it was synthesized from the model
        for band, shift in zip(phot.absmag_bands, phot.band_shift):
            add_field(f'KCORR{int(10*shift):02d}_OBSBAND_{band.upper()}', dtype=np.int16)

        for wave in ['1500', '2800']:
            add_field(f'LOGLNU_{wave}',  dtype='f4', nbits=NBITS_LOG, unit=10**(-28)*u.erg/u.second/u.Hz)
            add_field(f'LOGLNU_{wave}_IVAR',  dtype='f4', unit=10**56*(u.second*u.Hz)**2/u.erg**2)
        for wave in ['1450', '1700', '3000', '5100']:
            add_field(f'LOGL_{wave}', dtype='f4', nbits=NBITS_LOG, unit=10**(10)*u.solLum)
            add_field(f'LOGL_{wave}_IVAR', dtype='f4', unit=10**(-20)/u.solLum**2)
        for line in ['FLYA_1215', 'FOII_3727', 'FHBETA', 'FOIII_5007', 'FHALPHA']:
            add_field(f'{line}_CONT', dtype='f4', unit=10**(-17)*u.erg/(u.second*u.cm**2*u.Angstrom))
            add_field(f'{line}_CONT_IVAR', dtype='f4',
                      unit=10**34*u.second**2*u.cm**4*u.Angstrom**2/u.erg**2)

        # One block of columns for each continuum component, which must be last so
        # that the first part of the table is the same for all the modes.
        if 'stellar' in mode.components:
            add_field('COEFF', shape=(ncoeff,), dtype='f4', nbits=None)
            add_field('VDISP', dtype='f4', unit=u.kilometer/u.second)
            if mode.fit_spectra:
                add_field('VDISP_IVAR', dtype='f4', unit=u.second**2/u.kilometer**2)
            add_field('TAUV', dtype='f4')
            add_field('TAUV_IVAR', dtype='f4')
            add_field('DUST_SLOPE', dtype='f4', nbits=None) # exact if fixed
            add_field('DUST_SLOPE_IVAR', dtype='f4')
            add_field('AGE', dtype='f4', unit=u.Gyr)
            add_field('AGE_IVAR', dtype='f4', unit=1/u.Gyr**2)
            add_field('ZZSUN', dtype='f4')
            add_field('ZZSUN_IVAR', dtype='f4')
            add_field('LOGMSTAR', dtype='f4', nbits=NBITS_LOG, unit=u.solMass)
            add_field('LOGMSTAR_IVAR', dtype='f4', unit=1/u.solMass**2)
            add_field('SFR', dtype='f4', unit=u.solMass/u.year)
            add_field('SFR_IVAR', dtype='f4', unit=u.year**2/u.solMass**2)
            #add_field('FAGN', dtype='f4')

            if mode.fit_spectra:
                add_field('DN4000', dtype='f4')
                add_field('DN4000_OBS', dtype='f4')
                add_field('DN4000_IVAR', dtype='f4')
            add_field('DN4000_MODEL', dtype='f4')
            add_field('DN4000_MODEL_IVAR', dtype='f4')

        # The best-fitting values are not rounded because they are used to rebuild
        # the model.
        if 'quasar' in mode.components:
            fluxunit = 10**(-17)*u.erg/(u.second*u.cm**2)
            for col, unit in (('PL_SLOPE', None),                # F_nu ~ nu**slope
                              ('PL_FLUX', fluxunit/u.Angstrom),  # flux density at 3000 A (rest)
                              ('FE_FLUX', fluxunit),             # flux at 2250-2650 A (rest)
                              ('FE_SIGMA', u.kilometer/u.second),
                              ('BALMERCONT_FLUX', fluxunit/u.Angstrom), # like PL_FLUX
                              ('HOTDUST_FLUX', fluxunit),        # bolometric
                              ('WARMDUST_FLUX', fluxunit),
                              ('TAUV', None)):
                add_field(col, dtype='f4', unit=unit, nbits=None)
                add_field(f'{col}_IVAR', dtype='f4', unit=None if unit is None else unit**-2)
            add_field('DUST_SLOPE', dtype='f4', nbits=None)
            add_field('NPIX_ABSORBED', dtype=np.int32) # pixels rejected from the continuum fit

    else:

        if mode.fit_spectra:
            for cam in cameras:
                add_field(f'SNR_{cam.upper()}', dtype='f4') # median S/N in each camera
            # smooth continuum: chi2 without minus with, number of spline
            # coefficients, and rms relative to the stellar continuum [%]
            for cam in cameras:
                add_field(f'DELTA_SMOOTHCHI2_{cam.upper()}', dtype='f4')
            for cam in cameras:
                add_field(f'DELTA_SMOOTHNDOF_{cam.upper()}', dtype=np.int32)
            for cam in cameras:
                add_field(f'SMOOTHRMS_{cam.upper()}', dtype='f4')
            # knots and coefficients of the smooth-continuum spline, padded
            # with zeros; see continuum.eval_smooth_continuum
            for cam, nknot in zip(cameras, nsmoothknots, strict=True):
                add_field(f'SMOOTHKNOTS_{cam.upper()}', shape=(nknot,), dtype='f4', unit=u.Angstrom, nbits=None)
                add_field(f'SMOOTHCOEFF_{cam.upper()}', shape=(nknot + 2,), dtype='f4',
                          unit=10**(-17)*u.erg/(u.second*u.cm**2*u.Angstrom), nbits=None)

            # aperture corrections
            add_field('APERCORR', dtype='f4') # median aperture correction
            for band in phot.synth_bands:
                add_field(f'APERCORR_{band.upper()}', dtype='f4')

        if mode.fit_spectra:
            add_field('INIT_SIGMA_UV', dtype='f4', unit=u.kilometer / u.second)
            add_field('INIT_SIGMA_NARROW', dtype='f4', unit=u.kilometer / u.second)
            add_field('INIT_SIGMA_BALMER', dtype='f4', unit=u.kilometer / u.second)
            add_field('INIT_VSHIFT_UV', dtype='f4', unit=u.kilometer / u.second)
            add_field('INIT_VSHIFT_NARROW', dtype='f4', unit=u.kilometer / u.second)
            add_field('INIT_VSHIFT_BALMER', dtype='f4', unit=u.kilometer / u.second)

        if mode.fit_spectra:
            # Add chi2 metrics
            add_field('DELTA_LINECHI2', dtype='f4') # delta-reduced chi2 with and without broad line-emission
            add_field('DELTA_LINENDOF', dtype=np.int32)
            add_field('BROAD_SNR', dtype='f4') # S/N of the broad Balmer lines, even if they are not adopted
            add_field('DELTA_KINECHI2', dtype='f4') # delta-reduced chi2 with and without final-pass optimization
            add_field('DELTA_KINENDOF', dtype=np.int32)

            # tests of the optional kinematic groups and lines
            if constraints is None:
                constraints = sc_data.constraints
            for gname in [*constraints.group_tests, *constraints.droppable_tests]:
                for col, dtype in zip(constraints.get_test_columns(gname), ('f4', np.int32, 'f4')):
                    add_field(col, dtype=dtype)

            # special columns for the fixed and fitted amplitude ratios
            for col in constraints.ratio_columns(linetable):
                add_field(col, dtype='f4')
                add_field(f'{col}_IVAR', dtype='f4')

            for line in linetable['name']:
                line = line.upper()
                add_field(f'{line}_MODELAMP', dtype='f4',
                                      unit=10**(-17)*u.erg/(u.second*u.cm**2*u.Angstrom))
                #add_field(f'{line}_MODELAMP_IVAR', dtype='f4',
                #                      unit=10**34*u.second**2*u.cm**4*u.Angstrom**2/u.erg**2)
                add_field(f'{line}_AMP', dtype='f4',
                                      unit=10**(-17)*u.erg/(u.second*u.cm**2*u.Angstrom))
                add_field(f'{line}_AMP_IVAR', dtype='f4',
                                      unit=10**34*u.second**2*u.cm**4*u.Angstrom**2/u.erg**2)
                add_field(f'{line}_FLUX', dtype='f4',
                                      unit=10**(-17)*u.erg/(u.second*u.cm**2))
                #add_field(f'{line}_FLUX_GAUSS_IVAR', dtype='f4',
                #                      unit=10**34*u.second**2*u.cm**4/u.erg**2)
                add_field(f'{line}_FLUX_IVAR', dtype='f4',
                                      unit=10**34*u.second**2*u.cm**4/u.erg**2)
                add_field(f'{line}_BOXFLUX', dtype='f4',
                                      unit=10**(-17)*u.erg/(u.second*u.cm**2))
                add_field(f'{line}_BOXFLUX_IVAR', dtype='f4',
                                      unit=10**34*u.second**2*u.cm**4/u.erg**2)

                add_field(f'{line}_VSHIFT', dtype='f4',
                                      unit=u.kilometer/u.second)
                add_field(f'{line}_VSHIFT_IVAR', dtype='f4',
                                      unit=u.second**2/u.kilometer**2)
                add_field(f'{line}_SIGMA', dtype='f4',
                                      unit=u.kilometer / u.second)
                add_field(f'{line}_SIGMA_IVAR', dtype='f4',
                                      unit=u.second**2/u.kilometer**2)

                add_field(f'{line}_CONT', dtype='f4',
                                      unit=10**(-17)*u.erg/(u.second*u.cm**2*u.Angstrom))
                add_field(f'{line}_CONT_IVAR', dtype='f4',
                                      unit=10**34*u.second**2*u.cm**4*u.Angstrom**2/u.erg**2)
                add_field(f'{line}_EW', dtype='f4',
                                      unit=u.Angstrom)
                add_field(f'{line}_EW_IVAR', dtype='f4',
                                      unit=1/u.Angstrom**2)
                add_field(f'{line}_CHI2', dtype='f4')
                add_field(f'{line}_NPIX', dtype=np.int32)

            # sums of several components of the same line
            for line in constraints.combined:
                add_field(f'{line}_FLUX', dtype='f4', unit=10**(-17)*u.erg/(u.second*u.cm**2))
                add_field(f'{line}_FLUX_IVAR', dtype='f4', unit=10**34*u.second**2*u.cm**4/u.erg**2)
                for col in ('VSHIFT', 'FWHM'):
                    add_field(f'{line}_{col}', dtype='f4', unit=u.kilometer/u.second)
                    add_field(f'{line}_{col}_IVAR', dtype='f4', unit=u.second**2/u.kilometer**2)

            for line in constraints.moments:
                for n in range(1, 4):
                    # the first moment is a wavelength
                    add_field(f'{line}_MOMENT{n}', dtype='f4', unit=u.Angstrom**n,
                              nbits=NBITS_WAVE if n == 1 else NBITS_DEFAULT)
                    add_field(f'{line}_MOMENT{n}_IVAR', dtype='f4', unit=1/(u.Angstrom**n)**2)

    return np.dtype(out_dtype, align=True), out_units, out_nbits


def create_output_meta(input_meta, phot, mode='fastspec'):
    """Create the fastspecfit output metadata table.

    Parameters
    ----------
    input_meta : :class:`astropy.table.Table`
        Input metadata table from :meth:`~fastspecfit.io.DESISpectra.read`.
    phot : :class:`fastspecfit.photometry.Photometry`
        Photometry object providing band and column information.
    mode : str or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Defaults to ``'fastspec'``.

    Returns
    -------
    meta : :class:`astropy.table.Table`
        Output metadata table with columns in the standard data model order.

    """
    from fastspecfit.io import TARGETINGBITS
    from astropy.table import Table
    import astropy.units as u

    mode = get_mode(mode)
    nobj = len(input_meta)

    # The information stored in the metadata table depends on which spectra
    # were fitted (exposures, nightly coadds, deep coadds).
    if mode.stacked:
        fluxcols = ['PHOTSYS']
    else:
        fluxcols = []
        if hasattr(phot, 'outcols'):
            fluxcols.extend(phot.outcols)
        if hasattr(phot, 'fiber_bands'):
            fluxcols.extend([f'FIBERFLUX_{band.upper()}' for band in phot.fiber_bands])
            fluxcols.extend([f'FIBERTOTFLUX_{band.upper()}' for band in phot.fiber_bands])
        fluxcols.extend(phot.fluxcols)
        fluxcols.extend(phot.fluxivarcols)
        fluxcols.extend(phot.fracfluxcols)
        fluxcols.append('EBV')
        fluxcols.extend([f'MW_TRANSMISSION_{band.upper()}' for band in phot.bands])

    colunit = {'RA': u.deg, 'DEC': u.deg, 'EBV': u.mag}
    for fcol, icol in zip(phot.fluxcols, phot.fluxivarcols):
        colunit[fcol.upper()] = phot.photounits
        colunit[icol.upper()] = f'{phot.photounits}-2'
    if hasattr(phot, 'fiber_bands'):
        for band in phot.fiber_bands:
            band = band.upper()
            colunit[f'FIBERFLUX_{band}'] = phot.photounits
            colunit[f'FIBERTOTFLUX_{band}'] = phot.photounits

    skipcols = fluxcols + ['OBJTYPE', 'TARGET_RA', 'TARGET_DEC', 'BRICKNAME',
                           'BRICKID', 'BRICK_OBJID', 'RELEASE']

    if mode.stacked:
        redrockcols = ('Z')
    else:
        redrockcols = ('Z', 'ZWARN', 'DELTACHI2', 'SPECTYPE', 'SUBTYPE', 'Z_RR', 'ZWARN_RR',
                       'TSNR2_BGS', 'TSNR2_LRG', 'TSNR2_ELG', 'TSNR2_QSO', 'TSNR2_LYA')

    meta = Table()
    metacols = set(input_meta.colnames)

    # All of this business is so we can get the columns in the order we want
    # (i.e., the order that matches the data model).
    if mode.stacked:
        for metacol in ('STACKID', 'SURVEY', 'PROGRAM'):
            if metacol in metacols:
                meta[metacol] = input_meta[metacol]
    else:
        for metacol in ('TARGETID', 'SURVEY', 'PROGRAM', 'UNIQPIX', 'HEALPIX', 'TILEID', 'NIGHT', 'FIBER',
                        'EXPID', 'TILEID_LIST', 'RA', 'DEC', 'COADD_FIBERSTATUS'):
            if metacol in metacols:
                meta[metacol] = input_meta[metacol]

        if 'SURVEY' in meta.colnames:
            if np.any(np.isin(meta['SURVEY'], 'main')) or np.any(np.isin(meta['SURVEY'], 'special')):
                TARGETINGCOLS = TARGETINGBITS['default']
            else:
                TARGETINGCOLS = TARGETINGBITS['all']
        else:
            TARGETINGCOLS = TARGETINGBITS['all']

        for metacol in metacols:
            if metacol in skipcols or metacol in TARGETINGCOLS or metacol in meta.colnames or metacol in redrockcols:
                continue
            else:
                meta[metacol] = input_meta[metacol]

        for bitcol in TARGETINGCOLS:
            if bitcol in metacols:
                meta[bitcol] = input_meta[bitcol]
            else:
                meta[bitcol] = np.zeros(shape=(1,), dtype=np.int64)

    for redrockcol in redrockcols:
        if redrockcol in metacols: # the Z_RR from quasarnet may not be present
            meta[redrockcol] = input_meta[redrockcol]

    for fluxcol in fluxcols:
        meta[fluxcol] = input_meta[fluxcol]

    # assign units to any columns that should have them
    for col in meta.colnames:
        if col in colunit:
            meta[col].unit = colunit[col]

    return meta


def _check_measurements(records, uniqueids, maxlog=10):
    """Replace invalid measurements with zeros and log a warning.

    Non-finite values and their inverse variances, and inverse variances which
    are non-finite or negative, are set to zero (i.e., not measured). This is
    independent of the type of measurement, so it applies to every column of
    every fitting mode; see also :data:`fastspecfit.modes.MIN_SIGMA`.

    Parameters
    ----------
    records : :class:`numpy.ndarray`
        Structured array of measurements, which is modified in place.
    uniqueids : array-like
        Identifier of each row for the log messages.
    maxlog : :class:`int`, optional
        Maximum number of identifiers to log for each column. Default is 10.

    """
    uniqueids = np.asarray(uniqueids)
    names = records.dtype.names

    # e.g., ABSMAG01_SDSS_R --> ABSMAG01_IVAR_SDSS_R
    ivarcols = {'_'.join(part for part in name.split('_') if part != 'IVAR'): name
                for name in names if 'IVAR' in name.split('_')}

    for name in names:
        values = records[name] # view
        if values.dtype.kind != 'f':
            continue

        bad = ~np.isfinite(values)
        if name in ivarcols.values():
            bad |= values < 0.
        if not np.any(bad):
            continue

        values[bad] = 0.
        rows = np.any(bad.reshape(len(records), -1), axis=1) # subarray columns
        if name in ivarcols:
            records[ivarcols[name]][rows] = 0.

        badids = uniqueids[rows]
        strids = ', '.join(badids[:maxlog].astype(str))
        if len(badids) > maxlog:
            strids += ', ...'
        log.warning(f'Setting invalid {name} to zero for {len(badids):,d} object(s) [{strids}].')


def create_output_absorption(records, meta):
    """Create the table of the absorption which was masked in the spectra of quasars.

    Unlike in the other tables, there is one row for each absorbed interval of
    wavelength, so an object can have any number of rows, including none.

    Parameters
    ----------
    records : list of :class:`numpy.ndarray`
        Output records of each object, in the same order as ``meta``.
    meta : :class:`astropy.table.Table`
        Output metadata table from :func:`create_output_meta`.

    Returns
    -------
    :class:`astropy.table.Table`
        Table with the columns which identify the object (see ``ABSORPTION_IDCOLS``)
        and :data:`ABSORPTION_COLUMNS`.

    """
    index = np.repeat(np.arange(len(meta)), [len(record) for record in records])
    records = np.hstack(records)
    absorption = Table()
    for col in ABSORPTION_IDCOLS:
        if col in meta.colnames:
            values = np.asarray(meta[col])[index]
            if col != 'TARGETID' and values.dtype.kind in 'iu':
                values = values.astype(np.int32) # always the same type, for merging
            absorption[col] = values
    for col, (dtype, unit) in ABSORPTION_COLUMNS.items():
        absorption[col] = Column(records[col], unit=unit)
    return absorption


def _split_absorption_ids(absorption, meta):
    """Separate the columns which are the same for every object in a file (e.g.,
    SURVEY), which are written to the header; see :func:`read_absorption_table`."""
    header = {}
    for col in ABSORPTION_IDCOLS[1:]:
        if col in meta.colnames and len(np.unique(meta[col])) == 1:
            value = np.asarray(meta[col])[0]
            header[col] = str(value) if value.dtype.kind in 'SU' else int(value)
    absorption = absorption[[col for col in absorption.colnames if col not in header]]
    return absorption, header


def read_absorption_table(F):
    """Read the ABSORPTION extension of an open FITS file.

    Parameters
    ----------
    F : :class:`fitsio.FITS`
        Open file.

    Returns
    -------
    :class:`astropy.table.Table` or None
        See :func:`create_output_absorption`, or ``None`` if there isn't one.

    """
    if 'ABSORPTION' not in F:
        return None
    data = Table(F['ABSORPTION'].read())
    header = F['ABSORPTION'].read_header()

    # undo _split_absorption_ids
    absorption = Table()
    for col in ABSORPTION_IDCOLS:
        if col in data.colnames:
            absorption[col] = data[col]
        elif col in header:
            value = header[col]
            value = value.strip() if isinstance(value, str) else np.int32(value)
            absorption[col] = np.full(len(data), value)
    for col in ABSORPTION_COLUMNS:
        absorption[col] = data[col]
    return absorption


def select_absorption(absorption, meta):
    """Select the absorption of some of the objects in a catalog.

    Parameters
    ----------
    absorption : :class:`astropy.table.Table`
        Table from :func:`create_output_absorption`.
    meta : :class:`astropy.table.Table` or :class:`astropy.table.Row`
        Metadata of one or more objects.

    Returns
    -------
    :class:`astropy.table.Table`
        Rows of ``absorption`` with these objects, in the original order.

    """
    keys = [col for col in ABSORPTION_IDCOLS if col in absorption.colnames]
    missing = [col for col in keys if col not in meta.colnames]
    if missing:
        errmsg = f"The {', '.join(missing)} column(s) of the metadata are needed to select the absorption."
        log.critical(errmsg)
        raise ValueError(errmsg)

    def get_ids(table):
        values = [np.char.decode(val) if val.dtype.kind == 'S' else val
                  for val in (np.atleast_1d(np.asarray(table[col])) for col in keys)]
        return list(zip(*(val.tolist() for val in values)))

    absorption = absorption[np.isin(absorption['TARGETID'], meta['TARGETID'])] # fast
    ids = set(get_ids(meta))
    return absorption[np.array([absid in ids for absid in get_ids(absorption)], bool)]


def create_output_table(records, meta, units, nbits, mode='fastspec'):
    """Generate the output FASTSPEC/FASTPHOT or SPECPHOT table.

    Parameters
    ----------
    records : list of :class:`numpy.ndarray`
        Per-object output records.
    meta : :class:`astropy.table.Table`
        Output metadata table from :func:`create_output_meta`.
    units : dict
        Mapping from column name to astropy unit.
    nbits : dict
        Mapping from column name to the number of mantissa bits to keep; see
        :func:`get_output_dtype`.
    mode : str or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Defaults to ``'fastspec'``.

    Returns
    -------
    output_table : :class:`astropy.table.Table`
        Table with identification columns from ``meta`` prepended to the
        fitted-quantity columns. Invalid measurements (e.g., NaN) are zero.

    """
    from astropy.table import hstack

    mode = get_mode(mode)

    # Initialize the output table from the metadata table.
    metacols = set(meta.colnames)

    if mode.stacked:
        initcols = ('STACKID', 'SURVEY', 'PROGRAM')
    else:
        initcols = [col for col in ID_COLUMNS if col != 'STACKID']
    initcols = [col for col in initcols if col in metacols]

    cdata = [meta[col] for col in initcols]

    output_table = Table()
    output_table.add_columns(cdata)

    # Now add the measurements, rounded to their output precision. Columns and
    # their dtypes are inferred from the array's dtype.
    records = np.array(records)
    for col, nbit in nbits.items():
        records[col] = round_mantissa(records[col], nbit)
    _check_measurements(records, meta['STACKID' if mode.stacked else 'TARGETID'])
    output_table = hstack((output_table, Table(records, units=units)))

    return output_table
