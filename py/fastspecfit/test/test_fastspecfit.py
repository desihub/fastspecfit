"""
fastspecfit.test.test_fastspecfit
==================================

"""
import os
import numpy as np
import pytest


# ---------------------------------------------------------------------------
# Template tests
# ---------------------------------------------------------------------------

@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_template_dt_column(templates):
    """Templates >=2.1.0 must carry a dt column for 100-Myr SFR averaging."""
    from fastspecfit.templates import Templates
    T = Templates(template_file=templates)
    assert 'dt' in T.info.colnames, 'dt column missing'
    assert np.all(T.info['dt'] > 0), 'dt values must be positive'


# ---------------------------------------------------------------------------
# Fitting integration tests
# ---------------------------------------------------------------------------

@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastphot(fastphot_output):
    """Test that fastphot produces a valid output file."""
    import fitsio
    assert os.path.exists(fastphot_output)
    fits = fitsio.FITS(fastphot_output)
    for hdu in fits:
        if hdu.has_data():
            assert(hdu.get_extname() in ['METADATA', 'SPECPHOT'])


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_stackfit(stackfit_output):
    """Test that stackfit produces a valid output file."""
    import fitsio
    assert os.path.exists(stackfit_output)
    fits = fitsio.FITS(stackfit_output)
    assert fits[0].read_header()['FLUXCAL'] == 0.
    for hdu in fits:
        if hdu.has_data():
            assert(hdu.get_extname() in ['METADATA', 'SPECPHOT', 'FASTSPEC', 'MODELS'])


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_stackfit_line_fluxes(filenames, templates, outdir):
    """stackfit recovers the fluxes and widths of lines added to the LRG stack."""
    import fitsio
    from shutil import copyfile
    from fastspecfit.fastspecfit import stackfit, parse
    from fastspecfit.resolution import Resolution
    from fastspecfit.util import C_LIGHT

    sigma_kms = 120.
    lines = {'HBETA': (4862.683, 10.), 'OIII_4959': (4960.295, 30./2.98),
             'OIII_5007': (5008.240, 30.)}

    stackfile = os.path.join(outdir, 'stack-lines.fits')
    copyfile(filenames['stackfile'], stackfile)
    with fitsio.FITS(stackfile, 'rw') as F:
        wave = F['WAVE'].read()
        flux = F['FLUX'].read()
        res = Resolution(F['RES'].read()[0].astype('f8'))
        for linewave, lineflux in lines.values():
            sigma = sigma_kms / C_LIGHT * linewave
            flux[0, :] += res.dot(lineflux / np.sqrt(2. * np.pi) / sigma * \
                                  np.exp(-0.5 * ((wave - linewave) / sigma)**2))
        F['FLUX'].write(flux)

    outfile = os.path.join(outdir, 'stackfit-lines.fits')
    cmd = f'stackfit {stackfile} -o {outfile} --templates {templates}'
    stackfit(args=parse(options=cmd.split()[1:]))

    data = fitsio.read(outfile, ext='FASTSPEC')
    for line in ('HBETA', 'OIII_5007'):
        assert np.isclose(data[f'{line}_FLUX'][0], lines[line][1], rtol=0.05)
        assert np.isclose(data[f'{line}_SIGMA'][0], sigma_kms, rtol=0.05)


@pytest.mark.parametrize('faint', [(), ('oii_3729', 'nev_3426')])
@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_doublet_shifts(filenames, templates, outdir, monkeypatch, faint):
    """Doublets with a free ([OII]) and a fixed ([NeV]) ratio are shifted with
    respect to [OIII], e.g., because of the wavelength calibration, even if
    only one of the two lines (not in ``faint``) is well detected."""
    import fitsio
    from shutil import copyfile
    from fastspecfit.emlines import EMFitTools
    from fastspecfit.fastspecfit import stackfit, parse
    from fastspecfit.resolution import Resolution
    from fastspecfit.util import C_LIGHT

    line_snr = EMFitTools.line_snr
    def _line_snr(self, *args, **kwargs):
        snr = line_snr(self, *args, **kwargs)
        snr[np.isin(self.line_table['name'], faint)] = 0.
        return snr
    monkeypatch.setattr(EMFitTools, 'line_snr', _line_snr)

    # rest wavelength, amplitude, and velocity shift
    sigma_kms, oii_shift, nev_shift = 120., 60., -50.
    lines = [(5008.240, 10., 0.), (4960.295, 10. / 2.9643, 0.),
             (3729.874, 5., oii_shift), (3727.092, 4., oii_shift),
             (3426.85, 5., nev_shift), (3346.79, 0.3789 * 5., nev_shift)]

    stackfile = os.path.join(outdir, f'stack-doublets{len(faint)}.fits')
    copyfile(filenames['stackfile'], stackfile)
    with fitsio.FITS(stackfile, 'rw') as F:
        wave = F['WAVE'].read()
        flux = F['FLUX'].read()
        res = Resolution(F['RES'].read()[0].astype('f8'))
        for restwave, amp, vshift in lines:
            linewave = restwave * (1. + vshift / C_LIGHT)
            sigma = sigma_kms / C_LIGHT * linewave
            flux[0, :] += res.dot(amp * np.exp(-0.5 * ((wave - linewave) / sigma)**2))
        F['FLUX'].write(flux)

    outfile = os.path.join(outdir, f'stackfit-doublets{len(faint)}.fits')
    cmd = f'stackfit {stackfile} -o {outfile} --templates {templates} --nmonte 0'
    stackfit(args=parse(options=cmd.split()[1:]))

    data = fitsio.read(outfile, ext='FASTSPEC')[0]
    assert data['DELTA_KINENDOF'] > 0
    assert np.isclose(data['OII_3729_VSHIFT'] - data['OIII_5007_VSHIFT'], oii_shift, rtol=0., atol=5.)
    assert np.isclose(data['NEV_3426_VSHIFT'] - data['OIII_5007_VSHIFT'], nev_shift, rtol=0., atol=5.)
    assert np.isclose(data['OII_DOUBLET_RATIO'], 0.8, rtol=0., atol=0.05)
    for line, ref in (('OII_3726', 'OII_3729'), ('NEV_3346', 'NEV_3426')):
        assert data[f'{line}_VSHIFT'] == data[f'{ref}_VSHIFT']
        assert data[f'{line}_SIGMA'] == data[f'{ref}_SIGMA'] == data['OIII_5007_SIGMA']


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_doublet_ratios(fastspec_output, fastspec_hii_output):
    """The two lines of a doublet have the same kinematics, and every ratio is
    line / ref, whether it is fixed (with zero inverse variance) or free."""
    from importlib import resources
    from fastspecfit.emlines import EmlineConstraints
    from fastspecfit.io import read_fastspecfit

    for outfile, basename in ((fastspec_output, 'emline-constraints.yaml'),
                              (fastspec_hii_output, 'emline-constraints-hii.yaml')):
        constraints = EmlineConstraints(str(resources.files('fastspecfit').joinpath('data', basename)))
        data = read_fastspecfit(outfile).fastfit[0]
        nfit = 0
        for entry in constraints.amplitude_fixed + constraints.doublet_ratios:
            line, ref = entry['line'].upper(), entry['ref'].upper()
            if data[f'{line}_SIGMA'] == 0. or data[f'{ref}_SIGMA'] == 0.:
                continue # out of range
            nfit += 1
            for col in ('VSHIFT', 'SIGMA'):
                assert data[f'{line}_{col}'] == data[f'{ref}_{col}'], (line, col)
            if 'param_name' not in entry:
                continue
            ratio = entry['param_name'].upper()
            if entry in constraints.amplitude_fixed:
                assert np.isclose(data[ratio], entry['factor'], rtol=2e-3), ratio
                assert data[f'{ratio}_IVAR'] == 0., ratio
            if data[f'{ref}_MODELAMP'] != 0.:
                assert np.isclose(data[f'{line}_MODELAMP'] / data[f'{ref}_MODELAMP'], data[ratio], rtol=5e-3), ratio
        assert nfit >= 8


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastspec(fastspec_output):
    """Test that fastspec produces a valid output file."""
    import fitsio
    assert os.path.exists(fastspec_output)
    fits = fitsio.FITS(fastspec_output)
    assert fits[0].read_header()['FLUXCAL'] == 0.05
    for hdu in fits:
        if hdu.has_data():
            assert(hdu.get_extname() in ['METADATA', 'SPECPHOT', 'FASTSPEC', 'MODELS'])


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastqso(fastqso_output):
    """fastqso uses its own line list and fits every component with data."""
    import fitsio
    from desiutil.depend import getdep
    from fastspecfit.io import read_fastspecfit
    header = fitsio.read_header(fastqso_output)
    assert header['FITMODE'] == 'fastqso'
    assert header['FLUXCAL'] == 0. # not the default of fastspec
    assert getdep(header, 'CONSTRAINTS_FILE').endswith('emline-constraints-qso.yaml')
    specphot, lines = [fitsio.read(fastqso_output, ext) for ext in ('SPECPHOT', 'FASTSPEC')]
    assert 'VDISP' not in specphot.dtype.names
    assert {'NARROW_BALMER_SNR', 'HEII_1640_FLUX', 'CIV_1549_WING_FLUX', 'CIV_1549_TOTAL_FWHM'} <= set(lines.dtype.names)
    for col in ('PL_SLOPE', 'PL_FLUX', 'FE_UV_FLUX', 'BALMERCONT_FLUX', 'HOTDUST_FLUX', 'WARMDUST_FLUX'):
        assert np.all(specphot[f'{col}_IVAR'] > 0.), col
    assert header['FETEMPL'] in ('DESI', 'COMBINED')
    assert np.allclose(np.sum(specphot['HOST_COEFF'], axis=1), specphot['HOST_FLUX_4200'])
    # not covered at this redshift, so it is not measured
    assert np.all(specphot['FE_OPT_FLUX_IVAR'] == 0.)

    # the artificial trough is masked, and is the only significant absorption (the
    # ends are not exact because the spectrum is noisy)
    absorption = read_fastspecfit(fastqso_output, read_absorption=True).absorption
    strong = absorption[absorption['EW'] * np.sqrt(absorption['EW_IVAR']) > 20.]
    assert len(strong) == 1
    assert np.isclose(strong['WAVEMIN'][0], 5830., atol=30.)
    assert np.isclose(strong['WAVEMAX'][0], 5940., atol=30.)
    assert np.isclose(strong['EW'][0], 110. / 2.2, rtol=0.2) # rest frame
    assert specphot['NPIX_ABSORBED'][0] > 120


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastspec_hii_morelines(fastspec_hii_output):
    """The HII-region maximal line list (81 lines) exceeds the FITS 999-column
    limit, triggering the FASTSPEC/MORELINES HDU split (see issue #236)."""
    import fitsio
    from fastspecfit.io import read_fastspecfit, MAX_FASTSPEC_COLUMNS, MORELINES_IDCOLS

    fits = fitsio.FITS(fastspec_hii_output)
    extnames = [fits[i].get_extname() for i in range(1, len(fits))]
    assert 'MORELINES' in extnames

    fastspec_cols = fits['FASTSPEC'].get_colnames()
    morelines_cols = fits['MORELINES'].get_colnames()
    assert len(fastspec_cols) <= MAX_FASTSPEC_COLUMNS
    assert len(morelines_cols) <= MAX_FASTSPEC_COLUMNS
    assert 'TARGETID' in morelines_cols

    # a known strong line stays in FASTSPEC; a known weak/auroral line moves
    # to MORELINES
    assert 'OIII_5007_AMP' in fastspec_cols
    assert 'HEI_4471_AMP' in morelines_cols
    assert 'HEI_4471_AMP' not in fastspec_cols

    # reading transparently merges FASTSPEC+MORELINES back into one table
    fastfit = read_fastspecfit(fastspec_hii_output).fastfit
    idcols_in_morelines = [c for c in morelines_cols if c in MORELINES_IDCOLS]
    expected_ncols = len(fastspec_cols) + len(morelines_cols) - len(idcols_in_morelines)
    assert len(fastfit.colnames) == expected_ncols
    assert 'HEI_4471_AMP' in fastfit.colnames
    assert 'OIII_5007_AMP' in fastfit.colnames
    assert np.all(np.isfinite(fastfit['HEI_4471_AMP']))


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastspec_fixedvdisp(fastspec_fixedvdisp_output):
    """--vdisp-bounds 0 0 fixes the convolution kernel to 0 (native template
    resolution): VDISP == SIGMA_C3K and VDISP_IVAR == 0 (see issue #266)."""
    import fitsio
    from fastspecfit.templates import Templates
    data = fitsio.read(fastspec_fixedvdisp_output, ext='SPECPHOT')
    assert np.allclose(data['VDISP'], Templates.SIGMA_C3K, atol=0.01)
    assert np.all(data['VDISP_IVAR'] == 0.)


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastspec_fixedtauv(fastspec_fixedtauv_output):
    """--tauv-bounds 0.3 0.3 fixes tau(V): TAUV == 0.3, TAUV_IVAR == 0, and
    the bounds are recorded in the primary header. The dust slope is fitted."""
    import fitsio
    data = fitsio.read(fastspec_fixedtauv_output, ext='SPECPHOT')
    assert np.allclose(data['TAUV'], 0.3, rtol=1e-4) # rounded in the catalog
    assert np.all(data['TAUV_IVAR'] == 0.)
    assert np.all(data['LOGMSTAR'] > 0.)
    hdr = fitsio.read_header(fastspec_fixedtauv_output)
    assert hdr['TAUVBND'].strip() == '0.3,0.3'
    assert hdr['SLOPEBND'].strip() == '-1.3,-0.4'
    assert np.all((data['DUST_SLOPE'] > -1.301) & (data['DUST_SLOPE'] < -0.399))
    assert np.all(data['DUST_SLOPE'] != np.float32(-0.7))
    assert np.all(data['DUST_SLOPE_IVAR'] > 0.)
    assert np.all(data['NFREE_CONT'] == data['COEFF'].shape[1] + 1)


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastphot_notauv(fastphot_notauv_output, fastphot_output):
    """--tauv-bounds 0 0 gives a dust-free fit; the default bounds are
    recorded otherwise."""
    import fitsio
    data = fitsio.read(fastphot_notauv_output, ext='SPECPHOT')
    assert np.all(data['TAUV'] == 0.)
    assert np.all(data['TAUV_IVAR'] == 0.)
    assert np.all(data['LOGMSTAR'] > 0.)
    assert fitsio.read_header(fastphot_notauv_output)['TAUVBND'].strip() == '0.0,0.0'
    assert fitsio.read_header(fastphot_output)['TAUVBND'].strip() == '0.0,2.0'


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastphot_maxtauv(fastphot_maxtauv_output):
    """The best-fitting value is written, with the minimum uncertainty, if
    tau(V) is at its upper bound in every realization (see #327)."""
    import fitsio
    from fastspecfit.modes import MIN_SIGMA
    data = fitsio.read(fastphot_maxtauv_output, ext='SPECPHOT')
    assert np.allclose(data['TAUV'], 0.02, rtol=0.01) # the solver stops just short of it
    assert np.allclose(data['TAUV_IVAR'], 1. / MIN_SIGMA['stellar']['TAUV']**2, rtol=0.01)


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_min_sigma(fastphot_output, fastspec_output, stackfit_output):
    """All the fitted parameters are measured and have credible uncertainties."""
    import fitsio
    from fastspecfit.modes import MIN_SIGMA
    for outfile in (fastphot_output, fastspec_output, stackfit_output):
        data = fitsio.read(outfile, ext='SPECPHOT')
        for col, min_sigma in MIN_SIGMA['stellar'].items():
            if col == 'DUST_SLOPE': # fixed by default
                assert np.allclose(data[col], -0.7) and np.all(data[f'{col}_IVAR'] == 0.)
                continue
            if col == 'SFR':
                min_sigma = min_sigma * 10.**data['LOGMSTAR']
            ivar = data[f'{col}_IVAR']
            assert np.all(ivar > 0.), col
            assert np.all(ivar <= 1.01 / min_sigma**2), col # rounded in the catalog


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_obsband(fastphot_output, fastspec_output, stackfit_output):
    """The absolute magnitudes can be reproduced from the observed bands."""
    import fitsio
    from fastspecfit.photometry import Photometry
    phot = Photometry()
    for outfile in (fastphot_output, fastspec_output):
        meta, data = [fitsio.read(outfile, ext=ext) for ext in ('METADATA', 'SPECPHOT')]
        for band, shift in zip(phot.absmag_bands, phot.band_shift):
            band, shift = band.upper(), f'{int(10*shift):02d}'
            obsband = phot.bands[data[f'KCORR{shift}_OBSBAND_{band}'][0]].upper()
            offset = -2.5 * np.log10(meta[f'FLUX_{obsband}'] / data[f'FLUX_SYNTH_PHOTMODEL_{obsband}'])
            assert np.allclose(data[f'ABSMAG{shift}_{band}'], data[f'ABSMAG{shift}_SYNTH_{band}'] + offset,
                               rtol=0., atol=2e-3), band

    # no photometry
    data = fitsio.read(stackfit_output, ext='SPECPHOT')
    cols = [col for col in data.dtype.names if '_OBSBAND_' in col]
    assert len(cols) == 5
    assert all(np.all(data[col] == -1) for col in cols)


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastphot_dr11(fastphot_dr11_output, fastphot_output):
    """DR11 photometry of a galaxy in the north, which has no i-band."""
    import fitsio
    meta, data = [fitsio.read(fastphot_dr11_output, ext=ext) for ext in ('METADATA', 'SPECPHOT')]
    dr9 = fitsio.read(fastphot_output, ext='SPECPHOT')
    assert meta['PHOTSYS'][0] == 'N'
    assert meta['LS_ID'][0] >> 42 == 11011
    assert meta['FLUX_I'][0] == meta['FLUX_IVAR_I'][0] == 0.
    assert data['FLUX_SYNTH_PHOTMODEL_I'][0] > 0.
    assert data['NDATA_PHOT'][0] == np.sum([meta[f'FLUX_IVAR_{band}'][0] > 0. for band in
                                            ('G', 'R', 'Z', 'W1', 'W2', 'W3', 'W4')])
    assert not any(data[col][0] == 2 for col in data.dtype.names if '_OBSBAND_' in col) # i-band
    assert np.isclose(data['LOGMSTAR'][0], dr9['LOGMSTAR'][0], rtol=0., atol=0.3)


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_photometry_cuts(fastphot_output, fastspec_output, fastphot_dr11_output,
                         fastphot_cuts_output, stackfit_output):
    """The bands in PHOT_FITBITS are the ones which were fit."""
    import fitsio
    expected = {fastphot_output: 0b0111111, fastspec_output: 0b0111111, # FRACFLUX_W4=0.54
                fastphot_dr11_output: 0b11111011,                       # no i-band in the north
                fastphot_cuts_output[0]: 0b0001111, stackfit_output: 0}
    for outfile, fitbits in expected.items():
        data = fitsio.read(outfile, ext='SPECPHOT')
        assert np.all(data['PHOT_FITBITS'] == fitbits), outfile
        assert np.all(data['NDATA_PHOT'] == fitbits.bit_count()), outfile

    # The photometry in the catalog does not depend on the cuts, but an
    # excluded band is not used for the K-corrections.
    meta, cuts_meta = [fitsio.read(outfile, ext='METADATA') for outfile in (fastphot_output, fastphot_cuts_output[0])]
    assert np.array_equal(meta, cuts_meta)
    assert np.all(meta['FLUX_IVAR_W2'] > 0.)
    data, cuts = [fitsio.read(outfile, ext='SPECPHOT') for outfile in (fastphot_output, fastphot_cuts_output[0])]
    assert data['KCORR01_OBSBAND_W1'][0] == 4 # W2
    assert cuts['KCORR01_OBSBAND_W1'][0] == 3 # W1


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_stackfit_notauv(stackfit_notauv_output):
    """With tau(V) fixed to zero the velocity dispersion is still fitted."""
    import fitsio
    data = fitsio.read(stackfit_notauv_output, ext='SPECPHOT')
    assert np.all(data['TAUV'] == 0.)
    assert np.all(data['TAUV_IVAR'] == 0.)
    assert np.all(data['VDISP_IVAR'] > 0.)


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastspec_smooth_options(fastspec_smooth_output, fastspec_output,
                                 filenames, templates, outdir):
    """--smooth-knot-spacing changes the smooth continuum, is
    recorded in the primary header, and are honored by fastqa."""
    import fitsio
    from pathlib import Path
    from fastspecfit.qa import fastqa, parse as qa_parse

    hdr = fitsio.read_header(fastspec_smooth_output)
    assert hdr['SMKNOTS'] == 500
    hdr = fitsio.read_header(fastspec_output)
    assert hdr['SMKNOTS'] == 800

    models = fitsio.read(fastspec_smooth_output, ext='MODELS')
    models_default = fitsio.read(fastspec_output, ext='MODELS')
    assert models.shape == models_default.shape
    assert not np.allclose(models[:, 1, :], models_default[:, 1, :]) # smooth continuum
    assert np.allclose(models[:, 0, :], models_default[:, 0, :])     # continuum

    qa_outdir = str(outdir / 'qa_fastspec_smooth')
    cmd = (f'fastqa {fastspec_smooth_output} '
           f'--redrockfiles {filenames["redrockfile"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--templates {templates} --outdir {qa_outdir} --overwrite')
    fastqa(args=qa_parse(options=cmd.split()[1:]))
    assert len(list(Path(qa_outdir).glob('*.png'))) > 0


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_sfr_values(fastspec_output, fastphot_output):
    """SFR in SPECPHOT must be finite and non-negative for all objects."""
    import fitsio
    for outfile in [fastspec_output, fastphot_output]:
        data = fitsio.read(outfile, ext='SPECPHOT')
        assert 'SFR' in data.dtype.names
        assert np.all(data['SFR'] >= 0), f'negative SFR in {outfile}'
        assert np.all(np.isfinite(data['SFR'])), f'non-finite SFR in {outfile}'


# ---------------------------------------------------------------------------
# QA integration tests
# ---------------------------------------------------------------------------

@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_qa_fastphot(fastphot_output, filenames, templates, outdir):
    """Test that fastqa runs and produces output for a fastphot file."""
    from pathlib import Path
    from fastspecfit.qa import fastqa, parse as qa_parse
    qa_outdir = str(outdir / 'qa_fastphot')
    cmd = (f'fastqa {fastphot_output} '
           f'--redrockfiles {filenames["redrockfile"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--templates {templates} --outdir {qa_outdir} --overwrite')
    fastqa(args=qa_parse(options=cmd.split()[1:]))
    assert len(list(Path(qa_outdir).glob('*.png'))) > 0


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
@pytest.mark.parametrize('older', [False, True])
def test_qa_excluded_bands(fastphot_cuts_output, filenames, templates, outdir, monkeypatch, older):
    """Only bands excluded by FRACFLUX are crossed out, and never in older
    catalogs, which do not have PHOT_FITBITS."""
    from astropy.table import Table
    from astropy.io import fits
    from matplotlib.axes import Axes
    from fastspecfit.qa import fastqa, parse as qa_parse

    outfile, fphotofile = fastphot_cuts_output
    if older:
        with fits.open(outfile) as hdus:
            specphot = Table(hdus['SPECPHOT'].data)
            specphot.remove_column('PHOT_FITBITS')
            hdus['SPECPHOT'] = fits.BinTableHDU(specphot, name='SPECPHOT')
            outfile = str(outdir / 'fastphot-older.fits')
            hdus.writeto(outfile, overwrite=True)

    crosses = []
    plot = Axes.plot
    def _plot(self, *args, **kwargs):
        if any(isinstance(arg, str) and arg == 'x' for arg in args):
            crosses.extend(np.asarray(args[0]))
        return plot(self, *args, **kwargs)
    monkeypatch.setattr(Axes, 'plot', _plot)

    fastqa(args=qa_parse(options=[
        outfile, '--redrockfiles', str(filenames['redrockfile']), '--mapdir', str(filenames['mapdir']),
        '--fphotodir', str(filenames['fphotodir']), '--fphotofile', fphotofile, '--templates', str(templates),
        '--outdir', str(outdir / f'qa_excluded_{older}'), '--overwrite']))
    assert np.allclose(crosses, [] if older else [4.6, 22.], atol=1.) # W2 and W4 (micron)


def test_wrong_files(filenames, outdir, capsys):
    """The fitting exits immediately if the input or output files are wrong."""
    from fastspecfit.fastspecfit import fastphot

    catalog = outdir / 'fastphot-wrong.fits'
    catalog.touch()
    for infile, outfile, message in (
            ('nonexistent/redrock-0.fits', outdir / 'wrong.fits', 'nonexistent/redrock-0.fits'),
            (catalog, outdir / 'wrong.fits', 'use fastqa'),
            (filenames['redrockfile'], outdir, 'not a directory')):
        with pytest.raises(SystemExit) as err:
            fastphot(args=[str(infile), '-o', str(outfile)])
        assert err.value.code == 1
        assert message in capsys.readouterr().out


def test_qa_wrong_files(filenames, fastphot_output, outdir, capsys):
    """fastqa exits immediately if the redrock files cannot be found, or if the
    input is one of them instead of a catalog."""
    from fastspecfit.qa import fastqa
    for infile, message in ((fastphot_output, '--redrockfiles'), (filenames['redrockfile'], 'use, e.g., fastspec')):
        with pytest.raises(SystemExit) as err:
            fastqa(args=[str(infile), '--redux_dir', str(outdir / 'nonexistent'),
                         '--outdir', str(outdir / 'qa_wrong')])
        assert err.value.code == 1
        assert message in capsys.readouterr().out


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_qa_constraintsfile(fastphot_output, filenames, templates, outdir):
    """Test that fastqa accepts a custom --constraintsfile argument."""
    from pathlib import Path
    from importlib import resources
    from fastspecfit.qa import fastqa, parse as qa_parse
    constraintsfile = str(resources.files('fastspecfit').joinpath('data/emline-constraints.yaml'))
    qa_outdir = str(outdir / 'qa_constraintsfile')
    cmd = (f'fastqa {fastphot_output} '
           f'--redrockfiles {filenames["redrockfile"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--templates {templates} --constraintsfile {constraintsfile} '
           f'--outdir {qa_outdir} --overwrite')
    fastqa(args=qa_parse(options=cmd.split()[1:]))
    assert len(list(Path(qa_outdir).glob('*.png'))) > 0


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
@pytest.mark.parametrize('output', ['fastspec_output', 'fastqso_output'])
def test_qa_fastspec(output, request, filenames, templates, outdir):
    """Test that fastqa runs and produces output for a fastspec or fastqso file."""
    from pathlib import Path
    from fastspecfit.qa import fastqa, parse as qa_parse
    qa_outdir = str(outdir / f'qa_{output}')
    cmd = (f'fastqa {request.getfixturevalue(output)} '
           f'--redrockfiles {filenames["redrockfile"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--templates {templates} --outdir {qa_outdir} --overwrite')
    fastqa(args=qa_parse(options=cmd.split()[1:]))
    assert len(list(Path(qa_outdir).glob('*.png'))) > 0


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
@pytest.mark.parametrize('output', ['fastspec_output', 'fastspec_fixedvdisp_output'])
def test_qa_vdisp(output, request, filenames, templates, outdir, monkeypatch):
    """The QA model is not broadened twice by the resolution of the templates."""
    import fitsio
    from fastspecfit import continuum
    from fastspecfit.qa import fastqa, parse as qa_parse
    from fastspecfit.templates import Templates

    kernels = []
    build = continuum.build_stellar_continuum

    def _build(*args, **kwargs):
        wave, model = build(*args, **kwargs)
        assert np.all(np.isfinite(model))
        kernels.append(kwargs['vdisp'])
        return wave, model

    monkeypatch.setattr(continuum, 'build_stellar_continuum', _build)
    outfile = request.getfixturevalue(output)
    cmd = (f'fastqa {outfile} --redrockfiles {filenames["redrockfile"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--templates {templates} --outdir {outdir / ("qa_vdisp_" + output)} --overwrite')
    fastqa(args=qa_parse(options=cmd.split()[1:]))
    vdisp = fitsio.read(outfile, ext='SPECPHOT', columns='VDISP')
    # the models of the photometry and spectrum of each object
    assert len(kernels) == 2 * len(vdisp)
    assert np.allclose(np.hypot(kernels, Templates.SIGMA_C3K), np.repeat(vdisp, 2), atol=0.01)


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_fastspec_suprime(fastspec_suprime_output, suprime_filenames):
    """Test fastspec with an external photometric catalog (Suprime/HSC mode)."""
    import fitsio
    assert os.path.exists(fastspec_suprime_output)
    fits = fitsio.FITS(fastspec_suprime_output)
    for hdu in fits:
        if hdu.has_data():
            assert hdu.get_extname() in ['METADATA', 'SPECPHOT', 'FASTSPEC', 'MODELS']
    meta = fitsio.read(fastspec_suprime_output, ext='METADATA')
    assert meta['TARGETID'][0] == suprime_filenames['targetid']


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_qa_stackfit(stackfit_output, filenames, templates, outdir):
    """Test that fastqa runs and produces output for a stackfit file."""
    from pathlib import Path
    from fastspecfit.qa import fastqa, parse as qa_parse
    qa_outdir = str(outdir / 'qa_stackfit')
    cmd = (f'fastqa {stackfit_output} '
           f'--redrockfiles {filenames["stackfile"]} '
           f'--templates {templates} --outdir {qa_outdir} --overwrite')
    fastqa(args=qa_parse(options=cmd.split()[1:]))
    assert len(list(Path(qa_outdir).glob('*.png'))) > 0


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
@pytest.mark.parametrize('zcat', [None, 1e-4])
def test_qa_header_options(fastspec_nondefault_output, filenames, templates, outdir, monkeypatch, zcat):
    """fastqa gets the non-default fitting options from the header, and keeps
    the objects which are below the default minimum redshift."""
    import fastspecfit.io as io
    from fastspecfit.qa import fastqa
    from fastspecfit.singlecopy import sc_data

    if zcat is not None:
        read_fastspecfit = io.read_fastspecfit

        def _read(*args, **kwargs):
            cat = read_fastspecfit(*args, **kwargs)
            cat.meta['Z'] = zcat
            return cat

        monkeypatch.setattr(io, 'read_fastspecfit', _read)

    # stop before reading the spectra
    kwargs = {}

    def _gather_metadata(self, **kw):
        kwargs.update(kw)
        raise FileNotFoundError

    monkeypatch.setattr(io.DESISpectra, 'gather_metadata', _gather_metadata)
    with pytest.raises(SystemExit):
        fastqa(args=[fastspec_nondefault_output, '--redrockfiles', str(filenames['redrockfile']),
                     '--mapdir', str(filenames['mapdir']), '--fphotodir', str(filenames['fphotodir']),
                     '--templates', templates, '--outdir', str(outdir / 'qa_nondefault'), '--overwrite'])

    assert sc_data.cosmology.omega_m == 0.25
    assert sc_data.templates.vdisp_nominal == 220.
    assert 'oiii_5007_wing' in sc_data.emlines.table['name']
    assert kwargs['use_quasarnet'] is False
    assert kwargs['zmin'] == 1e-3 if zcat is None else kwargs['zmin'] < zcat


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_smooth_continuum_columns(fastspec_output, fastspec_smooth_output, stackfit_output):
    """The width of the columns depends on the knot spacing and wavelengths."""
    import fitsio
    for outfile, nknots in ((fastspec_output, {'B': 4, 'R': 3, 'Z': 4}),
                            (fastspec_smooth_output, {'B': 5, 'R': 5, 'Z': 6}),
                            (stackfit_output, {'BRZ': None})):
        data = fitsio.read(outfile, 'FASTSPEC')
        for cam, nknot in nknots.items():
            knots, coeff = data[f'SMOOTHKNOTS_{cam}'], data[f'SMOOTHCOEFF_{cam}']
            assert coeff.shape[1] == knots.shape[1] + 2
            if nknot is not None:
                assert knots.shape[1] == nknot
            ndof = data[f'DELTA_SMOOTHNDOF_{cam}'][0]
            assert ndof >= 4
            assert np.count_nonzero(knots[0]) == ndof - 2
            assert np.all(np.diff(knots[0][:ndof - 2]) > 0.)
            assert np.all(coeff[0][ndof:] == 0.)


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_write_models(fastspec_output, stackfit_output):
    """The MODELS extension is optional, and off by default."""
    import fitsio
    from fastspecfit.io import read_fastspecfit
    assert 'MODELS' in fitsio.FITS(fastspec_output)
    assert 'MODELS' not in fitsio.FITS(stackfit_output)
    assert read_fastspecfit(stackfit_output, read_models=True).models is None


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_cosmology_header(fastspec_output, fastspec_nondefault_output):
    import fitsio
    hdr = fitsio.read_header(fastspec_output)
    assert hdr['COSMO'] == 'DESI' and 'OMEGAM' not in hdr
    hdr = fitsio.read_header(fastspec_nondefault_output)
    assert hdr['COSMO'] == 'flatLCDM' and hdr['OMEGAM'] == 0.25


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_read_fastspecfit(fastspec_output, fastphot_output):
    """The catalog object, and chi2 statistics which agree with the reduced chi2."""
    from fastspecfit.io import read_fastspecfit

    cat = read_fastspecfit(fastspec_output, read_models=True)
    assert cat.mode.name == 'fastspec'
    assert len(cat.meta) == len(cat.specphot) == len(cat.fastfit) == len(cat.models)
    spec = cat.specphot[0]
    assert not any(col.startswith('RCHI2') for col in cat.specphot.colnames)
    assert spec['CHI2'] > 0.
    for fit in ('LINE', 'CONT'):
        assert spec[f'CHI2_{fit}'] > 0.
        assert 0 < spec[f'NFREE_{fit}'] < spec[f'NDATA_{fit}']
    assert 0 < spec['NDATA_PHOT'] < spec['NDATA_CONT']
    assert 0. < spec['CHI2_PHOT'] < spec['CHI2_CONT']
    assert read_fastspecfit(fastspec_output).models is None

    cat = read_fastspecfit(fastphot_output, read_models=True)
    assert cat.mode.name == 'fastphot'
    assert cat.fastfit is None and cat.models is None
    assert cat.specphot['CHI2_PHOT'][0] > 0.
    assert 'CHI2_CONT' not in cat.specphot.colnames

    # not a tuple, so that old code fails instead of misassigning the results
    with pytest.raises(TypeError):
        meta, specphot, fastfit, coadd_type, fastphot = cat

    assert read_fastspecfit('missing.fits').specphot is None


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_output_precision(fastspec_output):
    """The measurements are rounded and the coefficients are not."""
    from fastspecfit.io import (NBITS_CHI2, NBITS_DEFAULT, NBITS_IVAR, NBITS_LOG,
                                read_fastspecfit)
    from fastspecfit.util import round_mantissa

    cat = read_fastspecfit(fastspec_output)
    for table in (cat.specphot, cat.fastfit):
        for name in table.colnames:
            if 'IVAR' in name.split('_'):
                assert np.array_equal(round_mantissa(table[name], NBITS_IVAR), table[name]), name

    for name, nbits in (('VDISP', NBITS_DEFAULT), ('LOGMSTAR', NBITS_LOG), ('CHI2', NBITS_CHI2)):
        assert np.array_equal(round_mantissa(cat.specphot[name], nbits), cat.specphot[name]), name
    for name in ('OIII_5007_FLUX', 'HALPHA_AMP'):
        assert np.array_equal(round_mantissa(cat.fastfit[name], NBITS_DEFAULT), cat.fastfit[name]), name

    coeff = np.asarray(cat.specphot['COEFF'])
    assert not np.array_equal(round_mantissa(coeff, NBITS_LOG), coeff)
