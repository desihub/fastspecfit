"""
fastspecfit.test.test_io
========================
Unit tests for pure, file-I/O-free functions in io.py:
  - select()         — filter metadata/specphot tables by healpix / tile / night
  - get_qa_filename() — build QA PNG filenames from metadata

The heavy I/O methods (DESISpectra.read, write_fastspecfit, etc.) are
covered by the integration tests in test_fastspecfit.py.
"""
import os
import numpy as np
import pytest
from astropy.table import Table


# ── shared fixtures ───────────────────────────────────────────────────────────

@pytest.fixture(scope='module')
def healpix_tables():
    """Small metadata + specphot Tables with healpix-coadd columns."""
    meta = Table({
        'TARGETID': np.array([1, 2, 3, 4, 5]),
        'HEALPIX':  np.array([100, 200, 100, 300, 200]),
        'SURVEY':   ['main', 'main', 'sv3', 'main', 'sv3'],
        'PROGRAM':  ['bright', 'dark', 'bright', 'dark', 'bright'],
    })
    specphot = Table({'FLUX': np.ones(5)})
    return meta, specphot


@pytest.fixture(scope='module')
def tile_tables():
    """Small metadata + specphot Tables with tile-coadd columns."""
    meta = Table({
        'TARGETID': np.array([10, 20, 30, 40]),
        'TILEID':   np.array([1000, 1000, 2000, 2000]),
        'NIGHT':    np.array([20230101, 20230101, 20230202, 20230303]),
    })
    specphot = Table({'FLUX': np.ones(4)})
    return meta, specphot


@pytest.fixture(scope='module')
def healpix_row():
    """Single astropy Row with healpix columns for get_qa_filename tests."""
    t = Table({
        'SURVEY':   ['main'],
        'PROGRAM':  ['bright'],
        'HEALPIX':  [42],
        'TARGETID': [999],
    })
    return t[0]


@pytest.fixture(scope='module')
def tile_row():
    """Single astropy Row with tile/night columns."""
    t = Table({
        'TILEID':   [1234],
        'NIGHT':    [20230101],
        'EXPID':    [56789],
        'TARGETID': [888],
    })
    return t[0]


@pytest.fixture(scope='module')
def stacked_row():
    """Single astropy Row with STACKID column."""
    t = Table({'STACKID': [7]})
    return t[0]


# ── select: healpix mode ──────────────────────────────────────────────────────

class TestSelectHealpix:

    def _call(self, meta, specphot, **kwargs):
        from fastspecfit.io import select
        return select(meta, specphot, coadd_type='healpix', **kwargs)

    def test_no_filter_keeps_all(self, healpix_tables):
        meta, sp = healpix_tables
        out_meta, out_sp, out_ff = self._call(meta, sp)
        assert len(out_meta) == len(meta)

    def test_single_healpixel_filter(self, healpix_tables):
        meta, sp = healpix_tables
        out_meta, out_sp, _ = self._call(meta, sp, healpixels=['100'])
        assert len(out_meta) == 2
        assert np.all(out_meta['HEALPIX'] == 100)

    def test_multiple_healpixels(self, healpix_tables):
        meta, sp = healpix_tables
        out_meta, out_sp, _ = self._call(meta, sp, healpixels=['100', '300'])
        assert len(out_meta) == 3
        assert set(out_meta['HEALPIX'].tolist()) == {100, 300}

    def test_nonexistent_healpixel_returns_empty(self, healpix_tables):
        meta, sp = healpix_tables
        out_meta, out_sp, _ = self._call(meta, sp, healpixels=['9999'])
        assert len(out_meta) == 0

    def test_return_index_gives_array(self, healpix_tables):
        meta, sp = healpix_tables
        idx = self._call(meta, sp, healpixels=['200'], return_index=True)
        assert isinstance(idx, np.ndarray)
        assert np.all(meta['HEALPIX'][idx] == 200)

    def test_fastfit_filtered_in_sync(self, healpix_tables):
        meta, sp = healpix_tables
        fastfit = Table({'VAL': np.arange(len(meta))})
        out_meta, out_sp, out_ff = self._call(meta, sp, fastfit=fastfit,
                                              healpixels=['100'])
        assert len(out_ff) == len(out_meta)

    def test_specphot_filtered_in_sync(self, healpix_tables):
        meta, sp = healpix_tables
        out_meta, out_sp, _ = self._call(meta, sp, healpixels=['300'])
        assert len(out_sp) == len(out_meta)


# ── select: tile mode ─────────────────────────────────────────────────────────

class TestSelectTile:

    def _call(self, meta, specphot, **kwargs):
        from fastspecfit.io import select
        return select(meta, specphot, coadd_type='cumulative', **kwargs)

    def test_no_filter_keeps_all(self, tile_tables):
        meta, sp = tile_tables
        out_meta, out_sp, _ = self._call(meta, sp)
        assert len(out_meta) == len(meta)

    def test_tile_filter_only(self, tile_tables):
        meta, sp = tile_tables
        out_meta, _, _ = self._call(meta, sp, tiles=['1000'])
        assert len(out_meta) == 2
        assert np.all(out_meta['TILEID'] == 1000)

    def test_night_filter_only(self, tile_tables):
        meta, sp = tile_tables
        out_meta, _, _ = self._call(meta, sp, nights=['20230101'])
        assert len(out_meta) == 2
        assert np.all(out_meta['NIGHT'] == 20230101)

    def test_tile_and_night_filter(self, tile_tables):
        meta, sp = tile_tables
        out_meta, _, _ = self._call(meta, sp, tiles=['1000'], nights=['20230101'])
        assert len(out_meta) == 2

    def test_tile_and_night_no_intersection(self, tile_tables):
        """Tile 2000 + night 20230101 don't overlap → empty result."""
        meta, sp = tile_tables
        out_meta, _, _ = self._call(meta, sp, tiles=['2000'], nights=['20230101'])
        assert len(out_meta) == 0

    def test_return_index_tile_filter(self, tile_tables):
        meta, sp = tile_tables
        idx = self._call(meta, sp, tiles=['2000'], return_index=True)
        assert np.all(meta['TILEID'][idx] == 2000)


# ── get_qa_filename ───────────────────────────────────────────────────────────

class TestGetQaFilename:

    def _call(self, metadata, coadd_type, **kwargs):
        from fastspecfit.io import get_qa_filename
        return get_qa_filename(metadata, coadd_type, **kwargs)

    def test_healpix_default_prefix(self, healpix_row):
        fn = self._call(healpix_row, 'healpix')
        assert fn.endswith('.png')
        assert 'fastspec' in fn
        assert 'main' in fn
        assert 'bright' in fn
        assert '42' in fn
        assert '999' in fn

    def test_custom_coadd_type_same_as_healpix(self, healpix_row):
        fn_hp  = self._call(healpix_row, 'healpix')
        fn_cus = self._call(healpix_row, 'custom')
        assert fn_hp == fn_cus

    def test_fastphot_prefix(self, healpix_row):
        fn = self._call(healpix_row, 'healpix', mode='fastphot')
        assert fn.startswith('./fastphot')

    def test_custom_outprefix(self, healpix_row):
        fn = self._call(healpix_row, 'healpix', outprefix='myprefix')
        assert 'myprefix' in fn

    def test_custom_outdir(self, healpix_row, tmp_path):
        fn = self._call(healpix_row, 'healpix', outdir=str(tmp_path))
        assert fn.startswith(str(tmp_path))

    def test_cumulative(self, tile_row):
        fn = self._call(tile_row, 'cumulative')
        assert 'cumulative' in fn
        assert '1234' in fn
        assert '888' in fn

    def test_pernight(self, tile_row):
        fn = self._call(tile_row, 'pernight')
        assert '20230101' in fn
        assert '888' in fn

    def test_perexp(self, tile_row):
        fn = self._call(tile_row, 'perexp')
        assert '56789' in fn
        assert '888' in fn

    def test_stacked(self, stacked_row):
        fn = self._call(stacked_row, 'stacked')
        assert 'stacked' in fn
        assert '7' in fn

    def test_unknown_coadd_type_raises(self, healpix_row):
        with pytest.raises(ValueError):
            self._call(healpix_row, 'bogus_type')

    def test_table_input_returns_list(self, healpix_row):
        """Passing a multi-row Table returns a list of filenames."""
        t = Table({
            'SURVEY':   ['main', 'sv3'],
            'PROGRAM':  ['dark', 'bright'],
            'HEALPIX':  [10, 20],
            'TARGETID': [1, 2],
        })
        result = self._call(t, 'healpix')
        assert isinstance(result, list)
        assert len(result) == 2


# ── read_fastspec_table() ─────────────────────────────────────────────────────

class TestLegacyColumns:
    """Older catalogs mislabeled H8 as H6; the columns are renamed on read."""

    @pytest.fixture
    def legacy_file(self, tmp_path):
        import fitsio
        data = np.zeros(3, dtype=[('HBETA_FLUX', 'f4'), ('H6_FLUX', 'f4'),
                                  ('H6_BROAD_FLUX', 'f4')])
        data['H6_FLUX'] = 1.
        data['H6_BROAD_FLUX'] = 2.
        filename = str(tmp_path / 'fastspec-legacy.fits')
        fitsio.write(filename, data, extname='FASTSPEC')
        return filename

    def test_renamed_on_read(self, legacy_file):
        import fitsio
        from fastspecfit.io import read_fastspec_table
        with fitsio.FITS(legacy_file) as F:
            fastfit = read_fastspec_table(F)
        assert fastfit.colnames == ['HBETA_FLUX', 'H8_FLUX', 'H8_BROAD_FLUX']
        assert np.all(fastfit['H8_FLUX'] == 1.)
        assert np.all(fastfit['H8_BROAD_FLUX'] == 2.)

    @pytest.mark.parametrize('prefix', ['H6', 'H8'])
    def test_requested_columns(self, legacy_file, prefix):
        import fitsio
        from fastspecfit.io import read_fastspec_table
        with fitsio.FITS(legacy_file) as F:
            fastfit = read_fastspec_table(F, columns=[f'{prefix}_BROAD_FLUX'])
        assert fastfit.colnames == ['H8_BROAD_FLUX']


# ── DESISpectra.read_stacked() ────────────────────────────────────────────────

class TestReadStacked:
    """Stacks must have a usable resolution matrix and only finite values."""

    def _read(self, filename, res=None, flux=None, ivar=None):
        import fitsio
        from fastspecfit.cosmo import TabulatedDESI
        from fastspecfit.io import DESISpectra
        from fastspecfit.photometry import Photometry

        npix = 50
        with fitsio.FITS(filename, 'rw', clobber=True) as F:
            F.write(np.ones((1, npix)) if flux is None else flux, extname='FLUX')
            F.write(np.ones((1, npix)) if ivar is None else ivar, extname='IVAR')
            F.write(4000. + 0.8 * np.arange(npix), extname='WAVE')
            if res is not None:
                F.write(res, extname='RES')
            F.write(np.array([(0, 0.1)], dtype=[('STACKID', 'i8'), ('Z', 'f8')]),
                    extname='STACKINFO')

        Spec = DESISpectra(phot=Photometry(fitstack=True), cosmo=TabulatedDESI())
        return Spec.read_stacked([filename])

    @pytest.fixture
    def filename(self, tmp_path):
        return str(tmp_path / 'stack.fits')

    @pytest.fixture
    def res(self):
        res = np.zeros((1, 11, 50))
        res[:, 5, :] = 1.
        return res

    def test_valid(self, filename, res):
        data, meta = self._read(filename, res=res)
        assert len(data) == len(meta) == 1

    def test_zero_ivar_allowed(self, filename, res):
        ivar = np.ones((1, 50))
        ivar[0, :10] = 0.
        data, _ = self._read(filename, res=res, ivar=ivar)
        assert np.all(data[0]['ivar0'][0][:10] == 0.)

    def test_missing_resolution_raises(self, filename):
        with pytest.raises(ValueError, match='no resolution matrix'):
            self._read(filename)

    def test_too_few_diagonals_raises(self, filename):
        with pytest.raises(ValueError, match='diagonal'):
            self._read(filename, res=np.ones((1, 1, 50)))

    @pytest.mark.parametrize('ext', ['flux', 'ivar'])
    def test_nonfinite_raises(self, filename, res, ext):
        bad = np.ones((1, 50))
        bad[0, 10] = np.nan
        with pytest.raises(ValueError, match=f'Non-finite values in the {ext.upper()}'):
            self._read(filename, res=res, **{ext: bad})


# ── DESISpectra.update_qso_redshifts ──────────────────────────────────────────

def test_update_qso_redshifts(tmp_path):
    """Only confident QuasarNet redshifts of QSO and WISE_VAR_QSO targets are
    adopted; no MgII afterburner file is needed."""
    import fitsio
    from desitarget.targetmask import desi_mask, scnd_mask
    from fastspecfit.io import DESISpectra, QNLINES

    # QSO, WISE_VAR_QSO, low-confidence WISE_VAR_QSO, and LRG
    nobj = 4
    targetid = np.arange(nobj)
    meta = Table({
        'TARGETID': targetid,
        'DESI_TARGET': np.array([desi_mask.QSO, desi_mask.SCND_ANY, desi_mask.SCND_ANY, desi_mask.LRG]),
        'BGS_TARGET': np.zeros(nobj, int),
        'MWS_TARGET': np.zeros(nobj, int),
        'SCND_TARGET': np.array([0, scnd_mask.WISE_VAR_QSO, scnd_mask.WISE_VAR_QSO, 0]),
    })
    zb = Table({'TARGETID': targetid, 'Z': np.ones(nobj), 'ZWARN': np.zeros(nobj, int),
                'SPECTYPE': ['GALAXY'] * nobj})

    qn = Table({'TARGETID': targetid, 'Z_NEW': np.full(nobj, 2.), 'ZWARN_NEW': np.full(nobj, 4),
                'IS_QSO_QN_NEW_RR': np.ones(nobj, bool)})
    for line in QNLINES:
        qn[line] = np.array([0.999, 0.999, 0.5, 0.999])
    qnfile = str(tmp_path / 'qso_qn-test.fits')
    fitsio.write(qnfile, qn.as_array(), extname='QN_RR')

    DESISpectra.update_qso_redshifts(zb, meta, qnfile, np.arange(nobj), 'loa')
    assert np.all(zb['Z'] == [2., 2., 1., 1.])
    assert np.all(zb['ZWARN'] == [4, 4, 0, 0])


# ── DESISpectra._gather_photometry ────────────────────────────────────────────

def test_missing_photometric_catalog(tmp_path):
    """The error message says how to specify a non-standard catalog."""
    from types import SimpleNamespace
    from fastspecfit.io import DESISpectra

    phot = SimpleNamespace(uniqueid_col='TARGETID', readcols=['TARGETID'],
                           fluxcols=['FLUX_R'], fluxivarcols=['FLUX_IVAR_R'], fracfluxcols=[])
    Spec = DESISpectra(phot=phot, cosmo=None, fphotodir=str(tmp_path / 'nonexistent.fits'))
    Spec.meta = [Table({'TARGETID': [1]})]
    with pytest.raises(FileNotFoundError, match='--fphotodir'):
        Spec._gather_photometry()


@pytest.mark.parametrize('suffix, ext', [('', None), ('[PHOTINFO]', 'PHOTINFO'), ('[1]', 1)])
def test_fphotodir_extension(suffix, ext):
    """The extension of the photometric catalog can be a name or a number."""
    from fastspecfit.io import DESISpectra

    Spec = DESISpectra(phot=None, cosmo=None, fphotodir=f'/path/to/catalog.fits{suffix}')
    assert Spec.fphotodir == '/path/to/catalog.fits'
    assert Spec.fphotoext == ext


@pytest.mark.parametrize('from_env', [False, True])
def test_gather_photometry_dr11(monkeypatch, from_env):
    """The DR9 identifiers and PHOTSYS from targeting are not used for DR11."""
    from importlib import resources
    from fastspecfit.io import DESISpectra
    from fastspecfit.photometry import Photometry
    import fitsio

    datadir = resources.files('fastspecfit').joinpath('test/data')
    fphotodir = str(datadir.joinpath('dr11'))
    tractor = fitsio.read(os.path.join(fphotodir, 'south', 'tractor', '036', 'tractor-0363m002.fits'))
    nobj = len(tractor)

    phot = Photometry(fphotofile=resources.files('fastspecfit').joinpath('data/legacysurvey-dr11.yaml'))
    if from_env:
        monkeypatch.setenv('FPHOTO_DIR', fphotodir)
        Spec = DESISpectra(phot=phot, cosmo=None)
    else:
        Spec = DESISpectra(phot=phot, cosmo=None, fphotodir=fphotodir)

    # the identifiers are those of a different source
    Spec.meta = [Table({
        'TARGETID': np.arange(nobj) + 1, 'TARGET_RA': tractor['ra'], 'TARGET_DEC': tractor['dec'],
        'RELEASE': np.full(nobj, 9011, '>i2'), 'BRICKID': tractor['brickid'],
        'BRICK_OBJID': np.roll(tractor['objid'], 1), 'PHOTSYS': ['N'] * nobj})]
    meta, = Spec._gather_photometry()

    assert np.array_equal(meta['LS_ID'], tractor['ls_id_dr11'])
    assert np.all(meta['PHOTSYS'] == 'S')
    for band in ('G', 'R', 'I', 'Z', 'W1'):
        assert np.array_equal(meta[f'FLUX_{band}'], tractor[f'flux_{band.lower()}'])
        assert np.all(meta[f'FLUX_IVAR_{band}'] > 0.)


# ── _check_measurements ──────────────────────────────────────────────────────

def test_check_measurements():
    """Invalid values and inverse variances are set to zero, with a warning."""
    from unittest import mock
    from fastspecfit import io
    from fastspecfit.io import create_output_table

    names = ['AGE', 'AGE_IVAR', 'ABSMAG01_SDSS_R', 'ABSMAG01_IVAR_SDSS_R',
             'ABSMAG01_SYNTH_SDSS_R', 'ABSMAG01_SYNTH_IVAR_SDSS_R', 'FLUX']
    dtype = np.dtype([('SEED', 'i8'), ('COEFF', 'f4', (2, ))] + [(name, 'f4') for name in names])
    records = np.ones(4, dtype=dtype)
    records['FLUX'] = -5. # negative values are not necessarily invalid
    good = records.copy()

    records['AGE'][0] = np.nan
    records['AGE_IVAR'][1] = -1.
    records['ABSMAG01_SDSS_R'][2] = -np.inf
    records['ABSMAG01_SYNTH_IVAR_SDSS_R'][0] = np.inf
    records['COEFF'][1, 0] = np.nan

    expected = good.copy()
    expected['AGE'][0] = expected['AGE_IVAR'][:2] = 0.
    expected['ABSMAG01_SDSS_R'][2] = expected['ABSMAG01_IVAR_SDSS_R'][2] = 0.
    expected['ABSMAG01_SYNTH_IVAR_SDSS_R'][0] = 0.
    expected['COEFF'][1, 0] = 0.

    meta = Table({'TARGETID': [11, 12, 13, 14]})
    messages = []
    with mock.patch.object(io.log, 'warning', messages.append):
        table = create_output_table(list(records), meta, {}, {})
        assert len(messages) == 5
        assert any('AGE_IVAR' in msg and '[12]' in msg for msg in messages)
        for name in dtype.names:
            assert np.array_equal(table[name], expected[name]), name

        # nothing to do
        messages.clear()
        table = create_output_table(list(good), meta, {}, {})
        assert len(messages) == 0
        for name in dtype.names:
            assert np.array_equal(table[name], good[name]), name


def test_moment_precision():
    """The first moments are wavelengths, so they need more precision."""
    from fastspecfit.io import NBITS_WAVE
    from fastspecfit.util import round_mantissa

    wave = np.linspace(3600., 9800., 1000).astype('f4')
    assert np.max(np.abs(round_mantissa(wave, NBITS_WAVE) - wave)) < 0.005
