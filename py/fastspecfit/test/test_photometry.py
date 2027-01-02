"""
fastspecfit.test.test_photometry
================================

"""
import os
import pytest
import numpy as np
import fitsio
from astropy.table import Table


@pytest.fixture
def phot():
    from fastspecfit.photometry import Photometry
    phot = Photometry()
    assert(os.path.isfile(phot.fphotofile))
    yield phot


@pytest.fixture
def phot_stacked():
    from fastspecfit.photometry import Photometry
    phot_stacked = Photometry(fitstack=True)
    yield phot_stacked


@pytest.fixture
def phot_ignore():
    from fastspecfit.photometry import Photometry
    phot_ignore = Photometry(ignore_photometry=True)
    yield phot_ignore


@pytest.fixture
def data(phot):
    from fastspecfit.cosmo import TabulatedDESI
    cosmo = TabulatedDESI()

    zwave = np.logspace(np.log10(50.), np.log10(40e4), 10000)
    zflux = np.ones_like(zwave)
    zivar = np.zeros_like(zwave) + 100.

    redshift = 0.2
    dmod = cosmo.distance_modulus(redshift)
    photsys = 'S'

    absmag_filters = np.array(['bessell-U', 'bessell-B', 'bessell-V', 'twomass-J',
                               'sdss2010-u', 'sdss2010-g', 'sdss2010-r',
                               'sdss2010-i', 'sdss2010-z', 'wise2010-W1'])

    nanomaggies = np.ones(len(phot.filters[photsys]))
    nanomaggies_ivar = np.ones_like(nanomaggies) + 100.

    data = {'zwave': zwave, 'zflux': zflux, 'zivar': zivar,
            'redshift': redshift, 'dmod': dmod, 'photsys': photsys,
            'absmag_filters': absmag_filters, 'nanomaggies': nanomaggies,
            'nanomaggies_ivar': nanomaggies_ivar}

    yield data


@pytest.fixture
def expected(phot, data):

    synth_absmag = np.array([-17.0631772 ,
                             -17.49934411, -17.98466151, -19.74184508, -16.85210932,
                             -17.43688202, -18.02971177, -18.45005832, -18.82373475,
                             -21.71275126])
    rest_nanomaggies = np.array([1.42731286,
                                 2.13297587,  3.33513103, 16.82621093, 1.17514654,
                                 2.01372938,  3.47642615,  5.12001964, 7.22340889,
                                 103.35911934])
    kcorr = np.array([-4.36832738e-01,
                      -6.69176268e-04, -1.38803532e-01,  8.47950031e-01, -6.47904968e-01,
                      -6.31308290e-02, -9.37527202e-02, -4.43827450e-01, -7.01527417e-02,
                      -9.00627082e-03])
    dn4000 = 1.078368181
    dn4000_ivar = 1201.979596

    expected = {'synth_absmag': synth_absmag, 'rest_nanomaggies': rest_nanomaggies,
                'kcorr': kcorr, 'dn4000': dn4000, 'dn4000_ivar': dn4000_ivar}

    yield expected


#def test_photometry(self):
#    from fastspecfit.photometry import Photometry
#    phot_stacked = Photometry(fitstack=True)
#    phot_ignore = Photometry(ignore_photometry=True)
#
#    self.assertTrue(os.path.isfile(self.phot.fphotofile))
#    self.assertTrue(np.all(self.phot.absmag_filters.names == self.absmag_filters))


def test_kcorr_and_absmag(phot, data, expected):
    synth_absmag, synth_maggies_rest = phot.synth_absmag(
        data['redshift'], data['dmod'], data['zwave'],
        data['zflux'])
    assert(np.all(np.isclose(synth_absmag, expected['synth_absmag'], 1e-4)))
    assert(np.all(np.isclose(1e9 * synth_maggies_rest, expected['rest_nanomaggies'], 1e-4)))

    kcorr, absmag, ivarabsmag, synth_mmaggies_obs, obsband = phot.kcorr_and_absmag(
        data['nanomaggies'], data['nanomaggies_ivar'], data['redshift'],
        data['dmod'], data['photsys'], data['zwave'], data['zflux'],
        synth_absmag, synth_maggies_rest)
    assert(np.all(np.isclose(kcorr, expected['kcorr'], 1e-4)))
    # nearest to U, B, V, J, and ugriz and W1 at z=0.1
    assert(np.all(phot.bands[obsband] == ['g', 'g', 'r', 'z', 'g', 'g', 'r', 'z', 'z', 'W1']))

    # test redshift=0.
    synth_absmag, synth_maggies_rest = phot.synth_absmag(
        0., data['dmod'], data['zwave'], data['zflux'])
    assert(np.all(synth_absmag == 0.))
    assert(np.all(synth_maggies_rest == 0.))

    kcorr, absmag, ivarabsmag, synth_maggies_obs, obsband = phot.kcorr_and_absmag(
        data['nanomaggies'], data['nanomaggies_ivar'], 0.,
        data['dmod'], data['photsys'], data['zwave'],
        data['zflux'], synth_absmag, synth_maggies_rest)
    assert(np.all(kcorr == 0.))
    assert(np.all(absmag == 0.))
    assert(np.all(ivarabsmag == 0.))
    assert(np.all(obsband == -1))
    assert(np.all(synth_maggies_obs == 0.))


def test_dn4000(phot, data, expected):
    dn4000_1, dn4000_ivar_1 = phot.get_dn4000(
        data['zwave'], data['zflux'], redshift=data['redshift'],
        rest=False)
    assert(np.isclose(dn4000_1, expected['dn4000'], 1e-4))
    assert(np.isclose(dn4000_ivar_1, 0.))

    dn4000_2, dn4000_ivar_2 = phot.get_dn4000(
        data['zwave'] / (1. + data['redshift']), data['zflux'] * (1. + data['redshift']),
        flam_ivar=data['zivar'] / (1. + data['redshift'])**2, redshift=None, rest=True)
    assert(np.isclose(dn4000_2, expected['dn4000'], 1e-4))
    assert(np.isclose(dn4000_ivar_2, expected['dn4000_ivar'], 1e-4))

    I = data['zwave'] / (1. + data['redshift']) > 3850.
    dn4000_3, dn4000_ivar_3 = phot.get_dn4000(
        data['zwave'][I] / (1. + data['redshift']), data['zflux'][I] * (1. + data['redshift']),
        flam_ivar=data['zivar'][I] / (1. + data['redshift'])**2, redshift=None, rest=True)
    assert(dn4000_3 == 0.)
    assert(dn4000_ivar_3 == 0.)


def test_dn4000_camera_overlap(phot):
    """Concatenated cameras give the same answer as the equivalent sorted
    spectrum when a Dn(4000) band lands on the R/Z overlap."""
    redshift = 0.94
    wave = np.arange(5760., 9824., 0.8)
    rng = np.random.default_rng(1)
    flux = 1. + 0.1 * rng.standard_normal(len(wave))
    ivar = np.full(len(wave), 100.)

    # Split the spectrum into overlapping cameras, each with half the
    # inverse variance in the overlap. The grids differ by round-off.
    R, Z = wave < 7620., wave > 7520.
    ivar_cam = np.where(R & Z, ivar / 2., ivar)
    dn4000, dn4000_ivar = phot.get_dn4000(
        np.hstack((wave[R], wave[Z] + 4e-10)), np.hstack((flux[R], flux[Z])),
        flam_ivar=np.hstack((ivar_cam[R], ivar_cam[Z])), redshift=redshift, rest=False)

    expected, expected_ivar = phot.get_dn4000(
        wave, flux, flam_ivar=ivar, redshift=redshift, rest=False)
    assert(expected_ivar > 0.)
    assert(np.isclose(dn4000, expected, rtol=1e-6))
    assert(np.isclose(dn4000_ivar, expected_ivar, rtol=1e-6))


@pytest.mark.parametrize('redshift', [0.2, 0.8])
def test_dn4000_ivar_matches_scatter(phot, redshift):
    """DN4000_IVAR agrees with the scatter among noise realizations."""
    wave = np.arange(3600., 9824., 0.8)
    sigma = 0.1
    ivar = np.full(len(wave), 1. / sigma**2)
    rng = np.random.default_rng(1)
    dn4000, dn4000_ivar = np.array([
        phot.get_dn4000(wave, 1. + sigma * rng.standard_normal(len(wave)),
                        flam_ivar=ivar, redshift=redshift, rest=False)
        for _ in range(1000)]).T
    assert(np.isclose(np.median(1. / np.sqrt(dn4000_ivar)), np.std(dn4000), rtol=0.1))


# ---------------------------------------------------------------------------
# gather_tractorphot
# ---------------------------------------------------------------------------

# Two synthetic Tractor sources sharing one brick, used across the tests
# below. OBJ_A and OBJ_B have different RELEASE values so that a mismatch
# between the two is unambiguous.
BRICK = '1501p020'
OBJ_A = dict(OBJID=100, BRICKID=555, RELEASE=9010, RA=150.00, DEC=2.00,
            BRICK_PRIMARY=True, FLUX_R=10.0)
OBJ_B = dict(OBJID=200, BRICKID=555, RELEASE=9011, RA=150.01, DEC=2.01,
            BRICK_PRIMARY=True, FLUX_R=20.0)


def _write_fake_tractor_brick(tractorfile, rows):
    """Write a minimal but structurally-valid Tractor brick FITS file."""
    from fastspecfit.photometry import tractorphot_datamodel

    datamodel = tractorphot_datamodel(datarelease='dr9')
    tractor = Table(np.hstack(np.repeat(datamodel, len(rows))))
    for irow, row in enumerate(rows):
        tractor['BRICKNAME'][irow] = BRICK
        for key, val in row.items():
            tractor[key][irow] = val

    os.makedirs(os.path.dirname(tractorfile), exist_ok=True)
    fitsio.write(tractorfile, tractor.as_array(), clobber=True)


@pytest.fixture
def legacysurveydir(tmp_path):
    # Naming the directory 'dr9' lets gather_tractorphot infer the data
    # release without a warning.
    legacysurveydir = tmp_path / 'dr9'
    tractorfile = legacysurveydir / 'south' / 'tractor' / BRICK[:3] / f'tractor-{BRICK}.fits'
    _write_fake_tractor_brick(str(tractorfile), [OBJ_A, OBJ_B])
    return str(legacysurveydir)


def test_obsband(phot, data):
    """Bands which are masked or have low S/N are not used for K-corrections."""
    synth = phot.synth_absmag(data['redshift'], data['dmod'], data['zwave'], data['zflux'])

    def kcorr(ivar):
        return phot.kcorr_and_absmag(
            data['nanomaggies'], ivar, data['redshift'], data['dmod'],
            data['photsys'], data['zwave'], data['zflux'], *synth)

    rband = list(phot.absmag_bands).index('sdss_r')
    ivar = data['nanomaggies_ivar'].copy()
    ivar[phot.bands == 'r'] = 1. # S/N=1
    _, absmag, ivarabsmag, _, obsband = kcorr(ivar)
    assert phot.bands[obsband[rband]] in ('g', 'z')
    assert ivarabsmag[rband] > 0.
    assert np.all(obsband >= 0)

    # synthesized
    _, absmag, ivarabsmag, _, obsband = kcorr(np.zeros_like(ivar))
    assert np.all(obsband == -1)
    assert np.all(ivarabsmag == 0.)
    assert np.array_equal(absmag, synth[0])


@pytest.mark.parametrize('dr', ['dr9', 'dr10', 'dr11'])
def test_legacysurvey_files(dr):
    """The parameter files are self-consistent, with the same rest-frame bands."""
    from importlib import resources
    from fastspecfit.photometry import Photometry, tractorphot_datamodel

    phot = Photometry(fphotofile=resources.files('fastspecfit').joinpath(f'data/legacysurvey-{dr}.yaml'))
    assert phot.legacysurveydr == dr
    assert ('i' in phot.bands) == (dr != 'dr9')
    assert set(phot.filters) == ({'S'} if dr == 'dr10' else {'N', 'S'})

    nband = len(phot.bands)
    for col in (phot.bands_to_fit, phot.min_uncertainty, phot.fluxcols, phot.fluxivarcols,
                phot.fracfluxcols, phot.max_fracflux):
        assert len(col) == nband
    for photsys in phot.filters:
        assert len(phot.filters[photsys]) == nband
        assert len(phot.synth_filters[photsys]) == len(phot.synth_bands)
        assert len(phot.fiber_filters[photsys]) == len(phot.fiber_bands)
        for band, filt in zip(phot.bands, phot.filters[photsys].names):
            assert filt.endswith(f'-{band}')

    default = Photometry()
    assert np.array_equal(phot.absmag_bands, default.absmag_bands)
    assert np.array_equal(phot.band_shift, default.band_shift)
    assert np.all(phot.band_shift < 1.)

    columns = set(tractorphot_datamodel(datarelease=dr).colnames)
    assert set(phot.readcols) | set(phot.fluxcols) | set(phot.fluxivarcols) | set(phot.fracfluxcols) <= columns


def test_select_bands(phot, phot_ignore):
    """Bands at or above the FRACFLUX limit are not fit."""
    from importlib import resources
    from astropy.table import Table
    from fastspecfit.photometry import Photometry

    # by default, there is no limit in the optical
    meta = Table(rows=[[100., 0., 0., 0.99, 1., 0.49, np.nan]], names=phot.fracfluxcols)[0]
    assert phot.select_bands(meta).tolist() == [True, True, True, True, False, True, False]
    assert np.all(phot.bands_to_fit) # not modified

    phot.bands_to_fit[3] = False
    assert not phot.select_bands(meta)[3]
    assert not np.any(phot_ignore.select_bands(meta))

    # older catalogs do not have these columns
    assert np.array_equal(phot.select_bands(Table(rows=[[1]], names=['TARGETID'])[0]), phot.bands_to_fit)

    # no cuts (and no FRACFLUX columns) if they are not in the parameter file
    nocuts = Photometry(resources.files('fastspecfit').joinpath('test/data/suprime-photinfo.yaml'))
    assert len(nocuts.fracfluxcols) == 0
    assert np.all(nocuts.select_bands({}))


@pytest.mark.parametrize('key, value', [
    ('fracfluxcols', ['FRACFLUX_G']), ('max_fracflux', [1.]), ('fracfluxcols', [])])
def test_invalid_fracflux(phot, tmp_path, key, value):
    """Wrong number of elements, or limits without the columns."""
    import yaml
    from fastspecfit.photometry import Photometry

    with open(phot.fphotofile) as F:
        params = yaml.safe_load(F)
    params[key] = value
    fphotofile = tmp_path / 'phot.yaml'
    fphotofile.write_text(yaml.safe_dump(params))
    with pytest.raises(ValueError, match='fracflux'):
        Photometry(fphotofile)


def test_unpack_fitbits(phot):
    from fastspecfit.photometry import unpack_fitbits

    fit = unpack_fitbits(np.array([63, 31, 0], dtype='i4'), phot.bands) # full catalog
    assert list(fit) == ['g', 'r', 'z', 'W1', 'W2', 'W3', 'W4']
    assert fit['g'].tolist() == [True, True, False]
    assert fit['W3'].tolist() == [True, False, False]
    assert not np.any(fit['W4'])

    fit = unpack_fitbits(63, phot.bands) # one object
    assert fit['W3'] and not fit['W4']


def test_gather_tractorphot_direct_match(legacysurveydir):
    from desitarget.targets import encode_targetid
    from fastspecfit.photometry import gather_tractorphot

    # TARGETID is consistent with the (correct) BRICKID/BRICK_OBJID/RELEASE
    # metadata, so no RELEASE mismatch and no repair pass.
    targetid = encode_targetid(objid=OBJ_A['OBJID'], brickid=OBJ_A['BRICKID'], release=OBJ_A['RELEASE'])
    cat = Table({
        'TARGETID': [targetid], 'TARGET_RA': [OBJ_A['RA']], 'TARGET_DEC': [OBJ_A['DEC']],
        'BRICKNAME': [BRICK], 'BRICKID': [OBJ_A['BRICKID']], 'BRICK_OBJID': [OBJ_A['OBJID']],
        'RELEASE': [OBJ_A['RELEASE']], 'PHOTSYS': ['S'],
    })
    out = gather_tractorphot(cat, legacysurveydir=legacysurveydir)
    assert out['OBJID'][0] == OBJ_A['OBJID']
    assert out['FLUX_R'][0] == OBJ_A['FLUX_R']
    assert out['LS_ID'][0] != 0


def test_gather_tractorphot_positional_match(legacysurveydir):
    from desitarget.targets import encode_targetid
    from fastspecfit.photometry import gather_tractorphot

    # No BRICKID/BRICK_OBJID supplied, so matching falls back to RA/Dec;
    # TARGETID encodes the true (matching) RELEASE so no repair is triggered.
    targetid = encode_targetid(objid=OBJ_B['OBJID'], brickid=OBJ_B['BRICKID'], release=OBJ_B['RELEASE'])
    cat = Table({
        'TARGETID': [targetid], 'TARGET_RA': [OBJ_B['RA']], 'TARGET_DEC': [OBJ_B['DEC']],
    })
    out = gather_tractorphot(cat, legacysurveydir=legacysurveydir)
    assert out['OBJID'][0] == OBJ_B['OBJID']
    assert out['FLUX_R'][0] == OBJ_B['FLUX_R']


def test_gather_tractorphot_positional_match_many(tmp_path):
    """Match several targets on one brick by position."""
    from fastspecfit.photometry import gather_tractorphot

    sources = [OBJ_A, OBJ_B, dict(OBJ_A, OBJID=300, RA=150.02, DEC=2.02, FLUX_R=30.),
               dict(OBJ_A, OBJID=400, RA=150.03, DEC=2.03, FLUX_R=40., BRICK_PRIMARY=False)]
    legacysurveydir = tmp_path / 'dr9'
    _write_fake_tractor_brick(str(legacysurveydir / 'south' / 'tractor' / BRICK[:3] / f'tractor-{BRICK}.fits'),
                              sources)

    # in a different order from the file, with two targets on one source, a
    # target which is not near any source, and one near a source which is not primary
    offset = 0.3 / 3600.
    cat = Table({'TARGETID': np.arange(1, 6),
                 'TARGET_RA': [150.02, 150.00, 150.02 + offset, 150.05, 150.03],
                 'TARGET_DEC': [2.02, 2.00, 2.02, 2.05, 2.03]})
    out = gather_tractorphot(cat, legacysurveydir=str(legacysurveydir))
    assert list(out['TARGETID']) == list(cat['TARGETID'])
    assert list(out['OBJID']) == [300, 100, 300, 0, 0]
    assert list(out['FLUX_R']) == [30., 10., 30., 0., 0.]


def test_gather_tractorphot_repair_path(legacysurveydir):
    """Regression test: a RELEASE mismatch must trigger a positional
    re-match whose result is merged back into the output (out[bug] = bugout).
    """
    from desitarget.targets import encode_targetid
    from fastspecfit.photometry import gather_tractorphot

    # TARGETID encodes the true match (OBJ_B), but the catalog's BRICKID/
    # BRICK_OBJID/RELEASE columns are stale and point at OBJ_A instead. The
    # direct-match pass will therefore land on the wrong source (OBJ_A), the
    # RELEASE check will catch the discrepancy, and the repair pass should
    # recover OBJ_B via positional matching on the (correct) RA/Dec.
    targetid = encode_targetid(objid=OBJ_B['OBJID'], brickid=OBJ_B['BRICKID'], release=OBJ_B['RELEASE'])
    cat = Table({
        'TARGETID': [targetid], 'TARGET_RA': [OBJ_B['RA']], 'TARGET_DEC': [OBJ_B['DEC']],
        'BRICKNAME': [BRICK], 'BRICKID': [OBJ_A['BRICKID']], 'BRICK_OBJID': [OBJ_A['OBJID']],
        'RELEASE': [OBJ_A['RELEASE']], 'PHOTSYS': ['S'],
    })
    out = gather_tractorphot(cat, legacysurveydir=legacysurveydir)
    assert out['OBJID'][0] == OBJ_B['OBJID']
    assert out['RELEASE'][0] == OBJ_B['RELEASE']
    assert out['FLUX_R'][0] == OBJ_B['FLUX_R']


def test_gather_tractorphot_columns_subset(legacysurveydir):
    from desitarget.targets import encode_targetid
    from fastspecfit.photometry import gather_tractorphot

    targetid = encode_targetid(objid=OBJ_A['OBJID'], brickid=OBJ_A['BRICKID'], release=OBJ_A['RELEASE'])
    cat = Table({
        'TARGETID': [targetid], 'TARGET_RA': [OBJ_A['RA']], 'TARGET_DEC': [OBJ_A['DEC']],
        'BRICKNAME': [BRICK], 'BRICKID': [OBJ_A['BRICKID']], 'BRICK_OBJID': [OBJ_A['OBJID']],
        'RELEASE': [OBJ_A['RELEASE']], 'PHOTSYS': ['S'],
    })
    out = gather_tractorphot(cat, legacysurveydir=legacysurveydir, columns=['TARGETID', 'FLUX_R'])
    assert out.colnames == ['TARGETID', 'FLUX_R']


def test_gather_tractorphot_missing_column():
    from fastspecfit.photometry import gather_tractorphot

    cat = Table({'TARGETID': [1]})  # missing TARGET_RA, TARGET_DEC
    with pytest.raises(ValueError):
        gather_tractorphot(cat)


def test_gather_tractorphot_bad_legacysurveydir(tmp_path):
    from fastspecfit.photometry import gather_tractorphot

    cat = Table({'TARGETID': [1], 'TARGET_RA': [150.0], 'TARGET_DEC': [2.0]})
    with pytest.raises(IOError):
        gather_tractorphot(cat, legacysurveydir=str(tmp_path / 'nonexistent'))


def test_gather_tractorphot_missing_brick(tmp_path):
    """The error message says how to specify the location of the catalogs."""
    from fastspecfit.photometry import gather_tractorphot

    cat = Table({
        'TARGETID': [1], 'TARGET_RA': [OBJ_A['RA']], 'TARGET_DEC': [OBJ_A['DEC']],
        'BRICKNAME': [BRICK], 'BRICKID': [OBJ_A['BRICKID']], 'BRICK_OBJID': [OBJ_A['OBJID']],
        'RELEASE': [OBJ_A['RELEASE']], 'PHOTSYS': ['S'],
    })
    # not a Legacy Surveys directory
    with pytest.raises(FileNotFoundError, match='No north or south'):
        gather_tractorphot(cat, legacysurveydir=str(tmp_path))

    (tmp_path / 'south').mkdir()
    with pytest.raises(FileNotFoundError, match='--fphotodir'):
        gather_tractorphot(cat, legacysurveydir=str(tmp_path))

    # objects without targeting photometry can be outside the footprint
    cat.remove_columns(['BRICKNAME', 'BRICKID', 'BRICK_OBJID', 'RELEASE', 'PHOTSYS'])
    out = gather_tractorphot(cat, legacysurveydir=str(tmp_path))
    assert out['FLUX_R'][0] == 0.


def test_gather_tractorphot_other_survey(legacysurveydir):
    """Targets from other surveys are matched by position, not by OBJID."""
    from desitarget.targets import encode_targetid
    from fastspecfit.photometry import gather_tractorphot

    # the OBJID is the one of OBJ_A, but the position is the one of OBJ_B; the
    # second target is not near any source
    cat = Table({
        'TARGETID': encode_targetid(objid=np.full(2, OBJ_A['OBJID']), brickid=np.full(2, OBJ_A['BRICKID']),
                                    release=np.full(2, 7777)),
        'TARGET_RA': [OBJ_B['RA'], 150.05], 'TARGET_DEC': [OBJ_B['DEC'], 2.05],
        'BRICKNAME': [BRICK] * 2, 'BRICKID': [OBJ_A['BRICKID']] * 2, 'BRICK_OBJID': [OBJ_A['OBJID']] * 2,
        'RELEASE': [7777] * 2, 'PHOTSYS': ['P', 'G'],
    })
    out = gather_tractorphot(cat, legacysurveydir=legacysurveydir)
    assert list(out['OBJID']) == [OBJ_B['OBJID'], 0]
    assert list(out['FLUX_R']) == [OBJ_B['FLUX_R'], 0.]


# Rows of the actual DR10 and DR11 catalogs; see build_test_tractor.py.
DATADIR = os.path.join(os.path.dirname(__file__), 'data')
TRACTOR = [('dr10', 'south', '0363m002'), ('dr11', 'south', '0363m002'),
           ('dr11', 'north', '0363m002'), ('dr11', 'north', '1054p567')]


def _read_tractor(dr, region, brick):
    return fitsio.read(os.path.join(DATADIR, dr, region, 'tractor', brick[:3], f'tractor-{brick}.fits'),
                       upper=True)


@pytest.mark.parametrize('byid', [True, False])
@pytest.mark.parametrize('dr, region, brick', TRACTOR)
def test_gather_tractorphot_real(dr, region, brick, byid):
    """Every column of the original catalogs, matching by identifier or position."""
    from desitarget.targets import encode_targetid
    from fastspecfit.photometry import gather_tractorphot

    tractor = _read_tractor(dr, region, brick)[::-1] # different order
    cat = Table({
        'TARGETID': encode_targetid(objid=tractor['OBJID'], brickid=tractor['BRICKID'],
                                    release=tractor['RELEASE']),
        'TARGET_RA': tractor['RA'], 'TARGET_DEC': tractor['DEC']})
    if byid:
        # incorrect coordinates, to be sure that they are not used
        cat['TARGET_RA'] += 1.
        for col in ('BRICKNAME', 'BRICKID', 'RELEASE'):
            cat[col] = tractor[col]
        cat['BRICK_OBJID'] = tractor['OBJID']
        cat['PHOTSYS'] = region[0].upper()

    out = gather_tractorphot(cat, legacysurveydir=os.path.join(DATADIR, dr), restrict_region=region)

    assert np.array_equal(out['TARGETID'], cat['TARGETID'])
    for col in tractor.dtype.names:
        assert np.array_equal(out[col], tractor[col]), col

    # there is no i-band imaging in the north
    missing = set(out.colnames) - set(tractor.dtype.names) - {'TARGETID', 'LS_ID'}
    assert ('FLUX_I' in missing) == (region == 'north')
    for col in missing:
        assert col.endswith('_I')
        assert np.all(out[col] == 0)

    if dr == 'dr11':
        assert np.array_equal(out['LS_ID'], tractor['LS_ID_DR11'])
    else:
        assert np.array_equal(out['LS_ID'] >> 40, tractor['RELEASE'])
        assert np.array_equal(out['LS_ID'] & (2**16 - 1), tractor['OBJID'])


def test_gather_tractorphot_region():
    """Use the southern catalog at low declination if there are two."""
    from fastspecfit.photometry import gather_tractorphot

    south, north = [_read_tractor('dr11', region, '0363m002') for region in ('south', 'north')]
    cat = Table({'TARGETID': np.arange(3), 'TARGET_RA': south['RA'], 'TARGET_DEC': south['DEC']})
    legacysurveydir = os.path.join(DATADIR, 'dr11')
    out = gather_tractorphot(cat.copy(), legacysurveydir=legacysurveydir)
    assert np.array_equal(out['LS_ID'], south['LS_ID_DR11'])
    out = gather_tractorphot(cat.copy(), legacysurveydir=legacysurveydir, restrict_region='north')
    assert np.array_equal(out['LS_ID'], north['LS_ID_DR11'])


def test_gather_tractorphot_missing_tractor_column(tmp_path):
    """Only the i-band columns are optional."""
    from fastspecfit.photometry import gather_tractorphot

    tractor = Table(_read_tractor('dr11', 'south', '0363m002'))
    cat = Table({'TARGETID': np.arange(3), 'TARGET_RA': tractor['RA'], 'TARGET_DEC': tractor['DEC']})
    tractor.remove_column('FLUX_R')
    tractorfile = tmp_path / 'dr11' / 'south' / 'tractor' / '036' / 'tractor-0363m002.fits'
    tractorfile.parent.mkdir(parents=True)
    fitsio.write(str(tractorfile), tractor.as_array())
    with pytest.raises(ValueError, match='FLUX_R'):
        gather_tractorphot(cat, legacysurveydir=str(tmp_path / 'dr11'))


def test_gather_tractorphot_wrong_datarelease():
    from fastspecfit.photometry import gather_tractorphot

    cat = Table({'TARGETID': [1], 'TARGET_RA': [36.3], 'TARGET_DEC': [-0.25]})
    with pytest.raises(ValueError, match='Expected DR11'):
        gather_tractorphot(cat, legacysurveydir=os.path.join(DATADIR, 'dr10'), datarelease='dr11')


@pytest.mark.parametrize('path, dr', [
    ('/path/to/dr9', 'dr9'), ('/path/to/dr10/', 'dr10'), ('/path/to/dr11', 'dr11'),
    ('/public/dr1/legacysurvey/dr9', 'dr9'), ('/dr9/copy/dr11', 'dr11'),
    ('/public/dr1', None), ('/path/to/dr110', None), ('/path/to/data', None)])
def test_infer_datarelease(path, dr):
    from fastspecfit.photometry import _infer_datarelease
    assert _infer_datarelease(path) == dr
