"""
fastspecfit.test.test_validation
================================

Tests of the tools for checking and comparing catalogs.

"""
import pytest
import numpy as np
from astropy.table import Table

pytestmark = pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")

NOBJ = 100


@pytest.fixture(scope='module')
def constraints():
    """Default constraints and the lines which are fit."""
    from fastspecfit.emlines import EmlineConstraints
    from fastspecfit.linetable import LineTable
    line_table = LineTable().table
    constraints = EmlineConstraints(None, line_table)
    return constraints, constraints.select_lines(line_table)


@pytest.fixture
def lines(constraints):
    """Every line measured with a S/N of 10, with no parameters at a limit."""
    constraints, line_table = constraints
    data = {}
    for name in line_table['name']:
        sigma_min, sigma_max, _ = constraints.line_bounds(name)
        for col, value in (('FLUX', 10.), ('FLUX_IVAR', 1.), ('VSHIFT', 0.), ('SIGMA', (sigma_min + sigma_max) / 2.)):
            data[f'{name.upper()}_{col}'] = np.full(NOBJ, value)
    for col in constraints.ratio_columns(line_table):
        data[col] = np.full(NOBJ, 0.7)
    return data


def test_line_statistics(constraints, lines):
    from fastspecfit.validation import line_statistics

    sigma_min, sigma_max, vshift_max = constraints[0].line_bounds('halpha')
    lines['HALPHA_FLUX'][:10] = -5.          # troughs
    lines['HALPHA_FLUX'][10:20] = 0.         # not measured
    lines['HALPHA_FLUX_IVAR'][10:30] = 0.    # 10 of these have a flux
    lines['HALPHA_FLUX'][30:40] = 2.         # not detected
    lines['HALPHA_VSHIFT'][35:43] = -vshift_max # 5 undetected and 3 detected
    lines['HALPHA_VSHIFT'][43:46] = 0.995 * vshift_max # rounded in the catalog
    lines['HALPHA_SIGMA'][50:62] = sigma_max
    lines['HALPHA_SIGMA'][62:65] = sigma_min

    stats = line_statistics(lines, *constraints)
    assert list(stats['LINE']) == [name.upper() for name in constraints[1]['name']]
    row = stats[stats['LINE'] == 'HALPHA'][0]
    assert (row['NOBJ'], row['NOIVAR'], row['NDET'], row['NTROUGH']) == (80, 10, 60, 10)
    assert np.isclose(row['FVSHIFT'], 6 / 60)
    assert np.isclose(row['FVSHIFT_ALL'], 11 / 80)
    assert np.isclose(row['FSIGMAX'], 12 / 60)
    assert np.isclose(row['FSIGMIN'], 3 / 60)

    # the other lines are not affected
    others = stats[stats['LINE'] != 'HALPHA']
    assert np.all(others['NDET'] == NOBJ)
    assert np.all(others['FVSHIFT'] == 0.) and np.all(others['FSIGMAX'] == 0.)

    # fractions are undefined if nothing is detected
    stats = line_statistics(lines, *constraints, snrmin=100.)
    assert np.all(stats['NDET'] == 0) and np.all(np.isnan(stats['FVSHIFT']))


def test_ratio_statistics(constraints, lines):
    from fastspecfit.validation import ratio_statistics

    entry = next(entry for entry in constraints[0].doublet_ratios if entry['param_name'] == 'oii_doublet_ratio')
    ref = entry['ref'].upper()
    lines[f'{ref}_FLUX'][:20] = 1. # not detected
    lines['OII_DOUBLET_RATIO'][10:25] = entry['bounds']['min']
    lines['OII_DOUBLET_RATIO'][25:35] = entry['bounds']['max']

    ratios = ratio_statistics(lines, *constraints)
    row = ratios[ratios['RATIO'] == 'OII_DOUBLET_RATIO'][0]
    assert row['NDET'] == 80 and np.isclose(row['MEDIAN'], 0.7)
    assert np.isclose(row['FMIN'], 5 / 80) and np.isclose(row['FMAX'], 10 / 80)

    # no free ratios
    none = constraints[1][constraints[1]['name'] == 'halpha']
    assert len(ratio_statistics(lines, constraints[0], none)) == 0


def test_find_suspicious():
    from fastspecfit.validation import find_suspicious

    ones = np.ones(4)
    table = Table({
        'TARGETID': np.arange(4), 'A_EW': [1., 2e4, 50., np.nan], 'A_EW_IVAR': ones, 'A_CONT': [9., .1, .1, 9.],
        'A_CONT_IVAR': ones, 'A_VSHIFT_IVAR': [1., 99., 101., 0.], 'ABSMAG01_IVAR_SDSS_R': [1., 1e9, 1., 1.],
        'SFR_IVAR': 1e20 * ones, 'DN4000': [1., 2., 3., 11.], 'COEFF': [[1., 2.], [np.inf, 1.], [1., 1.], [1., 1.]]})
    rows = {key: value.tolist() for key, value in find_suspicious(table).items()}
    assert rows == {
        ('A_EW', 'not finite'): [3],
        ('A_EW', 'larger than 1e4 A'): [1],
        ('A_EW', 'S/N > 5 but continuum S/N < 1'): [1, 2],
        ('A_VSHIFT_IVAR', 'sigma < 0.1 km/s'): [2],
        ('ABSMAG01_IVAR_SDSS_R', 'sigma < 0.0001'): [1],
        ('DN4000', 'larger than 10'): [3],
        ('COEFF', 'not finite'): [1]}

    assert find_suspicious(table[:1]) == {}


def _older_and_newer():
    """The same measurements, as written before and after version 4.0.0."""
    def catalog(older):
        ones = np.ones(NOBJ)
        bgs = np.arange(NOBJ) < 40
        data = {'TARGETID': np.arange(NOBJ), 'SURVEY': np.full(NOBJ, 'sv3'), 'PROGRAM': np.full(NOBJ, 'dark'),
                'HEALPIX': np.arange(NOBJ), 'Z': 1. * ones, 'SPECTYPE': np.full(NOBJ, 'GALAXY'),
                'DESI_TARGET': np.zeros(NOBJ, 'i8'), 'SV3_DESI_TARGET': np.where(bgs, 1 << 60, 1 << 1),
                'LOGMSTAR': 10. * ones, 'LOGMSTAR_IVAR': 100. * ones}
        names = ('H6', 'CIII_1908', 'SILIII_1892') if older else ('H8', 'CIII_SILIII_1908')
        for line in ('HALPHA', 'HALPHA_BROAD', *names):
            flux = 20. if line == 'CIII_SILIII_1908' else 10.
            for quantity, value, ivar in (('FLUX', flux, 1.), ('BOXFLUX', flux, 1.),
                                          ('VSHIFT', 60. if older else 30., 0.25 if older else 1.)):
                data[f'{line}_{quantity}'] = value * ones
                data[f'{line}_{quantity}_IVAR'] = ivar * ones
            if older:
                data[f'{line}_FLUX_LIMIT'] = 1. * ones
        return data
    return catalog(True), catalog(False)


def test_update_definitions():
    from fastspecfit.compare import update_definitions

    older, newer = _older_and_newer()
    updated = update_definitions(older)
    for col, values in newer.items():
        if col.startswith('CIII_SILIII_1908'):
            continue
        assert np.array_equal(updated[col], values), col

    # only the total flux of a blend is comparable
    blend = {col for col in updated if col.startswith(('CIII', 'SILIII'))}
    assert blend == {'CIII_SILIII_1908_FLUX', 'CIII_SILIII_1908_FLUX_IVAR'}
    assert np.all(updated['CIII_SILIII_1908_FLUX'] == 20.)
    assert np.allclose(updated['CIII_SILIII_1908_FLUX_IVAR'], 0.5) # variances add
    assert set(updated) <= set(newer)

    # nothing to convert
    assert update_definitions(newer) is newer


def test_compare():
    from fastspecfit.compare import (
        compare_detections, compare_quantities, find_outliers, same_redshift, update_definitions)

    older, new = _older_and_newer()
    ref = update_definitions(older)

    # no differences
    table = compare_quantities(new, ref)
    assert np.all(table['DELTA'] == 0.) and np.all(table['FOUTLIER'] == 0.)
    assert len(find_outliers(new, ref)) == 0

    # the pull uses the larger uncertainty, even if the other one is far too small
    new['LOGMSTAR'] += 0.2
    new['LOGMSTAR'][7] = 11.
    new['LOGMSTAR_IVAR'][:] = 1e30
    new['HALPHA_FLUX'][:5] = 1.     # lost
    new['HALPHA_BOXFLUX'][:3] = 1.  # but two are still in BOXFLUX
    new['HALPHA_FLUX'][5] = 4.      # not detected, but close to the threshold
    ref['H8_FLUX'][50:53] = 0.      # gained
    ref['H8_FLUX_IVAR'][50:53] = 0.

    table = compare_quantities(new, ref)
    rows = {(row['CLASS'], row['QUANTITY']): row for row in table}
    row = rows['ALL', 'LOGMSTAR']
    assert row['N'] == NOBJ and not row['FRAC']
    assert np.isclose(row['DELTA'], 0.2) and np.isclose(row['PULL'], 2.) and np.isclose(row['FOUTLIER'], 0.01)
    assert (rows['BGS', 'LOGMSTAR']['N'], rows['ELG', 'LOGMSTAR']['N']) == (40, 60)
    assert ('LRG', 'LOGMSTAR') not in rows
    assert rows['ALL', 'HALPHA_FLUX']['N'] == NOBJ - 6 # detected in both
    assert rows['ALL', 'H8_FLUX']['N'] == NOBJ - 3

    table = compare_detections(new, ref)
    counts = {(row['CLASS'], row['LINE']): tuple(row)[2:] for row in table}
    assert counts['ALL', 'HALPHA'] == (94, 100, 0, 0, 5, 2)
    assert counts['BGS', 'HALPHA'] == (34, 40, 0, 0, 5, 2)
    assert counts['ALL', 'H8'] == (100, 97, 3, 3, 0, 0)
    assert counts['BGS', 'H8'] == (40, 40, 0, 0, 0, 0)

    outliers = find_outliers(new, ref)
    assert list(outliers['TARGETID']) == [7]
    assert np.isclose(outliers['PULL'][0], 10.) and np.isclose(outliers['REF'][0], 10.)

    ref['Z'][3] += 0.01
    assert np.flatnonzero(~same_redshift(new, ref)).tolist() == [3]


def test_pair_files(tmp_path):
    from fastspecfit.compare import pair_files

    for name, pixels in (('new', (100, 2345)), ('ref', (100, 777))):
        for pixel in pixels:
            pixdir = tmp_path / name / 'healpix' / 'sv3' / 'dark' / str(pixel // 100) / str(pixel)
            pixdir.mkdir(parents=True)
            (pixdir / f'fastspec-sv3-dark-{pixel}.fits.gz').touch()
    new, ref = str(tmp_path / 'new'), str(tmp_path / 'ref')
    pairs = pair_files(new, ref)
    assert len(pairs) == 1
    assert [name.split('/')[-1] for name in pairs[0]] == ['fastspec-sv3-dark-100.fits.gz'] * 2
    assert pairs[0][0].startswith(new) and pairs[0][1].startswith(ref)

    assert pair_files('new.h5', 'ref.fits') == [('new.h5', 'ref.fits')]
    with pytest.raises(ValueError, match='two files or two directories'):
        pair_files(new, 'ref.fits')
    with pytest.raises(ValueError, match='No files to compare'):
        pair_files(new, str(tmp_path))
