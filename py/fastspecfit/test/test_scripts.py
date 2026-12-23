"""
fastspecfit.test.test_scripts
=============================

Tests of the scripts which use the merged catalogs.

"""
import runpy
import pytest
import numpy as np
from argparse import Namespace
from importlib.resources import files

pytestmark = pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")


def _load(name):
    script = files('fastspecfit').joinpath(f'../../bin/{name}').resolve()
    if not script.is_file():
        pytest.skip('requires a source checkout')
    return runpy.run_path(str(script))


@pytest.fixture
def merged(catalog_tree):
    """Function which merges the catalogs and returns the VAC directory."""
    from fastspecfit.mpi import PROGRAMS, SV_SURVEYS, merge_fastspecfit
    outdir, nobj = catalog_tree

    def _merge(merge_format):
        merge_fastspecfit(specprod='test', coadd_type='healpix', survey=['main', 'special', *SV_SURVEYS],
                          program=PROGRAMS, outdir_data=str(outdir), merge_format=merge_format, nside=0)
        return outdir / 'test', nobj
    return _merge


def test_vac_statistics(merged):
    """The number of objects does not depend on the format."""
    script = _load('vac-statistics')

    def statistics(vacdir):
        catalogs = script['gather_catalogs'](str(vacdir), 'test', 'fastspec')
        _, lines, _, ntotal, _ = script['fileinfo'](catalogs, 'fastspec')
        counts = [count for catalog in catalogs for count in script['count_corrected_redshifts'](catalog)]
        return [catalog.rsplit('/')[-1] for catalog in catalogs], lines, ntotal, counts

    vacdir, nobj = merged('fits')
    names, lines, ntotal, counts = statistics(vacdir)
    assert len(names) == len(lines) == len(counts) == len(nobj)
    assert ntotal == sum(nobj.values())
    assert all(ncorrected == 2 for _, _, ncorrected in counts) # one per input file

    # the HDF5 catalogs have precedence, and their objects are counted once
    vacdir, _ = merged('hdf5')
    h5names, h5lines, h5ntotal, h5counts = statistics(vacdir)
    assert h5names == ['fastspec-test-sv.h5', 'fastspec-test-special.h5', 'fastspec-test-main-dark.h5']
    assert len(h5lines) == 9
    assert h5ntotal == ntotal
    assert sorted(count[1:] for count in h5counts) == sorted(count[1:] for count in counts)
    assert ('fastspec-test-sv.h5 (sv3-dark)', nobj['sv3', 'dark'], 2) in h5counts


def test_compare_match():
    """A target can be in more than one survey."""
    match = _load('compare-fast-vacs')['match_catalogs']
    cat1 = {'TARGETID': np.array([5, 7, 5, 9]), 'SURVEY': np.array(['sv1', 'sv1', 'sv3', 'sv3']),
            'PROGRAM': np.array(['dark'] * 4)}
    cat2 = {'TARGETID': np.array([9, 5]), 'SURVEY': np.array([b'sv3 ', b'sv3 ']),
            'PROGRAM': np.array([b'dark', b'dark'])}
    idx1, idx2 = match(cat1, cat2)
    assert (list(idx1), list(idx2)) == ([2, 3], [1, 0])

    # different surveys do not match, unless the survey is unknown
    cat2['SURVEY'][:] = b'main'
    assert len(match(cat1, cat2)[0]) == 0
    del cat2['SURVEY']
    assert len(match(cat1, cat2)[0]) == 2


def test_compare_formats(merged):
    """The values which are plotted do not depend on the format."""
    script = _load('compare-fast-vacs')
    merged('fits')
    vacdir, nobj = merged('hdf5')
    fits = script['read_catalog'](str(vacdir / 'catalogs' / 'fastspec-test-sv3-dark.fits'))
    h5 = script['read_catalog'](str(vacdir / 'catalogs' / 'fastspec-test-sv.h5'))
    assert 'COEFF' not in h5 # not plotted

    idx1, idx2 = script['match_catalogs'](h5, fits)
    assert len(idx1) == nobj['sv3', 'dark']
    for col in ('TARGETID', 'VDISP', 'LOGMSTAR', 'APERCORR', 'HALPHA_FLUX', 'HALPHA_AMP_IVAR'):
        assert np.array_equal(h5[col][idx1], fits[col][idx2]), col


def test_validate(merged, monkeypatch):
    """HDF5 catalogs are validated along with the per-healpix files."""
    from unittest import mock
    import h5py

    script = _load('validate-fast-vac')
    run = script['run_validation']
    vacdir, nobj = merged('hdf5')
    args = Namespace(vacdir=str(vacdir), survey=None, program=None, prefix='auto', plan_threads=1)

    log = mock.MagicMock()
    monkeypatch.setitem(run.__globals__, 'log', log)
    monkeypatch.setattr(script['shutil'], 'which', lambda name: None) # no fitsverify
    run(args, None, 0, 1)
    nfiles = 2 * len(nobj) + 9
    log.info.assert_called_with(f'All {nfiles} file(s) passed validation.')

    lines = vacdir / 'catalogs' / 'fastspec-test-sv-lines.h5'
    with h5py.File(lines, 'r+') as F:
        F['FASTSPEC/HALPHA_FLUX'][0] = np.inf
    (vacdir / 'catalogs' / 'fastspec-test-main-bright.h5.tmp').touch()
    log.reset_mock()
    run(args, None, 0, 1)
    warnings = ' '.join(call.args[0] for call in log.warning.call_args_list)
    assert f'[{lines.name}] FASTSPEC.HALPHA_FLUX: 1 NaN/inf value(s)' in warnings
    assert 'extraneous file' in warnings and 'main-bright.h5.tmp' in warnings
    assert f'1/{nfiles} file(s) have issues' in warnings
