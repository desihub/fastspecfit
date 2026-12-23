"""
fastspecfit.test.test_hdf5
==========================

Tests of reading and writing merged catalogs in HDF5 format.

"""
import os
import pytest
import numpy as np
import h5py

from fastspecfit.hdf5 import (CatalogWriter, check_file, companion_file, concatenate_tables,
                              list_columns, read_header, read_row_ranges)
from fastspecfit.io import read_fastspecfit

CHUNK = 16
HEADER = {'FITMODE': 'fastspec', 'NMONTE': 50, 'SPECPROD': 'test'}

# survey, program, number of objects; more than one chunk, and one which is
# divided between chunks
SETS = [('sv1', 'dark', 5), ('sv1', 'dark', 20), ('sv3', 'backup', 3), ('sv3', 'dark', 40), ('special', 'dark', 2)]
NOBJ = 70


@pytest.fixture(autouse=True)
def small_chunks(monkeypatch):
    monkeypatch.setattr('fastspecfit.hdf5.CHUNK', CHUNK)


@pytest.fixture
def catalog(make_catalog, tmp_path):
    """Write a catalog in batches; return its name and the input tables."""
    h5file = str(tmp_path / 'fastspec-test.h5')
    batches, first = [], 0
    for survey, program, nobj in SETS:
        batches.append(make_catalog(nobj, survey, program, first=first))
        first += nobj
    with CatalogWriter(h5file, HEADER, nthreads=2) as writer:
        for batch in batches:
            writer.append(*batch)
    tables = [concatenate_tables(tables1, 'TEST') for tables1 in zip(*batches)]
    assert len(tables[0]) == NOBJ
    return h5file, tables


def _check(table, expected, rows=slice(None), columns=None):
    assert set(table.colnames) == set(columns or expected.colnames)
    for name in table.colnames:
        values = np.asarray(expected[name])[rows]
        assert np.array_equal(table[name], values.astype('U') if values.dtype.kind == 'S' else values), name


def test_round_trip(catalog):
    h5file, tables = catalog
    cat = read_fastspecfit(h5file)
    cat.meta.remove_column('SPECPROD') # added by read_fastspecfit
    assert cat.mode.name == 'fastspec'
    for table, expected in zip((cat.meta, cat.specphot, cat.fastfit), tables):
        assert table.colnames == expected.colnames # same order
        _check(table, expected)

    header = read_header(h5file)
    assert header['NOBJ'] == NOBJ
    for key, value in HEADER.items():
        assert header[key] == value

    # there are no temporary files
    assert sorted(os.listdir(os.path.dirname(h5file))) == [
        'fastspec-test-extra.h5', 'fastspec-test-lines.h5', 'fastspec-test.h5']


def test_layout(catalog):
    """Each column is in the expected file, with its units."""
    h5file, _ = catalog
    with h5py.File(companion_file(h5file, 'lines')) as lines, \
         h5py.File(companion_file(h5file, 'extra')) as extra, h5py.File(h5file) as main:
        assert set(main) == {'METADATA', 'SPECPHOT', 'ROWRANGES'}
        assert main['SPECPHOT/VDISP'].attrs['unit'] == 'km / s'
        assert 'unit' not in main['SPECPHOT/COEFF'].attrs
        ids = {'TARGETID', 'SURVEY', 'PROGRAM', 'HEALPIX'}
        assert set(lines['FASTSPEC']) == ids | {'HALPHA_AMP', 'HALPHA_AMP_IVAR', 'HALPHA_FLUX'}
        assert set(extra['FASTSPEC']) == ids | {'APERCORR', 'SMOOTHKNOTS_B', 'HALPHA_BOXFLUX'}

    columns = list_columns(h5file)
    assert {'COEFF', 'VDISP'} < columns['SPECPHOT']
    assert {'HALPHA_FLUX', 'APERCORR'} < columns['FASTSPEC']


@pytest.mark.parametrize('rows', [
    [0], [NOBJ-1, 3, 40], [5, 5, 2], np.arange(10, 40), np.arange(0, NOBJ, 7), [], np.arange(NOBJ) % 3 == 0],
    ids=['one', 'unsorted', 'repeated', 'contiguous', 'sparse', 'none', 'boolean'])
def test_rows(catalog, rows):
    h5file, tables = catalog
    rows = np.asarray(rows, dtype=None if len(rows) else int)
    cat = read_fastspecfit(h5file, rows=rows)
    for table, expected in zip((cat.specphot, cat.fastfit), tables[1:]):
        _check(table, expected, rows)


def test_bad_rows(catalog):
    h5file, _ = catalog
    for rows in ([-1], [NOBJ], np.ones(NOBJ-1, bool)):
        with pytest.raises(IndexError):
            read_fastspecfit(h5file, rows=rows)
    with pytest.raises(ValueError, match='either rows or survey'):
        read_fastspecfit(h5file, rows=[0], survey='sv1')


def test_columns(catalog):
    """Only the companion files with the requested columns are needed."""
    h5file, tables = catalog
    os.rename(companion_file(h5file, 'extra'), h5file + '.moved')

    kwargs = dict(metadata_columns=['Z'], specphot_columns=['vdisp'])
    cat = read_fastspecfit(h5file, fastspec_columns=['TARGETID', 'HALPHA_FLUX'], **kwargs)
    _check(cat.specphot, tables[1], columns=['VDISP'])
    _check(cat.fastfit, tables[2], columns=['TARGETID', 'HALPHA_FLUX'])
    assert read_fastspecfit(h5file, fastspec_columns=[], **kwargs).fastfit is None

    with pytest.raises(FileNotFoundError, match='APERCORR'):
        read_fastspecfit(h5file, fastspec_columns=['APERCORR'], **kwargs)
    with pytest.raises(ValueError, match='NOPE_FLUX'):
        read_fastspecfit(h5file, fastspec_columns=['NOPE_FLUX'], **kwargs)
    with pytest.raises(ValueError, match='main file'):
        read_fastspecfit(companion_file(h5file, 'lines'))


def test_survey_program(catalog):
    h5file, tables = catalog
    survey, program = (np.asarray(tables[0][name]).astype('U') for name in ('SURVEY', 'PROGRAM'))
    assert read_row_ranges(h5file) == [('sv1', 'dark', 0, 25), ('sv3', 'backup', 25, 28),
                                       ('sv3', 'dark', 28, 68), ('special', 'dark', 68, 70)]
    for kwargs, keep in (({'survey': 'sv3'}, survey == 'sv3'),
                         ({'program': 'dark'}, program == 'dark'),
                         ({'survey': ['sv3', 'special'], 'program': 'dark'}, (survey != 'sv1') & (program == 'dark')),
                         ({'survey': 'sv2'}, survey == 'sv2')):
        cat = read_fastspecfit(h5file, **kwargs)
        assert len(cat.meta) == np.sum(keep)
        _check(cat.fastfit, tables[2], keep)


def test_string_lengths(make_catalog, tmp_path):
    """Strings can get longer after the first chunk has been written."""
    h5file = str(tmp_path / 'test.h5')
    with CatalogWriter(h5file, HEADER) as writer:
        for ii, survey in enumerate(('sv1', 'special', 'main')):
            writer.append(*make_catalog(CHUNK + 1, survey, first=100*ii))
    assert list(read_fastspecfit(h5file).fastfit['SURVEY']) == [
        survey for survey in ('sv1', 'special', 'main') for _ in range(CHUNK + 1)]
    assert check_file(h5file) == []


def test_inconsistent_tables(make_catalog, tmp_path):
    """Nothing is written if the tables cannot be combined."""
    good = make_catalog(CHUNK + 1)
    meta, specphot, fastfit = make_catalog(5)
    missing = fastfit.copy()
    missing.remove_column('APERCORR')

    for bad, match in (((meta, specphot, missing), 'different columns: APERCORR'),
                       (make_catalog(5, nknots=4), 'smooth-knot-spacing'),
                       ((meta, specphot[::-1], fastfit), 'same TARGETID'),
                       ((meta, specphot, None), 'requires a FASTSPEC table')):
        with pytest.raises(ValueError, match=match):
            with CatalogWriter(str(tmp_path / 'test.h5'), HEADER) as writer:
                writer.append(*good)
                writer.append(*bad)
        assert os.listdir(tmp_path) == []

    with pytest.raises(ValueError, match='different columns'):
        concatenate_tables([fastfit, missing], 'FASTSPEC')
    with pytest.raises(ValueError, match='No objects'):
        with CatalogWriter(str(tmp_path / 'test.h5'), HEADER):
            pass
    assert os.listdir(tmp_path) == []


def test_not_row_matched(catalog, make_catalog, tmp_path):
    """Do not combine files which were written at different times."""
    h5file, _ = catalog
    other = str(tmp_path / 'other.h5')
    with CatalogWriter(other, HEADER) as writer:
        writer.append(*make_catalog(NOBJ, first=1))
    os.replace(companion_file(other, 'lines'), companion_file(h5file, 'lines'))
    with pytest.raises(ValueError, match='not the same'):
        read_fastspecfit(h5file, fastspec_columns=['HALPHA_FLUX'])
    assert 'not row-matched' in check_file(h5file)[0]


def test_check_file(catalog):
    """Every kind of problem is found."""
    h5file, _ = catalog
    lines, extra = (companion_file(h5file, suffix) for suffix in ('lines', 'extra'))
    for filename in (h5file, lines, extra):
        assert check_file(filename) == []

    with h5py.File(h5file, 'r+') as F:
        F['SPECPHOT/VDISP'][3] = np.nan
        F['METADATA/TARGETID'][()] = F['METADATA/TARGETID'][()][::-1]
    assert check_file(h5file) == ['METADATA.TARGETID: does not match ROWHASH', 'SPECPHOT.VDISP: 1 NaN/inf value(s)']

    # flip one bit
    with h5py.File(lines) as F:
        chunk = F['FASTSPEC/HALPHA_FLUX'].id.get_chunk_info(1)
    with open(lines, 'r+b') as F:
        F.seek(chunk.byte_offset + chunk.size // 2)
        value = F.read(1)[0]
        F.seek(-1, os.SEEK_CUR)
        F.write(bytes([value ^ 4]))
    problems = check_file(lines)
    assert len(problems) == 1 and problems[0].startswith('FASTSPEC.HALPHA_FLUX: read error')

    with open(extra, 'r+b') as F:
        F.truncate(os.path.getsize(extra) // 2)
    assert 'could not check' in check_file(extra)[0]
    os.remove(extra)
    assert any(problem.startswith('missing') for problem in check_file(h5file))


def test_write_fastspecfit(make_catalog, tmp_path):
    """The format depends on the file name, and the contents do not."""
    from fastspecfit.io import write_fastspecfit

    tables = make_catalog(20)
    cats = []
    for ext in ('fits', 'h5'):
        outfile = str(tmp_path / f'test.{ext}')
        write_fastspecfit(*tables, outfile=outfile, specprod='test', coadd_type='healpix', nmonte=7)
        cats.append(read_fastspecfit(outfile, survey='main'))
    fits, h5 = cats
    assert fits.coadd_type == h5.coadd_type == 'healpix'
    assert fits.header['NMONTE'] == h5.header['NMONTE'] == 7
    for name in ('meta', 'specphot', 'fastfit'):
        _check(getattr(h5, name), getattr(fits, name))

    with pytest.raises(ValueError, match='cannot be divided'):
        write_fastspecfit(*tables, outfile=str(tmp_path / 'test2.h5'), nside=1)


def test_build_models_columns(catalog):
    """The models need all the FASTSPEC columns."""
    from fastspecfit.models import build_models
    h5file, _ = catalog
    with pytest.raises(ValueError, match='columns of the FASTSPEC table are needed'):
        build_models(read_fastspecfit(h5file, fastspec_columns=['HALPHA_FLUX']))
