"""
fastspecfit.test.test_merge
===========================

Tests of merging per-healpix/tile catalogs, including rebuilding the primary
header (see issue #290) and deciding what to merge together.

"""
import os
import pytest
import numpy as np

# primary-header keywords written by io.write_fastspecfit, and non-default
# values for each, keyed by the corresponding write_fastspecfit argument
NONDEFAULT = {
    'inputz': ('INPUTZ', True),
    'inputseeds': ('INPUTS', True),
    'constrain_age': ('CONSAGE', True),
    'use_quasarnet': ('USEQNET', False),
    'nmonte': ('NMONTE', 7),
    'seed': ('SEED', 42),
    'vdisp_nominal': ('VDISPNOM', 155.),
    'vdisp_bounds': ('VDISPBND', (60., 400.)),
    'tauv_bounds': ('TAUVBND', (0., 3.)),
    'dust_slope_bounds': ('SLOPEBND', (-1.3, -0.4)),
    'cosmology': ('COSMO', 'flatLCDM'),
    'omega_m': ('OMEGAM', 0.25),
}

NONDEFAULT_FASTSPEC = {
    'no_smooth_continuum': ('NOSCORR', True),
    'smooth_knot_spacing': ('SMKNOTS', 650.),
    'ignore_photometry': ('NOPHOTO', True),
    'broadlinefit': ('BRDLFIT', False),
    'optional_lines': ('OPTLINES', False),
    'uncertainty_floor': ('UFLOOR', 0.05),
    'fluxcal_uncertainty': ('FLUXCAL', 0.03),
}

SPECPROD, COADD_TYPE = 'test', 'healpix'


def _write_inputs(infile, outdir, mode):
    """Write two single-object catalogs from one fastspec/fastphot output
    file, with non-default values for every primary-header keyword.

    """
    import fitsio
    from desiutil.depend import getdep, hasdep
    from fastspecfit.io import write_fastspecfit
    from fastspecfit.mpi import read_to_merge_one

    meta, specphot, fastfit, absorption = read_to_merge_one(infile, mode)
    fastphot = mode == 'fastphot'

    # carry over the emission-line file, which write_fastspecfit needs to
    # split FASTSPEC into FASTSPEC+MORELINES
    hdr = fitsio.read_header(infile)
    emlinesfile = getdep(hdr, 'EMLINES_FILE') if hasdep(hdr, 'EMLINES_FILE') else None

    kwargs = {arg: val for arg, (_, val) in NONDEFAULT.items()}
    if not fastphot:
        kwargs.update({arg: val for arg, (_, val) in NONDEFAULT_FASTSPEC.items()})

    outfiles = []
    for ii, offset in enumerate((0, 1)):
        meta1, specphot1 = meta.copy(), specphot.copy()
        meta1['TARGETID'] += offset
        specphot1['TARGETID'] += offset
        if fastphot:
            fastfit1 = None
        else:
            fastfit1 = fastfit.copy()
            fastfit1['TARGETID'] += offset
        # the second object does not have any absorption
        absorption1 = None if absorption is None else absorption[:len(absorption) * (1 - offset)]

        outfile = os.path.join(outdir, f'input-{ii}.fits')
        write_fastspecfit(meta1, specphot1, fastfit1, absorption=absorption1, outfile=outfile,
                          specprod=SPECPROD, coadd_type=COADD_TYPE,
                          mode=mode, fphotofile='fphoto-test.yaml',
                          template_file='ftemplates-test.fits',
                          emlinesfile=emlinesfile,
                          constraintsfile='constraints-test.yaml',
                          **kwargs)
        outfiles.append(outfile)

    return outfiles, meta, specphot, fastfit, absorption, emlinesfile


def _check_header(hdr, fastphot, emlinesfile):
    """Check that the merged primary header has every non-default value."""
    from desiutil.depend import getdep

    keys = list(NONDEFAULT.values())
    if not fastphot:
        keys += list(NONDEFAULT_FASTSPEC.values())

    for key, val in keys:
        if isinstance(val, tuple):
            assert tuple(float(x) for x in hdr[key].split(',')) == val, key
        else:
            assert hdr[key] == val, key

    assert hdr['SPECPROD'] == SPECPROD
    assert hdr['COADDTYP'] == COADD_TYPE
    assert getdep(hdr, 'FPHOTO_FILE') == 'fphoto-test.yaml'
    assert getdep(hdr, 'FTEMPLATES_FILE') == 'ftemplates-test.fits'
    assert getdep(hdr, 'CONSTRAINTS_FILE') == 'constraints-test.yaml'
    if emlinesfile is not None:
        assert getdep(hdr, 'EMLINES_FILE') == emlinesfile


def _check_tables(meta, specphot, fastfit, meta0, specphot0, fastfit0):
    """Check the row counts, column names, and order of the merged tables."""
    targetids = np.hstack((meta0['TARGETID'], meta0['TARGETID'] + 1))
    for tbl, tbl0 in zip((meta, specphot, fastfit), (meta0, specphot0, fastfit0)):
        if tbl0 is None:
            assert tbl is None
            continue
        assert len(tbl) == 2 * len(tbl0)
        assert tbl.colnames == tbl0.colnames
        assert np.all(tbl['TARGETID'] == targetids)


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
@pytest.mark.parametrize('ext', ['fits', 'h5'])
@pytest.mark.parametrize('mode', ['fastspec', 'fastphot', 'fastspec_hii', 'fastqso'])
def test_domerge(mode, ext, request, tmp_path):
    """Merge two catalogs and check the primary header and tables."""
    import fitsio
    from fastspecfit.hdf5 import ID_COLUMNS, check_file
    from fastspecfit.io import ABSORPTION_COLUMNS, read_fastspecfit
    from fastspecfit.mpi import _domerge, read_to_merge_one

    infile = request.getfixturevalue(f'{mode}_output')
    hii = mode == 'fastspec_hii'
    if hii:
        mode = 'fastspec'
    fastphot = mode == 'fastphot'
    outfiles, meta0, specphot0, fastfit0, absorption0, emlinesfile = \
        _write_inputs(infile, tmp_path, mode)

    mergefile = os.path.join(tmp_path, f'merged.{ext}')
    _domerge(outfiles, specprod=SPECPROD, coadd_type=COADD_TYPE,
             mergefile=mergefile, mode=mode)

    # any number of rows for each object
    absorption = read_fastspecfit(mergefile, read_absorption=True).absorption
    if mode == 'fastqso':
        assert len(absorption0) > 0
        assert absorption.colnames == absorption0.colnames
        # the same identifying columns as in the other tables
        idcols = [col for col in specphot0.colnames if col in ID_COLUMNS]
        assert absorption.colnames == idcols + list(ABSORPTION_COLUMNS)
        for col in absorption.colnames:
            assert np.array_equal(absorption[col], absorption0[col]), col
        for row, nrow in enumerate((len(absorption0), 0)):
            assert len(read_fastspecfit(mergefile, rows=[row], read_absorption=True).absorption) == nrow
    else:
        assert absorption is None

    if ext == 'h5':
        assert check_file(mergefile) == []
        cat = read_fastspecfit(mergefile)
        cat.meta.remove_column('SPECPROD') # added by read_fastspecfit
        assert cat.mode.name == mode
        _check_header(cat.header, fastphot, emlinesfile)
        _check_tables(cat.meta, cat.specphot, cat.fastfit, meta0, specphot0, fastfit0)
        return

    hdr = fitsio.read_header(mergefile)
    assert hdr['FITMODE'] == mode
    _check_header(hdr, fastphot, emlinesfile)
    _check_tables(*read_to_merge_one(mergefile, mode)[:3],
                  meta0, specphot0, fastfit0)

    extnames = [hdu.get_extname() for hdu in fitsio.FITS(mergefile)[1:]]
    if hii:
        assert 'MORELINES' in extnames
    else:
        assert 'MORELINES' not in extnames


def test_merge_groups():
    """The SV and special surveys are merged only if they are complete."""
    from fastspecfit.mpi import PROGRAMS, SV_SURVEYS, merge_groups

    surveys = ['main', 'special', *SV_SURVEYS]
    groups = merge_groups(surveys, PROGRAMS)
    assert groups[0] == ('sv', list(SV_SURVEYS), list(PROGRAMS))
    assert groups[1] == ('special', ['special'], list(PROGRAMS))
    assert {name for name, _, _ in groups[2:]} == {f'main-{program}' for program in PROGRAMS}

    # not all the programs or not all the SV surveys
    assert merge_groups(['special', 'sv3'], ['dark']) == [
        ('special-dark', ['special'], ['dark']), ('sv3-dark', ['sv3'], ['dark'])]
    assert 'sv' not in [name for name, _, _ in merge_groups(['sv1', 'sv3'], PROGRAMS)]

    # in FITS, never
    groups = merge_groups(surveys, PROGRAMS, merge_format='fits')
    assert len(groups) == len(surveys) * len(PROGRAMS)


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_merge_fastspecfit(catalog_tree):
    """Merge a tree of catalogs into HDF5 and compare with the FITS ones."""
    from fastspecfit.hdf5 import read_row_ranges
    from fastspecfit.io import read_fastspecfit
    from fastspecfit.mpi import PROGRAMS, SV_SURVEYS, merge_fastspecfit

    outdir, nobj = catalog_tree
    catdir = outdir / 'test' / 'catalogs'
    kwargs = dict(specprod='test', coadd_type='healpix', survey=['main', 'special', *SV_SURVEYS],
                  program=PROGRAMS, outdir_data=str(outdir))
    merge_fastspecfit(**kwargs)
    assert {path.name for path in catdir.iterdir()} == {
        f'fastspec-test-{name}{suffix}.h5' for name in ('sv', 'special', 'main-dark')
        for suffix in ('', '-lines', '-extra')}

    merge_fastspecfit(merge_format='fits', nside=0, **kwargs)
    for (survey, program), nobj1 in nobj.items():
        fits = read_fastspecfit(str(catdir / f'fastspec-test-{survey}-{program}.fits'))
        name = 'sv' if survey in SV_SURVEYS else survey if survey == 'special' else f'{survey}-{program}'
        h5 = read_fastspecfit(str(catdir / f'fastspec-test-{name}.h5'), survey=survey, program=program)
        assert len(h5.meta) == nobj1
        assert h5.header['NMONTE'] == fits.header['NMONTE'] == 7
        for table1, table2 in zip((h5.meta, h5.specphot, h5.fastfit), (fits.meta, fits.specphot, fits.fastfit)):
            assert table1.colnames == table2.colnames
            for col in table1.colnames:
                assert np.array_equal(table1[col], table2[col]), col

    # the rows of each survey and program are contiguous
    svfile = str(catdir / 'fastspec-test-sv.h5')
    ranges = read_row_ranges(svfile)
    assert {(survey, program): stop - start for survey, program, start, stop in ranges} == {
        key: value for key, value in nobj.items() if key[0] in SV_SURVEYS}
    assert len(ranges) == 4

    # existing files are not replaced by default
    mtime = os.stat(svfile).st_mtime_ns
    merge_fastspecfit(**kwargs)
    assert os.stat(svfile).st_mtime_ns == mtime
    merge_fastspecfit(overwrite=True, **kwargs)
    assert os.stat(svfile).st_mtime_ns > mtime


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_merge_multiprocessing(catalog_tree):
    """The order of the objects does not depend on the number of processes."""
    from fastspecfit.hdf5 import read_header
    from fastspecfit.mpi import _domerge_hdf5

    outdir, nobj = catalog_tree
    infiles = sorted(str(path) for path in outdir.glob('test/healpix/*/*/*/*/*.fits.gz'))
    headers = []
    for mp in (1, 2):
        mergefile = str(outdir / f'merged-{mp}.h5')
        _domerge_hdf5(infiles, mergefile, specprod='test', coadd_type='healpix', mp=mp, nbatch=1)
        headers.append(read_header(mergefile))
    assert headers[0] == headers[1] # includes ROWHASH
    assert headers[0]['NOBJ'] == sum(nobj.values())


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_merge_units(catalog_tree):
    """The units of the input files are in the merged HDF5 files."""
    import h5py
    from fastspecfit.io import read_units
    from fastspecfit.mpi import merge_fastspecfit

    outdir, _ = catalog_tree
    merge_fastspecfit(specprod='test', coadd_type='healpix', survey=['main'], program=['dark'],
                      outdir_data=str(outdir))
    units = read_units(str(outdir / 'test/healpix/main/dark/1/100/fastspec-main-dark-100.fits.gz'))
    assert units['VDISP'] and units['HALPHA_FLUX'] and 'COEFF' not in units
    for suffix, table, col in (('', 'SPECPHOT', 'VDISP'), ('-lines', 'FASTSPEC', 'HALPHA_FLUX')):
        with h5py.File(outdir / f'test/catalogs/fastspec-test-main-dark{suffix}.h5') as h5file:
            assert h5file[table][col].attrs['unit'] == units[col]


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
@pytest.mark.parametrize('ext', ['fits', 'h5'])
def test_merge_targeting_columns(make_catalog, tmp_path, monkeypatch, ext):
    """Merge surveys with different targeting columns; see issue #357."""
    from fastspecfit import hdf5
    from fastspecfit.io import TARGETINGBITS, read_fastspecfit, write_fastspecfit
    from fastspecfit.mpi import _domerge

    monkeypatch.setattr(hdf5, 'CHUNK', 8) # some of the rows are already written
    names = {'main': ['DESI_TARGET'], 'sv1': ['DESI_TARGET', 'SV1_DESI_TARGET'],
             'sv3': ['DESI_TARGET', 'SV1_DESI_TARGET', 'SV3_DESI_TARGET']}
    assert set(names['sv3']) <= set(TARGETINGBITS['all'])
    infiles, metas = {}, {}
    for isurvey, (survey, columns) in enumerate(names.items()):
        tables = make_catalog(11, survey, first=100*isurvey)
        for icol, col in enumerate(columns):
            tables[0].add_column(2**(40 + icol) + np.arange(11), name=col, index=4 + icol)
        infiles[survey] = str(tmp_path / f'{survey}.fits')
        write_fastspecfit(*tables, outfile=infiles[survey], specprod='test', coadd_type='healpix')
        metas[survey] = tables[0]

    for order in (('main', 'sv1', 'sv3'), ('sv3', 'sv1', 'main'), ('sv1', 'sv3', 'main')):
        mergefile = str(tmp_path / f'{"-".join(order)}.{ext}')
        _domerge([infiles[survey] for survey in order], mergefile=mergefile, specprod='test', coadd_type='healpix')
        meta = read_fastspecfit(mergefile).meta
        assert np.array_equal(meta['TARGETID'], np.hstack([metas[survey]['TARGETID'] for survey in order]))
        assert [col for col in meta.colnames if col in names['sv3']] == names['sv3']
        for col in names['sv3']:
            expected = [metas[survey][col] if col in names[survey] else np.zeros(11, int) for survey in order]
            assert np.array_equal(meta[col], np.hstack(expected)), (order, col)
        if ext == 'h5':
            assert hdf5.check_file(mergefile) == []


def test_merge_nside(catalog_tree):
    """Only the large FITS catalogs are divided by healpixel."""
    from fastspecfit.mpi import merge_fastspecfit

    outdir, _ = catalog_tree
    kwargs = dict(specprod='test', coadd_type='healpix', survey=['main', 'sv3'], program=['dark'],
                  outdir_data=str(outdir))
    merge_fastspecfit(merge_format='fits', nside=1, **kwargs)
    names = [path.name for path in (outdir / 'test' / 'catalogs').iterdir()]
    assert 'fastspec-test-sv3-dark.fits' in names
    assert 'fastspec-test-main-dark.fits' not in names
    assert any(name.startswith('fastspec-test-main-dark-nside1-hp') for name in names)

    with pytest.raises(ValueError, match='Unknown merge format'):
        merge_fastspecfit(merge_format='csv', **kwargs)
