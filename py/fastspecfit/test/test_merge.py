"""
fastspecfit.test.test_merge
===========================

Tests of mpi._domerge, which concatenates per-healpix/tile catalogs and
rebuilds the primary header (see issue #290).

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
    'cosmology': ('COSMO', 'flatLCDM'),
    'omega_m': ('OMEGAM', 0.25),
}

NONDEFAULT_FASTSPEC = {
    'no_smooth_continuum': ('NOSCORR', True),
    'smooth_knot_spacing': ('SMKNOTS', 650.),
    'ignore_photometry': ('NOPHOTO', True),
    'broadlinefit': ('BRDLFIT', False),
    'uncertainty_floor': ('UFLOOR', 0.05),
    'minsnr_balmer_broad': ('SNRBBALM', 3.5),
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

    meta, specphot, fastfit = read_to_merge_one(infile, mode)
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

        outfile = os.path.join(outdir, f'input-{ii}.fits')
        write_fastspecfit(meta1, specphot1, fastfit1, outfile=outfile,
                          specprod=SPECPROD, coadd_type=COADD_TYPE,
                          mode=mode, fphotofile='fphoto-test.yaml',
                          template_file='ftemplates-test.fits',
                          emlinesfile=emlinesfile,
                          constraintsfile='constraints-test.yaml',
                          verbose=False, **kwargs)
        outfiles.append(outfile)

    return outfiles, meta, specphot, fastfit, emlinesfile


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
@pytest.mark.parametrize('mode', ['fastspec', 'fastphot', 'fastspec_hii'])
def test_domerge(mode, request, tmp_path):
    """Merge two catalogs and check the primary header and tables."""
    import fitsio
    from fastspecfit.mpi import _domerge, read_to_merge_one

    infile = request.getfixturevalue(f'{mode}_output')
    hii = mode == 'fastspec_hii'
    if hii:
        mode = 'fastspec'
    fastphot = mode == 'fastphot'
    outfiles, meta0, specphot0, fastfit0, emlinesfile = \
        _write_inputs(infile, tmp_path, mode)

    mergefile = os.path.join(tmp_path, 'merged.fits')
    _domerge(outfiles, specprod=SPECPROD, coadd_type=COADD_TYPE,
             mergefile=mergefile, mode=mode)

    hdr = fitsio.read_header(mergefile)
    assert hdr['FITMODE'] == mode
    _check_header(hdr, fastphot, emlinesfile)
    _check_tables(*read_to_merge_one(mergefile, mode),
                  meta0, specphot0, fastfit0)

    extnames = [hdu.get_extname() for hdu in fitsio.FITS(mergefile)[1:]]
    if hii:
        assert 'MORELINES' in extnames
    else:
        assert 'MORELINES' not in extnames


@pytest.mark.filterwarnings("ignore::astropy.units.UnitsWarning")
def test_domerge_split_hdu(fastspec_hii_output, tmp_path):
    """With split_hdu=True, each HDU (including MORELINES) is written to its
    own file, each with the full primary header.

    """
    import fitsio
    from fastspecfit.mpi import _domerge

    outfiles, meta0, specphot0, fastfit0, emlinesfile = \
        _write_inputs(fastspec_hii_output, tmp_path, mode='fastspec')

    mergefile = os.path.join(tmp_path, 'merged.fits')
    _domerge(outfiles, specprod=SPECPROD, coadd_type=COADD_TYPE,
             mergefile=mergefile, split_hdu=True)
    assert not os.path.isfile(mergefile)

    for suffix in ('metadata', 'specphot', 'fastspec', 'morelines'):
        splitfile = mergefile.replace('.fits', f'-{suffix}.fits')
        assert os.path.isfile(splitfile)
        _check_header(fitsio.read_header(splitfile), False, emlinesfile)
        hdus = fitsio.FITS(splitfile)
        assert len(hdus) == 2
        assert hdus[1].get_nrows() == 2 * len(meta0)

    # FASTSPEC and MORELINES together hold every FASTSPEC column
    split_fastspec = fitsio.FITS(mergefile.replace('.fits', '-fastspec.fits'))['FASTSPEC'].get_colnames()
    split_morelines = fitsio.FITS(mergefile.replace('.fits', '-morelines.fits'))['MORELINES'].get_colnames()
    assert set(fastfit0.colnames) <= set(split_fastspec) | set(split_morelines)
