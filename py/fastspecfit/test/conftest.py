"""
fastspecfit.test.conftest
=========================

"""
import os
import pathlib
import pytest
from urllib.request import urlretrieve

# Use the non-interactive Agg backend so QA tests can render figures in
# headless CI environments without a display.
os.environ.setdefault('MPLBACKEND', 'Agg')


@pytest.fixture(scope='session')
def template_version():
    from fastspecfit.templates import Templates
    yield Templates.DEFAULT_TEMPLATEVERSION


@pytest.fixture(scope='session')
def outdir(tmp_path_factory):
    outdir = tmp_path_factory.mktemp('data')
    yield outdir


@pytest.fixture(scope='session')
def templatedir(outdir, template_version):
    cache_dir = os.environ.get('FTEMPLATES_CACHE_DIR')
    if cache_dir:
        templatedir = pathlib.Path(cache_dir) / template_version
        templatedir.mkdir(parents=True, exist_ok=True)
    else:
        templatedir = outdir / template_version
        templatedir.mkdir()
    yield templatedir


@pytest.fixture(scope='session')
def templates(templatedir, template_version):
    templates_file = f'ftemplates-chabrier-{template_version}.fits'
    templates = os.path.join(templatedir, templates_file)

    if not os.path.isfile(templates):
        if os.path.islink(templates):  # stale symlink from a prior cached run
            os.remove(templates)

        # Prefer a local FTEMPLATES_DIR checkout (e.g. a template version not
        # yet published to the public URL) over hitting the network; symlink
        # it into templatedir so it's still found at the usual
        # <templatedir>/<file> location expected elsewhere (e.g.
        # get_templates_filename's FTEMPLATES_DIR auto-detection).
        ftemplates_dir = os.environ.get('FTEMPLATES_DIR')
        local = os.path.join(ftemplates_dir, template_version, templates_file) if ftemplates_dir else None
        if local and os.path.isfile(local):
            os.symlink(local, templates)
        else:
            url = f"https://data.desi.lbl.gov/public/external/templates/fastspecfit/{template_version}/{templates_file}"
            try:
                urlretrieve(url, templates)
            except Exception as e:
                pytest.skip(f'{url} unreachable ({e}) and no local copy at '
                            f'$FTEMPLATES_DIR/{template_version}/{templates_file}')

    yield templates

    # Skip cleanup when using a persistent cache directory.
    if not os.environ.get('FTEMPLATES_CACHE_DIR') and os.path.isfile(templates):
        os.remove(templates)


def add_stack_resolution(infile, outfile, sigma=0.5, ndiag=11):
    """Copy a stack, adding a Gaussian resolution matrix of width ``sigma``
    (Angstrom); the default is roughly the rest-frame DESI resolution of the
    z~0.4 LRG stack."""
    import fitsio
    import numpy as np
    from shutil import copyfile

    wave = fitsio.read(infile, 'WAVE')
    nobj = fitsio.read(infile, 'FLUX').shape[0]
    offsets = (np.arange(ndiag) - ndiag // 2) * np.median(np.diff(wave))
    kernel = np.exp(-0.5 * (offsets / sigma)**2)
    kernel /= np.sum(kernel)
    res = np.tile(kernel[np.newaxis, :, np.newaxis], (nobj, 1, len(wave)))

    copyfile(infile, outfile)
    with fitsio.FITS(outfile, 'rw') as F:
        F.write(res.astype('f4'), extname='RES')


@pytest.fixture(scope='session')
def filenames(outdir):
    from importlib import resources
    redux_dir    = resources.files('fastspecfit').joinpath('test/data')
    specprod     = resources.files('fastspecfit').joinpath('test/data')
    mapdir       = resources.files('fastspecfit').joinpath('test/data')
    fphotodir    = resources.files('fastspecfit').joinpath('test/data')
    redrockfile  = resources.files('fastspecfit').joinpath('test/data/redrock-4-80613-thru20210324.fits')
    stackfile    = os.path.join(outdir, 'stack-LRG.fits')
    add_stack_resolution(resources.files('fastspecfit').joinpath('test/data/stack-LRG.fits'), stackfile)
    yield {
        'redux_dir':        redux_dir,
        'specprod':         specprod,
        'mapdir':           mapdir,
        'fphotodir':        fphotodir,
        'redrockfile':      redrockfile,
        'stackfile':        stackfile,
        'fastphot_outfile': os.path.join(outdir, 'fastphot.fits'),
        'fastspec_outfile': os.path.join(outdir, 'fastspec.fits'),
        'stackfit_outfile': os.path.join(outdir, 'stackfit.fits'),
    }


@pytest.fixture(scope='session')
def fastphot_output(filenames, templates):
    from fastspecfit.fastspecfit import fastphot, parse
    outfile = filenames['fastphot_outfile']
    cmd = (f'fastphot {filenames["redrockfile"]} -o {outfile} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates}')
    fastphot(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def fastspec_output(filenames, templates):
    from fastspecfit.fastspecfit import fastspec, parse
    outfile = filenames['fastspec_outfile']
    cmd = (f'fastspec {filenames["redrockfile"]} -o {outfile} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates}')
    fastspec(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def fastspec_hii_output(filenames, templates, outdir):
    """fastspec with the HII-region maximal line list (--emlinesfile/
    --constraintsfile): 63 lines, enough to exceed the FITS 999-column limit
    and trigger the FASTSPEC/MORELINES HDU split (see issue #236)."""
    from importlib import resources
    from fastspecfit.fastspecfit import fastspec, parse
    emlinesfile = str(resources.files('fastspecfit').joinpath('data/emlines-hii.ecsv'))
    constraintsfile = str(resources.files('fastspecfit').joinpath('data/emline-constraints-hii.yaml'))
    outfile = os.path.join(outdir, 'fastspec-hii.fits')
    cmd = (f'fastspec {filenames["redrockfile"]} -o {outfile} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates} '
           f'--emlinesfile {emlinesfile} --constraintsfile {constraintsfile}')
    fastspec(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def fastspec_fixedvdisp_output(filenames, templates, outdir):
    """fastspec with equal --vdisp-bounds: fixed convolution kernel, no
    chi2 scan/optimizer (see issue #266)."""
    from fastspecfit.fastspecfit import fastspec, parse
    outfile = os.path.join(outdir, 'fastspec-fixedvdisp.fits')
    cmd = (f'fastspec {filenames["redrockfile"]} -o {outfile} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates} '
           f'--vdisp-bounds 0 0')
    fastspec(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def fastspec_fixedtauv_output(filenames, templates, outdir):
    """fastspec with equal (non-zero) --tauv-bounds: tau(V) is fixed, not
    fitted."""
    from fastspecfit.fastspecfit import fastspec, parse
    outfile = os.path.join(outdir, 'fastspec-fixedtauv.fits')
    cmd = (f'fastspec {filenames["redrockfile"]} -o {outfile} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates} '
           f'--tauv-bounds 0.3 0.3')
    fastspec(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def fastspec_smooth_output(filenames, templates, outdir):
    """fastspec with a non-default smooth-continuum knot spacing."""
    from fastspecfit.fastspecfit import fastspec, parse
    outfile = os.path.join(outdir, 'fastspec-smooth.fits')
    cmd = (f'fastspec {filenames["redrockfile"]} -o {outfile} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates} '
           f'--smooth-knot-spacing 500')
    fastspec(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def fastphot_notauv_output(filenames, templates, outdir):
    """fastphot with --tauv-bounds 0 0: dust-free fit."""
    from fastspecfit.fastspecfit import fastphot, parse
    outfile = os.path.join(outdir, 'fastphot-notauv.fits')
    cmd = (f'fastphot {filenames["redrockfile"]} -o {outfile} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates} '
           f'--tauv-bounds 0 0')
    fastphot(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def stackfit_output(filenames, templates):
    from fastspecfit.fastspecfit import stackfit, parse
    outfile = filenames['stackfit_outfile']
    cmd = f'stackfit {filenames["stackfile"]} -o {outfile} --templates {templates}'
    stackfit(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def stackfit_notauv_output(filenames, templates, outdir):
    """stackfit with --tauv-bounds 0 0; the LRG stack has a well-measured
    velocity dispersion, so this exercises the fixed-tau(V) vdisp fit."""
    from fastspecfit.fastspecfit import stackfit, parse
    outfile = os.path.join(outdir, 'stackfit-notauv.fits')
    cmd = (f'stackfit {filenames["stackfile"]} -o {outfile} --templates {templates} '
           f'--tauv-bounds 0 0')
    stackfit(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def suprime_filenames(outdir):
    from importlib import resources
    from fastspecfit.test.build_test_spectra import TARGETS

    target = next(t for t in TARGETS if t['label'] == 'loa-suprime')

    datadir      = resources.files('fastspecfit').joinpath('test/data')
    redrockfile  = datadir.joinpath('redrock-special-dark-27247.fits')
    photinfofile = datadir.joinpath('suprime-photinfo.fits')
    phoyamlfile  = datadir.joinpath('suprime-photinfo.yaml')

    for f in [redrockfile, photinfofile]:
        if not os.path.isfile(str(f)):
            pytest.skip(f'Missing test fixture: {f}')

    yield {
        'redrockfile':      str(redrockfile),
        'fphotodir':        f'{photinfofile}[{target["phot_ext"]}]',
        'fphotofile':       str(phoyamlfile),
        'mapdir':           str(datadir),
        'targetid':         target['targetid'],
        'input_redshift':   target['input_redshift'],
        'fastspec_outfile': os.path.join(outdir, 'fastspec-suprime.fits'),
    }


@pytest.fixture(scope='session')
def fastspec_suprime_output(suprime_filenames, templates):
    from fastspecfit.fastspecfit import fastspec, parse
    outfile = suprime_filenames['fastspec_outfile']
    tid     = suprime_filenames['targetid']
    z       = suprime_filenames['input_redshift']
    cmd = (f'fastspec {suprime_filenames["redrockfile"]} -o {outfile} '
           f'--redux_dir {suprime_filenames["mapdir"]} '
           f'--fphotodir {suprime_filenames["fphotodir"]} '
           f'--fphotofile {suprime_filenames["fphotofile"]} '
           f'--mapdir {suprime_filenames["mapdir"]} '
           f'--targetids {tid} --input-redshifts {z} --constrain-age '
           f'--templates {templates}')
    fastspec(args=parse(options=cmd.split()[1:]))
    yield outfile
