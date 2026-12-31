"""
fastspecfit.test.conftest
=========================

"""
import os
import pathlib
import shutil
import pytest
from urllib.request import urlopen

# Use the non-interactive Agg backend so QA tests can render figures in
# headless CI environments without a display.
os.environ.setdefault('MPLBACKEND', 'Agg')


def _download(url, filename, timeout=30., ntry=3):
    """Download a file, trying again if the connection stalls. An incomplete
    file is never left at ``filename``, since it could end up in a cache."""
    tmpfile = f'{filename}.tmp'
    for itry in range(ntry):
        try:
            with urlopen(url, timeout=timeout) as response, open(tmpfile, 'wb') as F:
                shutil.copyfileobj(response, F)
                size = response.headers['Content-Length']
                if size is not None and F.tell() != int(size):
                    raise OSError(f'Incomplete download of {url}')
            os.replace(tmpfile, filename)
            return
        except OSError: # includes URLError and timeouts
            if os.path.isfile(tmpfile):
                os.remove(tmpfile)
            if itry == ntry - 1:
                raise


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
                _download(url, templates)
            except Exception as e:
                if os.environ.get('GITHUB_ACTIONS'):
                    raise # otherwise, the checks pass without most of the tests
                pytest.skip(f'{url} unreachable ({e}) and no local copy at '
                            f'$FTEMPLATES_DIR/{template_version}/{templates_file}')

    yield templates

    # Skip cleanup when using a persistent cache directory.
    if not os.environ.get('FTEMPLATES_CACHE_DIR') and os.path.isfile(templates):
        os.remove(templates)


@pytest.fixture(scope='session')
def filenames(outdir):
    from importlib import resources
    redux_dir    = resources.files('fastspecfit').joinpath('test/data')
    specprod     = resources.files('fastspecfit').joinpath('test/data')
    mapdir       = resources.files('fastspecfit').joinpath('test/data')
    fphotodir    = resources.files('fastspecfit').joinpath('test/data')
    redrockfile  = resources.files('fastspecfit').joinpath('test/data/redrock-4-80613-thru20210324.fits')
    stackfile    = resources.files('fastspecfit').joinpath('test/data/stack-LRG.fits')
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
           f'--specprod {filenames["specprod"]} --templates {templates} --write-models')
    fastspec(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def fastqso_output(filenames, templates, outdir):
    """fastqso at a redshift (not the real one of this galaxy) where it fits all
    the components of the continuum, with an artificial absorption trough at 5830-5940
    Angstroms (2650-2700 Angstroms in the rest frame)."""
    import fitsio
    from fastspecfit.fastspecfit import fastqso
    outfile = os.path.join(outdir, 'fastqso.fits')

    # the spectra are read from the directory of the Redrock file
    qsodir = outdir / 'fastqso-input'
    qsodir.mkdir()
    redrockfile = pathlib.Path(filenames['redrockfile'])
    specfile = redrockfile.with_name(redrockfile.name.replace('redrock', 'coadd'))
    for infile in (redrockfile, specfile):
        shutil.copyfile(infile, qsodir / infile.name)
    with fitsio.FITS(str(qsodir / specfile.name), 'rw') as F:
        wave, flux = F['R_WAVELENGTH'].read(), F['R_FLUX'].read()
        # not zero, which means that there is no data
        flux[:, (wave > 5830.) & (wave < 5940.)] *= 0.02
        F['R_FLUX'].write(flux)

    cmd = (f'fastqso {qsodir / redrockfile.name} -o {outfile} --input-redshifts 1.2 '
           f'--targetids 39633345008634465 --redux_dir {filenames["redux_dir"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates} --write-models --nmonte 5')
    fastqso(args=cmd.split()[1:])
    yield outfile


@pytest.fixture(scope='session')
def wing_constraints():
    """Default constraints (which include an optional [OIII] wing) plus some settings
    which are off by default, as a dictionary."""
    import yaml
    from importlib import resources
    with open(resources.files('fastspecfit').joinpath('data/emline-constraints.yaml')) as F:
        raw = yaml.safe_load(F)
    raw['combined'] = [{'label': 'OIII_5007_TOTAL', 'lines': ['oiii_5007', 'oiii_5007_wing']}]
    raw['moments'] = [{'label': 'OIII_5007', 'lines': ['oiii_5007']}]
    wing, = [g for g in raw['global']['kinematic_groups'] if g['name'] == 'wing']
    wing['mask'] = True
    yield raw


@pytest.fixture(scope='session')
def fastspec_nondefault_output(filenames, templates, outdir, wing_constraints):
    """fastspec with non-default options which fastqa and build_models must
    get from the header."""
    import yaml
    from fastspecfit.fastspecfit import fastspec, parse
    outfile = os.path.join(outdir, 'fastspec-nondefault.fits')
    constraintsfile = os.path.join(outdir, 'wing.yaml')
    with open(constraintsfile, 'w') as F:
        yaml.safe_dump(wing_constraints, F)
    cmd = (f'fastspec {filenames["redrockfile"]} -o {outfile} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates} --write-models '
           f'--nmonte 0 --cosmology flatLCDM --omega-m 0.25 --vdisp-nominal 220 --ignore-quasarnet '
           f'--constraintsfile {constraintsfile}')
    fastspec(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def fastspec_hii_output(filenames, templates, outdir):
    """fastspec with the HII-region maximal line list
    (--constraintsfile): 81 lines, enough to exceed the FITS 999-column limit
    and trigger the FASTSPEC/MORELINES HDU split (see issue #236)."""
    from importlib import resources
    from fastspecfit.fastspecfit import fastspec, parse
    constraintsfile = str(resources.files('fastspecfit').joinpath('data/emline-constraints-hii.yaml'))
    outfile = os.path.join(outdir, 'fastspec-hii.fits')
    cmd = (f'fastspec {filenames["redrockfile"]} -o {outfile} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates} '
           f'--constraintsfile {constraintsfile}')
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
    fitted. The slope of the attenuation curve is free."""
    from fastspecfit.fastspecfit import fastspec, parse
    outfile = os.path.join(outdir, 'fastspec-fixedtauv.fits')
    cmd = (f'fastspec {filenames["redrockfile"]} -o {outfile} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates} '
           f'--tauv-bounds 0.3 0.3 --fit-dust-slope --write-models')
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
           f'--smooth-knot-spacing 500 --write-models')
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
def fastphot_maxtauv_output(filenames, templates, outdir):
    """fastphot with an upper bound on tau(V) which is well below the
    best-fitting value, so that every realization is at the bound."""
    from fastspecfit.fastspecfit import fastphot, parse
    outfile = os.path.join(outdir, 'fastphot-maxtauv.fits')
    cmd = (f'fastphot {filenames["redrockfile"]} -o {outfile} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--redux_dir {filenames["redux_dir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates} '
           f'--tauv-bounds 0 0.02 --nmonte 10')
    fastphot(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def fastphot_dr11_output(filenames, templates, outdir):
    """fastphot with DR11 photometry (in the north, so no i-band)."""
    from importlib import resources
    from fastspecfit.fastspecfit import fastphot, parse
    fphotofile = resources.files('fastspecfit').joinpath('data/legacysurvey-dr11.yaml')
    outfile = os.path.join(outdir, 'fastphot-dr11.fits')
    cmd = (f'fastphot {filenames["redrockfile"]} -o {outfile} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"].joinpath("dr11")} '
           f'--fphotofile {fphotofile} --redux_dir {filenames["redux_dir"]} '
           f'--specprod {filenames["specprod"]} --templates {templates}')
    fastphot(args=parse(options=cmd.split()[1:]))
    yield outfile


@pytest.fixture(scope='session')
def fastphot_cuts_output(filenames, templates, outdir):
    """fastphot without W2 and W4 (FRACFLUX) and W3 (bands_to_fit)."""
    import yaml
    from importlib import resources
    from fastspecfit.fastspecfit import fastphot, parse
    with open(resources.files('fastspecfit').joinpath('data/legacysurvey-dr9.yaml')) as F:
        params = yaml.safe_load(F)
    params['bands_to_fit'][5] = False
    params['max_fracflux'][4] = 0.01
    fphotofile = os.path.join(outdir, 'cuts.yaml')
    with open(fphotofile, 'w') as F:
        yaml.safe_dump(params, F)
    outfile = os.path.join(outdir, 'fastphot-cuts.fits')
    cmd = (f'fastphot {filenames["redrockfile"]} -o {outfile} '
           f'--mapdir {filenames["mapdir"]} --fphotodir {filenames["fphotodir"]} '
           f'--fphotofile {fphotofile} --redux_dir {filenames["redux_dir"]} --nmonte 0 '
           f'--specprod {filenames["specprod"]} --templates {templates}')
    fastphot(args=parse(options=cmd.split()[1:]))
    yield outfile, fphotofile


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


@pytest.fixture(scope='session')
def make_catalog():
    """Function which makes a small catalog without any fitting."""
    import numpy as np
    from astropy.table import Table

    def _make_catalog(nobj=10, survey='main', program='dark', healpix=100, first=0, nknots=3):
        """Return the METADATA, SPECPHOT, and FASTSPEC tables of ``nobj``
        objects with consecutive target IDs which start at ``first``."""
        rng = np.random.default_rng(first)
        ids = Table({'TARGETID': np.arange(first, first + nobj, dtype='i8'),
                     'SURVEY': np.full(nobj, survey), 'PROGRAM': np.full(nobj, program),
                     'HEALPIX': np.full(nobj, healpix, dtype='i4')})

        def table(columns):
            out = ids.copy()
            for name, (shape, unit) in columns.items():
                out[name] = rng.normal(size=(nobj,) + shape).astype('f4')
                out[name].unit = unit
            return out

        meta = table({'FLUX_R': ((), 'nanomaggies')})
        meta['RA'], meta['DEC'] = rng.uniform(0., 360., nobj), rng.uniform(-30., 80., nobj)
        meta['Z'] = meta['Z_RR'] = rng.uniform(0., 1., nobj)
        meta['Z'][0] += 1. # one corrected redshift
        specphot = table({'COEFF': ((5,), None), 'VDISP': ((), 'km / s'), 'LOGMSTAR': ((), 'solMass')})
        fastfit = table({'APERCORR': ((), None), 'SMOOTHKNOTS_B': ((nknots,), 'Angstrom'),
                         'HALPHA_AMP': ((), None), 'HALPHA_AMP_IVAR': ((), None),
                         'HALPHA_BOXFLUX': ((), None), 'HALPHA_FLUX': ((), '1e-17 erg / (s cm2)')})
        return meta, specphot, fastfit

    return _make_catalog


@pytest.fixture
def catalog_tree(make_catalog, tmp_path, monkeypatch):
    """Per-healpix catalogs of several surveys and programs. Some of the
    targets are in more than one of them."""
    from fastspecfit.io import write_fastspecfit

    monkeypatch.setenv('DESI_SPECTRO_REDUX', str(tmp_path))
    nobj = {('sv1', 'dark'): 12, ('sv1', 'other'): 11, ('sv3', 'bright'): 13, ('sv3', 'dark'): 14,
            ('special', 'dark'): 15, ('main', 'dark'): 16}
    for (survey, program), nobj1 in nobj.items():
        for ipix, healpix in enumerate((100, 2345)):
            pixdir = tmp_path / 'test' / 'healpix' / survey / program / str(healpix // 100) / str(healpix)
            pixdir.mkdir(parents=True)
            write_fastspecfit(*make_catalog(nobj1, survey, program, healpix, first=100*ipix),
                              outfile=str(pixdir / f'fastspec-{survey}-{program}-{healpix}.fits.gz'),
                              specprod='test', coadd_type='healpix', nmonte=7)
    # total number of objects of each survey and program
    return tmp_path, {key: 2 * nobj1 for key, nobj1 in nobj.items()}
