"""
fastspecfit.test.test_scripts
=============================

Tests of the scripts, most of which use the merged catalogs.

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
    from fastspecfit.compare import match_catalogs as match
    cat1 = {'TARGETID': np.array([5, 7, 5, 9]), 'SURVEY': np.array(['sv1', 'sv1', 'sv3', 'sv3']),
            'PROGRAM': np.array(['dark'] * 4)}
    cat2 = {'TARGETID': np.array([9, 5]), 'SURVEY': np.array([b'sv3 ', b'sv3 ']),
            'PROGRAM': np.array([b'dark', b'dark'])}
    idx1, idx2 = match(cat1, cat2)
    assert (list(idx1), list(idx2)) == ([2, 3], [1, 0])

    # different surveys do not match
    cat2['SURVEY'][:] = b'main'
    assert len(match(cat1, cat2)[0]) == 0


def test_compare_formats(merged):
    """The values which are compared do not depend on the format."""
    from fastspecfit.compare import match_catalogs, read_catalog
    merged('fits')
    vacdir, nobj = merged('hdf5')
    fits = read_catalog(str(vacdir / 'catalogs' / 'fastspec-test-sv3-dark.fits'))
    h5 = read_catalog(str(vacdir / 'catalogs' / 'fastspec-test-sv.h5'))
    assert 'COEFF' not in h5 # not compared

    idx1, idx2 = match_catalogs(h5, fits)
    assert len(idx1) == nobj['sv3', 'dark']
    for col in ('TARGETID', 'VDISP', 'LOGMSTAR', 'APERCORR', 'HALPHA_FLUX'):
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


def test_slurm_partition():
    """Every file is in one job, and the files of a pixel are in the same job."""
    partition = _load('generate-fast-slurm')['partition_by_pixel']
    rng = np.random.default_rng(1)
    pixels = np.hstack([np.arange(200), np.arange(50, 250), np.arange(10)]) # three programs
    ntargets = rng.integers(1, 2000, len(pixels))

    groups, totals = partition(pixels, ntargets, 4)
    assert len(groups) == 4
    assert np.array_equal(np.sort(np.hstack(groups)), np.arange(len(pixels)))
    assert sum(len(np.unique(pixels[group])) for group in groups) == len(np.unique(pixels))
    assert [np.sum(ntargets[group]) for group in groups] == list(totals)
    assert max(totals) < 1.05 * min(totals)

    # fewer pixels than jobs
    groups, totals = partition(np.array([5, 5, 7]), np.array([10, 20, 5]), 4)
    assert sorted(list(group) for group in groups) == [[0, 1], [2]]
    assert sorted(totals) == [5, 30]


def test_slurm_walltime(capsys):
    script = _load('generate-fast-slurm')
    minutes, walltime = script['estimate_minutes'], script['estimate_walltime']
    startup, perfile = script['_STARTUP_MINUTES'], script['_SEC_PER_FILE'] / 60.
    rate = script['_SEC_PER_OBJ']['fastspec'] / 60.

    # 80 files on 8 ranks
    files = np.full(80, 1600)
    assert np.isclose(minutes(files, 1, 16, 'fastspec'), startup + 10 * (100. * rate + perfile))
    assert minutes(files, 2, 16, 'fastspec') < minutes(files, 1, 16, 'fastspec')

    # limited by the largest file
    files = np.array([16000, 100, 100])
    assert np.isclose(minutes(files, 4, 16, 'fastspec'), startup + 1000. * rate + perfile)

    # small files are each fit on one core
    files = np.array([500] + [1] * 999)
    assert np.isclose(minutes(files, 1, 16, 'fastspec'), startup + 500. * rate + perfile)

    # rounded up to 30 minutes, and limited by the QOS
    assert walltime(np.array([1]), 1, 16, 'regular', 'fastspec') == '00:30:00'
    hours, mins, _ = walltime(np.full(800, 1600), 1, 16, 'regular', 'fastspec').split(':')
    padded = 1.5 * minutes(np.full(800, 1600), 1, 16, 'fastspec')
    assert padded <= 60 * int(hours) + int(mins) < padded + 30
    assert 'WARNING' not in capsys.readouterr().out
    assert walltime(np.full(800, 1600), 1, 16, 'debug', 'fastspec') == '00:30:00'
    assert 'debug QOS' in capsys.readouterr().out


def test_slurm_memory(capsys):
    check = _load('generate-fast-slurm')['check_memory']
    check(np.full(1000, 2000), 16)
    check(np.array([20000] * 2 + [500] * 100), 64)
    assert capsys.readouterr().out == ''
    check(np.array([20000] * 8 + [500] * 100), 16)
    assert '160,000 targets' in capsys.readouterr().out


def test_generate_slurm(tmp_path, monkeypatch, capsys):
    """Write the scripts of two jobs which have several files per pixel."""
    main = _load('generate-fast-slurm')['main']
    pixels = np.array([100, 101, 102, 100, 101])
    monkeypatch.setitem(main.__globals__, 'query_remaining', lambda **kwargs: (
        np.array([f'redrock-{pixel}.fits' for pixel in pixels]), pixels, np.array([500, 400, 300, 200, 100])))
    argv = ['generate-fast-slurm', '--specprod', 'test', '--njobs', '2', '--nodes', '1',
            '--outdir-scripts', str(tmp_path), '--outdir-data', str(tmp_path)]
    monkeypatch.setattr('sys.argv', argv + ['--plan'])
    main()
    assert not list(tmp_path.iterdir())

    monkeypatch.setattr('sys.argv', argv)
    main()
    scripts = [(tmp_path / f'fastspec-test-job0{ijob}.slurm').read_text() for ijob in (1, 2)]
    assert len(list(tmp_path.iterdir())) == 2
    for script, jobpixels, files in zip(scripts, ('100', '101,102'), ('2 | Targets: 700', '3 | Targets: 800')):
        # the order of the jobs is not important
        script = next(script for script in scripts if f'PIXELS="{jobpixels}"' in script)
        assert f'Files: {files}' in script
        assert '#SBATCH --time=00:30:00' in script


def _write_log(logdir, survey, program, healpix, nobj, fit, start='10:00:00.000', read='10:01:02.000',
               gather=None, mp=16):
    """Write the log file of one redrock file; fit=None if it did not finish."""
    pixdir = logdir / survey / program / str(healpix // 100) / str(healpix)
    pixdir.mkdir(parents=True)
    lines = [f'INFO:fastspecfit.py:1:parse: fastspec redrock.fits -o=/out/{healpix}.fits.gz --mp={mp} --nmonte=50 '
             '--vdisp-bounds 50.0 500.0 --firsttarget=0',
             f'INFO:fastspecfit.py:1:fastspec: fsftime 0.00 sec for sc_data_init at 2026-08-08T{start}',
             f'INFO:io.py:1:gather_metadata: specprod=test, coadd_type=healpix, survey={survey}, program={program}, '
             f'healpix={healpix}']
    if gather:
        lines += [f'INFO:io.py:1:gather_metadata: fsftime {gather:.2f} sec for gather_metadata [nfiles=1] at '
                  '2026-08-08T10:00:30.000']
    lines += [f'INFO:io.py:1:read: fsftime 2.00 sec for read_spectra [nobj={nobj}, nfiles=1] at 2026-08-08T{read}']
    if fit:
        lines += ['INFO:fastspecfit.py:1:fastspec_one: fsftime 9.00 sec for fastspec_one [targetid=1] at '
                  '2026-08-08T10:02:00.000',
                  f'INFO:fastspecfit.py:1:fastspec: fsftime {fit/60:.2f} min for fit_all '
                  f'[nobj={nobj},{fit*mp/nobj:.2f}s/obj/core] at 2026-08-08T10:05:00.000',
                  'INFO:io.py:1:write_fastspecfit: fsftime 1.00 sec for write_fastspecfit [file=x] at '
                  '2026-08-08T10:05:01.000']
    logfile = pixdir / f'fastspec-{survey}-{program}-{healpix}.log'
    logfile.write_text('\n'.join(lines) + '\n')
    return logfile


def test_parse_logfile(tmp_path):
    parse = _load('parse-fast-logs')['parse_logfile']
    rec = parse(_write_log(tmp_path, 'main', 'dark', 100, nobj=480, fit=120., gather=8.5))
    assert rec['scope'] == ('main', 'dark')
    assert (rec['nobj'], rec['mp'], rec['rate']) == (480, 16, 4.)
    assert (rec['gather'], rec['read'], rec['fit'], rec['write']) == (8.5, 2., 120., 1.)

    # old logs do not have the time to gather the metadata
    rec = parse(_write_log(tmp_path, 'main', 'bright', 100, nobj=480, fit=120.))
    assert np.isclose(rec['gather'], 60.)

    assert 'fit' not in parse(_write_log(tmp_path, 'sv1', 'dark', 100, nobj=480, fit=None))


@pytest.mark.parametrize('ending,outcome,elapsed', [
    ('SUCCESS: job done at Sat Aug  8 02:15:14 PM PDT 2026', 'SUCCESS', 6248),
    ('slurmstepd: error: Detected 1 oom_kill event in StepId=7.1.\n'
     'FAILED: job done at Sat Aug  8 12:41:06 PM PDT 2026', 'FAILED (out of memory)', 600),
    # Slurm uses UTC
    ('error: *** JOB 7 ON nid1 CANCELLED AT 2026-08-08T20:31:06 DUE TO TIME LIMIT ***',
     'CANCELLED (time limit)', 3600),
    ('', 'UNFINISHED', None)])
def test_parse_joblog(tmp_path, ending, outcome, elapsed):
    joblog = tmp_path / 'fastspec-test-job01-7654321.log'
    joblog.write_text(f"""\
Starting fastspec-test-job01 (job 1/1) at Sat Aug  8 12:31:06 PM PDT 2026
Files: 20 | Targets: 12,345
INFO:mpi-fastspecfit:76:run_fastspecfit: fsftime 0.80 sec for plan at 2026-08-08T12:32:15.304
time srun --nodes=2 --ntasks=16 --cpus-per-task=32 mpi-fastspecfit --survey=main --program=dark --mp=16
INFO:mpi-fastspecfit:76:run_fastspecfit: fsftime 2.00 min for plan at 2026-08-08T12:46:07.042
{ending}
""")
    job = _load('parse-fast-logs')['parse_joblog'](str(joblog))
    assert (job['jobid'], job['scope'], job['outcome']) == ('7654321', 'main/dark', outcome)
    assert (job['nodes'], job['ntasks'], job['mp'], job['nfiles'], job['ntargets']) == (2, 16, 16, 20, 12345)
    assert job['plan'] == 120. # not from the warm-up
    assert job.get('elapsed') == elapsed
    if elapsed:
        assert np.isclose(job['nodehours'], 2 * elapsed / 3600.)


def test_parse_joblog_steps(tmp_path):
    """A job which fits two sets of files, one after the other, and merges them."""
    fit = 'srun --nodes=2 --ntasks=16 --cpus-per-task=32 mpi-fastspecfit --mp=16'
    joblog = tmp_path / 'fastspec-validation-7654321.log'
    joblog.write_text(f"""\
Starting fastspec-validation at Sat Aug  8 12:31:06 PM PDT 2026
INFO:mpi.py:400:plan: Found 1/1 redrockfiles left.
INFO:mpi.py:453:plan: Number of targets left: 2,004.
INFO:mpi-fastspecfit:65:run_fastspecfit: fsftime 9.00 sec for plan at 2026-08-08T12:32:15.304
{fit} --survey=sv3,main --program=dark,bright
INFO:mpi.py:400:plan: Found 110/114 redrockfiles left.
INFO:mpi.py:453:plan: Number of targets left: 157,037.
INFO:mpi-fastspecfit:65:run_fastspecfit: fsftime 3.00 sec for plan at 2026-08-08T12:33:15.304
{fit} --survey=sv1 --program=dark
INFO:mpi.py:400:plan: Found 20/20 redrockfiles left.
INFO:mpi.py:453:plan: Number of targets left: 16,168.
INFO:mpi-fastspecfit:65:run_fastspecfit: fsftime 12.00 sec for plan at 2026-08-08T12:53:15.304
srun --nodes=1 --ntasks=1 mpi-fastspecfit --survey=special --program=dark --mp=32 --nompi --merge --overwrite
INFO:mpi-fastspecfit:65:run_fastspecfit: fsftime 5.00 sec for plan at 2026-08-08T12:58:15.304
SUCCESS: fastspec-validation done at Sat Aug  8 01:01:06 PM PDT 2026
""")
    job = _load('parse-fast-logs')['parse_joblog'](str(joblog))
    assert job['scope'] == 'sv3,main/dark,bright; sv1/dark'
    assert (job['nodes'], job['ntasks'], job['mp'], job['nfiles'], job['ntargets']) == (2, 16, 16, 130, 173205)
    assert (job['plan'], job['outcome'], job['nodehours']) == (15., 'SUCCESS', 1.)


def test_parse_fast_logs(tmp_path, capsys):
    """Write the summary of a small production."""
    script = _load('parse-fast-logs')
    main = script['main']
    logdir = tmp_path / 'logs'
    _write_log(logdir, 'main', 'dark', 100, nobj=480, fit=120., gather=27.)
    _write_log(logdir, 'main', 'dark', 101, nobj=480, fit=60., gather=27.)
    _write_log(logdir, 'sv1', 'bright', 100, nobj=240, fit=120., gather=27.)
    _write_log(logdir, 'sv1', 'bright', 101, nobj=240, fit=None)
    joblog = logdir / 'fastspec-test-job01-7654321.log' # not one of the per-file logs
    joblog.write_text('Starting job at Sat Aug  8 12:31:06 PM PDT 2026\n')

    outfile = tmp_path / 'results.txt'
    args = [str(logdir), '--joblogs', str(joblog), '--outfile', str(outfile), '--mp', '1']
    assert main(args) == 0
    report = outfile.read_text()
    assert 'Total: 3 files, 1,200 objects' in report
    assert 'main/dark: 2 files, 960 objects' in report
    assert 'Not finished or no objects to fit: 1 files' in report
    assert 'Options: --nmonte=50 --vdisp-bounds 50.0 500.0\n' in report
    assert '7654321' in report

    # core-seconds per object: 300 s of fitting, and 30 s per file for everything else
    records = [script['parse_logfile'](logfile) for logfile in logdir.rglob('fastspec-*-1??.log')]
    fit, total = script['throughput']([rec for rec in records if 'fit' in rec])
    assert np.allclose([fit, total], [300. * 16 / 1200, 390. * 16 / 1200])

    # do not overwrite the output, or accept a directory without logs
    assert main(args) == 1
    assert main(args + ['--overwrite']) == 0
    (tmp_path / 'empty').mkdir()
    assert main([str(tmp_path / 'empty')]) == 1
    assert 'no files matching' in capsys.readouterr().err


@pytest.fixture
def line_catalogs(make_catalog, tmp_path):
    """Two small catalogs of the same objects with all the emission lines."""
    from fastspecfit.emlines import EmlineConstraints
    from fastspecfit.io import write_fastspecfit
    from fastspecfit.linetable import LineTable

    line_table = LineTable().table
    constraints = EmlineConstraints(None, line_table)
    line_table = constraints.select_lines(line_table)

    filenames = []
    for name in ('new', 'ref'):
        meta, specphot, fastfit = make_catalog(20, survey='sv3')
        meta['SPECTYPE'] = ['QSO'] * 5 + ['GALAXY'] * 15
        meta['SV3_DESI_TARGET'] = np.array([1 << 2] * 5 + [1 << 60] * 15)
        for line in line_table['name']:
            for col, value in (('FLUX', 10.), ('BOXFLUX', 10.), ('EW', 10.), ('CONT', 5.), ('SIGMA', 100.), ('VSHIFT', 0.)):
                fastfit[f'{line.upper()}_{col}'] = np.full(20, value, 'f4')
                fastfit[f'{line.upper()}_{col}_IVAR'] = np.ones(20, 'f4')
        for col in constraints.ratio_columns(line_table):
            fastfit[col] = np.full(20, 0.7, 'f4')
        if name == 'new':
            fastfit['HALPHA_FLUX'][:2] = -10. # two of the quasars
            fastfit['HBETA_EW'][10] = 1e6
        filenames.append(str(tmp_path / f'{name}.fits'))
        write_fastspecfit(meta, specphot, fastfit, outfile=filenames[-1], specprod='test', coadd_type='healpix')
    return filenames


def test_check_catalog(line_catalogs, tmp_path, monkeypatch, capsys):
    from astropy.table import Table

    main = _load('check-fast-catalog')['main']
    outfile = str(tmp_path / 'lines.ecsv')

    def run(*options):
        monkeypatch.setattr('sys.argv', ['check-fast-catalog', line_catalogs[0], '--outfile', outfile, *options])
        main()
        stats = Table.read(outfile)
        row = stats[stats['LINE'] == 'HALPHA'][0]
        return (row['NOBJ'], row['NDET'], row['NTROUGH']), capsys.readouterr().out

    counts, out = run()
    assert counts == (20, 18, 2)
    assert 'Objects: 20' in out
    problems = [line.split() for line in out.split('REASON\n')[1].splitlines()]
    assert ['HBETA_EW', '1', '1e+06', 'larger', 'than', '1e4', 'A'] in problems

    counts, out = run('--spectype', 'QSO')
    assert counts == (5, 3, 2)
    assert 'HBETA_EW' not in out # not a quasar

    assert run('--survey', 'sv3', '--lines-only')[0] == (20, 18, 2)


def test_compare_script(line_catalogs, tmp_path, monkeypatch, capsys):
    from astropy.table import Table

    from fastspecfit.compare import line_names, read_pair

    def is_line(col, data):
        return any(col.startswith(f'{line}_') for line in line_names(data))

    script = _load('compare-fast-vacs')
    prefix = str(tmp_path / 'compare')
    monkeypatch.setattr('sys.argv', ['compare-fast-vacs', *line_catalogs, '--outprefix', prefix, '--no-figures'])
    script['main']()
    assert 'Objects: 20 new, 20 reference, 20 in both' in capsys.readouterr().out

    detections = Table.read(f'{prefix}-detections.ecsv')
    row = detections[(detections['CLASS'] == 'QSO') & (detections['LINE'] == 'HALPHA')][0]
    assert (row['NNEW'], row['NREF'], row['NLOST'], row['NLOST_BOX']) == (3, 5, 2, 2)
    outliers = Table.read(f'{prefix}-outliers.ecsv')
    assert list(outliers['QUANTITY']) == ['HBETA_EW'] and outliers['TARGETID'][0] == 10
    assert len(Table.read(f'{prefix}-quantities.ecsv')) > 0

    # only plot one line, which is much faster
    new, ref, _, _ = read_pair(*line_catalogs)
    new, ref = [{col: values for col, values in data.items() if col.startswith('HALPHA_') or not is_line(col, data)}
                for data in (new, ref)]
    script['write_figures'](f'{prefix}.pdf', new, ref, ('new', 'ref'), 5.)
    assert (tmp_path / 'compare.pdf').stat().st_size > 0


def test_group_and_stratify():
    script = _load('build-mini-specprod')

    # RA wraps at 0, and is compressed at high declination
    group = script['group_positions'](np.array([359.8, 0.2, 10., 10., 14.]), np.array([0., 0., 0., 80., 80.]))
    assert group.tolist() == [0, 0, 1, 2, 2]

    xx, yy = [arr.ravel() for arr in np.meshgrid(np.arange(9), np.arange(9))]
    cells = script['stratify']([xx, yy])
    assert len(cells) == 9 and all(len(cell) == 9 for cell in cells)
    assert sorted(np.concatenate(cells).tolist()) == list(range(81))
    # empty cells are included
    cells = script['stratify']([xx, xx])
    assert [len(cell) for cell in cells] == [27, 0, 0, 0, 27, 0, 0, 0, 27]


def test_select_pixels(tmp_path, monkeypatch):
    """Choose the validation sample from a small production."""
    import healpy as hp
    from astropy.table import Table
    from fastspecfit.util import ZWarningMask

    def ang2pix(ra, dec):
        return int(hp.ang2pix(64, ra, dec, nest=True, lonlat=True))

    # two sv3 rosettes with two pixels each, and a grid of main pixels
    rosettes = {1: (150., 2.), 2: (210., 5.)}
    sv3 = {tileid: [ang2pix(ra, dec), ang2pix(ra + 1., dec)] for tileid, (ra, dec) in rosettes.items()}
    in_sv3 = sorted(sv3[1] + sv3[2])
    grid = sorted({ang2pix(ra, dec) for ra in np.arange(0., 100., 3.) for dec in np.arange(-15., 60., 5.)} - set(in_sv3))
    sv1 = grid[:4]
    empty = sv3[1][0] # not enough main targets, so the other pixel must be chosen

    rows = [('sv3', program, pixel, tileid) for tileid in sv3 for pixel in sv3[tileid] for program in ('dark', 'bright')]
    rows += [('main', program, pixel, 1000 + itile) for ii, pixel in enumerate(grid + in_sv3)
             for itile in range(1 + ii % 7) for program in ('dark', 'bright')]
    rows += [('sv1', 'dark', pixel, 500) for pixel in sv1]
    healpixdir, zcatdir = tmp_path / 'healpix', tmp_path / 'zcatalog' / 'v1'
    healpixdir.mkdir()
    zcatdir.mkdir(parents=True)
    Table(rows=rows, names=('SURVEY', 'PROGRAM', 'HEALPIX', 'TILEID')).write(healpixdir / 'tilepix.fits')
    Table({'SURVEY': ['sv3', 'sv3', 'main'], 'PROGRAM': ['dark'] * 3, 'TILEID': [1, 2, 1000],
           'TILERA': [150., 210., 50.], 'TILEDEC': [2., 5., 20.]}).write(tmp_path / 'tiles-test.fits')
    for survey, program, pixels in (('sv3', 'dark', in_sv3), ('sv3', 'bright', in_sv3), ('sv1', 'dark', sv1)):
        # the number of targets increases along the list
        healpix = np.repeat(pixels, 10 + np.arange(len(pixels)))
        zcat = Table({'HEALPIX': healpix, 'Z': np.ones(len(healpix)), 'ZWARN': np.zeros(len(healpix), 'i8'),
                      'OBJTYPE': np.full(len(healpix), 'TGT')})
        # sky fibers, stars, and fibers without data are not counted
        for col, value in (('OBJTYPE', 'SKY'), ('Z', 0.), ('ZWARN', ZWarningMask.NODATA)):
            for _ in range(5):
                zcat.add_row(dict(zip(zcat.colnames, zcat[0])) | {col: value})
        zcat.meta['EXTNAME'] = 'ZCATALOG'
        zcat.write(zcatdir / f'zpix-{survey}-{program}.fits')
    for pixel in grid + in_sv3:
        for program in ('dark', 'bright'):
            pixdir = healpixdir / 'main' / program / str(pixel // 100) / str(pixel)
            pixdir.mkdir(parents=True)
            (pixdir / f'redrock-main-{program}-{pixel}.fits').touch()

    class SFDMap:
        def __init__(self, mapdir=None):
            pass
        def ebv(self, ra, dec):
            return 0.1 + 0.001 * np.asarray(ra)

    monkeypatch.setenv('DUST_DIR', str(tmp_path))
    monkeypatch.setattr('desiutil.dust.SFDMap', SFDMap)
    monkeypatch.setattr('fastspecfit.mpi.get_ntargets_one', lambda infile, *args: 3 if f'-{empty}.' in infile else 30)

    select = _load('build-mini-specprod')['select_validation_pixels']
    sample = select(str(tmp_path), 'test', mintargets=10, nsv1=2)
    pixels = {subset: sample['HEALPIX'][sample['SUBSET'] == subset].tolist() for subset in ('sv3', 'main', 'sv1')}

    # one pixel per rosette, in all four combinations of survey and program
    assert len(pixels['sv3']) == 8
    assert sv3[1][1] in pixels['sv3'] and empty not in sample['HEALPIX']
    assert len(set(pixels['sv3']) & set(sv3[2])) == 1
    # one pixel per cell, dark and bright, and none from sv3
    assert len(set(pixels['main'])) == 27 and len(pixels['main']) == 54
    assert not set(pixels['main']) & set(in_sv3)
    # the ones with the most targets
    assert pixels['sv1'] == sv1[:1:-1]
    assert sample['NTARGETS'][sample['SUBSET'] == 'sv1'].tolist() == [13, 12]
    assert np.all(sample['NTARGETS'] >= 10) and np.all(sample['NTILE'] > 0)

    # reproducible, but not for another seed
    assert np.array_equal(select(str(tmp_path), 'test', mintargets=10, nsv1=2)['HEALPIX'], sample['HEALPIX'])
    assert not np.array_equal(select(str(tmp_path), 'test', mintargets=10, nsv1=2, seed=2)['HEALPIX'], sample['HEALPIX'])

    # cells are skipped, not filled with sv3 pixels, if there are no usable pixels
    monkeypatch.setattr('fastspecfit.mpi.get_ntargets_one',
                        lambda infile, *args: 30 if any(f'-{pixel}.' in infile for pixel in in_sv3) else 3)
    sample = select(str(tmp_path), 'test', mintargets=10, nsv1=2)
    assert set(sample['SUBSET']) == {'sv3', 'sv1'}


def test_validation_sample():
    """The table in the repository can be used with two lists of pixels."""
    from astropy.table import Table

    samplefile = files('fastspecfit').joinpath('../../etc/validation-sample-loa.ecsv').resolve()
    if not samplefile.is_file():
        pytest.skip('requires a source checkout')
    sample = Table.read(str(samplefile))
    keys = {tuple(row) for row in sample['SURVEY', 'PROGRAM', 'HEALPIX']}
    assert len(keys) == len(sample) == 134
    pixels = {subset: set(sample['HEALPIX'][sample['SUBSET'] == subset]) for subset in ('sv3', 'main', 'sv1')}
    assert [len(pixels[subset]) for subset in ('sv3', 'main', 'sv1')] == [15, 27, 20]
    assert not pixels['sv3'] & pixels['main']
    for survey, subsets in (('sv3', ('sv3',)), ('main', ('sv3', 'main'))):
        for program in ('dark', 'bright'):
            these = (sample['SURVEY'] == survey) & (sample['PROGRAM'] == program)
            assert set(sample['HEALPIX'][these]) == set.union(*[pixels[subset] for subset in subsets])


def test_iron_template(templates, tmp_path):
    """Recover the iron template and the fluxes of the blended lines from simulated
    quasars with different continua, and then extend the template to the red."""
    from astropy.table import Table
    from fastspecfit.continuum import get_host_templates
    from fastspecfit.components import QuasarContinuum
    from fastspecfit.templates import Templates
    from fastspecfit.util import C_LIGHT
    script = _load('build-iron-templates')

    nobj, rng = 300, np.random.default_rng(1)
    grid = np.mean(script['GRID'].reshape(-1, script['NBIN']), axis=1)
    T = Templates(template_file=templates, iron_template='DESI')
    hostflux, hostweights = get_host_templates(T)
    component = QuasarContinuum(grid, 0., np.ones_like(grid), T.fewave, T.fe['DESI'], fe_fwhm=T.fe_fwhm['DESI'],
                                hostflux=np.array([np.interp(grid, T.wave, flux) for flux in hostflux]),
                                hostweights=hostweights)
    uviron, optiron = component.iron(component.FE_SIGMA)
    balmer, host = component.fixed()[:2]

    table = Table({'PL_SLOPE': rng.uniform(-0.8, 0.2, nobj), 'HBETA_MODELAMP': rng.uniform(0.3, 0.6, nobj),
                   'HBETA_VSHIFT': rng.normal(0., 200., nobj), 'HBETA_SIGMA': rng.uniform(1500., 2500., nobj)})
    table['NORM'], table['LOGL5100'], table['HOLDOUT'] = 1., 45., np.arange(nobj) % 2 == 0
    truth, results, red_results = {'HDELTA': 0.25, 'HEPSILON': 0.15, 'H8': 0.1}, [], []
    red = grid > 5070.
    for row in table:
        optcoeff = rng.uniform(20., 60.)
        flux = ((grid / 3000.)**(-2. - row['PL_SLOPE']) + rng.uniform(100., 300.) * uviron +
                optcoeff * optiron + rng.uniform(0., 0.2) * balmer + rng.uniform(0., 0.1) * host)
        for line, ratio in truth.items():
            linewave = script['BLENDED'][line][0]
            velocity = C_LIGHT * np.log(grid / linewave) - row['HBETA_VSHIFT']
            amp = ratio * row['HBETA_MODELAMP'] * script['HBETA_WAVE'] / linewave
            flux += amp * np.exp(-0.5 * (velocity / row['HBETA_SIGMA'])**2)
        result = {'FLUX': flux + rng.normal(0., 0.02, len(grid)), 'IVAR': np.full(len(grid), 2500.)}
        results.append(result)
        # weaker iron in the red
        red_results.append({'FLUX': result['FLUX'] - 0.5 * optcoeff * optiron * red, 'IVAR': result['IVAR']})
    spectra, outfile = str(tmp_path / 'spectra.fits'), str(tmp_path / 'iron.fits')
    script['write_spectra'](spectra, table, results)
    script['derive_template'](spectra, outfile, templates=templates)

    result = Table.read(outfile)
    for line, ratio in truth.items():
        assert result.meta[f'{line[:6]}_R'] == pytest.approx(ratio, abs=0.02)
    # Much closer to the truth than the template that it started from, except for smooth
    # changes, which are nearly degenerate with the power law, and the masked pixels.
    def shape(flux):
        return flux / np.mean(flux[result['WAVE'] < 2650.])
    wave = np.array(result['WAVE'])
    good = (wave > 2450.) & (wave < 4000.) # one amplitude
    for lo, hi in script['MASKED']:
        good &= (wave < lo) | (wave > hi)
    true, start = [shape(np.interp(result['WAVE'], T.fewave, flux)) for flux in (
        T.fe['DESI'], script['gaussian_filter1d'](T.fe['COMBINED'], 2000. / T.FE_PIXKMS))]
    smooth = (wave / 3000.)**-1.7
    terms = np.stack((true, smooth, smooth * np.log(wave / 3000.)), axis=1)[good]
    def rms(flux):
        diff = (flux - true)[good]
        return np.std(diff - terms @ np.linalg.lstsq(terms, diff, rcond=None)[0])
    assert rms(shape(result['FLUX'])) < 0.25 * rms(start)

    # Only the new range changes, and is closer to the truth than the starting point.
    redspectra, extended = str(tmp_path / 'red.fits'), str(tmp_path / 'extended.fits')
    with pytest.raises(ValueError, match='mid sample'):
        script['extend_template'](spectra, outfile, extended, templates=templates)
    script['write_spectra'](redspectra, table, red_results, name='low')
    script['extend_template'](redspectra, outfile, extended, templates=templates)
    final = Table.read(extended)
    wave2, flux2 = np.array(final['WAVE']), np.array(final['FLUX'])
    fixed = wave2 < 5000.
    assert np.array_equal(flux2[fixed], result['FLUX'][wave < 5000.])
    assert wave2[-1] > 6200. and np.all(flux2[~fixed] >= 0.)
    def red_ratio(wave, flux):
        I, J = (wave > 5100.) & (wave < 5500.), (wave > 4434.) & (wave < 4684.)
        return np.mean(flux[I]) / np.mean(flux[J])
    # the mean level is partly degenerate with the continuum
    true, start = 0.5 * red_ratio(T.fewave, T.fe['DESI']), red_ratio(T.fewave, T.fe['COMBINED'])
    assert abs(red_ratio(wave2, flux2) - true) < 0.5 * abs(start - true)


def test_update_dust(tmp_path):
    """The columns of the dust files alternate between the diffuse and PDR
    spectra of each Umin (#349), and only the dust spectrum is replaced."""
    from astropy.io import fits
    from astropy.table import Table
    from fastspecfit.util import trapz
    script = _load('build-templates')

    # In F_lambda, the diffuse dust only emits blueward of 100 microns, in
    # proportion to Umin, and the PDRs only emit redward.
    umin = np.array([0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.7, 0.8, 1., 1.2, 1.5, 2., 2.5,
                     3., 4., 5., 7., 8., 12., 15., 20., 25.])
    wave = np.linspace(1., 1000., 1001) # [micron]
    blue = wave < 100.
    columns = [wave]
    for U in umin:
        columns += [U * blue * wave**2, 10. * ~blue * wave**2]
    for model in range(0, 70, 10):
        np.savetxt(tmp_path / f'DL07_MW3.1_{model:02d}.dat', np.transpose(columns), header='\n')

    infile = tmp_path / 'ftemplates-chabrier-1.0.fits'
    primary = fits.PrimaryHDU(np.random.default_rng(1).random((1001, 5)))
    primary.header['EXTNAME'] = 'FLUX'
    primary.header['VERSION'] = '1.0'
    metadata = fits.table_to_hdu(Table({'age': np.arange(5.)}))
    metadata.header['EXTNAME'] = 'METADATA'
    metadata.header['IMF'] = 'chabrier'
    fits.HDUList([primary, fits.ImageHDU(np.ones(1001), name='DUSTFLUX'),
                  fits.ImageHDU(wave * 1e4, name='WAVE'), metadata]).writeto(infile)

    args = (str(infile), '1.1', str(tmp_path), str(tmp_path))
    outfile = script['update_dust'](*args, umin=2., gamma=0.1)
    assert outfile == str(tmp_path / '1.1/ftemplates-chabrier-1.1.fits')
    with fits.open(infile) as old, fits.open(outfile) as new:
        dust = new['DUSTFLUX'].data.astype('f8') # native byte order
        np.testing.assert_allclose(dust[~blue].mean() / dust[blue].mean(), 0.1 * 10. / (0.9 * 2.))
        assert trapz(dust, x=wave * 1e4) == pytest.approx(1.)
        assert (new['DUSTFLUX'].header['UMIN'], new['DUSTFLUX'].header['GAMMA']) == (2., 0.1)
        assert (new[0].header['VERSION'], new[0].header['BASEVER']) == ('1.1', '1.0')
        for name in ('FLUX', 'WAVE', 'METADATA'):
            np.testing.assert_array_equal(old[name].data, new[name].data)

    # never overwrite an existing file
    with pytest.raises(IOError, match='exists'):
        script['update_dust'](*args)

    # the components of the newer files are the same diffuse dust and PDRs
    qpah, dustwave, basis = script['build_dustem_basis'](str(tmp_path), umin=2.)
    assert basis.shape == (7, 2, 1001)
    mix = 0.9 * basis[3, 0] + 0.1 * basis[3, 1]
    _, expected = script['build_dustem_templates'](str(tmp_path), qpah=qpah[3], umin=2., gamma=0.1)
    np.testing.assert_allclose(mix / trapz(mix, x=dustwave), expected)
