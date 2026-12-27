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
