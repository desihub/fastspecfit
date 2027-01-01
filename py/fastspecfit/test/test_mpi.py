"""
fastspecfit.test.test_mpi
=========================

Tests of planning which files to process, without MPI.

"""
import argparse
import pytest
import numpy as np
from astropy.table import Table


@pytest.fixture
def redux(tmp_path, monkeypatch):
    monkeypatch.setenv('DESI_SPECTRO_REDUX', str(tmp_path / 'redux'))
    return tmp_path / 'redux' / 'test'


@pytest.fixture
def sample():
    return Table({'TARGETID': [1, 2, 3, 4, 5], 'SURVEY': ['main', 'sv3', 'main', 'main', 'main'],
                  'PROGRAM': ['dark', 'dark', 'dark', 'bright', 'dark'], 'HEALPIX': [100, 100, 2345, 100, 100],
                  'Z': [0.1, 0.2, 0.3, 0.4, 0.5], 'SEED': [11, 12, 13, 14, 15]})


def _get_args(makeqa=False):
    """Mimic the arguments of mpi-fastspecfit."""
    from fastspecfit.options import add_fitting_options
    parser = argparse.ArgumentParser()
    add_fitting_options(parser)
    args = parser.parse_args([])
    for key, val in dict(makeqa=makeqa, mp=1, targetids=None, verbose=False, ntargets=None, firsttarget=None).items():
        setattr(args, key, val)
    return args


def _targetids(sample, filenames, **kwargs):
    """Targets, redshifts, and seeds which are passed to the driver for each file."""
    from fastspecfit.fastspecfit import parse
    from fastspecfit.mpi import build_cmdargs

    out = []
    for filename in filenames:
        _, cmdargs, _ = build_cmdargs(_get_args(), filename, 'out.fits', sample=sample, **kwargs)
        args1 = parse(cmdargs.split())
        out.append((args1.targetids, args1.input_redshifts, args1.input_seeds))
    return out


def test_plan_sample(redux, sample, tmp_path):
    """Fit, merge, and make the QA of a sample with more than one survey."""
    from fastspecfit.mpi import build_cmdargs, plan

    pixels = ['main/bright/1/100/{}-main-bright-100.fits', 'main/dark/1/100/{}-main-dark-100.fits',
              'main/dark/23/2345/{}-main-dark-2345.fits', 'sv3/dark/1/100/{}-sv3-dark-100.fits']
    kwargs = dict(specprod='test', sample=sample, outdir_data=str(tmp_path))
    outdir, redrockfiles, outfiles, ntargets = plan(**kwargs)
    assert outdir == str(tmp_path / 'test' / 'healpix')
    assert list(redrockfiles) == [str(redux / 'healpix' / pixel.format('redrock')) for pixel in pixels]
    assert list(outfiles) == [f'{outdir}/{pixel.format("fastspec")}.gz' for pixel in pixels]
    assert list(ntargets) == [1, 2, 1, 1]

    assert _targetids(sample, redrockfiles) == [
        ('4', None, None), ('1,5', None, None), ('3', None, None), ('2', None, None)]
    assert _targetids(sample, redrockfiles, input_redshifts=True, input_seeds=True) == [
        ('4', '0.4', '14'), ('1,5', '0.1,0.5', '11,15'), ('3', '0.3', '13'), ('2', '0.2', '12')]

    _, _, mergefiles, _ = plan(merge=True, **kwargs)
    assert list(mergefiles) == list(outfiles)
    _, htmldirs, qafiles, ntargets = plan(makeqa=True, **kwargs)
    assert list(qafiles) == list(outfiles) and list(ntargets) == [1, 2, 1, 1]
    assert htmldirs[1] == str(tmp_path / 'test/html/healpix/main/dark/1/100')
    cmd, cmdargs, _ = build_cmdargs(_get_args(makeqa=True), htmldirs[1], qafiles[1], sample=sample)
    assert cmd == 'fastqa' and '--targetids=1,5' in cmdargs.split()

    # skip the files which are done
    done = tmp_path / 'test' / 'healpix' / (pixels[1].format('fastspec') + '.gz')
    done.parent.mkdir(parents=True)
    done.touch()
    _, redrockfiles, _, ntargets = plan(**kwargs)
    assert len(redrockfiles) == 3 and list(ntargets) == [1, 1, 1]
    assert len(plan(overwrite=True, **kwargs)[1]) == 4


@pytest.mark.parametrize('kwargs', [{}, {'makeqa': True}, {'merge': True}])
def test_plan_no_files(redux, tmp_path, kwargs):
    from fastspecfit.mpi import plan
    outdir, redrockfiles, outfiles, ntargets = plan(
        specprod='test', survey=['main'], program=['dark'], outdir_data=str(tmp_path), **kwargs)
    assert outdir == '' and len(redrockfiles) == len(outfiles) == 0 and ntargets is None


@pytest.mark.parametrize('coadd_type, kwargs, expected', [
    ('cumulative', {'tile': [10000]}, ['10000/20230202/redrock-0-10000-thru20230202.fits']), # most recent
    ('cumulative', {'tile': [10000, 20000]}, ['10000/20230202/redrock-0-10000-thru20230202.fits',
                                            '20000/20230101/redrock-0-20000-thru20230101.fits']),
    ('pernight', {'tile': [10000]}, ['10000/20230101/redrock-0-10000-20230101.fits',
                                    '10000/20230202/redrock-0-10000-20230202.fits']),
    ('pernight', {}, ['10000/20230101/redrock-0-10000-20230101.fits',
                      '10000/20230202/redrock-0-10000-20230202.fits',
                      '20000/20230101/redrock-0-20000-20230101.fits']),
    ('pernight', {'tile': [10000, 20000], 'night': [20230202]}, ['10000/20230202/redrock-0-10000-20230202.fits']),
    ('perexp', {'tile': [20000]}, ['20000/20230101/redrock-0-20000-exp20230101.fits'])])
def test_findfiles_tiles(tmp_path, coadd_type, kwargs, expected):
    from fastspecfit.mpi import findfiles
    prefix = {'cumulative': 'thru', 'pernight': '', 'perexp': 'exp'}[coadd_type]
    for tile, night in ((10000, 20230101), (10000, 20230202), (20000, 20230101)):
        path = tmp_path / coadd_type / str(tile) / str(night) / f'redrock-0-{tile}-{prefix}{night}.fits'
        path.parent.mkdir(parents=True)
        path.touch()
    files = findfiles(str(tmp_path), coadd_type=coadd_type, **kwargs)
    assert list(files) == [str(tmp_path / coadd_type / name) for name in expected]
