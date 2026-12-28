"""Build a stacked LRG spectrum for use as a fastspecfit unit-test fixture.

This script stacks five sv3/dark LRG spectra from the ``loa`` spectroscopic
production into a single rest-frame spectrum and writes the result to
``test/data/``. The five targets span z ~ 0.41–0.45 and were selected by
hand to be representative LRGs with reliable fastspecfit solutions. Spectra
are shifted to the rest frame, normalized by their median flux in a 50 Å window
centered on 4500 Å (rest), and combined with inverse-variance weighting using
:mod:`fastspecfit.stacking`.

Requirements
------------
``DESI_ROOT`` must be set so that ``desispec`` can locate the ``loa`` coadd
files, and ``DUST_DIR`` must point to the SFD dust maps. This script is
intended to be run once by collaborators with NERSC access when the test target
or stacking parameters change; it must not be run as part of the automated test
suite.

Run from the ``test/`` directory::

    python build_test_stack.py

Outputs
-------
``test/data/stack-LRG.fits``
    Single stacked spectrum, including its resolution matrix, in the format
    expected by ``stackfit``.

"""
import os
import numpy as np
from astropy.table import Table
from desispec.io.spectra import read_spectra_parallel

from fastspecfit.stacking import prepare_spectra, stack_spectra, write_stacks

SPECPROD = 'loa'
NORM_WINDOW = (4475.0, 4525.0)   # centered on ~4500 Å rest (LRG continuum)

TARGETS = Table({
    'TARGETID': np.array([
        39627763635720044,
        39627829507262695,
        39627921001810574,
        39633290050669693,
        39627775727900698,
    ], dtype=np.int64),
    'SURVEY':  ['sv3'] * 5,
    'PROGRAM': ['dark'] * 5,
    'HEALPIX': np.array([26275, 27247, 26091, 11425, 26276], dtype=np.int32),
    'Z': np.array([
        0.4052904043347254,
        0.411587106145884,
        0.4462853971996436,
        0.44740186572631313,
        0.4263606540076314,
    ]),
})


def build_stack(outdir='data'):
    """Stack five LRG spectra into a rest-frame composite and write to *outdir*."""
    spectra = read_spectra_parallel(
        TARGETS,
        prefix='coadd',
        specprod=SPECPROD,
        nproc=1,
        rdspec_kwargs={'skip_hdus': ['EXP_FIBERMAP', 'SCORES', 'EXTRA_CATALOG']},
    )
    assert np.all(spectra.target_ids() == TARGETS['TARGETID']), \
        'Spectra order does not match targets table.'

    stack = stack_spectra(prepare_spectra(spectra, TARGETS['Z'].data), normwave=NORM_WINDOW)

    good = stack['ivar'] > 0.
    snr = np.median(stack['flux'][good] * np.sqrt(stack['ivar'][good]))

    stackinfo = Table({
        'STACKID': np.array([0], dtype=np.int32),
        'Z':       np.array([0.0]),
        'NOBJ':    np.array([stack['nobj']], dtype=np.int32),
        'ZMED':    np.array([np.median(TARGETS['Z'])], dtype=np.float32),
        'SNR':     np.array([snr], dtype=np.float32),
    })

    outfile = os.path.join(outdir, 'stack-LRG.fits')
    write_stacks(outfile, [stack], stackinfo)
    print(f'Wrote {outfile}  (NOBJ={stack["nobj"]}, SNR={snr:.2f}, {np.sum(good)} good pixels)')


if __name__ == '__main__':
    build_stack()
