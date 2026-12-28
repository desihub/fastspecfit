"""Build small DR10 and DR11 Tractor catalogs for use as unit-test fixtures.

This script copies a few sources, with all their columns, from two bricks:

* ``0363m002`` (Stripe 82), the same three galaxies from the DR10 (south), DR11
  south, and DR11 north catalogs. The southern catalogs include *i*-band
  photometry but the northern one does not have any of the *i*-band columns.
* ``1054p567`` (DR11 north), the galaxy in ``redrock-4-80613-thru20210324.fits``
  and its two nearest neighbors.

The object identifiers are different in each data release and region.

Requirements
------------
``DESI_ROOT`` must be set, in order to find the Legacy Surveys catalogs. This
script is intended to be run once by collaborators with NERSC access; it must
not be run as part of the automated test suite. Existing files are not
overwritten.

Run from the ``test/`` directory::

    python build_test_tractor.py

Outputs
-------
``test/data/dr{10,11}/{north,south}/tractor/AAA/tractor-BRICKNAME.fits``

"""
import os
import numpy as np
import fitsio
import astropy.units as u
from astropy.coordinates import SkyCoord

NSOURCE = 3

OVERLAP_BRICK = '0363m002'
OVERLAP_CATALOGS = ('dr11/south', 'dr10/south', 'dr11/north')

SPECTRUM_BRICK = '1054p567'
SPECTRUM_RADEC = (105.48977452498902, 56.669300058331935)


def tractor_path(catalog, brick):
    return os.path.join(catalog, 'tractor', brick[:3], f'tractor-{brick}.fits')


def read_tractor(catalog, brick):
    """Read the primary sources; the original column names are lowercase."""
    rootdir = os.path.join(os.environ['DESI_ROOT'], 'external', 'legacysurvey')
    tractor = fitsio.read(os.path.join(rootdir, tractor_path(catalog, brick)))
    return tractor[tractor['brick_primary']]


def write_tractor(catalog, brick, tractor):
    outfile = os.path.join('data', tractor_path(catalog, brick))
    if os.path.isfile(outfile):
        print(f'Skipping existing file {outfile}')
        return
    print(f"Writing {outfile} with objid={tractor['objid'].tolist()}")
    os.makedirs(os.path.dirname(outfile), exist_ok=True)
    fitsio.write(outfile, tractor)


def coords(tractor):
    return SkyCoord(tractor['ra']*u.deg, tractor['dec']*u.deg)


def build_overlap():
    """The first bright, extended, and isolated galaxies in all the catalogs."""
    tractors = [read_tractor(catalog, OVERLAP_BRICK) for catalog in OVERLAP_CATALOGS]
    ref = tractors[0]

    good = (ref['flux_r'] > 20.) & (ref['flux_r'] < 200.) & (ref['type'] != 'PSF') & (ref['maskbits'] == 0)
    _, sep, _ = coords(ref).match_to_catalog_sky(coords(ref), nthneighbor=2)
    good &= sep > 2.5*u.arcsec # larger than the default matching radius

    matches = []
    for tractor in tractors:
        indx, sep, _ = coords(ref).match_to_catalog_sky(coords(tractor))
        good &= sep < 0.2*u.arcsec
        for band in ('g', 'r', 'i', 'z', 'w1'):
            if f'flux_ivar_{band}' in tractor.dtype.names:
                good &= tractor[f'flux_ivar_{band}'][indx] > 0.
        matches.append(indx)

    rows = np.where(good)[0][:NSOURCE]
    assert len(rows) == NSOURCE
    for catalog, tractor, indx in zip(OVERLAP_CATALOGS, tractors, matches):
        write_tractor(catalog, OVERLAP_BRICK, tractor[indx[rows]])


def build_spectrum():
    """The target with a test spectrum and its nearest neighbors."""
    tractor = read_tractor('dr11/north', SPECTRUM_BRICK)
    sep = coords(tractor).separation(SkyCoord(*SPECTRUM_RADEC, unit='deg'))
    rows = np.argsort(sep)[:NSOURCE]
    assert sep[rows[0]] < 0.5*u.arcsec
    write_tractor('dr11/north', SPECTRUM_BRICK, tractor[rows])


if __name__ == '__main__':
    build_overlap()
    build_spectrum()
