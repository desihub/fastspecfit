"""
fastspecfit.compare
===================

Tools for comparing two catalogs of the same objects, e.g., the validation
sample fit with two versions of the code. See also ``bin/compare-fast-vacs``.

"""
import os
from glob import glob

import numpy as np
from astropy.table import Table

from fastspecfit.hdf5 import is_hdf5, list_columns
from fastspecfit.io import read_fastspecfit
from fastspecfit.logger import log
from fastspecfit.util import percentile_sigma, read_table

ID_COLUMNS = ('SURVEY', 'PROGRAM', 'TARGETID')

# Bits of the target classes, which are the same in every survey.
TARGET_BITS = {'BGS': 60, 'LRG': 0, 'ELG': 1, 'QSO': 2}
TARGET_COLUMNS = ('DESI_TARGET', 'SV1_DESI_TARGET', 'SV2_DESI_TARGET', 'SV3_DESI_TARGET')
METADATA_COLUMNS = ID_COLUMNS + ('HEALPIX', 'Z', 'SPECTYPE') + TARGET_COLUMNS

# Quantities to compare: name, inverse variance (or None), and whether to compare
# the fractional difference instead of the difference.
CONTINUUM_QUANTITIES = (
    ('LOGMSTAR', 'LOGMSTAR_IVAR', False),
    ('SFR', 'SFR_IVAR', True),
    ('AGE', 'AGE_IVAR', True),
    ('TAUV', 'TAUV_IVAR', False),
    ('DUST_SLOPE', 'DUST_SLOPE_IVAR', False),
    ('VDISP', 'VDISP_IVAR', False),
    ('DN4000', 'DN4000_IVAR', False),
    ('DN4000_OBS', 'DN4000_IVAR', False),
    ('DN4000_MODEL', 'DN4000_MODEL_IVAR', False),
    ('ABSMAG01_SDSS_R', 'ABSMAG01_IVAR_SDSS_R', False),
    ('KCORR01_SDSS_R', None, False),
    ('LOGL_1450', 'LOGL_1450_IVAR', False),
    ('LOGL_3000', 'LOGL_3000_IVAR', False),
    ('LOGL_5100', 'LOGL_5100_IVAR', False),
    ('APERCORR', None, True),
    ('OII_DOUBLET_RATIO', 'OII_DOUBLET_RATIO_IVAR', False),
    ('SII_DOUBLET_RATIO', 'SII_DOUBLET_RATIO_IVAR', False),
)
LINE_QUANTITIES = (
    ('FLUX', True),
    ('BOXFLUX', True),
    ('EW', True),
    ('CONT', True),
    ('SIGMA', True),
    ('VSHIFT', False),
)

# Lines which had another name before version 4.0.0. The first line of a blend is
# the one with the name of the blend.
RENAMED_LINES = {'H6': 'H8', 'H6_BROAD': 'H8_BROAD', 'SILIV_1396': 'SILIV_OIV_1399'}
BLENDED_LINES = {'CIII_SILIII_1908': ('CIII_1908', 'SILIII_1892')}


def _strings(values):
    """Convert to an array of strings without trailing spaces."""
    values = np.asarray(values)
    if values.dtype.kind == 'S':
        values = np.char.decode(values)
    return np.char.strip(values.astype(str))


def line_names(columns):
    """Names of the emission lines, given the names of the columns."""
    return [col[:-len('_FLUX')] for col in columns if col.endswith('_FLUX')]


def _find_columns(columns):
    """Columns which are needed, out of the ones in a catalog."""
    wanted = set(METADATA_COLUMNS)
    for col, ivar, _ in CONTINUUM_QUANTITIES:
        wanted |= {col, ivar}
    for line in line_names(columns):
        # FLUX_LIMIT is only needed to identify older catalogs
        wanted |= {f'{line}_FLUX_LIMIT'}
        for quantity, _ in LINE_QUANTITIES:
            wanted |= {f'{line}_{quantity}', f'{line}_{quantity}_IVAR'}
    return [col for col in columns if col in wanted]


def read_catalog(filename):
    """Read the columns to compare and convert them to the current definitions.

    Parameters
    ----------
    filename : :class:`str`
        Catalog in FITS or HDF5 format (the main file), from any version since
        3.0.0.

    Returns
    -------
    :class:`dict`
        Array of each column.

    """
    data = {}
    if is_hdf5(filename):
        columns = list_columns(filename)
        if 'FASTSPEC' not in columns:
            errmsg = f'No FASTSPEC table found in {filename} or its companion files'
            log.critical(errmsg)
            raise ValueError(errmsg)
        meta, specphot, fastspec = [_find_columns(list(columns[table])) for table in ('METADATA', 'SPECPHOT', 'FASTSPEC')]
        # some columns were moved between the tables, so keep the first copy
        cat = read_fastspecfit(filename, metadata_columns=meta, specphot_columns=specphot,
                               fastspec_columns=[col for col in fastspec if col not in specphot])
        for table in (cat.meta, cat.specphot, cat.fastfit):
            for col in table.colnames:
                data.setdefault(col, np.asarray(table[col]))
    else:
        for ext in ('METADATA', 'SPECPHOT', 'FASTSPEC'):
            table = read_table(filename, ext)
            for col in _find_columns(table.dtype.names):
                data.setdefault(col, table[col].copy()) # do not keep the whole table in memory

    for col in ('SURVEY', 'PROGRAM', 'SPECTYPE'):
        if col in data:
            data[col] = _strings(data[col])
    return update_definitions(data)


def update_definitions(data):
    """Convert measurements from before version 4.0.0 to the current definitions.

    The velocity shifts are divided by 1+z; the lines in :data:`RENAMED_LINES` are
    renamed; and the fluxes of the lines in :data:`BLENDED_LINES` are added (the
    other measurements of these lines are not comparable). Older catalogs are
    identified by their FLUX_LIMIT columns, which merging does not change.

    Parameters
    ----------
    data : :class:`dict`
        Array of each column.

    Returns
    -------
    :class:`dict`
        Converted columns, or the input if there is nothing to convert.

    """
    if not any(col.endswith('_FLUX_LIMIT') for col in data):
        return data

    lines = line_names(data)
    zfactor = 1. + data['Z']
    new = {}
    for col, values in data.items():
        line = next((line for line in lines if col.startswith(f'{line}_')
                     and (not col.startswith(f'{line}_BROAD_'))), None)
        if col.endswith('_FLUX_LIMIT') or line in np.ravel(list(BLENDED_LINES.values())):
            continue
        if col.endswith('_VSHIFT'):
            values = values / zfactor
        elif col.endswith('_VSHIFT_IVAR'):
            values = values * zfactor**2
        if line in RENAMED_LINES:
            col = RENAMED_LINES[line] + col[len(line):]
        new[col] = values

    for blend, parts in BLENDED_LINES.items():
        if not all(part in lines for part in parts):
            continue
        flux, ivar = [np.array([data[f'{part}_{col}'] for part in parts], dtype='f8') for col in ('FLUX', 'FLUX_IVAR')]
        with np.errstate(divide='ignore'):
            var = np.where(ivar > 0., 1. / ivar, 0.)
        measured = np.any(ivar > 0., axis=0)
        new[f'{blend}_FLUX'] = np.sum(flux, axis=0)
        new[f'{blend}_FLUX_IVAR'] = np.where(measured, 1. / np.where(measured, np.sum(var, axis=0), 1.), 0.)
    return new


def match_catalogs(cat1, cat2):
    """Match two catalogs on SURVEY, PROGRAM, and TARGETID, since a target can be
    in more than one survey or program.

    Parameters
    ----------
    cat1, cat2 : :class:`dict`
        Array of each column.

    Returns
    -------
    rows1, rows2 : :class:`numpy.ndarray`
        Rows of the objects which are in both catalogs.

    """
    rows = [{key: row for row, key in enumerate(zip(_strings(cat['SURVEY']).tolist(), _strings(cat['PROGRAM']).tolist(),
                                                    np.asarray(cat['TARGETID']).tolist()))} for cat in (cat1, cat2)]
    match = [(row, rows[1][key]) for key, row in rows[0].items() if key in rows[1]]
    match = np.array(match, dtype=int).reshape(-1, 2)
    return match[:, 0], match[:, 1]


def pair_files(new, ref):
    """Find the files to compare.

    Parameters
    ----------
    new, ref : :class:`str`
        Two catalogs, or the top-level directories of two productions, i.e., the
        ones with the ``healpix`` directories.

    Returns
    -------
    :class:`list`
        (new, ref) pairs of files. For directories, only the files which are in
        both of them.

    """
    if os.path.isdir(new) != os.path.isdir(ref):
        errmsg = 'Specify two files or two directories.'
        log.critical(errmsg)
        raise ValueError(errmsg)
    if not os.path.isdir(new):
        return [(new, ref)]

    files = sorted(glob(os.path.join(new, 'healpix', '*', '*', '*', '*', 'fastspec-*.fits.gz')))
    pairs = [(filename, os.path.join(ref, os.path.relpath(filename, new))) for filename in files]
    pairs = [pair for pair in pairs if os.path.isfile(pair[1])]
    if len(pairs) < len(files):
        log.warning(f'{len(files) - len(pairs):,d} of {len(files):,d} files are not in {ref}')
    if not pairs:
        errmsg = f'No files to compare in {new} and {ref}'
        log.critical(errmsg)
        raise ValueError(errmsg)
    return pairs


def read_pair(newfile, reffile):
    """Read two catalogs and keep the objects which are in both.

    Returns
    -------
    new, ref : :class:`dict`
        Row-matched columns.
    nnew, nref : :class:`int`
        Number of objects in each catalog.

    """
    new, ref = read_catalog(newfile), read_catalog(reffile)
    nnew, nref = len(new['TARGETID']), len(ref['TARGETID'])
    rows1, rows2 = match_catalogs(new, ref)
    return ({col: values[rows1] for col, values in new.items()},
            {col: values[rows2] for col, values in ref.items()}, nnew, nref)


def same_redshift(new, ref, dvmax=1000.):
    """Objects whose redshifts agree to within ``dvmax`` (in km/s)."""
    return np.abs(new['Z'] - ref['Z']) * 2.998e5 < dvmax * (1. + ref['Z'])


def target_classes(data):
    """Objects in each target class. An object can be in more than one."""
    bits = np.zeros(len(data['TARGETID']), dtype=np.int64)
    for col in TARGET_COLUMNS:
        if col in data:
            bits |= data[col].astype(np.int64)
    classes = {'ALL': np.ones(len(bits), bool)}
    for name, bit in TARGET_BITS.items():
        classes[name] = bits & (1 << bit) != 0
    return classes


def _snr(data, column):
    return np.asarray(data[column], dtype='f8') * np.sqrt(np.asarray(data[f'{column}_IVAR'], dtype='f8'))


def _measured(data, col, ivar):
    good = np.isfinite(data[col])
    # without an uncertainty, zero means not measured
    return good & (data[ivar] > 0. if ivar else data[col] != 0.)


def list_quantities(new, ref):
    """Quantities in both catalogs.

    Returns
    -------
    :class:`list`
        (column, inverse variance or None, fractional, line or None).

    """
    quantities = [(col, ivar, frac, None) for col, ivar, frac in CONTINUUM_QUANTITIES]
    quantities += [(f'{line}_{quantity}', f'{line}_{quantity}_IVAR', frac, line)
                   for line in line_names(new) for quantity, frac in LINE_QUANTITIES]
    return [quantity for quantity in quantities
            if all(col in data for data in (new, ref) for col in quantity[:2] if col is not None)]


def difference(new, ref, quantity, snrmin=5.):
    """Difference between two sets of measurements of the same objects.

    Parameters
    ----------
    new, ref : :class:`dict`
        Row-matched columns.
    quantity : :class:`tuple`
        One of the output of :func:`list_quantities`.
    snrmin : :class:`float`, optional
        For the emission lines, only use the ones whose flux has at least this
        signal-to-noise ratio in both catalogs.

    Returns
    -------
    rows : :class:`numpy.ndarray`
        Objects with a measurement in both catalogs.
    delta : :class:`numpy.ndarray`
        New minus reference, divided by the reference if fractional.
    pull : :class:`numpy.ndarray` or None
        New minus reference, divided by the larger of the two uncertainties. The
        noise is the same in both, so this is not expected to have a scatter of
        one: it should be much smaller. The larger one is used because some of the
        uncertainties in older catalogs are much too small.

    """
    col, ivar, fractional, line = quantity
    keep = _measured(new, col, ivar) & _measured(ref, col, ivar)
    if fractional:
        keep &= ref[col] != 0.
    if line is not None:
        keep &= (_snr(new, f'{line}_FLUX') > snrmin) & (_snr(ref, f'{line}_FLUX') > snrmin)
    rows = np.flatnonzero(keep)

    val1, val2 = [np.asarray(data[col], dtype='f8')[rows] for data in (new, ref)]
    delta, pull = val1 - val2, None
    if ivar is not None:
        pull = delta * np.sqrt(np.minimum(*[np.asarray(data[ivar], dtype='f8')[rows] for data in (new, ref)]))
    if fractional:
        delta = delta / np.abs(val2)
    return rows, delta, pull


def compare_quantities(new, ref, snrmin=5., nmin=10):
    """Compare every quantity, for each target class.

    Parameters
    ----------
    new, ref, snrmin
        See :func:`difference`.
    nmin : :class:`int`, optional
        Minimum number of objects.

    Returns
    -------
    :class:`astropy.table.Table`
        One row per target class and quantity: the number of objects; the median
        and robust scatter of the difference (fractional if FRAC) and of the
        difference in units of the uncertainty (PULL); and the fraction of objects
        which differ by more than three times the uncertainty.

    """
    classes = target_classes(new)
    out = []
    for quantity in list_quantities(new, ref):
        rows, delta, pull = difference(new, ref, quantity, snrmin=snrmin)
        for name, members in classes.items():
            these = members[rows]
            if np.sum(these) < nmin:
                continue
            stats = [np.median(delta[these]), percentile_sigma(delta[these])]
            if pull is None:
                stats += [np.nan] * 3
            else:
                stats += [np.median(pull[these]), percentile_sigma(pull[these]), np.mean(np.abs(pull[these]) > 3.)]
            out.append((name, quantity[0], quantity[2], np.sum(these), *stats))
    return Table(rows=out or None, names=('CLASS', 'QUANTITY', 'FRAC', 'N', 'DELTA', 'DELTA_SCATTER', 'PULL', 'PULL_SCATTER', 'FOUTLIER'),
                 dtype=(str, str, bool, int, float, float, float, float, float))


def compare_detections(new, ref, snrmin=5., snrlost=3.):
    """Count the lines which are detected in only one of the catalogs.

    Parameters
    ----------
    new, ref : :class:`dict`
        Row-matched columns.
    snrmin : :class:`float`, optional
        Minimum signal-to-noise ratio of the flux of a detected line.
    snrlost : :class:`float`, optional
        A line is lost (gained) if it is detected in the reference (new) catalog
        and its signal-to-noise ratio in the other one is less than this. This is
        less than ``snrmin`` so that lines near the threshold are not counted.

    Returns
    -------
    :class:`astropy.table.Table`
        One row per target class and line: the number of detections in each
        catalog (NNEW, NREF) and the number of lines gained and lost. NGAINED_BOX
        and NLOST_BOX are the ones whose BOXFLUX in the new catalog, which does not
        assume a line profile, is also above ``snrmin``. A line which is lost but
        is in NLOST_BOX may be real (or blended with another line).

    """
    classes = target_classes(new)
    out = []
    for line in line_names(new):
        if f'{line}_FLUX' not in ref or f'{line}_BOXFLUX' not in new:
            continue
        snr1, snr2, boxsnr = _snr(new, f'{line}_FLUX'), _snr(ref, f'{line}_FLUX'), _snr(new, f'{line}_BOXFLUX')
        gained = (snr1 > snrmin) & (snr2 < snrlost)
        lost = (snr2 > snrmin) & (snr1 < snrlost)
        for name, members in classes.items():
            out.append((name, line, *[np.sum(these & members) for these in (
                snr1 > snrmin, snr2 > snrmin, gained, gained & (boxsnr > snrmin), lost, lost & (boxsnr > snrmin))]))
    return Table(rows=out or None, names=('CLASS', 'LINE', 'NNEW', 'NREF', 'NGAINED', 'NGAINED_BOX', 'NLOST', 'NLOST_BOX'),
                 dtype=(str, str) + (int,) * 6)


def find_outliers(new, ref, snrmin=5., pullmin=3., nmax=5):
    """List the objects with the largest differences in each quantity.

    Parameters
    ----------
    new, ref, snrmin
        See :func:`difference`.
    pullmin : :class:`float`, optional
        Minimum difference in units of the uncertainty.
    nmax : :class:`int`, optional
        Maximum number of objects per quantity.

    Returns
    -------
    :class:`astropy.table.Table`
        One row per object and quantity.

    """
    out = []
    for quantity in list_quantities(new, ref):
        rows, _, pull = difference(new, ref, quantity, snrmin=snrmin)
        if pull is None:
            continue
        for ii in np.argsort(-np.abs(pull))[:nmax]:
            if np.abs(pull[ii]) > pullmin:
                row = rows[ii]
                out.append((quantity[0], *[new[col][row] for col in ID_COLUMNS + ('HEALPIX', 'Z', 'SPECTYPE')],
                            new[quantity[0]][row], ref[quantity[0]][row], pull[ii]))
    return Table(rows=out or None, names=('QUANTITY',) + ID_COLUMNS + ('HEALPIX', 'Z', 'SPECTYPE', 'NEW', 'REF', 'PULL'),
                 dtype=(str, str, str, int, int, float, str, float, float, float))
