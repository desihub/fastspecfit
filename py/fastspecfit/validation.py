"""
fastspecfit.validation
======================

Tools for checking the measurements in a FastSpecFit catalog, e.g., of the
validation sample. See also ``bin/check-fast-catalog``.

"""
import argparse
import re

import fitsio
import numpy as np
from astropy.table import Table

from fastspecfit.emlines import EmlineConstraints
from fastspecfit.hdf5 import is_hdf5, read_header
from fastspecfit.io import read_fastspecfit
from fastspecfit.linetable import LineTable
from fastspecfit.logger import log
from fastspecfit.options import infer_model_options


# Limits for find_suspicious: a regular expression which matches the full column
# name, the largest credible (absolute) value, and the reason. The first match is
# used. For the uncertainties, the limit is the smallest credible sigma.
MAX_VALUE = (
    (r'.*_EW', 1e4, 'larger than 1e4 A'),
    (r'.*_MOMENT1', 1.1e4, 'larger than 11000 A'),
    (r'.*_MOMENT2', 1e6, 'larger than (1000 A)^2'),
    (r'DN4000.*', 10., 'larger than 10'),
    (r'APERCORR.*', 100., 'larger than 100'),
)
MIN_UNCERTAINTY = (
    # the smallest credible uncertainty in the SFR depends on the stellar mass
    (r'SFR', 0., ''),
    (r'.*_(VSHIFT|SIGMA)', 0.1, 'sigma < 0.1 km/s'),
    (r'.*_RATIO', 1e-3, 'sigma < 0.001'),
    (r'.*', 1e-4, 'sigma < 0.0001'),
)


def read_constraints(filename, constraintsfile=None):
    """Read the emission-line constraints which were used to fit a catalog.

    Parameters
    ----------
    filename : :class:`str`
        Catalog in FITS or HDF5 format (the main file), from any version since
        3.0.0. For catalogs from before version 4.0.0, these are the
        constraints in ``data/emline-constraints-v3.yaml``, so the limits are
        not always the ones which were used.
    constraintsfile : :class:`str` or None, optional
        Constraints file, if not the one in the header of the catalog.

    Returns
    -------
    constraints : :class:`fastspecfit.emlines.EmlineConstraints`
        Constraints.
    line_table : :class:`astropy.table.Table`
        Lines which were fit, sorted by wavelength.

    """
    header = read_header(filename) if is_hdf5(filename) else fitsio.read_header(filename, 0)
    # we only need the files with the lines, so do not look for the others
    args = argparse.Namespace(constraintsfile=constraintsfile, emlinesfile=None, templates='',
                              fphotofile='', cosmology='', omega_m=0.)
    infer_model_options(args, header)

    line_table = LineTable(args.emlinesfile).table
    constraints = EmlineConstraints(args.constraintsfile, line_table)
    # not all the lines, if some were added to the constraints file more recently
    fastfit = read_fastspecfit(str(filename), rows=[0], metadata_columns=['TARGETID'],
                               specphot_columns=['TARGETID']).fastfit
    columns = None if fastfit is None else fastfit.colnames
    return constraints, constraints.select_lines(line_table, columns)


def read_lines(filenames, constraints, line_table, survey=None, program=None, spectype=None):
    """Read the measurements which are needed by :func:`line_statistics`.

    Parameters
    ----------
    filenames : :class:`str` or list of :class:`str`
        One or more catalogs, all of which were fit with the same constraints.
    constraints, line_table
        Output of :func:`read_constraints`.
    survey, program, spectype : :class:`str`, list of :class:`str`, or None, optional
        Only read these surveys, programs, and spectral types (e.g., ``'QSO'``).

    Returns
    -------
    :class:`dict`
        Array of each column.

    """
    columns = [f'{line.upper()}_{suffix}' for line in line_table['name']
               for suffix in ('FLUX', 'FLUX_IVAR', 'VSHIFT', 'SIGMA')]
    columns += constraints.ratio_columns(line_table)

    data = {col: [] for col in columns}
    for filename in np.atleast_1d(filenames):
        cat = read_fastspecfit(str(filename), survey=survey, program=program, metadata_columns=['SPECTYPE'],
                               specphot_columns=['TARGETID'], fastspec_columns=columns)
        if cat.fastfit is None:
            errmsg = f'No emission lines in {filename}'
            log.critical(errmsg)
            raise ValueError(errmsg)
        keep = np.ones(len(cat.meta), bool)
        if spectype is not None:
            keep = np.isin(np.char.strip(np.asarray(cat.meta['SPECTYPE']).astype(str)), np.atleast_1d(spectype))
        for col in columns:
            data[col].append(np.asarray(cat.fastfit[col])[keep])
    return {col: np.concatenate(values) for col, values in data.items()}


def _fraction(these, sample):
    """Fraction of the sample which is in these, or NaN if there is no sample."""
    nsample = np.sum(sample)
    return np.sum(these & sample) / nsample if nsample > 0 else np.nan


def line_snr(data, line):
    """Signal-to-noise ratio of the flux of a line; zero if not measured."""
    return data[f'{line}_FLUX'] * np.sqrt(data[f'{line}_FLUX_IVAR'])


def line_statistics(data, constraints, line_table, snrmin=5., snrtrough=-3., tol=0.01):
    """Count the detections, troughs, and parameters at a limit of each line.

    Parameters
    ----------
    data : :class:`dict`
        Output of :func:`read_lines`.
    constraints, line_table
        Output of :func:`read_constraints`.
    snrmin : :class:`float`, optional
        Minimum signal-to-noise ratio of the flux of a detected line.
    snrtrough : :class:`float`, optional
        Maximum signal-to-noise ratio of a significant trough. For Gaussian
        noise, 0.13% of undetected lines are below the default value.
    tol : :class:`float`, optional
        Fractional tolerance for a parameter to be at its limit, since the
        catalogs are rounded.

    Returns
    -------
    :class:`astropy.table.Table`
        One row per line, with the columns

        * ``NOBJ``: number of objects with a measured flux and uncertainty;
        * ``NOIVAR``: number of objects with a flux but no uncertainty;
        * ``NDET`` and ``NTROUGH``: number of detections and troughs;
        * ``FVSHIFT``, ``FSIGMIN``, and ``FSIGMAX``: fraction of the detections
          with a velocity shift at either limit, or a line width at the lower or
          upper limit;
        * ``FVSHIFT_ALL``: like ``FVSHIFT``, but of all the measured lines.

    """
    rows = []
    for name, restwave, role in line_table.iterrows('name', 'restwave', 'role'):
        line = name.upper()
        snr = line_snr(data, line)
        measured = (data[f'{line}_FLUX_IVAR'] > 0.) & (data[f'{line}_FLUX'] != 0.)
        detected = measured & (snr > snrmin)

        sigma_min, sigma_max, vshift_max = constraints.line_bounds(name)
        vshift_limit = np.abs(data[f'{line}_VSHIFT']) >= (1. - tol) * vshift_max
        rows.append((line, restwave, role, np.sum(measured),
                     np.sum((data[f'{line}_FLUX'] != 0.) & (data[f'{line}_FLUX_IVAR'] == 0.)),
                     np.sum(detected), np.sum(measured & (snr < snrtrough)),
                     _fraction(vshift_limit, detected),
                     _fraction(data[f'{line}_SIGMA'] <= (1. + tol) * sigma_min, detected),
                     _fraction(data[f'{line}_SIGMA'] >= (1. - tol) * sigma_max, detected),
                     _fraction(vshift_limit, measured)))
    return Table(rows=rows, names=('LINE', 'RESTWAVE', 'ROLE', 'NOBJ', 'NOIVAR', 'NDET', 'NTROUGH',
                                   'FVSHIFT', 'FSIGMIN', 'FSIGMAX', 'FVSHIFT_ALL'))


def ratio_statistics(data, constraints, line_table, snrmin=5., tol=0.01):
    """Count how often each free doublet ratio is at a limit.

    Parameters
    ----------
    data, constraints, line_table, snrmin, tol
        See :func:`line_statistics`.

    Returns
    -------
    :class:`astropy.table.Table`
        One row per doublet, with the number of objects in which the reference
        line is detected (``NDET``), the median ratio, and the fraction with a
        ratio at the lower and upper limits (``FMIN`` and ``FMAX``).

    """
    lines = set(line_table['name'])
    rows = []
    for entry in constraints.doublet_ratios:
        if entry['line'] not in lines or entry['ref'] not in lines:
            continue
        ratio = data[entry['param_name'].upper()]
        detected = line_snr(data, entry['ref'].upper()) > snrmin
        lo, hi = float(entry['bounds']['min']), float(entry['bounds']['max'])
        delta = tol * (hi - lo)
        rows.append((entry['param_name'].upper(), lo, hi, np.sum(detected),
                     np.median(ratio[detected]) if np.any(detected) else np.nan,
                     _fraction(ratio <= lo + delta, detected), _fraction(ratio >= hi - delta, detected)))
    return Table(rows=rows or None, names=('RATIO', 'MIN', 'MAX', 'NDET', 'MEDIAN', 'FMIN', 'FMAX'),
                 dtype=(str, float, float, int, float, float, float) if not rows else None)


def _find_limit(column, limits):
    for pattern, limit, reason in limits:
        if re.fullmatch(pattern, column):
            return limit, reason
    return None, None


def find_suspicious(table):
    """Find values and uncertainties which are not credible.

    The checks are for values which are not finite; values larger than
    :data:`MAX_VALUE`; uncertainties smaller than :data:`MIN_UNCERTAINTY`, i.e.,
    very large inverse variances; and equivalent widths which are significant
    even though the continuum is not.

    Parameters
    ----------
    table : :class:`astropy.table.Table`
        Any table of a catalog, e.g., ``fastfit`` or ``specphot``.

    Returns
    -------
    :class:`dict`
        Rows with each problem, with (column, reason) as the key. Columns with
        no problems are not included.

    """
    suspicious = {}

    def add(column, reason, these):
        rows = np.flatnonzero(these)
        if len(rows) > 0:
            suspicious[column, reason] = rows

    for column in table.colnames:
        values = np.asarray(table[column])
        if values.dtype.kind != 'f':
            continue
        finite = np.isfinite(values)
        if values.ndim > 1:
            add(column, 'not finite', ~np.all(finite, axis=tuple(range(1, values.ndim))))
            continue
        add(column, 'not finite', ~finite)

        if '_IVAR' in column: # e.g., HBETA_FLUX_IVAR or ABSMAG01_IVAR_SDSS_R
            limit, reason = _find_limit(column.replace('_IVAR', ''), MIN_UNCERTAINTY)
            if limit:
                add(column, reason, finite & (values > 1. / limit**2))
            continue

        limit, reason = _find_limit(column, MAX_VALUE)
        if limit:
            add(column, reason, finite & (np.abs(values) > limit))

        if column.endswith('_EW'):
            cont = column[:-len('_EW')] + '_CONT'
            if all(col in table.colnames for col in (f'{column}_IVAR', cont, f'{cont}_IVAR')):
                snr, contsnr = [np.abs(np.asarray(table[col], dtype='f8')) * np.sqrt(np.asarray(table[f'{col}_IVAR'], dtype='f8'))
                                for col in (column, cont)]
                add(column, 'S/N > 5 but continuum S/N < 1', (snr > 5.) & (contsnr < 1.))

    return suspicious
