"""
fastspecfit.hdf5
================

Tools for reading and writing merged catalogs in HDF5 format.

A merged catalog can have tens of millions of objects, so it is divided into
row-matched files: the main file (e.g., ``fastspec-loa-main-dark.h5``) has the
``METADATA`` and ``SPECPHOT`` tables, and the companion files (with suffixes
``-lines`` and ``-extra``) have the columns of the ``FASTSPEC`` table; see
:meth:`fastspecfit.modes.FitMode.get_companion`. For quasars, the main file also has
the ``ABSORPTION`` table, which is not row-matched to the others because an object can
have any number of rows; see :func:`fastspecfit.io.create_output_absorption`.

Each table is a group with one compressed dataset per column, and the keywords
in the primary header of the equivalent FITS file are attributes of the root
group. The ``ROWRANGES`` group has the rows of each survey and program.

"""
import os
import zlib
import hashlib
import numpy as np
from concurrent.futures import ThreadPoolExecutor
import h5py
from astropy.table import Table

from fastspecfit.logger import log
from fastspecfit.modes import get_mode

# Rows per chunk. Whole chunks are read and written, so this sets the smallest
# amount of data which can be read (up to 512 KB for most columns).
CHUNK = 65536

# Any reader of HDF5 files supports these. The gzip format includes a checksum
# which is verified on read, so the fletcher32 option is not needed.
GZIP_LEVEL = 1
DATASET_OPTIONS = {'compression': 'gzip', 'compression_opts': GZIP_LEVEL, 'shuffle': True}

# columns which identify an object and are repeated in every table
ID_COLUMNS = ('TARGETID', 'STACKID', 'SURVEY', 'PROGRAM', 'UNIQPIX', 'HEALPIX',
              'TILEID', 'NIGHT', 'FIBER', 'EXPID')


def is_hdf5(filename):
    """Return ``True`` if the file name has an HDF5 extension."""
    return str(filename).endswith(('.h5', '.hdf5'))


def companion_file(filename, suffix):
    """Name of the companion file of a merged catalog.

    Parameters
    ----------
    filename : :class:`str`
        Name of the main file, e.g., ``fastspec-loa-main-dark.h5``.
    suffix : :class:`str`
        Companion suffix, e.g., ``lines``.

    Returns
    -------
    :class:`str`
        Name of the companion file, e.g., ``fastspec-loa-main-dark-lines.h5``.

    """
    base, ext = os.path.splitext(str(filename))
    return f'{base}-{suffix}{ext}'


def _raise(errmsg, exception=ValueError):
    log.critical(errmsg)
    raise exception(errmsg)


# ---------------------------------------------------------------------------
# writing
# ---------------------------------------------------------------------------

def _native(name, column):
    """Convert a table column to a native-endian array, with bytes for strings."""
    if np.any(getattr(column, 'mask', False)):
        _raise(f'Column {name} has masked values, which are not supported.')
    values = np.asarray(column)
    if values.dtype.kind == 'U':
        return values.astype('S')
    return values.astype(values.dtype.newbyteorder('='), copy=False)


def _check_columns(table, data, columns):
    """Raise an exception unless ``data`` can be appended to a table with these
    ``columns``, which are ``{name: (dtype, shape of one row, ...)}``."""
    different = sorted(set(data) ^ set(columns))
    if different:
        _raise(f'Cannot combine {table} tables with different columns: '
               f'{", ".join(different[:5])}{", ..." if len(different) > 5 else ""}.')
    for name, values in data.items():
        dtype, shape = columns[name][:2]
        if values.shape[1:] != shape:
            _raise(f'Cannot combine {table} tables because {name} has {values.shape[1:]} and '
                   f'{shape} values per object. Were they fit using different options (e.g., '
                   '--smooth-knot-spacing)?')
        if values.dtype != dtype and not values.dtype.kind == dtype.kind == 'S':
            _raise(f'Cannot combine {table} tables because {name} has type {values.dtype} and {dtype}.')


def _targeting_columns():
    from fastspecfit.io import TARGETINGBITS # avoid a circular import
    return TARGETINGBITS['all']


def match_targeting_columns(tables):
    """Give all the tables the same targeting columns.

    Only the SV surveys have all the targeting columns (e.g.,
    ``SV1_DESI_TARGET``), so add the missing ones, filled with zeros, i.e., not a
    target. Any other difference between the tables is not changed.

    Parameters
    ----------
    tables : :class:`list` of :class:`astropy.table.Table`
        Input tables, which are not modified.

    Returns
    -------
    :class:`list` of :class:`astropy.table.Table`

    """
    colnames = [set(table.colnames) for table in tables]
    if all(names == colnames[0] for names in colnames):
        return tables

    # use the order of the columns in the most complete table
    full = tables[np.argmax([len(names) for names in colnames])]
    targeting = [name for name in full.colnames if name in _targeting_columns()]

    out = []
    for table, names in zip(tables, colnames):
        missing = [name for name in targeting if name not in names]
        if missing:
            table = table.copy(copy_data=False)
            for name in missing:
                table[name] = np.zeros(len(table), full[name].dtype)
            order = [name for name in full.colnames if name in table.colnames]
            table = table[order + [name for name in table.colnames if name not in full.colnames]]
        out.append(table)
    return out


def concatenate_tables(tables, name):
    """Concatenate tables which must have the same columns.

    Unlike :func:`astropy.table.vstack`, missing columns are not allowed, except for
    targeting columns; see :func:`match_targeting_columns`.

    Parameters
    ----------
    tables : :class:`list` of :class:`astropy.table.Table`
        Input tables.
    name : :class:`str`
        Name of the table for error messages, e.g., ``METADATA``.

    Returns
    -------
    :class:`astropy.table.Table`

    """
    data = [{col: _native(col, table[col]) for col in table.colnames}
            for table in match_targeting_columns(tables)]
    columns = {col: (values.dtype, values.shape[1:]) for col, values in data[0].items()}
    for data1 in data[1:]:
        _check_columns(name, data1, columns)
    return Table({col: np.concatenate([data1[col] for data1 in data]) for col in columns}, copy=False)


def _compress(values):
    """Apply the same filters as HDF5 (see ``DATASET_OPTIONS``) to one chunk.

    HDF5 only uses one thread, and compression takes most of the time.

    """
    values = np.ascontiguousarray(values)
    shuffled = values.view(np.uint8).reshape(-1, values.dtype.itemsize).T
    return zlib.compress(shuffled.tobytes(), GZIP_LEVEL)


class _TableWriter:
    """Append rows to one table, writing whole chunks at a time."""

    def __init__(self, group, units, executor):
        self.group = group
        self.units = units
        self.executor = executor # for compressing the chunks
        self.columns = None # {name: (dtype, shape of one row, unit, index)}
        self.buffer, self.nbuffer = [], 0

    def append(self, table, keep=lambda name: True):
        """Append the columns of an :class:`astropy.table.Table` for which
        ``keep(name)`` is ``True``."""
        # do not use table[names], which is slow because it copies the columns
        data = {name: _native(name, table[name]) for name in table.colnames if keep(name)}

        if self.columns is None:
            self.columns = {name: (data[name].dtype, data[name].shape[1:],
                                   self.units.get(name, table[name].unit), index)
                            for index, name in enumerate(table.colnames) if name in data}
        else:
            if set(data) != set(self.columns):
                self._match_targeting_columns(data, table)
            _check_columns(self.group.name.strip('/'), data, self.columns)

        self.buffer.append(data)
        self.nbuffer += len(table)
        if self.nbuffer >= CHUNK:
            self._flush(self.nbuffer - self.nbuffer % CHUNK)

    def _match_targeting_columns(self, data, table):
        """Like :func:`match_targeting_columns`, but for the rows in ``data`` and
        all the previous ones, some of which are already in the file."""
        targeting = _targeting_columns()
        for name in set(self.columns) - set(data):
            if name in targeting:
                data[name] = np.zeros(len(table), self.columns[name][0])

        new = [name for name in table.colnames if name in data and
               name not in self.columns and name in targeting]
        if not new:
            return
        nwritten = len(self.group[next(iter(self.columns))]) if len(self.group) > 0 else 0
        for name in new:
            dtype = data[name].dtype
            for previous in self.buffer:
                previous[name] = np.zeros(len(next(iter(previous.values()))), dtype)
            if nwritten > 0:
                # values which are not written are zero
                self._create(name, dtype, (CHUNK,)).resize(nwritten, axis=0)
            self.columns[name] = (dtype, (), self.units.get(name, table[name].unit), None)

        # use the order of the columns in this table, which is more complete
        order = [name for name in table.colnames if name in self.columns]
        order += [name for name in self.columns if name not in order]
        self.columns = {name: self.columns[name][:3] + (index,) for index, name in enumerate(order)}

    def _flush(self, nrow):
        """Write the first ``nrow`` buffered rows."""
        remainder, chunks = {}, []
        for name, (_, shape, _, _) in self.columns.items():
            values = np.concatenate([data[name] for data in self.buffer])
            remainder[name] = values[nrow:].copy() # do not keep all of values in memory
            values = values[:nrow]

            if name not in self.group:
                dset = self._create(name, values.dtype, (max(min(nrow, CHUNK), 1),) + shape)
            else:
                dset = self.group[name]
                if values.dtype.kind == 'S' and values.dtype.itemsize > dset.dtype.itemsize:
                    dset = self._widen(name, values.dtype)

            start = dset.shape[0]
            dset.resize(start + nrow, axis=0)
            values = values.astype(dset.dtype, copy=False) # strings can be shorter
            nwhole = nrow - nrow % CHUNK
            for lo in range(0, nwhole, CHUNK):
                offset = (start + lo,) + (0,) * len(shape)
                chunks.append((name, offset, self.executor.submit(_compress, values[lo:lo + CHUNK])))
            if nwhole < nrow:
                dset[start + nwhole:] = values[nwhole:]

        for name, offset, chunk in chunks:
            self.group[name].id.write_direct_chunk(offset, chunk.result())

        self.buffer, self.nbuffer = [remainder], self.nbuffer - nrow

    def _create(self, name, dtype, chunks):
        return self.group.create_dataset(name, shape=(0,) + chunks[1:], dtype=dtype, chunks=chunks,
                                         maxshape=(None,) + chunks[1:], **DATASET_OPTIONS)

    def _widen(self, name, dtype):
        """Rewrite a column of strings with a larger maximum length."""
        old = self.group[name]
        new = self._create(f'{name}.new', dtype, old.chunks)
        new.resize(old.shape)
        for start in range(0, len(old), CHUNK):
            new[start:start + CHUNK] = old[start:start + CHUNK]
        for key, value in old.attrs.items():
            new.attrs[key] = value
        del self.group[name] # the space is reused
        self.group.move(f'{name}.new', name)
        return self.group[name]

    def close(self):
        # also create the columns of a table without any rows
        if self.nbuffer > 0 or (self.columns is not None and len(self.group) == 0):
            self._flush(self.nbuffer)
        for name, (_, _, unit, index) in (self.columns or {}).items():
            self.group[name].attrs['index'] = index
            if unit is not None:
                self.group[name].attrs['unit'] = str(unit)


class CatalogWriter:
    """Write a merged catalog, one set of tables at a time.

    At most about ``CHUNK`` objects (plus the ones being appended) are held in
    memory. The files have temporary names until all the objects have been
    written, and are removed if there is a problem. Use as a context manager::

        with CatalogWriter(outfile, header, mode='fastspec') as writer:
            for meta, specphot, fastfit, absorption in tables:
                writer.append(meta, specphot, fastfit, absorption)

    Parameters
    ----------
    outfile : :class:`str`
        Name of the main output file; see :func:`companion_file` for the others.
    header : dict-like
        Keywords from :func:`fastspecfit.io.create_output_header`.
    mode : :class:`str` or :class:`~fastspecfit.modes.FitMode`, optional
        Fitting mode. Defaults to ``'fastspec'``.
    units : :class:`dict` or None, optional
        Units of each column; only needed if they are not in the tables.
    nthreads : :class:`int`, optional
        Number of threads used to compress the data. Defaults to 1.

    """
    def __init__(self, outfile, header, mode='fastspec', units=None, nthreads=1):
        self.mode = get_mode(mode)
        self.header = header
        self.nobj = 0
        self.rowhash = hashlib.sha256()
        self.ranges = [] # [survey, program, start, stop]

        # The main file is last so that it only exists if the others do.
        self.outfiles = {suffix: companion_file(outfile, suffix) for suffix in self.mode.companions}
        self.outfiles[''] = str(outfile)

        self.executor = ThreadPoolExecutor(nthreads)
        self.files, self.tables = {}, {}
        try:
            for suffix, filename in self.outfiles.items():
                self.files[suffix] = h5py.File(f'{filename}.tmp', 'w')
                for name in (self.mode.hdu,) if suffix else self._main_tables():
                    self.tables[suffix, name] = _TableWriter(
                        self.files[suffix].create_group(name), units or {}, self.executor)
        except Exception:
            self._abort()
            raise

    def _main_tables(self):
        return ('METADATA', 'SPECPHOT') + (('ABSORPTION',) if 'quasar' in self.mode.components else ())

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        if exc_type is not None:
            self._abort()
            return
        try:
            self._close()
        except BaseException:
            self._abort()
            raise

    def append(self, meta, specphot, fastfit=None, absorption=None):
        """Append the results of one or more objects.

        Parameters
        ----------
        meta, specphot : :class:`astropy.table.Table`
            Metadata and spectrophotometric tables.
        fastfit : :class:`astropy.table.Table` or None, optional
            Results which are specific to the fitting mode; required unless
            the mode does not have any (e.g., ``fastphot``).
        absorption : :class:`astropy.table.Table` or None, optional
            Absorption which was masked; required if the mode fits quasars.

        """
        if (fastfit is None) != (self.mode.hdu is None):
            _raise(f'The {self.mode.name} mode {"requires" if fastfit is None else "does not have"} '
                   f'a {self.mode.hdu or "FASTSPEC"} table.')

        idcol = next(name for name in ID_COLUMNS if name in meta.colnames)
        for table in (specphot, fastfit):
            if table is not None and not np.array_equal(table[idcol], meta[idcol]):
                _raise(f'The tables do not have the same {idcol} values.')
        self.rowhash.update(_native(idcol, meta[idcol]).tobytes())

        self.tables['', 'METADATA'].append(meta)
        self.tables['', 'SPECPHOT'].append(specphot)
        if ('', 'ABSORPTION') in self.tables:
            if absorption is None:
                _raise(f'The {self.mode.name} mode requires an ABSORPTION table.')
            self.tables['', 'ABSORPTION'].append(absorption)
        if fastfit is not None:
            for suffix in self.mode.companions:
                self.tables[suffix, self.mode.hdu].append(
                    fastfit, keep=lambda name: name in ID_COLUMNS or self.mode.get_companion(name) == suffix)

        if 'SURVEY' in meta.colnames and 'PROGRAM' in meta.colnames and len(meta) > 0:
            self._update_ranges(_native('SURVEY', meta['SURVEY']), _native('PROGRAM', meta['PROGRAM']))
        self.nobj += len(meta)

    def _update_ranges(self, survey, program):
        first = np.flatnonzero((survey[1:] != survey[:-1]) | (program[1:] != program[:-1])) + 1
        edges = np.hstack((0, first, len(survey)))
        for lo, hi in zip(edges[:-1], edges[1:]):
            start, stop = int(lo) + self.nobj, int(hi) + self.nobj
            if self.ranges and self.ranges[-1][:2] == [survey[lo], program[lo]]:
                self.ranges[-1][3] = stop
            else:
                self.ranges.append([survey[lo], program[lo], start, stop])

    def _close(self):
        if self.nobj == 0:
            _raise('No objects to write.')
        for table in self.tables.values():
            table.close()
        self.executor.shutdown()
        for h5file in self.files.values():
            for key, value in self.header.items():
                h5file.attrs[key] = value
            h5file.attrs['NOBJ'] = self.nobj
            h5file.attrs['ROWHASH'] = self.rowhash.hexdigest() # to verify the row matching
            if self.ranges:
                group = h5file.create_group('ROWRANGES')
                for name, values in zip(('SURVEY', 'PROGRAM', 'START', 'STOP'), zip(*self.ranges)):
                    group[name] = np.array(values)
            h5file.close()
        for filename in self.outfiles.values():
            os.replace(f'{filename}.tmp', filename)

    def _abort(self):
        self.executor.shutdown(cancel_futures=True)
        for suffix, h5file in self.files.items():
            h5file.close()
            tmpfile = f'{self.outfiles[suffix]}.tmp'
            if os.path.isfile(tmpfile):
                os.remove(tmpfile)


# ---------------------------------------------------------------------------
# reading
# ---------------------------------------------------------------------------

def _open(filename):
    # some file systems at NERSC do not support locking
    return h5py.File(filename, 'r', locking='best-effort')


def _get_header(h5file):
    return {key: value.item() if isinstance(value, np.generic) else value
            for key, value in h5file.attrs.items()}


def read_header(filename):
    """Read the header keywords of a merged catalog.

    Parameters
    ----------
    filename : :class:`str`
        Name of any of the files.

    Returns
    -------
    :class:`dict`
        Keywords in the primary header of the equivalent FITS file, and
        ``NOBJ``, the number of objects.

    """
    with _open(filename) as h5file:
        return _get_header(h5file)


def read_row_ranges(filename):
    """Read which rows have each survey and program.

    Parameters
    ----------
    filename : :class:`str`
        Name of any of the files.

    Returns
    -------
    :class:`list` of :class:`tuple`
        Survey, program, first row, and last row (exclusive) of each contiguous
        set of objects; empty if the catalog does not have surveys and programs.

    """
    with _open(filename) as h5file:
        if 'ROWRANGES' not in h5file:
            return []
        group = h5file['ROWRANGES']
        return [(survey.decode(), program.decode(), int(start), int(stop)) for survey, program, start, stop in
                zip(*(group[name][()] for name in ('SURVEY', 'PROGRAM', 'START', 'STOP')))]


def list_columns(filename):
    """List the columns of a merged catalog, including its companion files.

    Parameters
    ----------
    filename : :class:`str`
        Name of the main file.

    Returns
    -------
    :class:`dict`
        Set of columns in each table, e.g., ``METADATA``.

    """
    columns = {}
    mode = get_mode(read_header(filename)['FITMODE'])
    for name in [filename] + [companion_file(filename, suffix) for suffix in mode.companions]:
        if os.path.isfile(name):
            with _open(name) as h5file:
                for table in ('METADATA', 'SPECPHOT', 'ABSORPTION', mode.hdu):
                    if table in h5file:
                        columns.setdefault(table, set()).update(h5file[table])
    return columns


class _Rows:
    """Rows to read from every dataset, in any order and with repeats.

    Selecting many rows using h5py is much slower than reading the chunks that
    include them.

    """
    def __init__(self, rows, nobj):
        rows = np.atleast_1d(rows)
        if rows.dtype.kind == 'b':
            if len(rows) != nobj:
                _raise(f'Expected {nobj:,d} boolean rows but got {len(rows):,d}.', IndexError)
            rows = np.flatnonzero(rows)
        rows = rows.astype(np.int64)
        if len(rows) > 0 and (np.min(rows) < 0 or np.max(rows) >= nobj):
            _raise(f'Rows must be between 0 and {nobj-1:,d}.', IndexError)

        self.nrow = len(rows)
        self.inverse = None
        if np.any(np.diff(rows) <= 0):
            rows, self.inverse = np.unique(rows, return_inverse=True)

        if len(rows) > 0 and rows[-1] - rows[0] == len(rows) - 1:
            self.blocks = [(rows[0], rows[-1] + 1, slice(None))]
        else:
            chunks, first = np.unique(rows // CHUNK, return_index=True)
            self.blocks = [(chunk * CHUNK, min((chunk + 1) * CHUNK, nobj), these - chunk * CHUNK)
                           for chunk, these in zip(chunks, np.split(rows, first[1:]))]

    def read(self, dset):
        if len(self.blocks) == 0:
            return np.empty((0,) + dset.shape[1:], dtype=dset.dtype)
        values = np.concatenate([dset[start:stop][these] for start, stop, these in self.blocks])
        return values if self.inverse is None else values[self.inverse]


def _read_columns(group, columns=None, rows=None):
    """Read columns from one group.

    Returns
    -------
    :class:`dict`
        Values of each column.
    :class:`dict`
        Position of each column in the full table.

    """
    if columns is None:
        columns = list(group)
    missing = [name for name in columns if name not in group]
    if missing:
        _raise(f'Column(s) {", ".join(missing)} not found in {group.name.strip("/")} in {group.file.filename}.')

    data, index = {}, {}
    for name in columns:
        dset = group[name]
        values = dset[()] if rows is None else rows.read(dset)
        if values.dtype.kind == 'S':
            # much faster than np.char.decode; the strings are always ASCII
            nchar = values.dtype.itemsize
            values = values.view(np.uint8).reshape(-1, nchar).astype(np.uint32).view(f'U{nchar}')[:, 0]
        data[name] = values
        index[name] = int(dset.attrs['index'])
    return data, index


def _to_table(data, index):
    return Table({name: data[name] for name in sorted(data, key=index.get)}, copy=False)


def _find_rows(h5file, survey=None, program=None):
    """Rows of the given survey(s) and program(s)."""
    if 'ROWRANGES' not in h5file:
        _raise(f'Cannot select by survey or program because {h5file.filename} does not have them.')
    ranges = {name: dset[()] for name, dset in h5file['ROWRANGES'].items()}
    keep = np.ones(len(ranges['START']), bool)
    for name, values in (('SURVEY', survey), ('PROGRAM', program)):
        if values is not None:
            keep &= np.isin(ranges[name], np.atleast_1d(values).astype('S'))
    return np.concatenate([np.arange(0)] + [
        np.arange(start, stop) for start, stop in zip(ranges['START'][keep], ranges['STOP'][keep])])


def _read_fastfit(filename, mode, header, rows=None, columns=None):
    """Read the table which is divided among the companion files."""
    available = {suffix: companion_file(filename, suffix) for suffix in mode.companions}
    missing = {suffix: name for suffix, name in available.items() if not os.path.isfile(name)}

    if columns is None:
        needed = {suffix: None for suffix in available if suffix not in missing}
        if missing:
            log.warning(f'Not reading all the {mode.hdu} columns; missing {", ".join(missing.values())}')
        if not needed:
            return None
    else:
        columns = list(dict.fromkeys(name.upper() for name in columns))
        needed = {}
        for name in columns:
            if name not in ID_COLUMNS:
                needed.setdefault(mode.get_companion(name), []).append(name)
        idcols = [name for name in columns if name in ID_COLUMNS]
        if idcols:
            suffix = next(iter(needed or [suffix for suffix in available if suffix not in missing] or available))
            needed.setdefault(suffix, []).extend(idcols)
        for suffix, names in needed.items():
            if suffix in missing:
                _raise(f'{missing[suffix]} is needed to read {", ".join(names)}.', FileNotFoundError)

    data, index = {}, {}
    for suffix, names in needed.items():
        with _open(available[suffix]) as h5file:
            if h5file.attrs['ROWHASH'] != header['ROWHASH']:
                _raise(f'The objects in {available[suffix]} and {filename} are not the same.')
            group = h5file[mode.hdu]
            if names is None: # only read the identifiers once
                names = [name for name in group if name not in data]
            data1, index1 = _read_columns(group, names, rows)
        data.update(data1)
        index.update(index1)
    return _to_table(data, index)


def read_absorption_hdf5(filename):
    """Read the ABSORPTION table of a merged catalog.

    Parameters
    ----------
    filename : :class:`str`
        Name of the main file.

    Returns
    -------
    :class:`astropy.table.Table` or None
        See :func:`fastspecfit.io.create_output_absorption`, or ``None`` if there
        isn't one.

    """
    with _open(filename) as h5file:
        if 'ABSORPTION' not in h5file:
            return None
        return _to_table(*_read_columns(h5file['ABSORPTION']))


def read_catalog(filename, rows=None, survey=None, program=None, metadata_columns=None,
                 specphot_columns=None, fastspec_columns=None):
    """Read a merged catalog; see :func:`fastspecfit.io.read_fastspecfit`.

    Returns
    -------
    meta, specphot : :class:`astropy.table.Table`
        Metadata and spectrophotometric tables.
    fastfit : :class:`astropy.table.Table` or None
        Results which are specific to the fitting mode.
    mode : :class:`~fastspecfit.modes.FitMode`
        Fitting mode.
    header : :class:`dict`
        Header keywords.

    """
    with _open(filename) as h5file:
        if 'METADATA' not in h5file:
            _raise(f'{filename} does not have a METADATA table; use the name of the main file, '
                   'without -lines or -extra.')
        header = _get_header(h5file)
        mode = get_mode(header['FITMODE'])

        if survey is not None or program is not None:
            rows = _find_rows(h5file, survey, program)
        if rows is not None:
            rows = _Rows(rows, header['NOBJ'])

        tables = []
        for name, columns in (('METADATA', metadata_columns), ('SPECPHOT', specphot_columns)):
            if columns is not None:
                columns = list(dict.fromkeys(column.upper() for column in columns))
            tables.append(_to_table(*_read_columns(h5file[name], columns, rows)))

    fastfit = None
    if mode.hdu is not None and (fastspec_columns is None or len(fastspec_columns) > 0):
        fastfit = _read_fastfit(filename, mode, header, rows, fastspec_columns)
    return *tables, fastfit, mode, header


# ---------------------------------------------------------------------------
# validation
# ---------------------------------------------------------------------------

def _check_dataset(dset, nobj):
    """Read one dataset, which also verifies its checksums."""
    if len(dset) != nobj:
        return [f'{len(dset):,d} rows instead of {nobj:,d}']
    nbad = 0
    for start in range(0, nobj, CHUNK):
        try:
            values = dset[start:start + CHUNK]
        except OSError as err:
            return [f'read error ({err})']
        if values.dtype.kind == 'f':
            nbad += np.count_nonzero(~np.isfinite(values))
    return [f'{nbad:,d} NaN/inf value(s)'] if nbad > 0 else []


def check_file(filename):
    """Check one of the files of a merged catalog.

    Reads all the data, which verifies the checksums; looks for NaN and infinite
    values; and verifies that the main file and its companions are row-matched.

    Parameters
    ----------
    filename : :class:`str`
        Name of the main file or of a companion file.

    Returns
    -------
    :class:`list` of :class:`str`
        Description of each problem; empty if there are none.

    """
    problems = []
    try:
        with _open(filename) as h5file:
            header = _get_header(h5file)
            mode, nobj = get_mode(header['FITMODE']), header['NOBJ']
            tables = ('METADATA', 'SPECPHOT') if 'METADATA' in h5file else (mode.hdu,)
            for table in tables:
                group = h5file[table]
                bad = {name: _check_dataset(dset, nobj) for name, dset in group.items()}
                problems += [f'{table}.{name}: {problem}' for name in bad for problem in bad[name]]

                # were the objects in this order when the file was written?
                idcol = next(name for name in ID_COLUMNS if name in group)
                if not bad[idcol] and group[idcol].dtype.kind != 'S': # strings can be padded
                    rowhash = hashlib.sha256()
                    for start in range(0, nobj, CHUNK):
                        rowhash.update(group[idcol][start:start + CHUNK].tobytes())
                    if rowhash.hexdigest() != header['ROWHASH']:
                        problems.append(f'{table}.{idcol}: does not match ROWHASH')

            if 'METADATA' in h5file and 'ABSORPTION' in h5file:
                group = h5file['ABSORPTION'] # not row-matched
                problems += [f'ABSORPTION.{name}: {problem}' for name, dset in group.items()
                             for problem in _check_dataset(dset, len(group['TARGETID']))]

            companions = mode.companions if 'METADATA' in h5file else ()

        for suffix in companions:
            companion = companion_file(filename, suffix)
            if not os.path.isfile(companion):
                problems.append(f'missing {companion}')
            elif read_header(companion)['ROWHASH'] != header['ROWHASH']:
                problems.append(f'not row-matched to {companion}')
    except Exception as err: # e.g., truncated or not written by CatalogWriter
        problems.append(f'could not check ({type(err).__name__}: {err})')
    return problems
