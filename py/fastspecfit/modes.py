"""
fastspecfit.modes
=================

Registry of the fitting modes.

A :class:`FitMode` holds what the I/O, MPI, and QA code needs to know about each
mode. To add a mode, write its driver and add an entry to :data:`FITMODES`.

"""
import re
from dataclasses import dataclass
from importlib import import_module

# The most commonly used measurements of each emission line, e.g.,
# HALPHA_FLUX_IVAR (but not HALPHA_BOXFLUX or HALPHA_MODELAMP).
LINE_COLUMNS = re.compile(r'_(AMP|FLUX|EW|SIGMA|VSHIFT)(_IVAR)?$')


@dataclass(frozen=True)
class FitMode:
    """Properties of one fitting mode.

    Parameters
    ----------
    name : :class:`str`
        Name of the mode, which is recorded in the ``FITMODE`` header keyword.
    driver : :class:`str`
        Function which reads, fits, and writes one set of input files, as
        ``'module:function'``. It must accept ``args`` (list of command-line
        arguments) and ``comm``, and return 0 on success. It must also accept
        ``mp_pool`` if ``production=True``.
    prefix : :class:`str`
        Prefix of the output catalog and QA file names.
    hdu : :class:`str` or None
        Name of the HDU with the results which are specific to this mode, or
        ``None`` if all the results are in the ``SPECPHOT`` HDU.
    components : :class:`tuple` of :class:`str`
        Continuum components which the mode fits. Each one adds a block of
        columns to the ``SPECPHOT`` HDU (see
        :func:`fastspecfit.io.get_output_dtype`) and needs a function to rebuild
        it from those columns (see :data:`fastspecfit.models.CONTINUUM_MODELS`).
    fit_spectra : :class:`bool`
        ``True`` if the mode fits spectra, not just broadband photometry.
    stacked : :class:`bool`
        ``True`` if the input is stacked spectra, not DESI coadds.
    gzip : :class:`bool`
        ``True`` if the catalogs of individual healpixels and tiles are
        compressed.
    production : :class:`bool`
        ``True`` if the mode is supported by ``mpi-fastspecfit``.
    qa : :class:`str`
        Like ``driver`` but for the function which generates the QA figures.

    """
    name: str
    driver: str
    prefix: str
    hdu: str | None = 'FASTSPEC'
    components: tuple[str, ...] = ('stellar',)
    fit_spectra: bool = True
    stacked: bool = False
    gzip: bool = True
    production: bool = True
    qa: str = 'fastspecfit.qa:fastqa'

    @property
    def companions(self):
        """Suffixes of the additional files of a merged HDF5 catalog, which
        have the columns of the ``hdu`` table; see :mod:`fastspecfit.hdf5`."""
        return () if self.hdu is None else ('lines', 'extra')

    def get_companion(self, column):
        """Return which of the ``companions`` has a column of the ``hdu`` table.

        This depends on the kind of measurement and not on the emission line,
        so it does not have to change with the line list.

        """
        return 'lines' if LINE_COLUMNS.search(column) else 'extra'

    def get_driver(self):
        """Import and return the driver function."""
        return _import_function(self.driver)

    def get_qa(self):
        """Import and return the QA function."""
        return _import_function(self.qa)


def _import_function(path):
    # import on demand because the drivers themselves import this module
    module, function = path.split(':')
    return getattr(import_module(module), function)


FITMODES = {mode.name: mode for mode in (
    FitMode('fastspec', driver='fastspecfit.fastspecfit:fastspec', prefix='fastspec'),
    FitMode('fastphot', driver='fastspecfit.fastspecfit:fastphot', prefix='fastphot',
            hdu=None, fit_spectra=False, gzip=False),
    FitMode('stackfit', driver='fastspecfit.fastspecfit:stackfit', prefix='fastspec',
            stacked=True, production=False),
)}

# modes supported by mpi-fastspecfit
PRODUCTION_MODES = [mode.name for mode in FITMODES.values() if mode.production]


def get_mode(mode):
    """Return the :class:`FitMode` with a given name.

    Parameters
    ----------
    mode : :class:`str` or :class:`FitMode`
        Name of the mode; a :class:`FitMode` is returned unchanged.

    Returns
    -------
    :class:`FitMode`

    """
    if isinstance(mode, FitMode):
        return mode
    if mode not in FITMODES:
        from fastspecfit.logger import log
        errmsg = f"Unknown fitting mode {mode!r}; choose from {', '.join(FITMODES)}."
        log.critical(errmsg)
        raise ValueError(errmsg)
    return FITMODES[mode]
