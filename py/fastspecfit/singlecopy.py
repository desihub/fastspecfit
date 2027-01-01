"""
fastspecfit.singlecopy
======================

Single-copy (per process) data structures read from files.

"""
import logging
from fastspecfit.cosmo import TabulatedDESI
from fastspecfit.igm import Inoue14
from fastspecfit.photometry import Photometry
from fastspecfit.linetable import LineTable
from fastspecfit.templates import Templates, VDISP_NOMINAL, VDISP_BOUNDS
from fastspecfit.logger import log, DEBUG
from fastspecfit.modes import get_mode

class Singletons(object):
    """Container for per-process singleton data structures.

    Holds global shared objects (templates, emission lines, photometry,
    cosmology, IGM model) that are read from disk once at startup and
    shared across all worker threads/processes within a single MPI rank.

    """
    def __init__(self):
        self._mapdir = None
        self._sfdmap = None

    def initialize(self,
                   emlines_file=None,
                   constraints_file=None,
                   fphotofile=None,
                   mode='fastspec',
                   vdisp_nominal=VDISP_NOMINAL,
                   vdisp_bounds=VDISP_BOUNDS,
                   ignore_photometry=False,
                   template_file=None,
                   template_version=None,
                   template_imf=None,
                   log_verbose=False,
                   mapdir=None,
                   cosmology=None,
                   catalog_columns=None,
                   optional_lines=True,
                   iron_template=None,
    ):
        """Load all singleton data structures from disk.

        Parameters
        ----------
        emlines_file : :class:`str` or None, optional
            Path to the emission-line parameter file; uses the bundled
            default when ``None``.
        constraints_file : :class:`str` or None, optional
            Path to the emission-line kinematic constraint YAML file; uses
            the bundled default of ``mode`` when ``None``. A consistency check against
            ``emlines_file`` is run at startup.
        fphotofile : :class:`str` or None, optional
            Path to the photometric configuration YAML file; uses the
            bundled DR9 default when ``None``.
        mode : :class:`str` or :class:`~fastspecfit.modes.FitMode`, optional
            Fitting mode; modes which fit stacked spectra use the
            stacked-spectra photometry configuration. Default is
            ``'fastspec'``.
        vdisp_nominal : :class:`float`, optional
            Nominal velocity dispersion in km/s used to pre-cache FFTs.
        vdisp_bounds : tuple of float, optional
            ``(min, max)`` velocity dispersion bounds in km/s.
        ignore_photometry : :class:`bool`, optional
            If ``True``, disable photometric fitting. Default is ``False``.
        template_file : :class:`str` or None, optional
            Full path to the SPS template FITS file; auto-detected when
            ``None``.
        template_version : :class:`str` or None, optional
            Template version string; used when ``template_file`` is
            ``None``.
        template_imf : :class:`str` or None, optional
            Initial mass function name for template selection.
        log_verbose : :class:`bool`, optional
            If ``True``, set the logger level to ``DEBUG``. Default is
            ``False``.
        mapdir : :class:`str` or None, optional
            Directory containing the Milky Way dust maps; defaults to
            ``$DUST_DIR/maps``. Only consulted if something actually
            accesses :attr:`sfdmap` (the map itself is loaded lazily, on
            first access, not here); stacked-spectra fits and other callers
            that never touch dust corrections never require it.
        cosmology : optional
            Pre-built cosmology object (e.g., an instance of
            :class:`~fastspecfit.cosmo.FlatLambdaCDM`) to use in place of
            the :class:`~fastspecfit.cosmo.TabulatedDESI` default. Intended
            for one-off projects that need a non-fiducial cosmology.
        catalog_columns : :class:`tuple` of :class:`str` or None, optional
            Columns of an existing catalog, to only use the lines which it has;
            see :meth:`fastspecfit.emlines.EmlineConstraints.select_lines`.
        optional_lines : :class:`bool`, optional
            If ``False``, do not fit the optional kinematic groups in the
            constraints file. Default is ``True``.
        iron_template : :class:`str` or None, optional
            Name of the iron template; see :class:`~fastspecfit.templates.Templates`.

        """
        if log_verbose:
            log.setLevel(DEBUG)

        mode = get_mode(mode)

        key = (emlines_file, constraints_file, fphotofile, mode.name,
               ignore_photometry, template_file, template_version, template_imf,
               vdisp_nominal, tuple(vdisp_bounds) if vdisp_bounds is not None else None,
               mapdir, cosmology, catalog_columns, optional_lines, iron_template)
        if getattr(self, '_init_key', None) == key:
            return
        self._init_key = key
        self._mapdir = mapdir
        self._sfdmap = None

        # templates for continuum fitting
        self.templates = Templates(template_file=template_file,
                                   template_version=template_version,
                                   imf=template_imf,
                                   mintemplatewave=None,
                                   maxtemplatewave=40e4,
                                   vdisp_nominal=vdisp_nominal,
                                   vdisp_bounds=vdisp_bounds,
                                   iron_template=iron_template)
        log.debug(f'Cached stellar templates {self.templates.file}')

        # table of all the known emission lines
        self.emlines = LineTable(emlines_file)
        log.debug(f'Cached emission-line table {self.emlines.file}')

        # constraints file, which also sets which of the lines are fit
        from fastspecfit.emlines import EmlineConstraints
        self.constraints = EmlineConstraints(constraints_file or mode.constraints_file, self.emlines.table,
                                             optional_lines=optional_lines)
        self.emlines.table = self.constraints.select_lines(self.emlines.table, catalog_columns)
        log.debug(f'Cached emission-line constraints {self.constraints.file}')

        # photometry
        self.photometry = Photometry(fphotofile, mode.stacked,
                                     ignore_photometry)
        log.debug(f'Cached photometric filters and parameters {self.photometry.fphotofile}')

        # fiducial cosmology
        self.cosmology = cosmology if cosmology is not None else TabulatedDESI()
        log.debug(f'Cached cosmology {self.cosmology!r}')

        # IGM model
        self.igm = Inoue14()
        log.debug(f'Cached {self.igm.reference} IGM attenuation parameters.')

    def set_mapdir(self, mapdir):
        """Set the Milky Way dust-map directory without loading the stellar
        template basis or emission-line tables.

        For callers that populate ``sc_data`` directly rather than via
        :meth:`initialize` (e.g. :mod:`fastspecfit.fastbayes`, which never
        needs templates/emission lines) but still call
        :func:`fastspecfit.io.one_spectrum`, which requires :attr:`sfdmap`
        to be usable.

        Parameters
        ----------
        mapdir : :class:`str` or None
            Directory containing the Milky Way dust maps; defaults to
            ``$DUST_DIR/maps`` when ``None``. As with :meth:`initialize`,
            the map itself is loaded lazily, on first access to
            :attr:`sfdmap`.

        """
        self._mapdir = mapdir
        self._sfdmap = None

    @property
    def sfdmap(self):
        """Milky Way dust map (:class:`desiutil.dust.SFDMap`), shared across
        every :meth:`~fastspecfit.io.DESISpectra.read` call in this process.

        Built lazily on first access rather than in :meth:`initialize`, so
        that stacked-spectra fits and any other caller that never touches
        dust corrections neither pay the load cost nor require ``$DUST_DIR``
        to be set.
        """
        if self._sfdmap is None:
            from desiutil.dust import SFDMap
            self._sfdmap = SFDMap(scaling=1.0, mapdir=self._mapdir)
            log.debug(f'Cached Milky Way dust map {self._sfdmap.mapdir}')
        return self._sfdmap


# global structure with single-copy data, initially empty
sc_data = Singletons()


def _initialize_sc_data(**kwargs):
    """Pool initializer: initialize the per-process sc_data singleton.

    This must be a module-level function so that multiprocessing (spawn mode)
    pickles it by reference rather than by value.  A bound method such as
    ``sc_data.initialize`` would be pickled together with the parent's fully
    initialized ``sc_data`` object and then called on that pickled copy in the
    worker, leaving the worker's own module-level ``sc_data`` uninitialized.
    """
    sc_data.initialize(**kwargs)


def _initialize_sc_data_worker(**kwargs):
    """Pool initializer for MPI production workers.

    Like :func:`_initialize_sc_data` but suppresses INFO logging in workers
    unless ``log_verbose=True`` was requested.  This keeps per-object progress
    messages out of the Slurm log (where output from all MPI ranks is
    interleaved) while still routing them to the per-healpix log file via the
    parent process.  Interactive ``fastspec``/``fastphot`` runs use
    :func:`_initialize_sc_data` instead and therefore keep full INFO logging
    regardless of ``--mp``.
    """
    sc_data.initialize(**kwargs)
    if not kwargs.get('log_verbose', False):
        log.setLevel(logging.WARNING)
