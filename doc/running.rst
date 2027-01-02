.. _running_fastspecfit:

Running FastSpecFit
===================

.. contents:: Contents
    :depth: 3

This page covers running ``FastSpecFit`` interactively on individual objects and
at scale across large datasets. For reading and working with existing output
catalogs, see :ref:`Working with FastSpecFit Data<data>`. For worked examples,
see the :ref:`Tutorials<tutorials>` page.

.. _fitting_individual:

Fitting Individual Objects
--------------------------

.. note::

   The examples in this section and in :ref:`Fitting at Scale<fitting_at_scale>`
   assume that ``FastSpecFit`` has been successfully
   :ref:`installed and set up<install>`.

``fastspec`` jointly models the DESI spectrophotometry and broadband
photometry for one or more objects, taking one or more `Redrock`_ redshift
catalogs as input. ``fastphot`` models only the broadband photometry and is
significantly faster. Both tools write results to a multi-extension FITS file
described in the :ref:`data model<fastspec datamodel>` pages. To fit quasars, see
:ref:`fastqso<fastqso example>`.

.. dropdown:: Click to view the fastspec help message.

    .. code-block:: bash

        fastspec --help
        usage: fastspec [-h] [--version] -o OUTFILE [--mp MP] [-n NTARGETS] [--firsttarget FIRSTTARGET] [--targetids TARGETIDS] [--input-redshifts INPUT_REDSHIFTS] [--input-seeds INPUT_SEEDS]
                        [--redux_dir REDUX_DIR] [--specprod SPECPROD] [--redrockfile-prefix REDROCKFILE_PREFIX] [--specfile-prefix SPECFILE_PREFIX]
                        [--qnfile-prefix QNFILE_PREFIX] [--templates TEMPLATES] [--templateversion TEMPLATEVERSION] [--imf IMF] [--emlinesfile EMLINESFILE]
                        [--constraintsfile CONSTRAINTSFILE] [--cosmology {flatLCDM}] [--omega-m OMEGA_M] [--mapdir MAPDIR] [--fphotodir FPHOTODIR] [--fphotofile FPHOTOFILE]
                        [--seed SEED] [--nmonte NMONTE] [--zmin ZMIN] [--vdisp-nominal VDISP_NOMINAL] [--vdisp-bounds MIN MAX] [--tauv-bounds MIN MAX]
                        [--fit-dust-slope] [--dust-slope-bounds MIN MAX] [--vdisp-nbin VDISP_NBIN] [--no-broadlinefit] [--no-optional-lines] [--ignore-photometry]
                        [--ignore-quasarnet] [--constrain-age] [--no-smooth-continuum] [--smooth-knot-spacing SMOOTH_KNOT_SPACING] [--uncertainty-floor UNCERTAINTY_FLOOR]
                        [--fluxcal-uncertainty FLUXCAL_UNCERTAINTY] [--write-models] [--debug-plots] [--verbose]
                        redrockfiles [redrockfiles ...]

        options:
          -h, --help            show this help message and exit
          --version             Print the version of FastSpecFit and exit.

        I/O and parallelism:
          redrockfiles          Full path to input redrock file(s).
          -o, --outfile OUTFILE
                                Full path to output filename (required).
          --mp MP               Number of multiprocessing threads per MPI rank. (default: 1)

        Target selection:
          -n, --ntargets NTARGETS
                                Number of targets to process in each file. (default: None)
          --firsttarget FIRSTTARGET
                                Index of first object to to process in each file, zero-indexed. (default: 0)
          --targetids TARGETIDS
                                Comma-separated list of TARGETIDs to process. (default: None)
          --input-redshifts INPUT_REDSHIFTS
                                Comma-separated list of input redshifts corresponding to the (required) --targetids input. (default: None)
          --input-seeds INPUT_SEEDS
                                Comma-separated list of input random-number seeds corresponding to the (required) --targetids input. (default: None)

        Data locations:
          --redux_dir REDUX_DIR
                                Optional full path $DESI_SPECTRO_REDUX. (default: None)
          --specprod SPECPROD   Optional override of the on-disk spectroscopic production directory name under --redux_dir, when it differs from the SPECPROD dependency recorded
                                in the Redrock/coadd file headers (e.g., a relocated or "mini" production tree). (default: None)
          --redrockfile-prefix REDROCKFILE_PREFIX
                                Prefix of the input Redrock file name(s). (default: redrock-)
          --specfile-prefix SPECFILE_PREFIX
                                Prefix of the spectral file(s). (default: coadd-)
          --qnfile-prefix QNFILE_PREFIX
                                Prefix of the QuasarNet afterburner file(s). (default: qso_qn-)

        Physical model and photometry:
          --templates TEMPLATES
                                Optional full path and filename to the templates. (default: None)
          --templateversion TEMPLATEVERSION
                                Template version number. (default: 4.3.0)
          --imf IMF             Initial mass function. (default: chabrier)
          --emlinesfile EMLINESFILE
                                Table of all the known emission lines. (default: None)
          --constraintsfile CONSTRAINTSFILE
                                YAML file with the emission lines to fit and their constraints; the default depends on the fitting mode. (default: None)
          --cosmology {flatLCDM}
                                Use an alternate cosmology model instead of the tabulated DESI fiducial cosmology. (default: None)
          --omega-m OMEGA_M     Matter density parameter; only used with --cosmology flatLCDM (h is fixed at 1). (default: 0.3)
          --mapdir MAPDIR       Optional directory name for the dust maps. (default: None)
          --fphotodir FPHOTODIR
                                Top-level location of the source photometry. (default: None)
          --fphotofile FPHOTOFILE
                                Photometric information file. (default: None)

        Monte Carlo:
          --seed SEED           Random seed for Monte Carlo reproducibility; ignored if --input-seeds is passed. (default: 1)
          --nmonte NMONTE       Number of Monte Carlo realizations. (default: 50)

        Fitting options:
          --zmin ZMIN           Override the default minimum redshift required for modeling. (default: None)
          --vdisp-nominal VDISP_NOMINAL
                                Nominal (default) velocity dispersion in km/s. (default: 150.0)
          --vdisp-bounds MIN MAX
                                Minimum and maximum velocity dispersion in km/s, given as two space-separated values, e.g. --vdisp-bounds 50 500. (default: (50.0, 500.0))
          --tauv-bounds MIN MAX
                                Minimum and maximum V-band optical depth, given as two space-separated values, e.g. --tauv-bounds 0 2; equal values fix tau(V), e.g. --tauv-bounds
                                0 0. If not set, use 0 2, or 0 1 for fastqso, which always uses the minimum at z > 2.2. (default: None)
          --fit-dust-slope      Fit for the power-law slope of the dust attenuation curve, which is otherwise fixed at -0.7 (or -1.3 for quasars, which do not support this option). (default: False)
          --dust-slope-bounds MIN MAX
                                Minimum and maximum slope of the dust attenuation curve, given as two space-separated values; implies --fit-dust-slope, except that equal values
                                fix the slope, e.g. --dust-slope-bounds -1 -1. If not set, --fit-dust-slope uses -1.3 -0.4. (default: None)
          --vdisp-nbin VDISP_NBIN
                                Number of grid points for the velocity dispersion chi2 scan. (default: 6)
          --no-broadlinefit     Do not model broad Balmer and helium line-emission. (default: True)
          --no-optional-lines   Do not fit the optional groups of emission lines in the constraints file, e.g., the [OIII] wings. (default: True)
          --ignore-photometry   Ignore the broadband photometry during model fitting. (default: False)
          --ignore-quasarnet    Do not use QuasarNet to improve QSO redshifts. (default: True)
          --constrain-age       Constrain the age of the SED. (default: False)
          --no-smooth-continuum
                                Do not fit the smooth continuum. (default: False)
          --smooth-knot-spacing SMOOTH_KNOT_SPACING
                                Approximate knot spacing of the smooth-continuum spline in Angstroms. (default: 800.0)
          --uncertainty-floor UNCERTAINTY_FLOOR
                                Minimum fractional uncertainty to add in quadrature to the formal inverse variance spectrum. (default: 0.01)
          --fluxcal-uncertainty FLUXCAL_UNCERTAINTY
                                Fractional uncertainty of the flux calibration at 3600 and 9800 Angstroms, modeled as a linear tilt of the whole spectrum in the joint fit to the
                                spectrum and photometry; zero for none. If not set, use 0.05, or zero for stacked spectra and fastqso. (default: None)

        Output:
          --write-models        Write the best-fitting model spectra to a MODELS extension. (default: False)

        Debugging:
          --debug-plots         Generate a variety of debugging plots (written to $PWD). (default: False)
          --verbose             Be verbose (for debugging purposes). (default: False)

.. note::

   In addition to the `Redrock`_ catalog, ``fastspec`` requires the DESI
   coadded spectrum to be located in the same directory (with a default
   *coadd-* prefix).

.. _`fastspec example`:

Running fastspec
~~~~~~~~~~~~~~~~

To model the spectrum of a single object, provide ``fastspec`` the full path
of an input Redrock catalog, the ``targetid`` of the object of interest, and
an output filename::

  fastspec $DESI_SPECTRO_REDUX/loa/healpix/sv1/bright/71/7108/redrock-sv1-bright-7108.fits \
    --targetids 39633345008634465 --outfile ./fastspec-example.fits

.. dropdown:: Click to view the logging output.

    .. code-block:: none

        INFO:fastspecfit.py:302:fastspec: Cached stellar templates /global/cfs/cdirs/desi/public/external/templates/fastspecfit/2.0.0/ftemplates-chabrier-2.0.0.fits
        INFO:fastspecfit.py:303:fastspec: Cached emission-line table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/emlines.ecsv
        INFO:fastspecfit.py:304:fastspec: Cached photometric filters and parameters /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/legacysurvey-dr9.yaml
        INFO:fastspecfit.py:305:fastspec: Cached cosmology table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/desi_fiducial_cosmology.dat
        INFO:fastspecfit.py:306:fastspec: Cached Inoue+2014 IGM attenuation parameters.
        INFO:io.py:728:gather_metadata: specprod=loa, coadd_type=healpix, survey=sv1, program=bright, healpix=7108
        INFO:io.py:1063:read: Reading 1 spectrum from /global/cfs/cdirs/desi/spectro/redux/loa/healpix/sv1/bright/71/7108/coadd-sv1-bright-7108.fits
        INFO:fastspecfit.py:154:fastspec_one: Continuum- and emission-line fitting object 0 [targetid 39633345008634465, seed 2032329983, z=0.368743].
        INFO:continuum.py:1456:continuum_fastspec: Median spectral S/N_b=3.42 S/N_r=6.45 S/N_z=6.19
        INFO:continuum.py:1320:vdisp_by_chi2scan: Initial velocity dispersion fit failed: delta-chi2=6<25
        INFO:continuum.py:1647:continuum_fastspec: Median aperture correction 1.451 [1.175-1.839].
        INFO:continuum.py:1844:continuum_specfit: Smooth continuum correction: b=7.370% r=1.651% z=-2.640%
        INFO:continuum.py:2049:continuum_specfit: vdisp=250.00 km/s log(M/Msun)=9.36+/-0.05 tau(V)=0.00+/-0.00 Age=10.57+/-0.57 Gyr SFR=0.73+/-0.03 Msun/yr Z/Zsun=0.00
        INFO:emlines.py:1722:emline_specfit: delta(v) UV=0.0 km/s Balmer broad=0.0 km/s narrow=-0.5+/-1.1 km/s
        INFO:emlines.py:1732:emline_specfit: sigma UV=0 km/s Balmer broad=0 km/s narrow=88+/-1 km/s
        INFO:emlines.py:1763:emline_specfit: Dn(4000)=1.051 in the emission-line subtracted spectrum.
        INFO:fastspecfit.py:433:fastspec: Fitting 1 object(s) took 9.12 seconds.
        INFO:io.py:1649:write: Writing 1 object to fastspec-example.fits

|

See the :ref:`fastspec data model<fastspec datamodel>` for a full description
of the output file. Visualize the results using ``fastqa``::

  fastqa ./fastspec-example.fits --outdir ./

``fastqa`` gets the templates, line list, cosmology, and other non-default
fitting options from the header of the catalog; command-line options, if any, take
precedence.

.. dropdown:: Click to view the logging output.

    .. code-block:: none

        INFO:qa.py:1447:parse: /global/common/software/desi/users/ioannis/fastspecfit/bin/fastqa ./fastspec-example.fits --outdir ./
        INFO:io.py:1530:read_fastspecfit: Read 1 object(s) from ./fastspec-example.fits
        INFO:qa.py:1546:fastqa: Building QA for 1 objects.
        INFO:qa.py:1586:fastqa: Cached stellar templates /global/cfs/cdirs/desi/public/external/templates/fastspecfit/2.0.0/ftemplates-chabrier-2.0.0.fits
        INFO:qa.py:1587:fastqa: Cached emission-line table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/emlines.ecsv
        INFO:qa.py:1588:fastqa: Cached photometric filters and parameters /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/legacysurvey-dr9.yaml
        INFO:qa.py:1589:fastqa: Cached cosmology table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/desi_fiducial_cosmology.dat
        INFO:qa.py:1590:fastqa: Cached Inoue+2014 IGM attenuation parameters.
        INFO:io.py:728:gather_metadata: specprod=loa, coadd_type=healpix, survey=sv1, program=bright, healpix=7108
        INFO:io.py:1063:read: Reading 1 spectrum from /global/cfs/cdirs/desi/spectro/redux/loa/healpix/sv1/bright/71/7108/coadd-sv1-bright-7108.fits
        INFO:qa.py:675:qa_fastspec: https://www.legacysurvey.org/viewer/jpeg-cutout?ra=105.48977452498902&dec=56.669300058331935&width=114&height=87&layer=ls-dr9
        INFO:qa.py:1395:qa_fastspec: Writing ./fastspec-sv1-bright-7108-39633345008634465.png

|

.. figure:: _static/fastspec-sv1-bright-7108-39633345008634465.png
   :target: _static/fastspec-sv1-bright-7108-39633345008634465.png


The figure above succinctly summarizes the ``fastspec`` inputs and modeling
results:

  * *Upper-right panel*: *grz* color cutout from the *Legacy Surveys*
    centered on the DESI target. The solid and dashed yellow circles
    represent the :math:`1.5^{"}` diameter DESI fiber aperture and a
    :math:`10^{"}` reference aperture, respectively.

  * *Middle-left panel*: Three-camera observed DESI spectrophotometry
    and best-fitting model, shown as light and dark blue, green, and
    red spectra, respectively, and spanning the observed-frame
    :math:`0.36-0.98~\mu m` wavelength range. The thin, light gray
    curve around zero flux shows the *smooth continuum* correction
    which is added to the thick, dark gray best-fitting stellar
    population synthesis model (see the :ref:`algorithms <Algorithms>`
    documentation for details).

  * *Top-middle panel*: Observed and modeled broadband spectral energy
    distribution between :math:`0.1-35~\mu m` in the observed frame. The orange
    points (or arrows) show the observed *grz* (optical) and *W1-W4* (infrared)
    fluxes or :math:`2\sigma` upper limits from the *Legacy Surveys*, and the
    open square markers represent the photometry synthesized from the
    best-fitting model. Open circles were not fit, and those with a cross were
    excluded because of :ref:`flux from neighboring sources<photometry cuts
    notes>`. The blue, green, and red spectra in this panel are the
    best-fitting DESI model after multiplying by the derived aperture correction
    (shown in the bottom portion of the panel as the factor of 1.32).

  * *Lower-right panel*: Zoomed panels showing the data and best-fit model for
    all the emission lines within the observed spectral range.

.. _`fastqso example`:

Running fastqso
~~~~~~~~~~~~~~~

``fastqso`` is an experimental version of ``fastspec`` for quasars. It has the same
options, but models the continuum as a power law, iron emission, the host galaxy, the Balmer continuum,
and hot dust instead of stars, and has its own line list. It fits every object as a
quasar, so select them first, e.g., using the spectral type from Redrock::

  fastqso $DESI_SPECTRO_REDUX/loa/healpix/main/dark/366/36618/redrock-main-dark-36618.fits \
    --targetids 39627386240634010 --outfile ./fastqso-example.fits

  fastqa ./fastqso-example.fits --outdir ./

See the :ref:`fastqso data model<fastqso datamodel>` for the components of the model, the
output columns, and the known limitations. The options for the stars, such as
``--vdisp-bounds``, are ignored.

.. _`custom line list`:

Customizing the Emission Lines
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The lines to fit, and how, are set in a YAML file. To use your own, copy the default
one, edit it, and pass it to ``fastspec`` with ``--constraintsfile``::

  cp $(python -c "from importlib.resources import files; print(files('fastspecfit') / 'data/emline-constraints.yaml')") custom.yaml

The comments in the file describe all the settings. A line is only fit if it is placed
in the file, so to remove a line, delete it everywhere. Files which were written for
earlier versions can still be used.

**Limits for the broad Balmer lines.** These are in the ``test`` setting of the
``broad_balmer`` group:

.. code-block:: yaml

      test: {nsigma: 4.0, min_snr: 2.5, min_sigma: 250.0}

The broad lines are only kept if they improve the fit by at least ``nsigma``, if
either of the two reddest lines has a signal-to-noise ratio above ``min_snr``, and if
they are broader than both ``min_sigma`` (in km/s) and the narrow lines. The values
above are used if there is no ``test``. To not fit these lines at all, use
``--no-broadlinefit``.

To always fit them, add ``required: true`` to this group. You can then drop the narrow Balmer
lines if they are not needed, by adding ``optional_lines`` to the ``narrow_broad`` profile. Its
``test`` can have a ``max_sigma``, the maximum width (in km/s) of these lines.

**Narrow lines on top of broad ones.** To keep the narrow Balmer lines from fitting the peak of
a much brighter broad line, list them as ``followers`` of the ``narrow_broad`` profile. The
velocity shift and width of their kinematic group are then measured without them, and held
fixed when they are added:

.. code-block:: yaml

    followers: [halpha, hbeta, hgamma, hdelta, hepsilon, h8]

If one line of a doublet is in this list, the other one must be too. The line list of
``fastqso``, ``emline-constraints-qso.yaml``, uses all of these settings.

**Line mask.** ``max_mask_sigma``, in the ``global`` section, is the maximum width (in km/s)
used to mask the broad UV lines when fitting the continuum, so that one bad fit cannot mask
most of the spectrum.

**Additional components.** Each line is one Gaussian, but you can add any number of
components. The default file has one, for the wings of [OIII] 4959,5007 in galaxies
with outflows. For example, to also fit the wings of [SII] 6716,31, add them to the
``components`` section:

.. code-block:: yaml

  components:
    - {suffix: wing, lines: [oiii_4959, oiii_5007]}
    - {suffix: wing, lines: [sii_6716, sii_6731]}

This defines ``sii_6716_wing`` and ``sii_6731_wing``. The ratio of the two lines of a
doublet is constrained in the same way as for the doublet itself.

Next, place the new lines in a kinematic group, i.e., a set of lines with the same
velocity shift and width, by adding this to the ``kinematic_groups`` list in the
``global`` section:

.. code-block:: yaml

    - name: sii_wing
      role: narrow
      anchor: sii_6716_wing
      members:
        - sii_6731_wing
      bounds:
        sigma:  {min: 1.0,     max: 1500.0}
        vshift: {min: -1000.0, max: 1000.0}
      initial: {vshift: 0.0, sigma: 400.0}
      prior: {vshift: 300.0, sigma: 200.0}
      mask: false
      test: {nsigma: 4.0, min_snr: 2.5, min_core_snr: 2.5}
      final_pass: {free_vshift: false, free_sigma: false}

* ``initial`` sets the starting values, in km/s.
* ``mask: false`` leaves the group out of the line mask, so it does not change the
  continuum of the objects which do not need it.
* ``test`` makes the group optional. It is only tried if the signal-to-noise ratio of
  the original lines is above ``min_core_snr``, and only kept if it improves the fit by
  at least ``nsigma`` and its own signal-to-noise ratio is above ``min_snr``. You can
  also set ``min_sigma``, the minimum width. Without ``test``, the group is always fit.
* ``narrow_core: true`` (optional) makes the narrower of the two components in the test
  the original line, and the broader one the new component.
* ``tie_core: true`` (optional) keeps the original lines tied to the other lines of their
  kinematic group if the new component is needed. Otherwise, they get their own velocity
  shift and width.

The test only fits these lines, with their own velocity shift and width, so it takes
little time. The other lines are held fixed, so be careful with blended lines, such as
H-alpha and [NII]. These values are only an example, so check them on your own sample.

Use ``--no-optional-lines`` to skip all the groups which have a ``test``, including the
[OIII] wings.

See :ref:`Multiple Components<multiple components notes>` for the new output columns.
``fastqa`` and ``build_models`` get the name of the line list from the header of the
catalog, so do not change or move the file.

.. _`fastspec external photometry`:

Running fastspec with External Photometry
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By default ``fastspec`` reads broadband photometry from the *Legacy Surveys*
DR9 catalogs. To use DR11 instead (or, similarly, DR10, which only covers the
south), specify both the parameter file and the location of the catalogs::

  fastspec redrock.fits -o fastspec.fits \
    --fphotofile=/path/to/fastspecfit/data/legacysurvey-dr11.yaml \
    --fphotodir=$DESI_ROOT/external/legacysurvey/dr11

``$FPHOTO_DIR`` can be used instead of ``--fphotodir``. The parameter file is
installed with the code; its location is given by::

  python -c "from importlib.resources import files; print(files('fastspecfit') / 'data/legacysurvey-dr11.yaml')"

The DR10 and DR11 sources are the nearest ones within 1 arcsecond of each target,
because the identifiers from DESI targeting are for DR9. These releases include
*i*-band photometry, but not in the north (``PHOTSYS=N``), where ``FLUX_I`` and
``FLUX_IVAR_I`` are zero.

To use a custom photometric dataset, pass the same two arguments:

* ``--fphotodir`` — path to a FITS file containing the photometric catalog,
  with the FITS extension name (optionally) appended in square brackets
  (e.g. ``catalog.fits[PHOTINFO]``).
* ``--fphotofile`` — path to a YAML file that defines the photometric bands,
  filter curves, flux column names, and fitting strategy. See
  ``py/fastspecfit/data/legacysurvey-dr9.yaml`` for an annotated example.
  The ``fracfluxcols`` and ``max_fracflux`` entries, which exclude photometry
  :ref:`contaminated by neighboring sources<photometry cuts notes>`, are optional.

The example below fits a high-redshift galaxy observed with the *loa*
spectroscopic production against Subaru Suprime-Cam and HSC photometry.
``--input-redshifts`` overrides the Redrock redshift with a better-determined
value, and ``--constrain-age`` restricts stellar templates to ages younger than
the age of the Universe at the object's redshift::

  fastspec $DESI_SPECTRO_REDUX/loa/healpix/special/dark/272/27247/redrock-special-dark-27247.fits \
    --fphotodir=$DESI_ROOT/users/ioannis/desihiz/suprime/v20260616/desi-suprime.fits[PHOTINFO] \
    --fphotofile=$DESI_ROOT/users/ioannis/desihiz/phot/suprime-photinfo.yaml \
    --targetids=39089837499744649 --input-redshifts=3.1484 \
    --constrain-age -o ./fastspec-suprime.fits

.. dropdown:: Click to view the logging output.

    .. code-block:: none

        INFO:fastspecfit.py:327:fastspec: fsftime 1.74 sec for sc_data_init at 2026-06-23T10:35:49.708
        INFO:fastspecfit.py:340:fastspec: Cached stellar templates /dvs_ro/cfs/cdirs/desi/public/external/templates/fastspecfit/2.1.0/ftemplates-chabrier-2.1.0.fits
        INFO:fastspecfit.py:341:fastspec: Cached emission-line table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/emlines.ecsv
        INFO:fastspecfit.py:342:fastspec: Cached photometric filters and parameters /global/cfs/cdirs/desi/users/ioannis/desihiz/phot/suprime-photinfo.yaml
        INFO:fastspecfit.py:343:fastspec: Cached cosmology table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/desi_fiducial_cosmology.dat
        INFO:fastspecfit.py:344:fastspec: Cached Inoue+2014 IGM attenuation parameters.
        INFO:io.py:729:gather_metadata: specprod=loa, coadd_type=healpix, survey=special, program=dark, healpix=27247
        INFO:io.py:852:gather_metadata: Applying 1 input_redshifts.
        INFO:io.py:1468:_gather_photometry: Read 3,145 objects from /global/cfs/cdirs/desi/users/ioannis/desihiz/suprime/v20260616/desi-suprime.fits
        INFO:io.py:1072:read: Reading 1 spectrum from /dvs_ro/cfs/cdirs/desi/spectro/redux/loa/healpix/special/dark/272/27247/coadd-special-dark-27247.fits
        INFO:io.py:1180:read: fsftime 0.70 sec for read_spectra [nobj=1, nfiles=1] at 2026-06-23T10:36:46.665
        INFO:fastspecfit.py:191:fastspec_one: Continuum- and emission-line fitting object 0 [targetid 39089837499744649, seed 2032329983, z=3.148400].
        INFO:continuum.py:1728:continuum_fastspec: Median spectral S/N_b=0.52 S/N_r=0.71 S/N_z=0.70
        INFO:continuum.py:1920:continuum_fastspec: Median aperture correction 0.923 [0.895-1.047].
        INFO:continuum.py:2128:continuum_specfit: Smooth continuum correction: b=2.620% r=-5.696% z=2.798%
        INFO:continuum.py:2322:continuum_specfit: vdisp=95.45 km/s log(M/Msun)=9.94+/-0.07 tau(V)=0.00+/-0.00 Age=0.53+/-0.02 Gyr SFR=13.43+/-1.64 Msun/yr Z/Zsun=0.00
        INFO:emlines.py:1775:emline_specfit: Skipping broad-line fitting (no broad Balmer lines in the spectral range).
        INFO:emlines.py:1942:emline_specfit: delta(v) UV=258.8+/-544.4 km/s Balmer broad=0.0 km/s narrow=0.0 km/s
        INFO:emlines.py:1952:emline_specfit: sigma UV=2857+/-2098 km/s Balmer broad=0 km/s narrow=0 km/s
        INFO:fastspecfit.py:236:fastspec_one: fsftime 2.14 sec for fastspec_one [targetid=39089837499744649] at 2026-06-23T10:36:48.878
        INFO:fastspecfit.py:478:fastspec: fsftime 2.61 sec for fit_all [nobj=1,2.61s/obj/core] at 2026-06-23T10:36:49.341
        INFO:io.py:1671:write: Writing 1 object to ./fastspec-suprime.fits
        INFO:io.py:1742:write_fastspecfit: fsftime 1.73 sec for write_fastspecfit [file=fastspec-suprime.fits] at 2026-06-23T10:36:51.076

|

Generate the QA figure with::

  fastqa ./fastspec-suprime.fits \
    --redrockfiles=$DESI_SPECTRO_REDUX/loa/healpix/special/dark/272/27247/redrock-special-dark-27247.fits \
    --fphotodir=$DESI_ROOT/users/ioannis/desihiz/suprime/v20260616/desi-suprime.fits[PHOTINFO] \
    --fphotofile=$DESI_ROOT/users/ioannis/desihiz/phot/suprime-photinfo.yaml \
    --outdir ./

.. dropdown:: Click to view the logging output.

    .. code-block:: none

        INFO:io.py:1549:read_fastspecfit: Read 1 object(s) from ./fastspec-suprime.fits
        INFO:qa.py:1837:fastqa: Building QA for 1 objects.
        INFO:qa.py:1877:fastqa: Cached stellar templates /dvs_ro/cfs/cdirs/desi/public/external/templates/fastspecfit/2.1.0/ftemplates-chabrier-2.1.0.fits
        INFO:qa.py:1878:fastqa: Cached emission-line table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/emlines.ecsv
        INFO:qa.py:1879:fastqa: Cached photometric filters and parameters /global/cfs/cdirs/desi/users/ioannis/desihiz/phot/suprime-photinfo.yaml
        INFO:qa.py:1880:fastqa: Cached cosmology table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/desi_fiducial_cosmology.dat
        INFO:qa.py:1881:fastqa: Cached Inoue+2014 IGM attenuation parameters.
        INFO:io.py:729:gather_metadata: specprod=loa, coadd_type=healpix, survey=special, program=dark, healpix=27247
        INFO:io.py:852:gather_metadata: Applying 1 input_redshifts.
        INFO:io.py:1468:_gather_photometry: Read 3,145 objects from /global/cfs/cdirs/desi/users/ioannis/desihiz/suprime/v20260616/desi-suprime.fits
        INFO:io.py:1072:read: Reading 1 spectrum from /dvs_ro/cfs/cdirs/desi/spectro/redux/loa/healpix/special/dark/272/27247/coadd-special-dark-27247.fits
        INFO:io.py:1180:read: fsftime 0.28 sec for read_spectra [nobj=1, nfiles=1] at 2026-06-23T10:38:50.824
        INFO:qa.py:734:_fetch_cutout: https://www.legacysurvey.org/viewer/jpeg-cutout?ra=149.465404248889&dec=1.7936467486355945&width=176&height=135&layer=hsc-dr3
        INFO:qa.py:1686:qa_fastspec: Writing ./fastspec-special-dark-27247-39089837499744649.png

|

.. figure:: _static/fastspec-special-dark-27247-39089837499744649.png
   :target: _static/fastspec-special-dark-27247-39089837499744649.png

.. _`fastphot example`:

Running fastphot
~~~~~~~~~~~~~~~~

``fastphot`` models only the broadband photometry at the `Redrock`_ redshift,
and is significantly faster than ``fastspec``. Using the same example object::

  fastphot $DESI_SPECTRO_REDUX/loa/healpix/sv1/bright/71/7108/redrock-sv1-bright-7108.fits \
    --targetids 39633345008634465 --outfile ./fastphot-example.fits

.. dropdown:: Click to view the logging output.

    .. code-block:: none

        INFO:fastspecfit.py:302:fastspec: Cached stellar templates /global/cfs/cdirs/desi/public/external/templates/fastspecfit/2.0.0/ftemplates-chabrier-2.0.0.fits
        INFO:fastspecfit.py:303:fastspec: Cached emission-line table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/emlines.ecsv
        INFO:fastspecfit.py:304:fastspec: Cached photometric filters and parameters /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/legacysurvey-dr9.yaml
        INFO:fastspecfit.py:305:fastspec: Cached cosmology table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/desi_fiducial_cosmology.dat
        INFO:fastspecfit.py:306:fastspec: Cached Inoue+2014 IGM attenuation parameters.
        INFO:io.py:728:gather_metadata: specprod=loa, coadd_type=healpix, survey=sv1, program=bright, healpix=7108
        INFO:io.py:1063:read: Reading 1 spectrum from /global/cfs/cdirs/desi/spectro/redux/loa/healpix/sv1/bright/71/7108/coadd-sv1-bright-7108.fits
        INFO:fastspecfit.py:151:fastspec_one: Continuum fitting object 0 [targetid 39633345008634465, seed 2032329983, z=0.368743].
        INFO:continuum.py:1222:continuum_fastphot: Fitting 5 models took 0.05 seconds [rchi2_phot=4.2, ndof=7].
        INFO:continuum.py:1248:continuum_fastphot: Model Dn(4000)=1.130+/-0.017 tau(V)=0.423+/-0.133 mag vdisp=250 km/s
        INFO:continuum.py:2049:continuum_specfit: vdisp=250.00 km/s log(M/Msun)=9.32+/-0.22 tau(V)=0.42+/-0.13 Age=5.75+/-3.41 Gyr SFR=3.34+/-0.85 Msun/yr Z/Zsun=0.00
        INFO:fastspecfit.py:433:fastspec: Fitting 1 object(s) took 2.86 seconds.
        INFO:io.py:1649:write: Writing 1 object to ./fastphot-example.fits

|

And to generate the QA::

  fastqa fastphot-example.fits --outdir ./

.. dropdown:: Click to view the logging output.

    .. code-block:: none

        INFO:qa.py:1447:parse: /global/common/software/desi/users/ioannis/fastspecfit/bin/fastqa fastphot-example.fits --outdir ./
        INFO:io.py:1530:read_fastspecfit: Read 1 object(s) from fastphot-example.fits
        INFO:qa.py:1546:fastqa: Building QA for 1 objects.
        INFO:qa.py:1586:fastqa: Cached stellar templates /global/cfs/cdirs/desi/public/external/templates/fastspecfit/2.0.0/ftemplates-chabrier-2.0.0.fits
        INFO:qa.py:1587:fastqa: Cached emission-line table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/emlines.ecsv
        INFO:qa.py:1588:fastqa: Cached photometric filters and parameters /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/legacysurvey-dr9.yaml
        INFO:qa.py:1589:fastqa: Cached cosmology table /global/common/software/desi/users/ioannis/fastspecfit/py/fastspecfit/data/desi_fiducial_cosmology.dat
        INFO:qa.py:1590:fastqa: Cached Inoue+2014 IGM attenuation parameters.
        INFO:io.py:728:gather_metadata: specprod=loa, coadd_type=healpix, survey=sv1, program=bright, healpix=7108
        INFO:io.py:1063:read: Reading 1 spectrum from /global/cfs/cdirs/desi/spectro/redux/loa/healpix/sv1/bright/71/7108/coadd-sv1-bright-7108.fits
        INFO:qa.py:675:qa_fastspec: https://www.legacysurvey.org/viewer/jpeg-cutout?ra=105.48977452498902&dec=56.669300058331935&width=114&height=87&layer=ls-dr9
        INFO:qa.py:1395:qa_fastspec: Writing ./fastphot-sv1-bright-7108-39633345008634465.png

|

.. figure:: _static/fastphot-sv1-bright-7108-39633345008634465.png
   :target: _static/fastphot-sv1-bright-7108-39633345008634465.png


Refer to the :ref:`fastphot data model<fastphot datamodel>` for a full
description of the output file.

.. note::

   The orange points (or arrows) show the observed *grz* (optical) and
   *W1-W4* (infrared) fluxes or :math:`2\sigma` upper limits from the
   *Legacy Surveys*, and the open square markers represent the photometry
   synthesized from the best-fitting model. Open circles were not fit, and
   those with a cross were excluded because of :ref:`flux from neighboring
   sources<photometry cuts notes>`.

Plotting the Best-Fit Model
~~~~~~~~~~~~~~~~~~~~~~~~~~~

The best-fitting model spectra can be built from the catalog, making it
straightforward to generate custom figures (see :ref:`Model Spectra<model
spectra>`):

.. code-block:: python

  import os
  import matplotlib.pyplot as plt

  from desiutil.dust import dust_transmission
  from desispec.io import read_spectra
  from desispec.coaddition import coadd_cameras

  from fastspecfit.io import read_fastspecfit
  from fastspecfit.models import build_models

  specfile = os.path.expandvars('$DESI_SPECTRO_REDUX/loa/healpix/sv1/bright/71/7108/coadd-sv1-bright-7108.fits')
  fastfile = 'fastspec-example.fits'

  cat = read_fastspecfit(fastfile)
  spec = read_spectra(specfile).select(targets=cat.meta['TARGETID'])
  models = build_models(cat, coadd=spec) # at the DESI resolution

  coadd_spec = coadd_cameras(spec)
  bands = coadd_spec.bands[0]

  mw_transmission_spec = dust_transmission(coadd_spec.wave[bands], cat.meta['EBV'])

  fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True)
  ax1.plot(coadd_spec.wave[bands], coadd_spec.flux[bands].flatten() / mw_transmission_spec,
           color='gray', alpha=0.7, label='Data')
  ax1.plot(models.wave, models.continuum, label='Stellar Continuum Model', ls='-', color='blue')
  ax1.plot(models.wave, models.smooth, label='Smooth Continuum Correction', ls='--', color='k')
  ax1.set_ylim(-2.5, 7.5)
  ax1.legend(fontsize=8, loc='upper right')

  ax2.plot(coadd_spec.wave[bands], coadd_spec.flux[bands].flatten() / mw_transmission_spec,
           color='gray', alpha=0.7, label='Data')
  ax2.plot(models.wave, models.total, label='Final Model', ls='-', color='red')
  ax2.legend(fontsize=8, loc='upper left')
  ax2.set_xlabel(r'Observed-frame Wavelength ($\AA$)')

  fig.subplots_adjust(hspace=0.05, top=0.95, right=0.95)
  fig.text(0.05, 0.5, r'Flux Density ($10^{-17}~{\rm erg}~{\rm s}^{-1}~{\rm cm}^{-2}~\AA^{-1}$)',
            ha='center', va='center', rotation='vertical')

  fig.savefig('fastspec-example.png')

.. image:: _static/fastspec-example.png

.. note::

   All quantities and models are measured from Galactic-extinction-corrected
   spectra, so the observed data must be dereddened before plotting, as shown
   above.

.. _`stackfit example`:

Generating and Fitting Stacked Spectra
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``stackfit`` models one or more stacked spectra using the same algorithms as
``fastspec`` but without broadband photometry. The input spectra can be generated
using the ``fastspecfit.stacking`` module or any other code which writes the
:ref:`file format<stackfit input>` described below.

The following example stacks five luminous red galaxies (LRGs) at
:math:`z\approx0.4` from the *loa* spectroscopic production:

.. code-block:: python

  import numpy as np
  from astropy.table import Table
  from desispec.io.spectra import read_spectra_parallel
  from fastspecfit.stacking import prepare_spectra, stack_spectra, write_stacks

  targets = Table({
      'TARGETID': [39627763635720044, 39627829507262695, 39627921001810574,
                   39633290050669693, 39627775727900698],
      'SURVEY': ['sv3'] * 5,
      'PROGRAM': ['dark'] * 5,
      'HEALPIX': [26275, 27247, 26091, 11425, 26276],
      'Z': [0.4052904, 0.4115871, 0.4462854, 0.4474019, 0.4263607],
  })

  spectra = read_spectra_parallel(targets, specprod='loa', nproc=1)

  # correct for Galactic extinction and shift to the rest frame
  prepared = prepare_spectra(spectra, targets['Z'].value)

  # normalize at 4500 Angstrom and stack
  stack = stack_spectra(prepared, normwave=(4475., 4525.))

  stackinfo = Table({'STACKID': [0], 'Z': [0.], 'NOBJ': [stack['nobj']]})
  write_stacks('stack-example.fits', [stack], stackinfo)

By default, ``stack_spectra`` computes the inverse-variance weighted mean on a
grid of 0.8 Angstrom pixels and propagates the individual resolution matrices
into the resolution matrix of the stack. Some of the optional arguments are:

* ``weighting='uniform'`` — weight every object equally.
* ``weights`` — relative weight of each object.
* ``nboot`` — number of bootstrap samples used to estimate the uncertainties,
  which then include the object-to-object scatter.

To model the stacked spectrum, provide ``stackfit`` the name of the input file
and an output filename::

  stackfit ./stack-example.fits --outfile ./stackfit-example.fits

.. dropdown:: Click to view the logging output.

    .. code-block:: none

        INFO:fastspecfit.py:144:parse: fastspec stack-example.fits --outfile ./stackfit-example.fits
        INFO:fastspecfit.py:381:fastspec: fsftime 0.46 sec for sc_data_init at 2026-12-12T17:17:12.897
        INFO:fastspecfit.py:394:fastspec: Cached stellar templates /path/to/templates/2.2.0/ftemplates-chabrier-2.2.0.fits
        INFO:fastspecfit.py:395:fastspec: Cached emission-line table /path/to/fastspecfit/py/fastspecfit/data/emlines.ecsv
        INFO:fastspecfit.py:396:fastspec: Cached photometric filters and parameters /path/to/fastspecfit/py/fastspecfit/data/stacked-phot.yaml
        INFO:fastspecfit.py:397:fastspec: Cached cosmology TabulatedDESI(file=/path/to/fastspecfit/py/fastspecfit/data/desi_fiducial_cosmology.dat)
        INFO:fastspecfit.py:398:fastspec: Cached Inoue+2014 IGM attenuation parameters.
        INFO:io.py:1297:read_stacked: specprod=stacked, coadd_type=stacked, survey=stacked, program=stacked, healpix=0
        INFO:io.py:1352:read_stacked: Reading 1 spectrum from stack-example.fits
        WARNING:io.py:1361:read_stacked: 1/1 input redshifts are zero or negative; setting to 1e-8!
        INFO:fastspecfit.py:242:fastspec_one: Continuum- and emission-line fitting object 0 [stackid 0, seed 2032329983, z=0.000000].
        INFO:continuum.py:1919:continuum_fastspec: Median spectral S/N_brz=15.99
        INFO:continuum.py:1782:vdisp_by_chi2scan: Initial velocity dispersion fit succeeded: delta-chi2=984>25, vdisp_init=230 km/s
        INFO:continuum.py:2099:continuum_fastspec: Skipping aperture correction since no bands were fit.
        INFO:continuum.py:2390:continuum_specfit: Smooth continuum (delta-chi2, ndof, rms): brz=(327.8, 8, 1.454%)
        INFO:continuum.py:2589:continuum_specfit: vdisp=232.53+/-9.38 km/s log(M/Msun)=11.61+/-0.02 tau(V)=0.00+/-0.01 Age=7.93+/-0.58 Gyr SFR=0.00+/-0.00 Msun/yr Z/Zsun=0.00
        INFO:emlines.py:2050:emline_specfit: delta(v) UV=-0.0 km/s Balmer broad=-0.0 km/s narrow=-19.6+/-18.6 km/s
        INFO:emlines.py:2060:emline_specfit: sigma UV=0 km/s Balmer broad=0 km/s narrow=112+/-15 km/s
        INFO:emlines.py:2094:emline_specfit: Dn(4000)=1.731 in the emission-line subtracted spectrum.
        INFO:fastspecfit.py:290:fastspec_one: fsftime 8.34 sec for fastspec_one [stackid=0] at 2026-12-12T17:17:21.313
        INFO:fastspecfit.py:534:fastspec: fsftime 8.42 sec for fit_all [nobj=1,8.42s/obj/core] at 2026-12-12T17:17:21.391
        INFO:io.py:1832:write: Writing 1 object to ./stackfit-example.fits
        INFO:io.py:1911:write_fastspecfit: fsftime 0.51 sec for write_fastspecfit [file=stackfit-example.fits] at 2026-12-12T17:17:22.142

|

The output file has the same :ref:`data model<fastspec datamodel>` as
``fastspec``, except that objects are identified by ``STACKID`` instead of
``TARGETID``. Generate the QA figure with::

  fastqa ./stackfit-example.fits --redrockfiles ./stack-example.fits --outdir ./

.. dropdown:: Click to view the logging output.

    .. code-block:: none

        INFO:qa.py:2014:parse: /path/to/fastspecfit/bin/fastqa ./stackfit-example.fits --redrockfiles ./stack-example.fits --outdir ./ --overwrite
        INFO:io.py:1672:read_fastspecfit: Read 1 object(s) from ./stackfit-example.fits
        INFO:qa.py:2114:fastqa: Building QA for 1 objects.
        INFO:qa.py:2177:fastqa: Cached stellar templates /path/to/templates/2.2.0/ftemplates-chabrier-2.2.0.fits
        INFO:qa.py:2178:fastqa: Cached emission-line table /path/to/fastspecfit/py/fastspecfit/data/emlines.ecsv
        INFO:qa.py:2179:fastqa: Cached photometric filters and parameters /path/to/fastspecfit/py/fastspecfit/data/stacked-phot.yaml
        INFO:qa.py:2180:fastqa: Cached cosmology TabulatedDESI(file=/path/to/fastspecfit/py/fastspecfit/data/desi_fiducial_cosmology.dat)
        INFO:qa.py:2181:fastqa: Cached Inoue+2014 IGM attenuation parameters.
        INFO:io.py:1297:read_stacked: specprod=stacked, coadd_type=stacked, survey=stacked, program=stacked, healpix=0
        INFO:io.py:1352:read_stacked: Reading 1 spectrum from ./stack-example.fits
        WARNING:io.py:1361:read_stacked: 1/1 input redshifts are zero or negative; setting to 1e-8!
        INFO:qa.py:1942:qa_fastspec: Writing ./fastspec-stacked-0.png

|

.. figure:: _static/fastspec-stacked-0.png
   :target: _static/fastspec-stacked-0.png


The large panel shows the stacked spectrum (light purple) and best-fitting model
(dark purple), and the smaller panels show the data and best-fit model for the
emission lines within the spectral range.

.. note::

   Quantities which depend on the absolute flux or luminosity distance, like the
   stellar mass, star-formation rate, and absolute magnitudes, are not meaningful
   for stacks which have been normalized or shifted to the rest frame.

.. _`stackfit input`:

Input File Format
^^^^^^^^^^^^^^^^^

The input file must contain the following extensions, where *nstack* is the
number of stacked spectra, *npix* is the number of pixels, and *ndiag* is the
number of diagonals of the resolution matrix:

* ``FLUX`` — flux density, with dimensions [*nstack*, *npix*], corrected for
  Galactic extinction.
* ``IVAR`` — inverse variance, with dimensions [*nstack*, *npix*].
* ``RES`` — resolution matrix, with dimensions [*nstack*, *ndiag*, *npix*], in the
  same format as the DESI coadded spectra. At least 11 diagonals are required.
* ``WAVE`` — wavelength in Angstroms, with dimensions [*npix*], common to all the
  spectra. We recommend 0.8 Angstrom pixels, which is the pixel size assumed
  when fitting the emission lines.
* ``STACKINFO`` — binary table with one row per stack and, at minimum, a unique
  ``STACKID`` and the redshift of the stack, ``Z``.

.. note::

   Pixels with no information should have zero flux and inverse variance;
   ``stackfit`` will not fit spectra with non-finite values. In addition, the
   emission-line widths are only corrected for the instrumental resolution
   represented by ``RES``.

.. _fitting_at_scale:

Fitting at Scale
----------------

.. _target_selection:

Target Selection
~~~~~~~~~~~~~~~~

The ``--targetids``, ``--ntargets``, ``--firsttarget``, and ``--mp`` flags
control which objects are fit and how many cores are used. ``--targetids``
accepts a comma-separated list::

  fastspec $DESI_SPECTRO_REDUX/iron/healpix/sv1/bright/71/7108/redrock-sv1-bright-7108.fits \
    --targetids 39633345008634465,39633334917139798,39633348330522913 \
    --outfile fastspec-example2.fits

To fit a contiguous subset, use ``--ntargets`` and optionally ``--firsttarget``::

  fastspec $DESI_SPECTRO_REDUX/iron/healpix/sv1/bright/71/7108/redrock-sv1-bright-7108.fits \
    --firsttarget 50 --ntargets 20 --outfile fastspec-example3.fits

When fitting more than one object, enable multiprocessing with ``--mp``::

  fastspec $DESI_SPECTRO_REDUX/iron/healpix/sv1/bright/71/7108/redrock-sv1-bright-7108.fits \
    --firsttarget 50 --ntargets 20 --mp 20 --outfile fastspec-example4.fits

.. _`production`:

Production Runs with mpi-fastspecfit
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For large-scale runs across many healpixels or tiles, use the higher-level
``mpi-fastspecfit`` script, which understands the DESI data organization and
can distribute work across MPI ranks. One must always specify the
spectroscopic production with ``--specprod``.

Use ``--plan`` or ``--dry-run`` to inspect the work before committing::

  mpi-fastspecfit --specprod iron --survey sv1 --program bright \
    --healpix 7108 --outdir-data . --plan

  INFO:mpi.py:223:_findfiles: Building file list for survey=sv1 and program=bright
  INFO:mpi.py:309:plan: Found 1/1 redrockfiles (left) to do.

  mpi-fastspecfit --specprod iron --survey sv1 --program bright \
    --healpix 7108 --outdir-data . --dry-run

  INFO:mpi.py:223:_findfiles: Building file list for survey=sv1 and program=bright
  INFO:mpi.py:309:plan: Found 1/1 redrockfiles (left) to do.
  INFO:mpi-fastspecfit:46:run_fastspecfit: Planning took 0.01 sec
  INFO:mpi-fastspecfit:96:run_fastspecfit: Rank 0, ntargets=264: fastspec /global/cfs/cdirs/desi/spectro/redux/iron/healpix/sv1/bright/71/7108/redrock-sv1-bright-7108.fits -o ./iron/healpix/sv1/bright/71/7108/fastspec-sv1-bright-7108.fits --mp 128

To run on a single interactive Perlmutter node::

  salloc -N 1 -C cpu -A desi -t 00:10:00 --qos interactive -L cfs
  source /global/cfs/cdirs/desi/software/desi_environment.sh main
  module load fastspecfit/main
  time mpi-fastspecfit --specprod iron --survey sv1 --program bright \
    --healpix 7108 --mp 128 --outdir-data .
  ls -l ./iron/healpix/sv1/bright/71/7108

  INFO:mpi.py:223:_findfiles: Building file list for survey=sv1 and program=bright
  INFO:mpi.py:309:plan: Found 1/1 redrockfiles (left) to do.
  INFO:mpi-fastspecfit:46:run_fastspecfit: Planning took 0.16 sec
  INFO:mpi-fastspecfit:96:run_fastspecfit: Rank 0, ntargets=264: fastspec /global/cfs/cdirs/desi/spectro/redux/iron/healpix/sv1/bright/71/7108/redrock-sv1-bright-7108.fits -o ./iron/healpix/sv1/bright/71/7108/fastspec-sv1-bright-7108.fits --mp 128
  INFO:mpi-fastspecfit:119:run_fastspecfit:   rank 0 done in 113.58 sec
  INFO:mpi-fastspecfit:140:run_fastspecfit: All done at Sun Aug  7 06:17:02 2022

  real	1m55.770s
  user	14m38.856s
  sys	1m16.424s

  total 12092
  -rw-rw-r-- 1 ioannis ioannis 12007670 Aug  7 06:17 fastspec-sv1-bright-7108.fits
  -rw-rw-r-- 1 ioannis ioannis   370424 Aug  7 06:17 fastspec-sv1-bright-7108.log

Omitting ``--survey``, ``--program``, or ``--healpix`` causes the code to
iterate over all available values. For example, to plan a full SV3 run::

  mpi-fastspecfit --specprod iron --survey sv3 --outdir-data . --plan
  INFO:mpi.py:223:_findfiles: Building file list for survey=sv3 and program=bright
  INFO:mpi.py:223:_findfiles: Building file list for survey=sv3 and program=dark
  INFO:mpi.py:223:_findfiles: Building file list for survey=sv3 and program=other
  INFO:mpi.py:223:_findfiles: Building file list for survey=sv3 and program=backup
  INFO:mpi.py:309:plan: Found 1023/1023 redrockfiles (left) to do.
  INFO:mpi.py:326:plan: Skipping 70 files with no targets.

To fit broadband photometry instead of spectroscopy, add ``--mode fastphot`` (or
its alias, ``--fastphot``)::

  mpi-fastspecfit --specprod iron --survey sv3 --outdir-data . --plan --mode fastphot
  INFO:mpi.py:223:_findfiles: Building file list for survey=sv3 and program=bright
  INFO:mpi.py:223:_findfiles: Building file list for survey=sv3 and program=dark
  INFO:mpi.py:223:_findfiles: Building file list for survey=sv3 and program=other
  INFO:mpi.py:223:_findfiles: Building file list for survey=sv3 and program=backup
  INFO:mpi.py:309:plan: Found 1023/1023 redrockfiles (left) to do.
  INFO:mpi.py:326:plan: Skipping 70 files with no targets.

``mpi-fastspecfit`` also supports tile-based coadds via ``--coadd-type``::

  mpi-fastspecfit --specprod iron --coadd-type cumulative --tile 80613 --outdir-data . --plan
  INFO:mpi.py:309:plan: Found 10/10 redrockfiles (left) to do.

  mpi-fastspecfit --specprod iron --coadd-type pernight --tile 80613 --outdir-data . --plan
  INFO:mpi.py:309:plan: Found 57/57 redrockfiles (left) to do.

  mpi-fastspecfit --specprod iron --coadd-type perexp --tile 80613 --outdir-data . --plan
  INFO:mpi.py:309:plan: Found 283/283 redrockfiles (left) to do.

All the options which affect the fitting results (e.g., ``--nmonte``,
``--uncertainty-floor``, or ``--no-broadlinefit``) are the same as for
``fastspec`` and ``fastphot``.

To fit a list of targets, use ``--samplefile`` with a FITS table with ``SURVEY``,
``PROGRAM``, ``HEALPIX`` (or ``UNIQPIX``), and ``TARGETID`` columns::

  mpi-fastspecfit --specprod iron --samplefile sample.fits --outdir-data . --mp 16

With ``--input-redshifts`` or ``--input-seeds``, the redshifts or random seeds are read from
its ``Z`` or ``SEED`` column. For example, to reproduce the results of some of the objects in
a catalog, use the values of ``Z`` and ``SEED`` in its ``METADATA`` and ``SPECPHOT`` tables.
The sample can have more than one survey and program.

Use ``--mode fastqso`` to fit quasars with :ref:`fastqso<fastqso example>`. It fits all the
targets, so use ``--samplefile`` with a list of quasars.

Slurm Batch Jobs
~~~~~~~~~~~~~~~~

.. note::

   A Slurm batch job template for multi-node production runs will be added here.

Merging Output Catalogs
~~~~~~~~~~~~~~~~~~~~~~~

After fitting, use ``--merge`` to combine the output files into merged catalogs,
which are written to ``OUTDIR_DATA/SPECPROD/catalogs`` unless ``--mergedir`` is
specified. The merge does not use MPI; instead, use ``--mp`` to set the number of
processes which read the files::

  mpi-fastspecfit --specprod iron --outdir-data . --merge --nompi --mp 32

This writes the ``sv``, ``special``, ``main-bright``, ``main-dark``, and
``main-backup`` catalogs in HDF5 format (see :ref:`Merged HDF5
Catalogs<reading merged catalogs>`). Existing catalogs are skipped unless
``--overwrite`` is used. To merge only some of them, use ``--survey`` and
``--program``::

  mpi-fastspecfit --specprod iron --outdir-data . --merge --nompi --mp 32 \
    --survey main --program dark

The ``sv`` catalog is only written if all its surveys (``cmx``, ``sv1``, ``sv2``,
and ``sv3``) and all the programs are requested, and ``special`` if all the
programs are requested; otherwise, there is one catalog for each survey and
program, e.g., ``sv3-dark``.

Other options:

* ``--mode fastphot`` merges the ``fastphot`` files (and similarly for ``fastqso``).
* ``--samplefile`` merges the files of a sample, and ``--merge-suffix`` sets the
  name of the catalog. If it has more than one survey, then the targeting columns which a
  survey does not have (e.g., ``SV1_DESI_TARGET`` in ``main``) are zero.
* ``--merge-format fits`` writes one FITS catalog for each survey and program.
  This requires enough memory for the whole catalog, so ``main-bright`` and
  ``main-dark`` are divided by healpixel using ``--merge-nside`` (1 by default, or
  0 to not divide them).

All the files in a catalog must have been fit using the same
``--smooth-knot-spacing``, because it determines the number of values in the
``SMOOTHKNOTS_{B,R,Z}`` and ``SMOOTHCOEFF_{B,R,Z}`` columns.

To check the catalogs and per-healpix files, and to print a summary, use::

  validate-fast-vac --vacdir ./iron
  vac-statistics --specprod iron --vacdir ./iron

To check the measurements themselves, or to compare them with another version, see
:ref:`validation`.

.. _`Redrock`: https://github.com/desihub/redrock
.. _`tutorial-fastspecfit.ipynb`: https://github.com/desihub/fastspecfit/blob/main/doc/nb/tutorial-fastspecfit.ipynb
