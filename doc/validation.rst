.. _validation:

====================
Validating a Version
====================

Before we use a new version of ``FastSpecFit`` for a value-added catalog, we fit
the same set of objects as in an earlier version and ask three questions:

1. **Did it run?** Every file should be fit without errors, and quickly enough.
2. **Are the measurements sensible?** There should be few impossible values or
   uncertainties, and the parameters should not pile up at the limits of the fit.
3. **What changed?** Every significant difference from the previous version should
   have an explanation.

This page explains how to answer them. It is mostly for developers and assumes
that you are working at `NERSC`_, but the two scripts which check and compare
catalogs, ``check-fast-catalog`` and ``compare-fast-vacs``, can be used with any
``FastSpecFit`` catalogs, anywhere.

The Validation Sample
---------------------

The sample has approximately 173,000 targets from DR2 (Loa), in 134 files. It is
made of whole healpix pixels, so the results can be compared directly with the
published catalogs.

.. list-table::
   :header-rows: 1
   :widths: 12 48 20 20

   * - Subset
     - What it is for
     - Pixels
     - Targets
   * - ``sv3``
     - Every type of target. The same pixels are fit in both SV3 and the main
       survey, so many objects were observed twice.
     - 15
     - 99,612
   * - ``main``
     - A representative piece of the main survey, spanning the full range of
       declination, Galactic extinction, and number of tiles.
     - 27
     - 57,425
   * - ``sv1``
     - The SV1 dark-time pixels with the most targets, including many quasars.
     - 20
     - 16,168

The pixels are listed in ``etc/validation-sample-loa.ecsv``. You should not need
to change this file, since its purpose is to be the same for every version. To
define a sample for another production, use::

  build-mini-specprod --specprod loa --select validation-sample-loa.ecsv

Loa does not have any of the ``bright1b`` and ``dark1b`` tiles, so there is a
second, smaller sample of approximately 22,000 targets from Nevis, in
``etc/validation-sample-nevis.ecsv``. It has six ``dark`` and six ``bright`` pixels
which are in two or more 1b tiles, spanning the range of declination and Galactic
extinction, and one pixel near M31, whose targets do not have Legacy Surveys
photometry. Olympus has the same tiles, so the same pixels can be used.

Step 1: Fit the Sample
----------------------

First, update the versions of the DESI software in ``etc/fastspecfit-env.sh``, if
necessary, and **commit your changes**. Then, from a login node, run::

  etc/fastspecfit-validation.sh

This makes a new directory, named after the latest commit, in
``$PSCRATCH/fastspecfit/validation``. It has its own clone of the code, so you can
keep working in your checkout while the jobs are running.

Go to that directory (the script prints its name) and start with a quick test,
which fits up to four targets from every file::

  NTARGETS=4 sbatch --qos=debug --time=00:30:00 fastspecfit-validation.slurm

If the last line of the log file begins with ``SUCCESS``, fit the full sample and,
optionally, refit the ``main`` subset using DR11 instead of DR9 photometry::

  sbatch fastspecfit-validation.slurm
  sbatch fastspecfit-validation.slurm dr11

To fit the sample of 1b tiles, specify the photometry and, optionally, the fitting
mode::

  sbatch fastspecfit-validation-nevis.slurm dr9
  sbatch fastspecfit-validation-nevis.slurm dr11
  sbatch fastspecfit-validation-nevis.slurm dr11 fastqso

The results are written to ``data-dr9`` and ``data-dr11`` (and the test to
``data-dr9-test``). If a job runs out of time, just submit it again; it only fits
the files which are missing.

.. note::

   The job scripts have the account and email address of the lead developer. Change
   the ``#SBATCH`` lines at the top before using them yourself.

Step 2: Did It Run?
-------------------

The last line of the log file should begin with ``SUCCESS``. For the timing, and a
list of any warnings and errors, use::

  parse-fast-logs data-dr9/loa/healpix --joblogs fastspec-validation-JOBID.log \
    --outfile performance-dr9.txt

Step 3: Are the Measurements Sensible?
--------------------------------------

``check-fast-catalog`` looks at one version by itself::

  check-fast-catalog data-dr9/loa/catalogs/*.h5

Since some problems only affect one type of object, it is also worth looking at,
for example, just the quasars::

  check-fast-catalog data-dr9/loa/catalogs/*-dark.h5 --spectype QSO

The first table has one row per emission line:

* ``NDET`` is the number of detections (a signal-to-noise ratio above 5).
* ``NTROUGH`` is the number of significantly *negative* lines (below -3). Line
  fluxes can be negative because of noise, but random noise this large is rare (about
  one in 700). Many troughs mean that the line is really absorption, or that the
  continuum model is wrong there.
* ``VSHIFT``, ``SIGMIN``, and ``SIGMAX`` are the percentages of the detections
  whose velocity shift or line width is at a limit of the fit. If this is more than
  a few percent, the model is probably fitting something other than the line.

A line which is rarely detected, often negative, or often at a limit may not be
worth fitting. The lines and limits are set in the constraints file,
``py/fastspecfit/data/emline-constraints.yaml``.

The second table counts the suspicious values in every column: infinities, values
which are too large, and uncertainties which are too small to be true. A handful of
these is normal, but hundreds in one column are not. The thresholds are at the top
of :mod:`fastspecfit.validation`.

Step 4: What Changed?
---------------------

``compare-fast-vacs`` compares two versions, the new one first::

  compare-fast-vacs data-dr9/loa \
    /dvs_ro/cfs/cdirs/desi/vac/dr2/fastspecfit/loa/v2.0 \
    --label-new main --label-ref v2.0 --outprefix main-v2.0 --mp 8

Here, we specified two directories, so it compares all the files which are in both
of them. You can also specify two catalogs. Either way, measurements from before
version 4.0.0 are first converted to the current definitions (e.g., of the
velocity shift), so that only real differences remain.

To compare two directories, they must have ``healpix`` coadds. For the sample from
Nevis, compare the merged catalogs, e.g., of DR11 and DR9 photometry::

  compare-fast-vacs data-dr11/nevis/catalogs/fastspec-nevis-main-dark.h5 \
    data-dr9/nevis/catalogs/fastspec-nevis-main-dark.h5 \
    --label-new DR11 --label-ref DR9 --outprefix nevis-dark-dr11-dr9

It writes four files:

``main-v2.0-quantities.ecsv``
    How much each quantity changed. ``DELTA`` is the median difference, which is a
    fraction if ``FRAC`` is true, and ``PULL`` is the same thing in units of the
    uncertainty.
``main-v2.0-detections.ecsv``
    How many emission lines were gained and lost.
``main-v2.0-outliers.ecsv``
    The objects which changed the most.
``main-v2.0.pdf``
    Figures of the new vs. the old values, with one page per emission line.

The tables have separate rows for the BGS, LRG, ELG, and QSO targets, since a change
in one of them can be hidden in the full sample.

**How to read the pulls.** Both versions fit the *same* spectra, so they have the
same noise. The differences should therefore be much smaller than the uncertainties,
and not comparable to them. A median ``PULL`` of more than a few tenths, or a
scatter close to one, is a real change.

**How to read the lost lines.** Losing lines is not necessarily bad, since they
may not have been real. The ``NLOST_BOX`` column helps to tell the difference: it is
the number of lost lines which are still detected in ``BOXFLUX``, which simply adds
up the flux near the line. If this is close to ``NLOST``, the new version is
probably missing real lines. The exception is a line with a close neighbor (e.g.,
[NII] next to H-alpha), because ``BOXFLUX`` includes both.

Step 5: Look at Some Spectra
----------------------------

Statistics show that something changed, but usually not why. Choose a few of the
objects in the outliers table and make a figure of each one, first with the new
version and then with the old one::

  fastqa data-dr9/loa/healpix/SURVEY/PROGRAM/GROUP/HEALPIX/fastspec-SURVEY-PROGRAM-HEALPIX.fits.gz \
    --targetids TARGETID --outdir qa-new

where ``GROUP`` is ``HEALPIX`` divided by 100, rounded down.

If the new version is better, describe the change in the :ref:`change log
<changes>`. If it is not, `open a ticket`_ with the target IDs.

.. _`NERSC`: https://nersc.gov
.. _`open a ticket`: https://github.com/desihub/fastspecfit/issues
