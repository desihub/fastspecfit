.. _iron fastphot vac:

Iron fastphot VAC (DR1)
=======================

.. contents:: Contents
    :depth: 3

Overview
--------

This page describes the ``Iron`` fastphot value-added catalog, which contains
photometry-only continuum fitting results and was publicly released as part of
`DESI Data Release 1 (DESI/DR1)`_. For the companion full spectrophotometric
catalog, see the :ref:`Iron fastspec VAC<iron fastspec vac>`.

Please refer to the :ref:`acknowledgments` section for the conditions for using
this VAC.

.. note::

   We only document the *latest* version of this VAC here; please see below for
   information regarding :ref:`previous versions<previous versions - iron fastphot>`.

Data Content & Access
---------------------

Data from the ``Iron`` fastphot VAC can be accessed at any of the following links:

============================ ================================================================================
Data url                     https://data.desi.lbl.gov/public/dr1/vac/dr1/fastphot/iron/v2.0
`NERSC`_ (for collaborators) ``/global/cfs/cdirs/desi/public/dr1/vac/dr1/fastphot/iron/v2.0``
Documentation                `v3.6.1 data model <https://fastspecfit.readthedocs.io/en/3.6.1/fastphot.html>`_
============================ ================================================================================

For more information regarding the content and organization of the VAC, please
click on the following links:

* :ref:`Healpix Catalogs<healpix catalogs>`
* :ref:`Merged Catalogs<merged catalogs>`
* :ref:`Sample Selection<sample selection>`
* :ref:`Updated QSO Redshifts<qso redshifts iron fastphot>`

.. _`qso redshifts iron fastphot`:

Updated QSO Redshifts
---------------------

The QSO redshift corrections applied to this VAC are identical to those used in
the :ref:`Iron fastspec VAC<iron fastspec vac>`; refer to that page for the
algorithm description and per-catalog correction counts.

Summary Statistics
------------------

The following tables summarize the size and number of targets in each merged
catalog, organized by survey and program.

.. rst-class:: columns

============================ ========= =================
File Name                    File Size Number of Targets
============================ ========= =================
fastphot-iron-cmx-other.fits 2.3 MB    2,762
============================ ========= =================

============================= ========= =================
File Name                     File Size Number of Targets
============================= ========= =================
fastphot-iron-sv1-backup.fits 3.0 MB    3,331
fastphot-iron-sv1-bright.fits 106 MB    126,650
fastphot-iron-sv1-dark.fits   196 MB    233,202
fastphot-iron-sv1-other.fits  29 MB     34,112
Total (sv1)                   334 MB    397,295
============================= ========= =================

============================= ========= =================
File Name                     File Size Number of Targets
============================= ========= =================
fastphot-iron-sv2-backup.fits 132 KB    105
fastphot-iron-sv2-bright.fits 39 MB     46,486
fastphot-iron-sv2-dark.fits   44 MB     52,690
Total (sv2)                   84 MB     99,281
============================= ========= =================

============================= ========= =================
File Name                     File Size Number of Targets
============================= ========= =================
fastphot-iron-sv3-backup.fits 1.3 MB    1,524
fastphot-iron-sv3-bright.fits 229 MB    265,293
fastphot-iron-sv3-dark.fits   511 MB    592,191
Total (sv3)                   741 MB    859,008
============================= ========= =================

================================= ========= =================
File Name                         File Size Number of Targets
================================= ========= =================
fastphot-iron-special-backup.fits 458 KB    552
fastphot-iron-special-bright.fits 32 MB     43,261
fastphot-iron-special-dark.fits   11 MB     14,954
fastphot-iron-special-other.fits  33 MB     42,064
Total (special)                   77 MB     100,831
================================= ========= =================

========================================== ========= =================
File Name                                  File Size Number of Targets
========================================== ========= =================
fastphot-iron-main-backup.fits             11 MB     15,163
fastphot-iron-main-bright-nside1-hp00.fits 77 MB     101,838
fastphot-iron-main-bright-nside1-hp01.fits 766 MB    1,017,041
fastphot-iron-main-bright-nside1-hp02.fits 1024 MB   1,358,627
fastphot-iron-main-bright-nside1-hp03.fits 304 MB    403,581
fastphot-iron-main-bright-nside1-hp04.fits 740 MB    981,600
fastphot-iron-main-bright-nside1-hp05.fits 227 MB    301,057
fastphot-iron-main-bright-nside1-hp06.fits 1015 MB   1,347,464
fastphot-iron-main-bright-nside1-hp07.fits 508 MB    673,711
fastphot-iron-main-bright-nside1-hp08.fits 62 MB     81,734
fastphot-iron-main-bright-nside1-hp09.fits 50 MB     66,856
fastphot-iron-main-bright-nside1-hp10.fits 34 MB     45,570
fastphot-iron-main-bright-nside1-hp11.fits 50 MB     66,848
fastphot-iron-main-dark-nside1-hp00.fits   269 MB    352,447
fastphot-iron-main-dark-nside1-hp01.fits   853 MB    1,118,746
fastphot-iron-main-dark-nside1-hp02.fits   1.3 GB    1,699,122
fastphot-iron-main-dark-nside1-hp03.fits   164 MB    214,658
fastphot-iron-main-dark-nside1-hp04.fits   1.3 GB    1,739,317
fastphot-iron-main-dark-nside1-hp05.fits   441 MB    579,026
fastphot-iron-main-dark-nside1-hp06.fits   2.1 GB    2,851,879
fastphot-iron-main-dark-nside1-hp07.fits   787 MB    1,032,151
fastphot-iron-main-dark-nside1-hp08.fits   165 MB    216,757
fastphot-iron-main-dark-nside1-hp09.fits   119 MB    156,454
fastphot-iron-main-dark-nside1-hp10.fits   57 MB     74,463
fastphot-iron-main-dark-nside1-hp11.fits   31 MB     40,609
Total (main)                               12 GB     16,536,719
========================================== ========= =================

Code & Template Versions
------------------------

The following tables document the code versions and environment variables used
to produce this VAC. For details regarding the revision history of
``FastSpecFit``, please see the `change log`_.

.. rst-class:: columns

================ ==========
Software Package Version(s)
================ ==========
python           3.13.12
numpy            2.3.5
scipy            1.16.3
astropy          7.2.0
yaml             6.0.3
matplotlib       3.10.8
fitsio           1.3.0
mpi4py           4.1.1
healpy           1.19.0
desiutil         3.6.1
desispec         0.71.0
desitarget       4.5.0
speclite         1.0.0
fastspecfit      3.6.1
================ ==========

.. rst-class:: columns

==================== ============================================================
Environment Variable Value
==================== ============================================================
DESI_SPECTRO_REDUX   /dvs_ro/cfs/cdirs/desi/spectro/redux
DUST_DIR             /dvs_ro/cfs/cdirs/cosmo/data/dust/v0_1
FPHOTO_DIR           /dvs_ro/cfs/cdirs/desi/external/legacysurvey/dr9
FTEMPLATES_DIR       /dvs_ro/cfs/cdirs/desi/public/external/templates/fastspecfit
FTEMPLATES_FILE      ftemplates-chabrier-2.2.0.fits
FPHOTO_FILE          legacysurvey-dr9.yaml
EMLINES_FILE         emlines.ecsv
CONSTRAINTS_FILE     emline-constraints.yaml
==================== ============================================================

.. _previous versions - iron fastphot:

Notes & Known Issues
--------------------

v2.0 (latest release)
~~~~~~~~~~~~~~~~~~~~~~

* Release date: 2027 (Exact date TBD)
* ``FastSpecFit`` version: ``3.6.1``
* Templates: ``ftemplates-chabrier-2.2.0.fits``  (see `README.txt`_).
* Known issues:

  * **Bug**: ``AGE`` is not the light-weighted age given in the data model but
    an average weighted by the stellar mass formed in each template, which lies
    between the mass- and light-weighted ages, in this and previous versions of
    this VAC (fixed in ``3.7.1``; see `issue/#284`_ and `PR/#309`_).
  * **Bug**: ``TAUV`` is zero, not the best-fitting value, for the ~2-7% of
    objects with ``TAUV_IVAR=0`` even though the continuum was fitted (i.e.,
    ``COEFF`` is not all zeros). Most of these objects probably do have ``TAUV``
    close to zero, but for some of them it is at the upper limit of the fit,
    ``TAUV=2``. The other measurements are based on the correct value. This only
    applies to this version of this VAC (fixed in ``4.0.0``; see
    `issue/#327`_).
  * **Bug**: The dust emission spectrum in the templates has the wrong
    parameters, so the models are too faint in W3 and W4. In our tests,
    correcting it makes ``FLUX_SYNTH_PHOTMODEL_W3`` brighter by about 0.03 mag
    and ``FLUX_SYNTH_PHOTMODEL_W4`` by 0.1-0.3 mag. The effect on the physical
    properties is negligible: for example, ``TAUV``, ``AGE``, and ``LOGMSTAR``
    each change by more than one sigma for less than 1% of galaxies. This
    applies to this and previous versions of this VAC (fixed in ``4.1.0``,
    and in version ``2.3.0`` and later of the templates; see `issue/#349`_).

v1.0
~~~~

* Release date: June 2026
* ``FastSpecFit`` version: ``3.2.0``
* Templates: ``ftemplates-chabrier-2.0.0.fits``  (see `README.txt`_).
* Notes:

  * Initial public release of the ``Iron`` fastphot VAC.

* Known issues:

  * **Bug**: ``FIBERFLUX_G``, ``FIBERFLUX_R``, and ``FIBERFLUX_Z`` are not
    corrected for Galactic extinction (contrary to the data model) in this
    version of this VAC; dividing them by ``MW_TRANSMISSION_G``,
    ``MW_TRANSMISSION_R``, and ``MW_TRANSMISSION_Z`` corrects them. In
    addition, ``FIBERTOTFLUX_G``, ``FIBERTOTFLUX_R``, and ``FIBERTOTFLUX_Z``
    erroneously hold the extinction-corrected ``FIBERFLUX`` values; the correct
    values must be retrieved from the Legacy Surveys catalogs and corrected the
    same way (fixed in ``3.3.0``; see `issue/#237`_ and `PR/#249`_).
  * **Bug**: The QuasarNet-based update of ``Z`` for ``WISE_VAR_QSO``
    secondary targets does not match the logic of the official DESI QSO
    catalogs for a small fraction of objects, and ``ZWARN`` is never updated
    (fixed in ``3.5.0``; see `issue/#263`_ and `PR/#264`_).

.. _`DESI Data Release 1 (DESI/DR1)`: https://data.desi.lbl.gov/doc/releases/dr1
.. _`NERSC`: https://nersc.gov
.. _`open a ticket`: https://github.com/desihub/fastspecfit/issues
.. _`change log`: https://github.com/desihub/fastspecfit/blob/main/doc/changes.rst
.. _`README.txt`: https://data.desi.lbl.gov/public/external/templates/fastspecfit/README.txt
.. _`issue/#237`: https://github.com/desihub/fastspecfit/issues/237
.. _`issue/#263`: https://github.com/desihub/fastspecfit/issues/263
.. _`issue/#284`: https://github.com/desihub/fastspecfit/issues/284
.. _`issue/#327`: https://github.com/desihub/fastspecfit/issues/327
.. _`issue/#349`: https://github.com/desihub/fastspecfit/issues/349
.. _`PR/#249`: https://github.com/desihub/fastspecfit/pull/249
.. _`PR/#264`: https://github.com/desihub/fastspecfit/pull/264
.. _`PR/#309`: https://github.com/desihub/fastspecfit/pull/309
