.. _loa fastphot vac:

Loa fastphot VAC (DR2)
======================

.. contents:: Contents
    :depth: 3

.. warning::

   This VAC has not yet been publicly released. It is currently
   accessible only to DESI collaboration members via NERSC.

Overview
--------

This page describes the ``Loa`` fastphot value-added catalog, which contains
photometry-only continuum fitting results and will be publicly released as part
of `DESI Data Release 2 (DESI/DR2)`_. For the companion full spectrophotometric
catalog, see the :ref:`Loa fastspec VAC<loa fastspec vac>`.

Please refer to the :ref:`acknowledgments` section for the conditions for using
this VAC.

.. note::

   We only document the *latest* version of this VAC here; please see below for
   information regarding :ref:`previous versions<previous versions - loa fastphot>`.

Data Content & Access
---------------------

Data from the ``Loa`` fastphot VAC can be accessed at any of the following links:

============================ ================================================================================
Data url                     https://data.desi.lbl.gov/desi/vac/dr2/fastphot/loa/v2.0
`NERSC`_ (for collaborators) ``/global/cfs/cdirs/desi/vac/dr2/fastphot/loa/v2.0``
Documentation                `v3.6.1 data model <https://fastspecfit.readthedocs.io/en/3.6.1/fastphot.html>`_
============================ ================================================================================

For more information regarding the content and organization of the VAC, please
click on the following links:

* :ref:`Healpix Catalogs<healpix catalogs>`
* :ref:`Merged Catalogs<merged catalogs>`
* :ref:`Sample Selection<sample selection>`
* :ref:`Updated QSO Redshifts<qso redshifts loa fastphot>`

.. _`qso redshifts loa fastphot`:

Updated QSO Redshifts
---------------------

The QSO redshift corrections applied to this VAC are identical to those used in
the :ref:`Loa fastspec VAC<loa fastspec vac>`; refer to that page for the
algorithm description and per-catalog correction counts.

Summary Statistics
------------------

The following tables summarize the size and number of targets in each merged
catalog, organized by survey and program.

=========================== ========= =================
File Name                   File Size Number of Targets
=========================== ========= =================
fastphot-loa-cmx-other.fits 2.3 MB    2,765
=========================== ========= =================

============================ ========= =================
File Name                    File Size Number of Targets
============================ ========= =================
fastphot-loa-sv1-backup.fits 1.0 MB    1,145
fastphot-loa-sv1-bright.fits 106 MB    126,658
fastphot-loa-sv1-dark.fits   198 MB    235,821
fastphot-loa-sv1-other.fits  29 MB     34,004
Total (sv1)                  334 MB    397,628
============================ ========= =================

============================ ========= =================
File Name                    File Size Number of Targets
============================ ========= =================
fastphot-loa-sv2-backup.fits 132 KB    107
fastphot-loa-sv2-bright.fits 39 MB     46,491
fastphot-loa-sv2-dark.fits   44 MB     52,693
Total (sv2)                  84 MB     99,291
============================ ========= =================

============================ ========= =================
File Name                    File Size Number of Targets
============================ ========= =================
fastphot-loa-sv3-backup.fits 1.4 MB    1,573
fastphot-loa-sv3-bright.fits 229 MB    265,307
fastphot-loa-sv3-dark.fits   511 MB    592,128
Total (sv3)                  741 MB    859,008
============================ ========= =================

================================ ========= =================
File Name                        File Size Number of Targets
================================ ========= =================
fastphot-loa-special-backup.fits 430 KB    512
fastphot-loa-special-bright.fits 88 MB     105,172
fastphot-loa-special-dark.fits   283 MB    261,706
Total (special)                  371 MB    367,390
================================ ========= =================

========================================= ========= =================
File Name                                 File Size Number of Targets
========================================= ========= =================
fastphot-loa-main-backup.fits             44 MB     60,372
fastphot-loa-main-bright-nside1-hp00.fits 247 MB    325,494
fastphot-loa-main-bright-nside1-hp01.fits 2.0 GB    2,693,426
fastphot-loa-main-bright-nside1-hp02.fits 2.3 GB    3,141,532
fastphot-loa-main-bright-nside1-hp03.fits 487 MB    641,198
fastphot-loa-main-bright-nside1-hp04.fits 1.7 GB    2,285,745
fastphot-loa-main-bright-nside1-hp05.fits 310 MB    408,754
fastphot-loa-main-bright-nside1-hp06.fits 1.7 GB    2,359,953
fastphot-loa-main-bright-nside1-hp07.fits 569 MB    749,725
fastphot-loa-main-bright-nside1-hp08.fits 234 MB    307,648
fastphot-loa-main-bright-nside1-hp09.fits 53 MB     69,672
fastphot-loa-main-bright-nside1-hp10.fits 46 MB     60,466
fastphot-loa-main-bright-nside1-hp11.fits 108 MB    141,886
fastphot-loa-main-dark-nside1-hp00.fits   645 MB    846,678
fastphot-loa-main-dark-nside1-hp01.fits   2.9 GB    3,937,260
fastphot-loa-main-dark-nside1-hp02.fits   2.8 GB    3,730,928
fastphot-loa-main-dark-nside1-hp03.fits   441 MB    578,709
fastphot-loa-main-dark-nside1-hp04.fits   3.8 GB    5,112,856
fastphot-loa-main-dark-nside1-hp05.fits   659 MB    864,168
fastphot-loa-main-dark-nside1-hp06.fits   4.0 GB    5,426,022
fastphot-loa-main-dark-nside1-hp07.fits   1.2 GB    1,616,210
fastphot-loa-main-dark-nside1-hp08.fits   591 MB    775,136
fastphot-loa-main-dark-nside1-hp09.fits   119 MB    156,454
fastphot-loa-main-dark-nside1-hp10.fits   107 MB    140,162
fastphot-loa-main-dark-nside1-hp11.fits   68 MB     88,647
Total (main)                              27 GB     36,519,101
========================================= ========= =================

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

.. _previous versions - loa fastphot:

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

v1.0 (latest release)
~~~~~~~~~~~~~~~~~~~~~~

* Release date: 2027 (Exact date TBD)
* ``FastSpecFit`` version: ``3.2.0``
* Templates: ``ftemplates-chabrier-2.0.0.fits``  (see `README.txt`_).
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

.. _`DESI Data Release 2 (DESI/DR2)`: https://data.desi.lbl.gov/doc/releases/dr2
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
