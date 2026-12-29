.. _loa vac:
.. _loa fastspec vac:

Loa fastspec VAC (DR2)
======================

.. contents:: Contents
    :depth: 3

.. warning::

   This VAC has not yet been publicly released. It is currently
   accessible only to DESI collaboration members via NERSC.

Overview
--------

This page describes the ``Loa`` fastspec value-added catalog, which contains
full spectrophotometric fitting results (continuum + emission lines) and will
be publicly released as part of `DESI Data Release 2 (DESI/DR2)`_. For the
companion photometry-only catalog, see the :ref:`Loa fastphot VAC<loa fastphot vac>`.

Please refer to the :ref:`acknowledgments` section for the conditions for using
this VAC.

.. note::

   We only document the *latest* version of this VAC here; please see below for
   information regarding :ref:`previous versions<previous versions - loa>`.

Data Content & Access
---------------------

Data from the ``Loa`` fastspec VAC can be accessed at any of the following links:

============================ ================================================================================
Data url                     https://data.desi.lbl.gov/desi/vac/dr2/fastspecfit/loa/v2.0
`NERSC`_ (for collaborators) ``/global/cfs/cdirs/desi/vac/dr2/fastspecfit/loa/v2.0``
Documentation                `v3.6.1 data model <https://fastspecfit.readthedocs.io/en/3.6.1/fastspec.html>`_
============================ ================================================================================

For more information regarding the content and organization of the VAC, please
click on the following links:

* :ref:`Healpix Catalogs<healpix catalogs>`
* :ref:`Merged Catalogs<merged catalogs>`
* :ref:`Sample Selection<sample selection>`
* :ref:`Updated QSO Redshifts<qso redshifts>`

Summary Statistics
------------------

The following tables summarize the size and number of targets in each merged
catalog, organized by survey and program.

=========================== ========= =================
File Name                   File Size Number of Targets
=========================== ========= =================
fastspec-loa-cmx-other.fits 12 MB     2,765
=========================== ========= =================

============================ =========== =================
File Name                    File Size   Number of Targets
============================ =========== =================
fastspec-loa-sv1-backup.fits 5.12 MB     1,145
fastspec-loa-sv1-bright.fits 543 MB      126,658
fastspec-loa-sv1-dark.fits   1010 MB     235,821
fastspec-loa-sv1-other.fits  146 MB      34,004
Total (sv1)                  1.66 GB     397,628
============================ =========== =================

============================ ========= =================
File Name                    File Size Number of Targets
============================ ========= =================
fastspec-loa-sv2-backup.fits 655 KB    107
fastspec-loa-sv2-bright.fits 200 MB    46,491
fastspec-loa-sv2-dark.fits   226 MB    52,693
Total (sv2)                  426 MB    99,291
============================ ========= =================

============================ ========= =================
File Name                    File Size Number of Targets
============================ ========= =================
fastspec-loa-sv3-backup.fits 6.93 MB   1,573
fastspec-loa-sv3-bright.fits 1.12 GB   265,307
fastspec-loa-sv3-dark.fits   2.49 GB   592,128
Total (sv3)                  3.61 GB   859,008
============================ ========= =================

================================ ========= =================
File Name                        File Size Number of Targets
================================ ========= =================
fastspec-loa-special-backup.fits 2.33 MB   512
fastspec-loa-special-bright.fits 450 MB    105,172
fastspec-loa-special-dark.fits   1.16 GB   261,706
Total (special)                  1.6 GB    367,390
================================ ========= =================

========================================= ========= =================
File Name                                 File Size Number of Targets
========================================= ========= =================
fastspec-loa-main-backup.fits             253 MB    60,372
fastspec-loa-main-bright-nside1-hp00.fits 1.34 GB   325,494
fastspec-loa-main-bright-nside1-hp01.fits 11.1 GB   2,693,426
fastspec-loa-main-bright-nside1-hp02.fits 12.9 GB   3,141,532
fastspec-loa-main-bright-nside1-hp03.fits 2.63 GB   641,198
fastspec-loa-main-bright-nside1-hp04.fits 9.38 GB   2,285,745
fastspec-loa-main-bright-nside1-hp05.fits 1.68 GB   408,754
fastspec-loa-main-bright-nside1-hp06.fits 9.69 GB   2,359,953
fastspec-loa-main-bright-nside1-hp07.fits 3.08 GB   749,725
fastspec-loa-main-bright-nside1-hp08.fits 1.26 GB   307,648
fastspec-loa-main-bright-nside1-hp09.fits 293 MB    69,672
fastspec-loa-main-bright-nside1-hp10.fits 254 MB    60,466
fastspec-loa-main-bright-nside1-hp11.fits 597 MB    141,886
fastspec-loa-main-dark-nside1-hp00.fits   3.48 GB   846,678
fastspec-loa-main-dark-nside1-hp01.fits   16.2 GB   3,937,260
fastspec-loa-main-dark-nside1-hp02.fits   15.3 GB   3,730,928
fastspec-loa-main-dark-nside1-hp03.fits   2.38 GB   578,709
fastspec-loa-main-dark-nside1-hp04.fits   21 GB     5,112,856
fastspec-loa-main-dark-nside1-hp05.fits   3.55 GB   864,168
fastspec-loa-main-dark-nside1-hp06.fits   22.3 GB   5,426,022
fastspec-loa-main-dark-nside1-hp07.fits   6.64 GB   1,616,210
fastspec-loa-main-dark-nside1-hp08.fits   3.18 GB   775,136
fastspec-loa-main-dark-nside1-hp09.fits   658 MB    156,454
fastspec-loa-main-dark-nside1-hp10.fits   589 MB    140,162
fastspec-loa-main-dark-nside1-hp11.fits   373 MB    88,647
Total (main)                              150 GB    36,519,101
========================================= ========= =================

The following tables summarize the number of QSO targets whose redshift has been
updated using the procedure documented :ref:`here<qso redshifts>`.

=========================== ================= ===============================
Catalog                     Number of Objects Number with Corrected Redshifts
=========================== ================= ===============================
fastspec-loa-cmx-other.fits 2,765             35
=========================== ================= ===============================

============================ ================= ===============================
Catalog                      Number of Objects Number with Corrected Redshifts
============================ ================= ===============================
fastspec-loa-sv1-backup.fits 1,145             17
fastspec-loa-sv1-bright.fits 126,658           34
fastspec-loa-sv1-dark.fits   235,821           2,934
fastspec-loa-sv1-other.fits  34,004            71
Total (sv1)                  397,628           3,056
============================ ================= ===============================

============================ ================= ===============================
Catalog                      Number of Objects Number with Corrected Redshifts
============================ ================= ===============================
fastspec-loa-sv2-backup.fits 107               0
fastspec-loa-sv2-bright.fits 46,491            2
fastspec-loa-sv2-dark.fits   52,693            674
Total (sv2)                  99,291            676
============================ ================= ===============================

============================ ================= ===============================
Catalog                      Number of Objects Number with Corrected Redshifts
============================ ================= ===============================
fastspec-loa-sv3-backup.fits 1,573             0
fastspec-loa-sv3-bright.fits 265,307           39
fastspec-loa-sv3-dark.fits   592,128           2,401
Total (sv3)                  859,008           2,440
============================ ================= ===============================

================================ ================= ===============================
Catalog                          Number of Objects Number with Corrected Redshifts
================================ ================= ===============================
fastspec-loa-special-backup.fits 512               0
fastspec-loa-special-bright.fits 105,172           1
fastspec-loa-special-dark.fits   261,706           232
Total (special)                  367,390           233
================================ ================= ===============================

========================================= ================= ===============================
Catalog                                   Number of Objects Number with Corrected Redshifts
========================================= ================= ===============================
fastspec-loa-main-backup.fits             60,372            0
fastspec-loa-main-bright-nside1-hp00.fits 325,494           27
fastspec-loa-main-bright-nside1-hp01.fits 2,693,426         258
fastspec-loa-main-bright-nside1-hp02.fits 3,141,532         265
fastspec-loa-main-bright-nside1-hp03.fits 641,198           60
fastspec-loa-main-bright-nside1-hp04.fits 2,285,745         203
fastspec-loa-main-bright-nside1-hp05.fits 408,754           35
fastspec-loa-main-bright-nside1-hp06.fits 2,359,953         215
fastspec-loa-main-bright-nside1-hp07.fits 749,725           54
fastspec-loa-main-bright-nside1-hp08.fits 307,648           25
fastspec-loa-main-bright-nside1-hp09.fits 69,672            3
fastspec-loa-main-bright-nside1-hp10.fits 60,466            5
fastspec-loa-main-bright-nside1-hp11.fits 141,886           11
fastspec-loa-main-dark-nside1-hp00.fits   846,678           6,631
fastspec-loa-main-dark-nside1-hp01.fits   3,937,260         29,773
fastspec-loa-main-dark-nside1-hp02.fits   3,730,928         26,301
fastspec-loa-main-dark-nside1-hp03.fits   578,709           6,483
fastspec-loa-main-dark-nside1-hp04.fits   5,112,856         33,583
fastspec-loa-main-dark-nside1-hp05.fits   864,168           5,680
fastspec-loa-main-dark-nside1-hp06.fits   5,426,022         30,107
fastspec-loa-main-dark-nside1-hp07.fits   1,616,210         10,346
fastspec-loa-main-dark-nside1-hp08.fits   775,136           5,401
fastspec-loa-main-dark-nside1-hp09.fits   156,454           910
fastspec-loa-main-dark-nside1-hp10.fits   140,162           905
fastspec-loa-main-dark-nside1-hp11.fits   88,647            998
Total (main)                              36,519,101        158,279
========================================= ================= ===============================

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

.. _previous versions - loa:

Notes & Known Issues
--------------------

v2.0 (latest release)
~~~~~~~~~~~~~~~~~~~~~~

* Release date: 2027 (Exact date TBD)
* ``FastSpecFit`` version: ``3.6.1``
* Templates: ``ftemplates-chabrier-2.2.0.fits``  (see `README.txt`_).
* Known issues:

  * **Warning**: The H8 Balmer line (3890 Angstrom) is mislabeled as ``H6`` in
    this and previous versions of this VAC; for example, ``H6_FLUX`` and
    ``H6_BROAD_FLUX`` should be ``H8_FLUX`` and ``H8_BROAD_FLUX``. The
    measurements themselves are unaffected (column names fixed in ``3.6.2``).
  * **Bug**: ``FLUX_SYNTH_G``, ``FLUX_SYNTH_R``, and ``FLUX_SYNTH_Z`` are not
    corrected for Galactic extinction in this and previous versions of this
    VAC; dividing them by ``MW_TRANSMISSION_G``, ``MW_TRANSMISSION_R``, and
    ``MW_TRANSMISSION_Z`` corrects them to good approximation. The
    emission-line subtracted ``DN4000`` is also affected (fixed in ``3.7.0``;
    see `PR/#306`_).
  * **Bug**: ``AGE`` is not the light-weighted age given in the data model but
    an average weighted by the stellar mass formed in each template, which lies
    between the mass- and light-weighted ages, in this and previous versions of
    this VAC (fixed in ``3.7.1``; see `issue/#284`_ and `PR/#309`_).
  * **Bug**: ``TAUV`` is zero, not the best-fitting value, for the ~4-7% of
    objects with ``TAUV_IVAR=0`` even though the continuum was fitted (i.e.,
    ``COEFF`` is not all zeros). In our tests, most of these objects do have
    ``TAUV`` close to zero, but for about 10% of them in the dark program (and
    1% in the bright program) it is at the upper limit of the fit, ``TAUV=2``.
    The other measurements are based on the correct value. This only applies to
    this version of this VAC (fixed in ``4.0.0``; see `issue/#327`_).
  * **Bug**: The dust emission spectrum in the templates has the wrong
    parameters, so the models are too faint in W3 and W4. In our tests,
    correcting it makes ``FLUX_SYNTH_PHOTMODEL_W3`` brighter by about 0.04 mag
    and ``FLUX_SYNTH_PHOTMODEL_W4`` by 0.1-0.3 mag. The effect on the physical
    properties and emission lines is negligible: for example, ``TAUV``,
    ``AGE``, and ``LOGMSTAR`` each change by more than one sigma for less than
    1% of galaxies. This applies to this and previous versions of this VAC
    (fixed in ``4.1.0``, and in version ``2.3.0`` and later of the templates;
    see `issue/#349`_).
  * **Bug**: ``DN4000_IVAR`` is far too large for about half the objects at
    0.92<z<0.96, where the Dn(4000) blue band falls in the camera overlap, and
    ``DN4000_OBS`` is unreliable there; at other redshifts, the uncertainties
    implied by ``DN4000_IVAR`` are 15-40% too large. This applies to this and
    previous versions of this VAC (fixed in ``3.7.0``; see `issue/#303`_ and
    `PR/#306`_).
  * **Bug**: ``LINENAME_FLUX_LIMIT`` underestimates the one-sigma flux limit by
    a factor of several (2-7 in our tests), and its units are ``1e-17 erg /
    (cm2 s)`` rather than ``erg / (cm2 s)`` as recorded in the data model. This
    applies to this and previous versions of this VAC (fixed in ``3.7.1``; see
    `issue/#300`_ and `PR/#309`_).
  * **Bug**: ``LINENAME_VSHIFT`` is ``1+Z`` times the rest-frame velocity
    shift, so it must be divided by ``1+Z`` (and ``LINENAME_VSHIFT_IVAR``
    multiplied by ``(1+Z)**2``) to obtain rest-frame velocities. The effect is
    small for most galaxies but a factor of 3-4 for QSOs at z~2-3, for which the
    allowed range of velocity shifts is correspondingly narrower in the rest
    frame. This applies to this and previous versions of this VAC and is not
    yet fixed (see `issue/#301`_).
  * **Bug**: For faint emission lines, ``LINENAME_AMP_IVAR``,
    ``LINENAME_FLUX_IVAR``, and ``LINENAME_EW_IVAR`` are too large (i.e., the
    uncertainties are too small) because the Monte Carlo realizations of the
    line amplitudes cannot be negative; ``LINENAME_BOXFLUX_IVAR`` is
    unaffected. This applies to this and previous versions of this VAC and is
    not yet fixed (see `issue/#296`_).
  * **Bug**: Some inverse variances are unphysically large (up to ~1e38),
    because the Monte Carlo realizations are nearly identical, usually when a
    parameter is at a limit of the fit. In our tests, this mostly affects
    undetected lines; for example, the uncertainty in ``LINENAME_VSHIFT`` is
    less than 0.1 km/s for about 30% of the undetected broad (UV and He II 4686)
    lines but 2% of the detected ones. It also affects ``MGII_DOUBLET_RATIO_IVAR``
    (17% of objects), and ``AGE_IVAR`` and ``TAUV_IVAR`` (5-6%). Do not select
    objects or lines using these inverse variances alone; to test whether a line
    is detected, use ``LINENAME_BOXFLUX`` and ``LINENAME_BOXFLUX_IVAR`` (fixed in
    ``4.0.0``; see `issue/#327`_).
  * **Warning**: A small number of measurements have unphysically large values,
    particularly the line moments (e.g., ``CIV_1549_MOMENT2``) of faint lines,
    ``LINENAME_EW`` where the continuum is close to zero, ``DN4000_OBS``, and
    ``APERCORR``. This is not yet fixed (see `issue/#329`_ for the moments and
    equivalent widths).
  * **Warning**: Compared with other QSO spectral-fitting codes, the Mg II
    2796,2803 line widths (e.g., ``MGII_2796_SIGMA``) are systematically larger
    and have more scatter, with a redshift-dependent feature near z~1.6, and the
    3000-Angstrom continuum luminosities (``LOGL_3000``) are systematically
    lower by about 0.2-0.3 dex. The continuum model consists of stellar
    population synthesis templates only (with no power-law or Fe II
    templates), so these and other QSO measurements should be used with
    caution. This applies to this and previous versions of this VAC (see
    `issue/#233`_ and `issue/#238`_).
  * **Warning**: Narrow He II 4686 emission is sometimes missed and fitted
    instead as a spurious broad line, so the He II 4686 measurements (e.g.,
    ``HEII_4686_FLUX``) are not reliable, for example for AGN diagnostics. This
    applies to this and previous versions of this VAC (see `issue/#288`_).

v1.0
~~~~

* Release date: 2027 (Exact date TBD)
* ``FastSpecFit`` version: ``3.1.4``
* Templates: ``ftemplates-chabrier-2.0.0.fits``  (see `README.txt`_).
* Known issues:

  * **Bug**: Significant errors in flux and equivalent-width inverse-variance
    estimates (fixed in ``3.1.5``; see `PR/#213`_).
  * **Bug**: Poor line fits for a small fraction of strong emission lines due
    to a clipping error in the ``ivar2var`` function (fixed in ``3.2.0``; see
    `PR/#228`_).
  * **Bug**: ``FIBERFLUX_G``, ``FIBERFLUX_R``, and ``FIBERFLUX_Z`` are not
    corrected for Galactic extinction (contrary to the data model) in this
    version of this VAC; dividing them by ``MW_TRANSMISSION_G``,
    ``MW_TRANSMISSION_R``, and ``MW_TRANSMISSION_Z`` corrects them. In
    addition, ``FIBERTOTFLUX_G``, ``FIBERTOTFLUX_R``, and ``FIBERTOTFLUX_Z``
    erroneously hold the extinction-corrected ``FIBERFLUX`` values; the correct
    values must be retrieved from the Legacy Surveys catalogs and corrected the
    same way (fixed in ``3.3.0``; see `issue/#237`_ and `PR/#249`_).
  * **Bug**: ``LINENAME_FLUX`` and ``LINENAME_EW`` of emission lines narrower
    than about one DESI pixel are biased by 5-30%, depending on the position of
    the line relative to the pixel grid; ``LINENAME_BOXFLUX`` is unaffected
    (fixed in ``3.4.0``; see `issue/#240`_, `PR/#244`_, and `PR/#252`_).
  * **Bug**: ``VDISP`` is not corrected for the intrinsic resolution of the
    templates (about 42 km/s, added in quadrature), so it is underestimated by a
    few km/s, most at low velocity dispersion (fixed in ``3.5.0``; see
    `PR/#265`_).
  * **Bug**: The QuasarNet-based update of ``Z`` for ``WISE_VAR_QSO``
    secondary targets does not match the logic of the official DESI QSO
    catalogs for a small fraction of objects, and ``ZWARN`` is never updated
    (fixed in ``3.5.0``; see `issue/#263`_ and `PR/#264`_).

.. _`DESI Data Release 2 (DESI/DR2)`: https://data.desi.lbl.gov/doc/releases/dr2
.. _`NERSC`: https://nersc.gov
.. _`open a ticket`: https://github.com/desihub/fastspecfit/issues
.. _`change log`: https://github.com/desihub/fastspecfit/blob/main/doc/changes.rst
.. _`README.txt`: https://data.desi.lbl.gov/public/external/templates/fastspecfit/README.txt
.. _`issue/#233`: https://github.com/desihub/fastspecfit/issues/233
.. _`issue/#237`: https://github.com/desihub/fastspecfit/issues/237
.. _`issue/#238`: https://github.com/desihub/fastspecfit/issues/238
.. _`issue/#240`: https://github.com/desihub/fastspecfit/issues/240
.. _`issue/#263`: https://github.com/desihub/fastspecfit/issues/263
.. _`issue/#284`: https://github.com/desihub/fastspecfit/issues/284
.. _`issue/#288`: https://github.com/desihub/fastspecfit/issues/288
.. _`issue/#296`: https://github.com/desihub/fastspecfit/issues/296
.. _`issue/#300`: https://github.com/desihub/fastspecfit/issues/300
.. _`issue/#301`: https://github.com/desihub/fastspecfit/issues/301
.. _`issue/#303`: https://github.com/desihub/fastspecfit/issues/303
.. _`issue/#327`: https://github.com/desihub/fastspecfit/issues/327
.. _`issue/#329`: https://github.com/desihub/fastspecfit/issues/329
.. _`issue/#349`: https://github.com/desihub/fastspecfit/issues/349
.. _`PR/#213`: https://github.com/desihub/fastspecfit/pull/213
.. _`PR/#227`: https://github.com/desihub/fastspecfit/pull/227
.. _`PR/#228`: https://github.com/desihub/fastspecfit/pull/228
.. _`PR/#244`: https://github.com/desihub/fastspecfit/pull/244
.. _`PR/#249`: https://github.com/desihub/fastspecfit/pull/249
.. _`PR/#252`: https://github.com/desihub/fastspecfit/pull/252
.. _`PR/#264`: https://github.com/desihub/fastspecfit/pull/264
.. _`PR/#265`: https://github.com/desihub/fastspecfit/pull/265
.. _`PR/#306`: https://github.com/desihub/fastspecfit/pull/306
.. _`PR/#309`: https://github.com/desihub/fastspecfit/pull/309
