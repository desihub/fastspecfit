.. _fuji vac:

Fuji VAC (EDR)
==============

.. contents:: Contents
    :depth: 3

Overview
--------

This page describes the ``Fuji`` value-added catalog which was publicly released
in December 2023 as part of the `DESI Early Data Release (DESI/EDR)`_.

Please refer to the :ref:`acknowledgments` section for the conditions for using
this VAC.

.. note::

   We only document the *latest* version of this VAC here; please see below for
   information regarding :ref:`previous versions<previous versions - fuji>`.

Data Content & Access
---------------------

Data from the ``Fuji`` VAC can be accessed at any of the following links:

============================ ================================================================================
Data url                     https://data.desi.lbl.gov/public/edr/vac/edr/fastspecfit/fuji/v3.2
Web-app (for collaborators)  https://fastspecfit.desi.lbl.gov
`NERSC`_ (for collaborators) ``/global/cfs/cdirs/desi/public/edr/vac/edr/fastspecfit/fuji/v3.2``
Documentation                `v2.5.0 data model <https://fastspecfit.readthedocs.io/en/2.5.0/fastspec.html>`_
============================ ================================================================================

For more information regarding the content and organization of the VAC, please
click on the following links:

* :ref:`Healpix Catalogs<healpix catalogs>`
* :ref:`Merged Catalogs<merged catalogs>`
* :ref:`Sample Selection<sample selection>`
* :ref:`Updated QSO Redshifts<qso redshifts>`

Summary Statistics
------------------

The following table summarizes the size and number of targets in each merged
catalog.

.. note::

   The last catalog listed in the table is a super-merge of all the preceding
   catalogs, i.e., a merge over all surveys and programs.

.. rst-class:: columns

=============================== ========= =================
File Name                       File Size Number of Targets
=============================== ========= =================
fastspec-fuji-cmx-other.fits    11.2 MB   2,771
fastspec-fuji-special-dark.fits 140 MB    35,649
fastspec-fuji-sv1-backup.fits   15 MB     3,683
fastspec-fuji-sv1-bright.fits   506 MB    126,678
fastspec-fuji-sv1-dark.fits     942 MB    235,942
fastspec-fuji-sv1-other.fits    136 MB    34,152
fastspec-fuji-sv2-backup.fits   599 KB    107
fastspec-fuji-sv2-bright.fits   186 MB    46,510
fastspec-fuji-sv2-dark.fits     211 MB    52,781
fastspec-fuji-sv3-backup.fits   6.41 MB   1,564
fastspec-fuji-sv3-bright.fits   1.04 GB   265,325
fastspec-fuji-sv3-dark.fits     2.32 GB   592,441
fastspec-fuji.fits              5.5 GB    1,397,603
=============================== ========= =================

The following table summarizes the number of QSO targets whose redshift has been
updated using the procedure documented :ref:`here<qso redshifts>`.

.. rst-class:: columns

=============================== ================= ===============================
Catalog                         Number of Objects Number with Corrected Redshifts
=============================== ================= ===============================
fastspec-fuji-cmx-other.fits    2,771             56
fastspec-fuji-special-dark.fits 35,649            313
fastspec-fuji-sv1-backup.fits   3,683             100
fastspec-fuji-sv1-bright.fits   126,678           65
fastspec-fuji-sv1-dark.fits     235,942           3,810
fastspec-fuji-sv1-other.fits    34,152            170
fastspec-fuji-sv2-backup.fits   107               0
fastspec-fuji-sv2-bright.fits   46,510            8
fastspec-fuji-sv2-dark.fits     52,781            1,029
fastspec-fuji-sv3-backup.fits   1,564             0
fastspec-fuji-sv3-bright.fits   265,325           133
fastspec-fuji-sv3-dark.fits     592,441           3,444
fastspec-fuji.fits              1,397,603         9,128
=============================== ================= ===============================

Code & Template Versions
------------------------

The following tables document the code versions and environment variables used
to produce this VAC. For details regarding the revision history of
``FastSpecFit``, please see the `change log`_.

.. rst-class:: columns

================ ==========
Software Package Version(s)
================ ==========
python           3.10.8
numpy            1.22.4
scipy            1.8.1
astropy          5.2.1
yaml             6.0
matplotlib       3.6.2
fitsio           1.1.8
desiutil         3.4.2
desispec         0.60.2
desitarget       2.7.0
desimodel        0.19.0
speclite         0.17
fastspecfit      2.5.0
================ ==========

.. rst-class:: columns

==================== =====
Environment Variable Value
==================== =====
DESI_ROOT            /dvs_ro/cfs/cdirs/desi
DUST_DIR             /dvs_ro/cfs/cdirs/cosmo/data/dust/v0_1
FPHOTO_DIR           /dvs_ro/cfs/cdirs/desi/external/legacysurvey/dr9
FTEMPLATES_DIR       /dvs_ro/cfs/cdirs/desi/science/gqp/templates/fastspecfit
FTEMPLATES_FILE      ftemplates-chabrier-1.3.0.fits (see `README.txt`_)
FPHOTO_FILE          /global/common/software/desi/perlmutter/desiconda/20230111-2.1.0/code/fastspecfit/2.5.0/lib/python3.10/site-packages/fastspecfit/data/legacysurvey-dr9.yaml
EMLINES_FILE         /global/common/software/desi/perlmutter/desiconda/20230111-2.1.0/code/fastspecfit/2.5.0/lib/python3.10/site-packages/fastspecfit/data/emlines.ecsv
==================== =====

.. _previous versions - fuji:

Notes & Known Issues
--------------------

In this section we briefly document issues or problems which were identified
with the VAC after its final release, and provide additional details regarding
previous versions of this VAC. 

Please see the `change log`_ for a record of what code and data model changes
have occurred since these versions were released and to report additional
problems or to request new features please `open a ticket`_.

v3.2 (latest release)
~~~~~~~~~~~~~~~~~~~~~

* Release date: January 2024
* ``FastSpecFit`` version: ``2.5.0``
* Templates: ``ftemplates-chabrier-1.3.0.fits``  (see `README.txt`_).
* Notes:

  * Several updates to the spectrophotometric templates aimed at addressing the
    stellar mass bias identified in `issue/#159`_ (see `PR/#166`_):

    * Templates are now just solar metallicity (previously 0.1, 1, and 1.6 times
      solar).
    * Five age bins now (vs 8 previously).
    * Expanded velocity dispersion grid (new measurable maximum value is now 475
      km/s).
  * Correction to how the light-weighted ages, dust attenuations, and SFRs were
    being computed.
  * When fitting the broad+narrow emission-line model, [OIII] 4959,5007 is now
    fitted separately and the narrow Balmer+helium+forbidden line-widths and
    velocity shifts are all tied together.
  * All known bugs fixed.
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
  * **Bug**: ``FIBERFLUX_G``, ``FIBERFLUX_R``, and ``FIBERFLUX_Z`` are not
    corrected for Galactic extinction (contrary to the data model) in this and
    previous versions of this VAC; dividing them by ``MW_TRANSMISSION_G``,
    ``MW_TRANSMISSION_R``, and ``MW_TRANSMISSION_Z`` corrects them. In
    addition, starting with v2.0 of this VAC, ``FIBERTOTFLUX_G``,
    ``FIBERTOTFLUX_R``, and ``FIBERTOTFLUX_Z`` erroneously hold the
    extinction-corrected ``FIBERFLUX`` values; the correct values must be
    retrieved from the Legacy Surveys catalogs and corrected the same way (fixed in ``3.3.0``; see `issue/#237`_ and `PR/#249`_).
  * **Bug**: ``AGE`` is not the light-weighted age given in the data model but
    an average weighted by the stellar mass formed in each template, which lies
    between the mass- and light-weighted ages, in this version (fixed in
    ``3.7.1``; see `issue/#284`_ and `PR/#309`_).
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
  * **Bug**: If one line of a doublet (e.g., [OII] 3726) is dropped during the
    fit, its companion is not necessarily dropped; this affects less than 0.1%
    of the [OII] measurements (fixed in ``3.0.0``; see `issue/#172`_).
  * **Bug**: The observed peak amplitude, ``LINENAME_AMP``, is grossly
    incorrect for some lines because the code looks for the line in the wrong
    camera; affected objects have very different values of ``LINENAME_AMP`` and
    ``LINENAME_MODELAMP`` (fixed in ``3.0.0``; see `issue/#173`_).
  * **Bug**: Contrary to the notes above, the line-widths and velocity shifts of
    the forbidden lines are not tied together (fixed in ``3.0.0``; see
    `issue/#174`_).

v3.1
~~~~

* Release date: December 2023
* ``FastSpecFit`` version: ``2.4.3``
* Templates: ``ftemplates-chabrier-1.2.0.fits``  (see `README.txt`_).
* Notes:

  * Minor updates to spectrophotometric templates (expanded velocity dispersion
    grid; see `PR/#158`_).
  * All known bugs fixed.
* Known Issues:

  * **Warning**: Stellar masses are systematically higher (by 0.2-0.5 dex)
    compared to other methods, so they should be used with caution (see
    `issue/#159`_). Similarly, star-formation rates and other SPS model
    parameters have not been fully validated.

v3.0
~~~~

* Release date: August 2023
* ``FastSpecFit`` versions: ``2.4.1``, ``2.4.2``
* Templates: ``ftemplates-chabrier-1.1.0.fits``  (see `README.txt`_).
* Notes:

  * Minor updates to spectrophotometric templates.
  * Just two rounds of emission-line fitting, not three (see `PR/#151`_).
  * Updated IGM attenuation coefficients (see `PR/#136`_).
  * Major algorithmic updates related to how emission-line amplitudes, fluxes,
    and inverse variances are computed, including a bug fix which the
    emission-line model spectra were not being convolved with the resolution
    matrix (see `PR/#137`_). 
* Known Issues:

  * **Warning**: Stellar masses are systematically higher (by 0.2-0.5 dex)
    compared to other methods, so they should be used with caution (see
    `issue/#159`_). Similarly, star-formation rates and other SPS model
    parameters have not been fully validated.
  * **Bug**: Fluxes (and EWs) of lines which lie in the camera-overlap region
    are overestimated by a factor of 2 due to a bug handling the different pixel
    scale (fixed in `PR/#157`_).

v2.0
~~~~

* Release date: February 2023
* ``FastSpecFit`` versions: ``2.1.0``, ``2.1.1``
* Templates: ``ftemplates-chabrier-1.0.0.fits``  (see `README.txt`_).
* Notes:

  * Major update of underlying spectrophotometric templates.
* Known Issues:

  * **Bug**: [OII] 7320,7330 doublet amplitude ratio incorrectly inverted (fixed
    in `PR/#120`_).
  * **Bug**: Artificial redshift dependence in derived stellar masses due to age
    prior (fixed in `PR/#132`_). 
  * **Bug**: Emission-line subtracted Dn(4000) values incorrectly computed
    (fixed in `PR/#135`_).
  * **Bug**: The broadband imaging photometry (e.g., ``FLUX_G``) is missing from
    the ``METADATA`` table for 0.93% of the objects (fixed in v3.0 of this
    VAC; see `issue/#121`_).
  * **Bug**: The inverse variances of the emission-line fluxes and equivalent
    widths are too large, leading to spurious detections (fixed in v3.0 of
    this VAC; see `issue/#127`_).
  * **Bug**: In some cases, the smooth-continuum correction erroneously changes
    the flux of the spectrum substantially (fixed in v3.0 of this VAC; see
    `issue/#128`_).

v1.0
~~~~

* Release date: August 2022
* ``FastSpecFit`` versions: ``1.0.0``, ``1.0.1``
* Templates: `SSP-CKC14z/v1.0`_
* Notes & Known Issues:

  * First major release; many issues addressed in future releases.

.. _`DESI Early Data Release (DESI/EDR)`: https://data.desi.lbl.gov/public/edr
.. _`NERSC`: https://nersc.gov
.. _`open a ticket`: https://github.com/desihub/fastspecfit/issues
.. _`change log`: https://github.com/desihub/fastspecfit/blob/main/doc/changes.rst
.. _`README.txt`: https://data.desi.lbl.gov/public/external/templates/fastspecfit/README.txt
.. _`SSP-CKC14z/v1.0`: https://data.desi.lbl.gov/public/external/templates/SSP-CKC14z/README.txt
.. _`issue/#121`: https://github.com/desihub/fastspecfit/issues/121
.. _`issue/#127`: https://github.com/desihub/fastspecfit/issues/127
.. _`issue/#128`: https://github.com/desihub/fastspecfit/issues/128
.. _`issue/#159`: https://github.com/desihub/fastspecfit/issues/159
.. _`issue/#172`: https://github.com/desihub/fastspecfit/issues/172
.. _`issue/#173`: https://github.com/desihub/fastspecfit/issues/173
.. _`issue/#174`: https://github.com/desihub/fastspecfit/issues/174
.. _`issue/#237`: https://github.com/desihub/fastspecfit/issues/237
.. _`issue/#284`: https://github.com/desihub/fastspecfit/issues/284
.. _`issue/#300`: https://github.com/desihub/fastspecfit/issues/300
.. _`issue/#301`: https://github.com/desihub/fastspecfit/issues/301
.. _`issue/#303`: https://github.com/desihub/fastspecfit/issues/303
.. _`PR/#120`: https://github.com/desihub/fastspecfit/pull/120
.. _`PR/#132`: https://github.com/desihub/fastspecfit/pull/132
.. _`PR/#135`: https://github.com/desihub/fastspecfit/pull/135
.. _`PR/#136`: https://github.com/desihub/fastspecfit/pull/136
.. _`PR/#137`: https://github.com/desihub/fastspecfit/pull/137
.. _`PR/#151`: https://github.com/desihub/fastspecfit/pull/151
.. _`PR/#157`: https://github.com/desihub/fastspecfit/pull/157
.. _`PR/#158`: https://github.com/desihub/fastspecfit/pull/158
.. _`PR/#166`: https://github.com/desihub/fastspecfit/pull/166
.. _`PR/#249`: https://github.com/desihub/fastspecfit/pull/249
.. _`PR/#306`: https://github.com/desihub/fastspecfit/pull/306
.. _`PR/#309`: https://github.com/desihub/fastspecfit/pull/309
