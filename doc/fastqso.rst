.. _fastqso datamodel:

==================
Fastqso Data Model
==================

:Summary: Spectrophotometric fitting results for quasars.
:Naming Convention:
    ``fastqso-SURVEY-PROGRAM-HEALPIX.fits.gz``, as for :ref:`fastspec<fastspec datamodel>`.
:File Type: FITS

.. important::

   ``fastqso`` is experimental, so its models and columns may change. See `issue #360`_
   for the known problems and next steps.

``fastqso`` is like ``fastspec``, but with a continuum model and line list for quasars
instead of galaxies. To run it, see :ref:`Running fastqso<fastqso example>`. This page only
describes the differences from the :ref:`fastspec data model<fastspec datamodel>`.

Contents
========

====== ============ ======== ======================
Number EXTNAME      Type     Contents
====== ============ ======== ======================
HDU00  PRIMARY      IMAGE    Keywords only.
HDU01  METADATA     BINTABLE Same as ``fastspec``.
HDU02  SPECPHOT     BINTABLE Same as ``fastspec``, except for the last columns; see :ref:`fastqso specphot`.
HDU03  FASTSPEC     BINTABLE Same as ``fastspec``, with additional lines; see :ref:`fastqso lines`.
HDU04  MODELS       IMAGE    Same as ``fastspec`` (optional).
====== ============ ======== ======================

The ``FITMODE`` header keyword is ``fastqso``.

.. _fastqso continuum:

Continuum Model
===============

The continuum is the sum of these components, none of which can be negative:

* **Power law**, from the accretion disk.
* **Iron emission**, from templates based on Vestergaard & Wilkes (2001) below 2200
  Angstroms, Tsuzuki et al. (2006) at 2200-3500 Angstroms, and Boroson & Green (1992) at
  longer wavelengths; see :ref:`templates`. It is broadened by a Gaussian. The width is 2000
  km/s (sigma), unless there is enough data to measure it.
* **Balmer continuum**, blueward of 3647 Angstroms, with a fixed temperature (15,000 K) and
  optical depth. It includes the high-order Balmer lines (H9 and higher), which merge with
  it at the edge (see `Kovačević et al. 2014`_). Their strengths relative to the continuum
  are fixed, and are from `PyNeb`_ at a density of 10\ :sup:`10` cm\ :sup:`-3`. It is only fit if the spectrum
  extends redward of these lines (z < 1.5, approximately), because otherwise it is
  degenerate with the power law.
* **Hot and warm dust**, modeled as blackbodies with temperatures of 1200 K and 400 K.

As in ``fastspec``, a smooth continuum is then fit to the residuals.

When using the results, note that:

* **Photometry.** The optical photometry only sets the aperture correction, because quasars
  vary and their emission lines affect the colors. The infrared photometry (*W1-W4*) mostly
  constrains the dust. *W1* and *W2* alone cannot constrain both blackbodies, so there is a
  broad prior on their ratio.
* **Lyman-alpha forest.** Pixels blueward of Lyman-alpha are not used to fit the
  continuum. The model there is the power law, multiplied by the mean transmission of the
  intergalactic medium. The smooth continuum is also added, but it is an extrapolation.
* **Absorption lines** are rejected when fitting the continuum (NPIX_ABSORBED is the number of
  pixels), but not when fitting the emission lines. Be careful with the results for
  broad-absorption-line quasars.
* **Attenuation.** There is none by default, i.e., TAUV is zero, because it is almost
  degenerate with the slope of the power law. Use ``--tauv-bounds`` to fit for it.
* **Host galaxy.** There is no stellar component, so the continuum of low-redshift and
  low-luminosity quasars is not reliable.

.. _fastqso specphot:

SPECPHOT Columns
================

These columns replace the ones for the stars, i.e., COEFF and all the columns after it. All
the fluxes are in the observed frame, corrected for Galactic extinction, and scaled to the
total flux using the aperture correction. They do not include the absorption by dust and
the intergalactic medium.

.. rst-class:: columns

==================== ======= ============================= ============================================
Name                 Type    Units                         Description
==================== ======= ============================= ============================================
            PL_SLOPE float32                               Slope of the power law, :math:`\alpha`, where :math:`F_{\nu} \propto \nu^{\alpha}`.
       PL_SLOPE_IVAR float32                               Inverse variance of PL_SLOPE.
             PL_FLUX float32  1e-17 erg / (Angstrom cm2 s) Flux density of the power law at 3000 Angstroms in the rest frame.
        PL_FLUX_IVAR float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of PL_FLUX.
             FE_FLUX float32           1e-17 erg / (cm2 s) Flux of the iron emission between 2250 and 2650 Angstroms in the rest frame.
        FE_FLUX_IVAR float32          1e+34 cm4 s2 / erg2  Inverse variance of FE_FLUX.
            FE_SIGMA float32                        km / s Gaussian width of the iron emission.
       FE_SIGMA_IVAR float32                      s2 / km2 Inverse variance of FE_SIGMA; zero if it is fixed.
     BALMERCONT_FLUX float32  1e-17 erg / (Angstrom cm2 s) Flux density of the Balmer continuum at 3000 Angstroms in the rest frame.
BALMERCONT_FLUX_IVAR float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of BALMERCONT_FLUX.
        HOTDUST_FLUX float32           1e-17 erg / (cm2 s) Bolometric flux of the hot (1200 K) dust.
   HOTDUST_FLUX_IVAR float32          1e+34 cm4 s2 / erg2  Inverse variance of HOTDUST_FLUX.
       WARMDUST_FLUX float32           1e-17 erg / (cm2 s) Bolometric flux of the warm (400 K) dust.
  WARMDUST_FLUX_IVAR float32          1e+34 cm4 s2 / erg2  Inverse variance of WARMDUST_FLUX.
                TAUV float32                               *V*-band dust optical depth.
           TAUV_IVAR float32                               Inverse variance of TAUV; zero if it is fixed (the default).
          DUST_SLOPE float32                               Power-law slope of the dust attenuation curve, which is always fixed.
       NPIX_ABSORBED   int32                               Number of pixels with absorption lines, which were not used to fit the continuum.
==================== ======= ============================= ============================================

* **Components without data.** If a component is not fit, its flux and inverse variance are
  both zero. If it is fit but not needed, its flux is zero but its inverse variance is not.
* **Luminosities.** The LOGL and LOGLNU columns are only from the power law, i.e., they do not
  include the iron emission or Balmer continuum.
* **Minimum uncertainties** are 0.01 for PL_SLOPE and TAUV, 50 km/s for FE_SIGMA, and 0.1% of
  the power law for the fluxes. See :ref:`Uncertainties<uncertainty notes>`.

.. _fastqso lines:

Emission Lines
==============

The lines are the same as :ref:`in fastspec<emission line notes>`, including the optional
[OIII] wings, with these additions:

* **OI_1304** and **HEII_1640**. OI 1304 is weak and often affected by absorption, so inspect
  any detections.
* **CIV_1549_WING**, an optional second component of CIV 1549, because the line is often
  asymmetric or more peaked than a Gaussian. It is tested like the :ref:`[OIII]
  wings<multiple components notes>`; the results are in ``DELTA_CIV_WINGCHI2``,
  ``DELTA_CIV_WINGNDOF``, and ``CIV_WING_SNR``. The wing can be on either side of the
  line, and be narrower or broader.
* **CIV_1549_TOTAL**, the sum of the two components, or just the main one if there is no
  wing: ``CIV_1549_TOTAL_FLUX``, ``CIV_1549_TOTAL_VSHIFT``, ``CIV_1549_TOTAL_FWHM``, and their
  inverse variances. Use these instead of the separate components, which are not well
  defined.

The lines are set in ``emline-constraints-qso.yaml``; use ``--constraintsfile`` to choose a
:ref:`different list<custom line list>`. The weaker UV lines have a narrower mask than the
strong ones, so that there are enough pixels left to fit the continuum.

.. _`Kovačević et al. 2014`: https://scixplorer.org/abs/2014AdSpR..54.1347K/abstract
.. _`PyNeb`: https://github.com/Morisset/PyNeb_devel
.. _`issue #360`: https://github.com/desihub/fastspecfit/issues/360
