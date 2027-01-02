.. _fastqso datamodel:

==================
Fastqso Data Model
==================

:Summary: Spectrophotometric fitting results for quasars.
:Naming Convention:
    ``fastqso-SURVEY-PROGRAM-HEALPIX.fits.gz``, as for :ref:`fastspec<fastspec datamodel>`.
:File Type: FITS

.. important::

   ``fastqso`` is experimental, so its models and columns may change. See `issue #370`_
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
HDU04  ABSORPTION   BINTABLE Absorption which was masked; see :ref:`fastqso absorption`.
HDU05  MODELS       IMAGE    Same as ``fastspec`` (optional).
====== ============ ======== ======================

The ``FITMODE`` header keyword is ``fastqso``.

.. _fastqso continuum:

Continuum Model
===============

The continuum is the sum of these components, none of which can be negative:

* **Power law**, from the accretion disk.
* **Iron emission**, from a template which was measured from DESI quasars at 1450-6240
  Angstroms, except under strong lines, and is from the literature at other wavelengths; see
  :ref:`iron templates`. The UV and optical iron (divided at 4000 Angstroms) are fit
  separately, but have the same width. It is 1400 km/s (sigma), unless there is enough data to measure it, and cannot be smaller than
  the width of the lines in the template (700 km/s, or 2000 km/s before version 4.3.0).
* **Balmer continuum**, blueward of 3647 Angstroms, with a fixed temperature (15,000 K) and
  optical depth. It includes the high-order Balmer lines (H9 and higher), which merge with
  it at the edge (see `Kovačević et al. 2014`_). Their strengths relative to the continuum
  are fixed, and are from `PyNeb`_ at a density of 10\ :sup:`10` cm\ :sup:`-3`. It is only
  fit if the spectrum extends redward of these lines (z < 1.5, approximately), because
  otherwise it is degenerate with the power law.
* **Host galaxy**, modeled as old stars (a constant star formation rate at ages of 1.1-11.6
  Gyr) with solar metallicity and a velocity dispersion of 200 km/s. It is only fit if there
  are enough data redward of 4000 Angstroms (z < 1.4, approximately), and it is dropped unless
  it decreases chi-squared by at least 9.
* **Hot and warm dust**, modeled as blackbodies with temperatures of 1200 K and 400 K, which
  are approximately the median values of luminous quasars (`Hernán-Caballero et al. 2016`_).

As in ``fastspec``, a smooth continuum is then fit to the residuals, separately in each
camera. If an emission line or a trough covers the end of a camera, then the smooth continuum
is a straight line across the masked pixels of both cameras, plus the difference in their flux
calibrations. This is measured where the cameras overlap, because there the lines and the
absorption are the same in both. If this difference is implausibly large (more than 25% of the
continuum), e.g., because of bad pixels, then the cameras are not connected, and the smooth
continuum is held constant in each one.

When using the results, note that:

* **Photometry.** The optical photometry only sets the aperture correction, because quasars
  vary and their emission lines affect the colors. The infrared photometry (*W1-W4*) mostly
  constrains the dust. *W1* and *W2* alone cannot constrain both blackbodies, so there is a
  broad prior on their ratio. It is centered on a warm-to-hot luminosity ratio of 0.65, from
  the median of the same quasars.
* **Lyman-alpha forest.** Pixels blueward of Lyman-alpha are not used to fit the
  continuum. The model there is the power law, multiplied by the mean transmission of the
  intergalactic medium. The smooth continuum is also added, but it is an extrapolation.
* **Absorption** is masked when fitting the continuum and the emission lines; see
  :ref:`fastqso absorption`.
* **Attenuation.** Everything except the host galaxy and the dust emission is attenuated, with
  TAUV between zero and one. A power law alone cannot describe the curvature of the continuum of
  most quasars, so TAUV is not necessarily a measurement of the dust. It is also correlated with
  PL_SLOPE, which is the slope *before* attenuation, so do not interpret either one alone; in
  particular, PL_SLOPE cannot be compared with the slope of a power law without attenuation.
  The fluxes are *not* corrected for it. TAUV is zero at z > 2.2, where there is too little of
  the spectrum redward of Lyman-alpha to separate it from PL_SLOPE. Use ``--tauv-bounds 0 0`` for
  no attenuation at any redshift.
* **Flux calibration.** Unlike in ``fastspec``, there is no :ref:`flux-calibration
  uncertainty<flux calibration notes>` by default, i.e., FLUXCAL is zero. The tilt would be
  degenerate with the slope of the power law and TAUV, and in bright quasars it can be much
  larger than the nominal 5%, which biases these parameters and has to be corrected by the
  smooth continuum. Use ``--fluxcal-uncertainty`` to include it.
* **Iron without enough data.** The UV iron needs 500 good pixels at 2200-3600 Angstroms, and
  the optical iron needs the same at 4434-4684 and 5100-5400 Angstroms, which is usually not the
  case at z > 1.2. Otherwise, it is tied to the other one with the typical ratio,
  FE_OPT_FLUX / FE_UV_FLUX = 0.13 before attenuation, and its inverse variance is zero.
* **Host galaxy.** There are no young stars, because they are nearly degenerate with the power
  law, so this is not a measurement of the stellar population. The age is also fixed, although
  these stars are older than the universe at high redshift. The aperture correction is the same
  as for the quasar, but the host galaxy is more extended, so its total flux is
  underestimated.
* **Broad H-delta, H-epsilon, and H8.** The smooth continuum absorbs part of these lines,
  which are blended with each other, so their fluxes are too low and can be significantly
  negative (e.g., H8 in about 30% of luminous quasars at z = 0.6-0.95). Do not use them to
  measure Balmer decrements.

.. _fastqso specphot:

SPECPHOT Columns
================

These columns replace the ones for the stars, i.e., COEFF and all the columns after it. All
the fluxes are in the observed frame, corrected for Galactic extinction and for absorption by
the intergalactic medium, and scaled to the total flux using the aperture correction. They are
not corrected for the attenuation by dust in the quasar (TAUV). To do so, multiply, e.g.,
PL_FLUX by ``exp(TAUV * (3000 / 5500)**DUST_SLOPE)``.

.. rst-class:: columns

==================== ======= ============================= ============================================
Name                 Type    Units                         Description
==================== ======= ============================= ============================================
            PL_SLOPE float32                               Slope of the power law before attenuation, :math:`\alpha`, where :math:`F_{\nu} \propto \nu^{\alpha}`.
       PL_SLOPE_IVAR float32                               Inverse variance of PL_SLOPE.
             PL_FLUX float32  1e-17 erg / (Angstrom cm2 s) Flux density of the power law at 3000 Angstroms in the rest frame.
        PL_FLUX_IVAR float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of PL_FLUX.
          FE_UV_FLUX float32           1e-17 erg / (cm2 s) Flux of the iron emission between 2250 and 2650 Angstroms in the rest frame.
     FE_UV_FLUX_IVAR float32          1e+34 cm4 s2 / erg2  Inverse variance of FE_UV_FLUX; zero if it is tied to FE_OPT_FLUX.
         FE_OPT_FLUX float32           1e-17 erg / (cm2 s) Flux of the iron emission between 4434 and 4684 Angstroms in the rest frame.
    FE_OPT_FLUX_IVAR float32          1e+34 cm4 s2 / erg2  Inverse variance of FE_OPT_FLUX; zero if it is tied to FE_UV_FLUX.
            FE_SIGMA float32                        km / s Gaussian width of the iron emission.
       FE_SIGMA_IVAR float32                      s2 / km2 Inverse variance of FE_SIGMA; zero if it is fixed.
     BALMERCONT_FLUX float32  1e-17 erg / (Angstrom cm2 s) Flux density of the Balmer continuum at 3000 Angstroms in the rest frame.
BALMERCONT_FLUX_IVAR float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of BALMERCONT_FLUX.
      HOST_FLUX_4200 float32  1e-17 erg / (Angstrom cm2 s) Flux density of the host galaxy at 4200 Angstroms in the rest frame.
 HOST_FLUX_4200_IVAR float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of HOST_FLUX_4200.
      HOST_FLUX_5100 float32  1e-17 erg / (Angstrom cm2 s) Flux density of the host galaxy at 5100 Angstroms in the rest frame.
 HOST_FLUX_5100_IVAR float32 1e+34 cm4 Angstrom2 s2 / erg2 Inverse variance of HOST_FLUX_5100.
        HOTDUST_FLUX float32           1e-17 erg / (cm2 s) Bolometric flux of the hot (1200 K) dust.
   HOTDUST_FLUX_IVAR float32          1e+34 cm4 s2 / erg2  Inverse variance of HOTDUST_FLUX.
       WARMDUST_FLUX float32           1e-17 erg / (cm2 s) Bolometric flux of the warm (400 K) dust.
  WARMDUST_FLUX_IVAR float32          1e+34 cm4 s2 / erg2  Inverse variance of WARMDUST_FLUX.
                TAUV float32                               *V*-band optical depth, or curvature of the continuum; see :ref:`fastqso continuum`.
           TAUV_IVAR float32                               Inverse variance of TAUV; zero if it is fixed.
       HOST_COEFF[5] float32  1e-17 erg / (Angstrom cm2 s) Contribution of each stellar template to HOST_FLUX_4200 (only one is used for now).
          DUST_SLOPE float32                               Power-law slope of the dust attenuation curve, which is always fixed.
       NPIX_ABSORBED   int32                               Number of masked pixels with absorption; see :ref:`fastqso absorption`.
==================== ======= ============================= ============================================

* **Components without data.** If a component is not fit, its flux and inverse variance are
  both zero. If it is fit but not needed, its flux is zero but its inverse variance is not.
* **Luminosities.** The LOGL and LOGLNU columns are only from the power law, i.e., they do not
  include the iron emission, Balmer continuum, or host galaxy. So, **do not subtract the host
  galaxy from LOGL_5100**, e.g., to estimate black hole masses.
* **HOST_FLUX_5100** is a constant multiple of HOST_FLUX_4200, because there is only one stellar
  population, so they are not independent. At z > 0.93, it is not in the spectrum.
* **Minimum uncertainties** are 0.01 for PL_SLOPE and TAUV, 50 km/s for FE_SIGMA, and 0.1% of
  the power law for the fluxes. See :ref:`Uncertainties<uncertainty notes>`.

.. _fastqso lines:

Emission Lines
==============

The lines are the same as :ref:`in fastspec<emission line notes>`, including the optional
[OIII] wings, with these differences:

* **OI_1304** and **HEII_1640**. OI 1304 is weak and often affected by absorption, so inspect
  any detections. It is not masked when fitting the continuum, because there are few other
  pixels between Lya and CIV, so the smooth continuum can absorb part of its flux.
* **Broad UV lines** have priors on their velocity shift and width which are centered on
  typical values for quasars, and narrower limits for the weak lines. HEII_1640 and ALIII_1857
  are blended with CIV and CIII], and are often at one of their limits (46% and 11% of the
  lines detected at 5 sigma in a test sample), so check their widths and velocity shifts.
* **CIV_1549_WING**, an optional second component of CIV 1549, because the line is often
  asymmetric or more peaked than a Gaussian. It is tested like the :ref:`[OIII]
  wings<multiple components notes>`; the results are in ``DELTA_CIV_WINGCHI2``,
  ``DELTA_CIV_WINGNDOF``, and ``CIV_WING_SNR``. The wing can be on either side of the
  line, and be narrower or broader.
* **HEII_4686** is a single narrow line, as in ``fastspec``. It is next to strong iron emission,
  so inspect any detections, including negative ones.
* **Weak lines.** HeI 4471, 6678, and 7065, [NII] 5755, [SIII] 6312, 9069, and 9532, [ArIII] 7135
  and 7751, and [OII] 7320 and 7330 are not fit, because they are rarely detected in quasars.
* **Broad Balmer lines** are always fit, unlike in ``fastspec``, so use their signal-to-noise
  ratios to find the ones which are detected. The minimum width is 425 km/s (sigma), i.e., a
  FWHM of 1000 km/s. ``DELTA_LINECHI2``, ``DELTA_LINENDOF``, and ``BROAD_SNR`` are still
  relative to a model with only narrow lines, but only at H-alpha, H-beta, and H-gamma, so
  they are zero if none of these is in the spectrum.
* **Narrow lines** all have the same velocity and width, including the core of [OIII] if it has a
  wing. These are measured from the forbidden lines (but not [NII] or [OIII] 4363), and are then
  held fixed to fit the lines which are blended with broad lines or iron: narrow Balmer, HeI
  5876, HeII 4686, [NII], and [OIII] 4363. If they were fit together, the narrow Balmer lines
  would become broader to fit the peak of the broad lines, which are not exactly Gaussian.
* **Narrow Balmer lines** cannot be negative, and are only kept if they improve the fit at 4 sigma
  and if the width (sigma) of the forbidden lines is less than 500 km/s; if these are broader,
  e.g., from an outflow, the two Balmer components cannot be separated. Otherwise, their amplitudes and fluxes are zero, and the inverse variances of the fluxes (e.g.,
  HBETA_FLUX_IVAR) are for a line with the same width as the other narrow lines, for upper
  limits. These do not include the uncertainty of the broad lines. The decrease in chi-squared,
  the number of additional parameters, and the signal-to-noise ratio per pixel are in
  ``DELTA_NARROW_BALMERCHI2``, ``DELTA_NARROW_BALMERNDOF``, and ``NARROW_BALMER_SNR``.
* **CIV_1549_TOTAL**, the sum of the two components, or just the main one if there is no
  wing: ``CIV_1549_TOTAL_FLUX``, ``CIV_1549_TOTAL_VSHIFT``, ``CIV_1549_TOTAL_FWHM``, and their
  inverse variances. Use these instead of the separate components, which are not well
  defined.

The lines are set in ``emline-constraints-qso.yaml``; use ``--constraintsfile`` to choose a
:ref:`different list<custom line list>`. The weaker UV lines have a narrower mask than the
strong ones, so that there are enough pixels left to fit the continuum.

.. _fastqso absorption:

Absorption
==========

Many quasars have narrow absorption lines or broad absorption troughs, often on top of the
emission lines. These pixels are masked, not modeled:

#. Fit the spectrum, and find the absorption relative to the continuum.
#. Find any absorption relative to the continuum plus the emission lines, and fit the
   spectrum again. Repeat this up to twice if there are many new pixels.
#. Fit the spectrum with the final mask, including the Monte Carlo realizations.

Narrow lines are masked anywhere between 1205 and 2900 Angstroms in the rest frame,
and broad troughs within 25,000 km/s blueward of NV, SiIV, CIV, AlIII, and MgII. The
absorption must be deeper than 25% and have a significance of at least 5 sigma.

The ABSORPTION extension has the masked wavelengths. Unlike the other tables, there is one
row for each **interval** of wavelength, so an object can have any number of rows, including
none.

.. rst-class:: columns

======== ======= ============= ============================================
Name     Type    Units         Description
======== ======= ============= ============================================
TARGETID   int64               Unique target ID.
 WAVEMIN float32      Angstrom First masked wavelength in the observed frame.
 WAVEMAX float32      Angstrom Last masked wavelength in the observed frame.
TYPEBITS   int16               How it was found (sum of): 1=narrow line, 2=broad trough, 4=only after fitting the emission lines.
      EW float32      Angstrom Equivalent width in the rest frame, relative to the best-fitting continuum and emission lines; positive for absorption.
 EW_IVAR float32 1 / Angstrom2 Inverse variance of EW, not including the uncertainty of the model.
======== ======= ============= ============================================

The table starts with the same columns which identify the object as in the other extensions
(e.g., SURVEY, PROGRAM, and HEALPIX, in addition to TARGETID). The wavelengths are rounded to
single precision, so allow for a small difference (e.g., 0.1 Angstroms) when comparing them
with the wavelengths of the spectrum. To read the table, use::

   from fastspecfit.io import read_fastspecfit, select_absorption

   cat = read_fastspecfit('fastqso.fits', read_absorption=True)
   absorption = select_absorption(cat.absorption, cat.meta[0]) # one object

When using the results, note that:

* **Goodness of fit.** Masked pixels are not included in any chi2, so use NPIX_ABSORBED as well
  as CHI2 to find objects with unreliable results.
* **Boxcar fluxes** of the emission lines (e.g., CIV_1549_BOXFLUX) use the best-fitting model in
  the masked pixels.
* **Dropped lines.** A line is dropped, i.e., has a flux of zero, if less than 25% of its
  best-fitting profile is on unmasked pixels. This is common for Lyman-alpha in
  broad-absorption-line quasars because of NV. Any flux in the unmasked pixels is then not in the
  model, which increases CHI2 but not CHI2_LINE.
* **Low significance.** The first estimate of the model is used to find the absorption, so some of
  the intervals are not significant relative to the final model; use EW and EW_IVAR to
  select the ones which are.
* **Forest.** The emission lines are only fit redward of 1205 Angstroms in the rest frame. The
  Lyman-alpha forest is not in this table.

.. _`Hernán-Caballero et al. 2016`: https://arxiv.org/abs/1605.04867
.. _`Kovačević et al. 2014`: https://scixplorer.org/abs/2014AdSpR..54.1347K/abstract
.. _`PyNeb`: https://github.com/Morisset/PyNeb_devel
.. _`issue #370`: https://github.com/desihub/fastspecfit/issues/370
