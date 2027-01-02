.. _changes:

==========
Change Log
==========

Starting with 3.7.1, version numbers follow the :ref:`versioning policy
<versioning policy>` at the bottom of this page.

4.2.0 (not released yet)
------------------------

* Extend the DESI iron template of ``fastqso`` to 1450-6240 Angstroms, with narrower
  lines; see :ref:`iron templates`. Also, fit for the attenuation (TAUV) at z < 2.2,
  measure the iron width of more quasars, and do not include the flux-calibration
  uncertainty by default. The ``fastqso`` fluxes are no longer corrected for TAUV. Use
  version 4.3.0 of the templates by default, which does not change the results of the
  other modes [`PR #372`_].

* Connect the smooth continuum of adjacent cameras in ``fastspec``, as in ``fastqso``,
  if there is a strong emission line where they overlap. Also, fit 30% faster (50% in
  ``fastphot``); merge samples with more than one survey; and read the random seeds from
  ``--samplefile`` if using ``mpi-fastspecfit --input-seeds`` [`PR #366`_].

* Update the priors and limits of the UV lines, and tie HeII 4686 to the other narrow
  lines. In ``fastqso``, also measure the narrow-line widths without the narrow Balmer
  lines, which are no longer fit if the others are broader than 500 km/s, and remove
  the broad HeII 4686 component; see :ref:`fastqso lines` [`PR #365`_].

* Improve the continuum model of ``fastqso``: add the host galaxy, fit the UV and
  optical iron separately, and use a new iron template measured from DESI quasars; see
  :ref:`iron templates`. Use version 4.2.0 of the templates by default, which does not
  change the results of the other modes [`PR #364`_].

* Improve ``fastqso``: mask absorption when fitting the emission lines, and write it to
  a new ``ABSORPTION`` extension; add the high-order Balmer lines to the continuum;
  always fit the broad Balmer lines; and fit fewer weak lines [`PR #363`_].

* Add an experimental mode for quasars, ``fastqso``; see :ref:`fastqso datamodel`.
  Also, move the columns for the stars,
  including ``COEFF``, to the end of the ``SPECPHOT`` table [`PR #361`_].

* Fit an optional wing to the [OIII] 4959,5007 doublet by default, which adds the
  ``OIII_4959_WING`` and ``OIII_5007_WING`` columns; if there is a wing,
  ``OIII_5007_FLUX`` is only the flux of the core. Use ``--no-optional-lines`` for
  the previous behavior. Also, require a 4-sigma improvement for the broad Balmer
  lines, set their limits in the constraints file instead of with
  ``--minsnr-balmer-broad``, which was removed, and do not measure the line
  moments by default. The versioning policy is also more flexible
  [`PR #359`_].

* Allow any number of components of each emission line in the constraints file,
  with optional tests of whether they are needed; see :ref:`custom line list`.
  Add the ``BROAD_SNR`` column [`PR #356`_].

.. _`PR #356`: https://github.com/desihub/fastspecfit/pull/356
.. _`PR #359`: https://github.com/desihub/fastspecfit/pull/359
.. _`PR #361`: https://github.com/desihub/fastspecfit/pull/361
.. _`PR #363`: https://github.com/desihub/fastspecfit/pull/363
.. _`PR #364`: https://github.com/desihub/fastspecfit/pull/364
.. _`PR #365`: https://github.com/desihub/fastspecfit/pull/365
.. _`PR #366`: https://github.com/desihub/fastspecfit/pull/366
.. _`PR #372`: https://github.com/desihub/fastspecfit/pull/372

4.1.0 (2026-12-29)
------------------

* Fix the line mask when a line has no good pixels, which changes the results
  for about 0.3% of objects [`issue #339`_].

* Use version 4.0.0 of the templates by default, still at solar metallicity.
  The nebular continuum is about 20% stronger, which hardly changes the
  results for BGS galaxies and LRGs but slightly changes the physical
  properties of ELGs, and changes those of quasars more [`PR #355`_].

* Read and build templates with a new file layout (version 4.0.0), which has
  separate stars, nebular emission, and dust emission on a grid of
  metallicities. See :ref:`templates` [`PR #354`_].

* Use one general solver for all the continuum fits, which is about 40%
  faster and occasionally finds a better solution but otherwise hardly
  changes the results, and add the ``--fit-dust-slope`` and
  ``--dust-slope-bounds`` options and ``DUST_SLOPE`` column to fit the slope
  of the dust attenuation curve, which is fixed by default [`PR #353`_].

* Correct the dust emission spectrum in version 2.3.0 of the templates,
  which makes the models brighter in W3 and W4 but hardly changes the
  other measurements; add ``--update-dust`` to ``build-templates``
  [`PR #351`_].

* Include a correlated, 5% flux-calibration uncertainty when jointly
  fitting spectra and photometry, which changes the ages, stellar
  masses, and dust attenuation; use ``--fluxcal-uncertainty 0`` for
  the previous behavior [`PR #348`_].

* Add the Tractor ``FRACFLUX`` columns, and by default do not fit
  infrared photometry which is contaminated by neighboring sources;
  the new ``PHOT_FITBITS`` column records which bandpasses were fit
  [`PR #346`_].

* Add ``fastbayes``, an experimental, standalone module and script for
  fitting broadband photometry with a grid of models; it is not one of
  the regular fitting modes, and its interface and output columns may
  change [`PR #276`_].

.. _`issue #339`: https://github.com/desihub/fastspecfit/issues/339
.. _`PR #276`: https://github.com/desihub/fastspecfit/pull/276
.. _`PR #346`: https://github.com/desihub/fastspecfit/pull/346
.. _`PR #348`: https://github.com/desihub/fastspecfit/pull/348
.. _`PR #351`: https://github.com/desihub/fastspecfit/pull/351
.. _`PR #353`: https://github.com/desihub/fastspecfit/pull/353
.. _`PR #354`: https://github.com/desihub/fastspecfit/pull/354
.. _`PR #355`: https://github.com/desihub/fastspecfit/pull/355

4.0.0 (2026-12-27)
------------------

* Remove the ``INIT_BALMER_BROAD`` column, and do not fit broad Balmer lines
  in the HII-region line list.

* Only measure equivalent widths where the continuum signal-to-noise
  ratio is at least 1.0, drop OI 1304 and HeII 1640 from the default
  line list, and tie the kinematics of NV 1240 to Lya [`PR #337`_].

* Add tools for validating new versions; see :ref:`validation` [`PR #336`_]:

  * Define a sample of 173,000 DR2/Loa targets, and add scripts to fit it.
  * New script ``check-fast-catalog``, which looks for unreliable emission lines and
    suspicious values.
  * Rewrite ``compare-fast-vacs``, which now counts the lines gained and lost and
    lists the largest differences; its command-line options have changed.
  * Add a ``--version`` option to all the main scripts.
  * Document additional known issues in the DR2/v2.0 and DR1/v4.0 catalogs.

* Prepare for the 4.0.0 production runs [`PR #335`_]:

  * Read whole FITS tables, which makes gathering the metadata ten times faster on
    the NERSC compute nodes.
  * ``parse-fast-logs`` writes a full summary of the performance of a production.
  * Update the walltime estimates in ``generate-fast-slurm``, and fix jobs with
    overlapping files when using ``--njobs``.

* Update the emission-line lists and constraints [`PR #334`_]:

  * Fit SiIV+OIV] 1399 and CIII]+SiIII] 1908 as blends; add [NeIII] 3968,
    [OI] 6364, HeI 6678, HeI 7065, and [ArIII] 7751; and fit HeII 4686 as a
    narrow line.
  * Fix the MgII ratio, and define every ``*_DOUBLET_RATIO`` column the same way,
    which inverts the [OIII], [NII], and [OII] 7320,30 ratios.
  * Allow doublets to shift as pairs in the final line-fitting pass, and update the
    priors on the broad UV lines.
  * Fix the units of the luminosity and continuum-flux inverse variances.

* Set which emission lines are fit in the constraints file, using a single line
  table; custom line tables and constraints files need to be updated
  [`PR #333`_].
* Support Legacy Surveys DR11 photometry, and clean up the uncertainties and
  absolute magnitudes [`PR #331`_]:

  * Set minimum uncertainties for ``TAUV``, ``AGE``, ``SFR``, and
    ``DN4000_MODEL``, and always write their best-fitting values.
  * Remove the z=1.0 DECam absolute magnitudes.
  * New ``KCORR*_OBSBAND_*`` columns with the observed bandpass used to derive
    each absolute magnitude.

* Write the merged catalogs in HDF5 format [`PR #328`_]:

  * Five catalogs (``sv``, ``special``, and ``main-{bright,dark,backup}``), each
    divided into row-matched files; ``read_fastspecfit`` reads both formats.
  * Round the measurements to a precision set in the data model.
  * Remove the ``--mergeall`` options; use ``--merge-format fits`` for FITS files.

* Store the smooth continuum and make the ``MODELS`` extension optional
  [`PR #325`_]:

  * New ``SMOOTHKNOTS_{B,R,Z}`` and ``SMOOTHCOEFF_{B,R,Z}`` columns.
  * New function ``fastspecfit.models.build_models`` to build the best-fitting
    model spectra from a catalog; only write ``MODELS`` with ``--write-models``.
  * ``fastqa`` gets the templates, cosmology, and other non-default fitting
    options from the catalog header; record the cosmology in the header.

* Generalize the fitting modes in preparation for new ones [`PR #323`_]:

  * ``read_fastspecfit`` returns an object instead of a tuple.
  * Replace the ``RCHI2*`` columns with the chi-squared, number of data points,
    and number of free parameters of each fit.
  * Replace the ``fastphot`` and ``fitstack`` arguments with ``mode``, and add a
    ``FITMODE`` header keyword.
  * ``mpi-fastspecfit`` accepts all the fitting options, and no longer ignores
    ``--input-seeds``, ``--nmonte 0``, and ``--seed 0``.
  * Fix ``--input-seeds`` being assigned to the wrong objects when used with
    ``--input-redshifts``.

* Estimate most Monte Carlo uncertainties using percentiles instead of the
  variance [`PR #322`_].
* Remove the ``LINENAME_FLUX_LIMIT`` columns and add a public function,
  ``fastspecfit.emlines.line_flux_error`` [`PR #320`_].
* Allow emission lines to be negative by default, and only adopt the final
  line-fitting pass if it significantly improves the fit [`PR #319`_].
* Much faster velocity dispersion solver; estimate ``VDISP_IVAR`` using
  percentiles; fix the velocity dispersion used in the QA [`PR #318`_].
* Faster and better-converged emission-line fitting, with weak priors on the
  line kinematics; limit the MgII doublet ratio to 1-2 [`PR #316`_].
* Move the web-app to `moustakas/fastspecfit-webapp`_ [`PR #313`_].
* ``LINENAME_VSHIFT`` (and the ``vshift`` bounds) are now rest-frame
  velocities [`PR #307`_].

.. _`PR #307`: https://github.com/desihub/fastspecfit/pull/307
.. _`PR #313`: https://github.com/desihub/fastspecfit/pull/313
.. _`PR #316`: https://github.com/desihub/fastspecfit/pull/316
.. _`PR #318`: https://github.com/desihub/fastspecfit/pull/318
.. _`PR #319`: https://github.com/desihub/fastspecfit/pull/319
.. _`PR #320`: https://github.com/desihub/fastspecfit/pull/320
.. _`PR #322`: https://github.com/desihub/fastspecfit/pull/322
.. _`PR #323`: https://github.com/desihub/fastspecfit/pull/323
.. _`PR #325`: https://github.com/desihub/fastspecfit/pull/325
.. _`PR #328`: https://github.com/desihub/fastspecfit/pull/328
.. _`PR #331`: https://github.com/desihub/fastspecfit/pull/331
.. _`PR #333`: https://github.com/desihub/fastspecfit/pull/333
.. _`PR #334`: https://github.com/desihub/fastspecfit/pull/334
.. _`PR #335`: https://github.com/desihub/fastspecfit/pull/335
.. _`PR #336`: https://github.com/desihub/fastspecfit/pull/336
.. _`PR #337`: https://github.com/desihub/fastspecfit/pull/337
.. _`moustakas/fastspecfit-webapp`: https://github.com/moustakas/fastspecfit-webapp

3.8.0 (2026-12-22)
------------------

* Fix ``--mp`` runs which could hang forever at NERSC, and raise an
  exception if a multiprocessing worker dies; require Python 3.10 or
  later [`PR #312`_].
* Fix systematic errors in the emission-line measurements, model
  spectra, synthesized photometry, and ``DN4000`` due to masked pixels
  [`PR #311`_].
* Miscellaneous bug fixes [`PR #309`_]:

  * Compute ``AGE`` as a light-weighted (at rest-frame 5500 Angstrom) age, as
    documented.
  * Compute ``FLUX_LIMIT`` as the one-sigma flux uncertainty at fixed line
    kinematics, which was underestimated by a factor of several, and fix its
    units (``1e-17 erg / (cm2 s)``).
  * Add unit tests for merging catalogs.

.. _`PR #309`: https://github.com/desihub/fastspecfit/pull/309
.. _`PR #311`: https://github.com/desihub/fastspecfit/pull/311
.. _`PR #312`: https://github.com/desihub/fastspecfit/pull/312

3.7.0 (2026-12-13)
------------------

* Fix ``DN4000_IVAR`` in the camera overlaps and its overall normalization;
  correct the camera-coadded spectrum (and thereby ``DN4000`` and
  ``FLUX_SYNTH_*``) for Galactic extinction; do not require the MgII
  afterburner file to update QSO redshifts [`PR #306`_].
* New ``fastspecfit.stacking`` module for generating stacked spectra
  [`PR #305`_]:

  * Weighted-mean stacks, including their resolution matrix, in the format
    expected by ``stackfit``.
  * ``stackfit`` now requires a resolution matrix (``RES``) with at least 11
    diagonals; previously, the emission-line fluxes of stacks without one
    were underestimated by 36%.
  * ``stackfit`` raises an exception if the input spectra have non-finite values.
  * Document ``stackfit`` and fix the axis labels of its ``fastqa`` figures.

* Optionally allow negative emission lines; fix template convolution
  edge effects [`PR #297`_].
* Replace the sliding-window smooth continuum with a per-camera cubic
  B-spline with fixed knots [`PR #293`_]:

  * New ``--smooth-knot-spacing`` command-line argument (default 800
    Angstrom), which replaces ``--smooth-window`` and ``--smooth-step``.
  * Replace the ``SMOOTHCORR_{B,R,Z}`` output columns with
    ``DELTA_SMOOTHCHI2_{B,R,Z}``, ``DELTA_SMOOTHNDOF_{B,R,Z}``, and
    ``SMOOTHRMS_{B,R,Z}``, and the ``SMWINDOW`` and ``SMSTEP`` header
    keywords with ``SMKNOTS``.
  * ``fastqa`` uses the previous algorithm for older catalogs.

* Add ``--tauv-bounds`` as a new command-line argument and MC the
  smooth-continuum correction [`PR #292`_].
* Miscellaneous emission-line updates [`PR #289`_]:

  * Rename the mislabeled ``H6`` and ``H6_BROAD`` lines (and output columns)
    to ``H8`` and ``H8_BROAD``; older catalogs are transparently updated on
    read.
  * Derive the doublet-ratio output columns from the line-list and
    constraints files rather than hard-coding them.
  * Update the [SIII] 9069,9532 rest wavelengths.
  * In the HII line-list, add [FeIII] 4658,4986, update the He I 5016
    wavelength, and fit (rather than fix) the [NII], [OIII], and [OII]
    7320,7330 doublet ratios.
  * New ``fastqa`` options ``--cutout-width``, ``--cutout-layer``, and
    ``--cutout-pixscale``.

* New ``Loa`` and ``Iron`` VACs [`PR #281`_].

.. _`PR #293`: https://github.com/desihub/fastspecfit/pull/293
.. _`PR #292`: https://github.com/desihub/fastspecfit/pull/292
.. _`PR #289`: https://github.com/desihub/fastspecfit/pull/289
.. _`PR #281`: https://github.com/desihub/fastspecfit/pull/281
.. _`PR #297`: https://github.com/desihub/fastspecfit/pull/297
.. _`PR #305`: https://github.com/desihub/fastspecfit/pull/305
.. _`PR #306`: https://github.com/desihub/fastspecfit/pull/306

3.6.1 (2026-08-07)
------------------

* Minor bug fix in ``photometry.gather_tractorphot`` [`PR #280`_].
* Switched to ``2.2.0`` templates with ``R=3000`` in lieu of the
  ``3.0.x`` templates (with ``R=10000``) used in ``3.6.0`` [`PR
  #279`_].
* New LCDM cosmology class and CLI; re-organized ``argparse`` help
  messages [`PR #278`_].
* More flexible ``build-templates`` script and improved header
  metadata [`PR #277`_].

.. _`PR #280`: https://github.com/desihub/fastspecfit/pull/280
.. _`PR #279`: https://github.com/desihub/fastspecfit/pull/279
.. _`PR #278`: https://github.com/desihub/fastspecfit/pull/278
.. _`PR #277`: https://github.com/desihub/fastspecfit/pull/277

3.6.0 (2026-07-25)
------------------

* Faster continuum fitting and I/O by caching the SFD dust map [`PR
  #275`_].
* Support analysis of mini-specprod datasets [`PR #274`_].
* Dynamically split ``FASTSPEC`` HDU into an additional ``MORELINES``
  HDU [`PR #273`_].
* Switch to new default templates (version 3.0.0) built from a
  higher-resolution (``R=10000``) C3K library [`PR #271`_].
* Pass ``constraintsfile`` argument to ``fastqa`` [`PR #270`_].
* New unit test and documentation of external photometric catalog
  "mode" [`PR #269`_].

.. _`PR #275`: https://github.com/desihub/fastspecfit/pull/275
.. _`PR #274`: https://github.com/desihub/fastspecfit/pull/274
.. _`PR #273`: https://github.com/desihub/fastspecfit/pull/273
.. _`PR #271`: https://github.com/desihub/fastspecfit/pull/271
.. _`PR #270`: https://github.com/desihub/fastspecfit/pull/270
.. _`PR #269`: https://github.com/desihub/fastspecfit/pull/269

3.5.0 (2026-06-16)
------------------

* Fix ``VDISP_IVAR`` bug; lower ``VDISP_BOUNDS`` floor to 50 km/s;
  increase chi2 scan to 6 grid points; use a vdisp-mstar scaling
  relation to estimate ``VDISP``; new unit tests [`PR #267`_].
* Correct ``VDISP`` to intrinsic by adding the C3K template resolution
  (~42.4 km/s) in quadrature and tighten ``can_compute_vdisp`` red-end
  threshold to 4900 Å (z ≲ 1.0). Guard ``TAUV_IVAR`` and
  ``DN4000_MODEL_IVAR`` against float32 overflow [`PR #265`_].
* Fix ``WISE_VAR_QSO`` redshift update to require the QuasarNet
  confidence threshold (matching
  ``LSS.qso_cat_utils.qso_catalog_maker``); also update ``ZERR`` and,
  for DR2 and later productions, ``ZWARN`` [`PR #264`_].
* Add ``dt`` (age bin width) to template ``METADATA`` and compute the
  continuum-based ``SFR`` averaged over the most recent 100 Myr; bump
  templates to ``2.1.0`` [`PR #262`_].
* Support new hierarchical healpixels (``uniqpix``) used for the first
  time in the ``Matterhorn`` (DR3) spectroscopic production [`PR
  #261`_].

.. _`PR #267`: https://github.com/desihub/fastspecfit/pull/267
.. _`PR #265`: https://github.com/desihub/fastspecfit/pull/265
.. _`PR #264`: https://github.com/desihub/fastspecfit/pull/264
.. _`PR #262`: https://github.com/desihub/fastspecfit/pull/262
.. _`PR #261`: https://github.com/desihub/fastspecfit/pull/261

3.4.3 (2026-06-06)
------------------

* VAC documentation overhaul: reorganize by data release; add Iron/fastphot
  and Loa/DR2 VAC pages; replace inaccurate QSO-redshift code block with
  prose [`PR #260`_].
* Propagate ``--constraintsfile`` through ``mpi-fastspecfit``. Exclude
  amplitude-constrained doublet pairs from kinematic relaxation in the
  final optimization pass and update the default narrow-only
  final-pass configuration to ``free_sigma: false`` [`PR #259`_].

.. _`PR #260`: https://github.com/desihub/fastspecfit/pull/260
.. _`PR #259`: https://github.com/desihub/fastspecfit/pull/259

3.4.2 (2026-06-03)
------------------

* Introduce YAML-based emission-line constraint system via
  ``data/emline-constraints.yaml`` to define kinematic groups, doublet
  bounds, amplitude constraints, and fitting-strategy parameters;
  enable the final per-line optimization pass by default for
  narrow-only solutions; two new columns: ``DELTA_KINECHI2`` and
  ``DELTA_KINENDOF`` [`PR #257`_].
* Use original resolution matrix for continuum-fitting; major bug fix
  in resolution matrix deconvolution [`PR #256`_].

.. _`PR #257`: https://github.com/desihub/fastspecfit/pull/257
.. _`PR #256`: https://github.com/desihub/fastspecfit/pull/256

3.4.1 (2026-05-26)
------------------

* Production logging and robustness fixes: replace ``desiutil`` logger with a
  custom ``getFastspecLogger()`` and ``_DynamicStdoutHandler`` that follows
  ``stdouterr_redirected`` without being reset by DESI library code; add
  ``_initialize_sc_data_worker()`` to suppress per-object INFO in SLURM logs
  while preserving them interactively; fix spawn-mode ``sc_data``
  ``AttributeError`` by using a module-level pool initializer; fix
  ``mpi-fastspecfit`` always reporting SUCCESS when workers fail; add output
  basename and ``uniqueid`` to WARNING messages for traceability; report
  per-object per-core CPU timing in ``fit_all`` log; replace ``corner``
  dependency with a self-contained ``_corner_plot()`` in ``qa.py``; replace
  dump-all-columns debug print with a curated column subset; suppress repeated
  zero-coefficient WARNING (was firing once per Monte Carlo realization); fix
  ``RuntimeWarning`` from ``log10(0)`` in ``_get_sps_properties`` and
  photometry absmag/kcorr calculations [`PR #254`_].

.. _`PR #254`: https://github.com/desihub/fastspecfit/pull/254

3.4.0 (2026-05-21)
------------------

* Production infrastructure overhaul: hoist ``MPPool`` creation out of the
  per-file loop in ``mpi-fastspecfit`` (templates now loaded once per rank
  rather than once per file); replace ``joblib.Parallel`` with ``MPPool`` for
  ``--mp-per-file`` mode; auto-detect per-file vs per-object parallelism when
  average targets per file is less than ``--mp``; add idempotency guard to
  ``Singletons.initialize()``; fix ``--ignore-photometry`` bug in
  ``build_cmdargs``; add ``bin/generate-fast-slurm`` for balanced Slurm job
  generation; add ``etc/`` production run scripts and READMEs [`PR #253`_].
* Fix position-dependent flux bias in emission-line fitting: replace the
  Buhler per-bin CDF integration forward model with Gaussian point evaluation
  matched to the Gaussian pre-convolution expected by the deconvolved resolution
  matrix; switch reported line flux to the analytic formula
  ``sqrt(2π)·A·λ*·σ/c``; update the Jacobian accordingly; remove dead
  ``norm_cdf``/``norm_pdf`` code; extend unit tests with flux-recovery and
  sub-pixel position-independence checks on a linear-lambda grid [`PR #252`_].
* Performance optimizations: replace TRF continuum optimizer with Variable
  Projection (VARPRO) for all ``fit_vdisp=False`` cases; vectorize the VARPRO
  inner loop (batched phi construction, spectroscopy, and photometry); use loose
  convergence tolerances for Monte Carlo and chi2-scan fits; warm-start Monte
  Carlo emission-line refits from the nominal best-fit values; add
  ``bin/profile-fastspec`` profiling harness [`PR #251`_].
* Add standalone ``build_stellar_continuum`` function and update
  tutorial notebooks to latest code API; add
  ``doc/technote/continuum-modeling.tex`` technote [`PR #232`_].

.. _`PR #253`: https://github.com/desihub/fastspecfit/pull/253
.. _`PR #252`: https://github.com/desihub/fastspecfit/pull/252
.. _`PR #251`: https://github.com/desihub/fastspecfit/pull/251
.. _`PR #232`: https://github.com/desihub/fastspecfit/pull/232

3.3.0 (2026-05-18)
------------------

* Fix ``Inoue14.full_IGM`` returning all-ones when ``lobs`` is an integer
  array; fix MW extinction correction not applied to ``FIBERFLUX`` and
  ``FIBERTOTFLUX`` in the output metadata table; fix ``FIBERTOTFLUX`` writeback
  in ``fastspec_one`` using wrong data source [`PR #249`_].
* Overhaul documentation: replace ``sphinx-toolbox`` with ``sphinx-design``;
  remove stale ``Sphinx<8.2`` pin; expand API docs to include
  ``fastspecfit.emline_fit`` subpackage; rewrite ``install.rst`` with
  simplified laptop setup, ``micromamba`` recommendation, and fleshed-out data
  dependency descriptions; restructure ``running.rst`` around three audience
  tiers; add new ``data.rst`` ("Working with FastSpecFit Data") and
  ``tutorials.rst`` top-level pages [`PR #248`_].
* Add integration tests for ``stackfit`` and ``fastqa``; fix ``stackfit``
  incorrectly requiring dust-map and photometry environment variables; fix
  ``fastqa`` incorrectly requiring ``DESI_SPECTRO_REDUX`` when
  ``--redrockfiles`` is provided; fix ``fastqa`` ``KeyError: 'TARGETID'``
  when running QA on stacked outputs by deriving the ``fitstack`` flag from
  the file header rather than the ``--stackfit`` CLI argument [`PR #247`_].
* Add unit tests for ``emline_fit``, ``resolution``, ``linemasker``, ``continuum``,
  ``emlines``, and ``io`` modules; cache template download in CI; streamline
  Python version matrix [`PR #246`_].
* Rewrite all docstrings to uniform NumPy style for ReadTheDocs rendering [`PR #245`_].
* Deconvolve the resolution matrix before fitting, as recommended
  by S. Koposov and update config files [`PR #244`_].

.. _`PR #249`: https://github.com/desihub/fastspecfit/pull/249
.. _`PR #248`: https://github.com/desihub/fastspecfit/pull/248
.. _`PR #247`: https://github.com/desihub/fastspecfit/pull/247
.. _`PR #246`: https://github.com/desihub/fastspecfit/pull/246
.. _`PR #245`: https://github.com/desihub/fastspecfit/pull/245
.. _`PR #244`: https://github.com/desihub/fastspecfit/pull/244

3.2.1 (2026-03-20)
------------------

* Add `vdisp-nominal` and `vdisp-bounds` optional inputs [`PR #231`_].
* Remove `python<3.13` constraint [`PR #242`_].

.. _`PR #231`: https://github.com/desihub/fastspecfit/pull/231
.. _`PR #242`: https://github.com/desihub/fastspecfit/pull/242

3.2.0 (2025-06-19)
------------------

* Add option to pass the reference to a custom linelist in ``mpi-fastspecfit`` [`PR #225`_].
* Bug due to clip level in ``ivar2var`` function caused poor line fits
  in very small number of strong emission lines. Issue described in
  [`PR #227`_] and bug fixed in [`PR #228`_].
* Make sure upper bound is above the amplitude estimate [`PR #229`_].

.. _`PR #225`: https://github.com/desihub/fastspecfit/pull/225
.. _`PR #227`: https://github.com/desihub/fastspecfit/pull/227
.. _`PR #228`: https://github.com/desihub/fastspecfit/pull/228
.. _`PR #229`: https://github.com/desihub/fastspecfit/pull/229

3.1.5 (2025-03-27)
------------------

* Significant bug fix in how the flux and EW inverse variance
  estimates [`PR #213`_]. Also adds option of merging ``main/dark``
  and ``main/bright`` catalogs by healpix.

.. _`PR #213`: https://github.com/desihub/fastspecfit/pull/213

3.1.4 (2025-02-24)
------------------

* Handle no ``ZWARN_NEW`` in Iron and older specprods; split large
  merge files into separate HDUs [`PR #211`_].

.. _`PR #211`: https://github.com/desihub/fastspecfit/pull/211

3.1.3 (2025-02-01)
------------------

* Eliminate the use of subcommunicators in ``mpi-fastspecfit`` [`PR #210`_].

.. _`PR #210`: https://github.com/desihub/fastspecfit/pull/210

3.1.2 (2025-01-08)
------------------

* A handful more bug fixes [`PR #207`_].
* Miscellaneous bug fixes revealed in Loa/Y3 processing [`PR #206`_].

.. _`PR #206`: https://github.com/desihub/fastspecfit/pull/206
.. _`PR #207`: https://github.com/desihub/fastspecfit/pull/207

3.1.1 (2025-01-05)
------------------

* Miscellaneous bug fixes [`PR #205`_].
* Pure-MPI implementation; new Podman container; bug fixes [`PR #203`_].
* Updated algorithm for updating QSO redshifts [`PR #201`_].
* Progress toward pure-MPI production code [`PR #200`_].
* Fix <1% bias in fluxes and EWs of tied and free doublet ratios [`PR #198`_].
* Backwards incompatible update to the data model; expanded unit tests [`PR #197`_].

.. _`PR #197`: https://github.com/desihub/fastspecfit/pull/197
.. _`PR #198`: https://github.com/desihub/fastspecfit/pull/198
.. _`PR #200`: https://github.com/desihub/fastspecfit/pull/200
.. _`PR #201`: https://github.com/desihub/fastspecfit/pull/201
.. _`PR #203`: https://github.com/desihub/fastspecfit/pull/203
.. _`PR #205`: https://github.com/desihub/fastspecfit/pull/205

3.1.0 (2024-11-21)
------------------

* Update theoretical [NII] 6548,84 and [OIII] 4959,5007 doublet ratios [`PR #195`_].
* Additional cleanups and speedups to the new Monte Carlo code [`PR #194`_].
* Implement a simplified idiom for Monte Carlo iteration [`PR #193`_].
* Merge two multiprocessing loops into one [`PR #192`_].
* Monte Carlo to estimate model parameters [`PR #189`_].
* Fix issues with log level retention [`PR #187`_].

.. _`PR #187`: https://github.com/desihub/fastspecfit/pull/187
.. _`PR #189`: https://github.com/desihub/fastspecfit/pull/189
.. _`PR #192`: https://github.com/desihub/fastspecfit/pull/192
.. _`PR #193`: https://github.com/desihub/fastspecfit/pull/193
.. _`PR #194`: https://github.com/desihub/fastspecfit/pull/194
.. _`PR #195`: https://github.com/desihub/fastspecfit/pull/195

3.0.0 (2024-10-30)
------------------

* Rewrite of the smooth continuum and continuum-flux algorithms [`PR #186`_].
* Miscellaneous bug fixes [`PR #185`_].
* Use Numba-based Resolution implementation with faster multiply.
  Also tweak parameters of continuum least_squares optimizer for
  speed. [`PR #181`_]
* Cache Fourier transforms of the templates for speed [`PR #180`_].
* Update line-list (drop broad HeI lines) and rest wavelengths [`PR #179`_].
* Near-total rewrite of both the continuum and emission-line fitting engines and
  major updates to the organizational infrastructure of the code, all with the
  goal of maximizing speed and accuracy [`PR #177`_].

.. _`PR #177`: https://github.com/desihub/fastspecfit/pull/177
.. _`PR #179`: https://github.com/desihub/fastspecfit/pull/179
.. _`PR #180`: https://github.com/desihub/fastspecfit/pull/180
.. _`PR #181`: https://github.com/desihub/fastspecfit/pull/181
.. _`PR #185`: https://github.com/desihub/fastspecfit/pull/185
.. _`PR #186`: https://github.com/desihub/fastspecfit/pull/186


2.5.2 (2024-04-28)
------------------

* Add support for processing a custom sample with full MPI [`PR #168`_].
* New optional inputs to ``mpi-fastspecfit``: ``--no-smooth-continuum``,
  ``--fphotodir``, and ``--fphotofile``.
* Documentation bug in ``LOGLNU`` definitions (reported by R. Hada).
* Add ``--zmin`` optional argument to ``fastspecfit``.
* Other miscellaneous changes committed directly to `main`.

.. _`PR #168`: https://github.com/desihub/fastspecfit/pull/168

2.5.1 (2024-01-18)
------------------

* Bug fix: handle Lya falling in a masked camera (only for objects at z>5ish).

2.5.0 (2024-01-13)
------------------

* Address stellar mass bias; more constrained broad+narrow fitting; and max
  velocity dispersion increased to 475 km/s (bump template version to 1.3.0)
  [`PR #166`_].

.. _`PR #166`: https://github.com/desihub/fastspecfit/pull/166

2.4.3 (2023-12-03)
------------------

* Expand velocity dispersion grid to 425 km/s and bump the template version to
  1.2.0 [`PR #158`_].
* Handle variable pixel size in camera-overlap region bug [`PR #157`_].
* Fix minor bug that broke the stackfit functionality [`PR #155`_].

.. _`PR #155`: https://github.com/desihub/fastspecfit/pull/155
.. _`PR #157`: https://github.com/desihub/fastspecfit/pull/157
.. _`PR #158`: https://github.com/desihub/fastspecfit/pull/158

2.4.2 (2023-08-30)
------------------

* Fix incorrect syntax synthesizing photometry for highest-redshift targets bug
  [`PR #152`_].

.. _`PR #152`: https://github.com/desihub/fastspecfit/pull/152

2.4.1 (2023-08-23)
------------------

* Just two rounds of emission-line fitting [`PR #151`_].

.. _`PR #151`: https://github.com/desihub/fastspecfit/pull/151

2.4.0 (2023-08-19)
------------------

* Bug fixes and miscellaneous feature requests for next VACs, including modified
  SPS templates and a user-friendly refactor of the K-correction code [`PR #148`_].

.. _`PR #148`: https://github.com/desihub/fastspecfit/pull/148

2.3.0 (2023-08-07)
------------------

* Support non-DR9 photometry via a new photometric configuration file [`PR #133`_].
* Miscellaneous updates and bug fixes ahead of next version of VACs [`PR #145`_].

.. _`PR #133`: https://github.com/desihub/fastspecfit/pull/133
.. _`PR #145`: https://github.com/desihub/fastspecfit/pull/145

2.2.0 (2023-08-02)
------------------

* Allow the Redrock redshift to be overridden [`PR #115`_].
* Code to support fitting stacked spectra [`PR #116`_].
* Bug fix of reversed tied flux ratio of [OII]7320,7330 doublet [`PR #120`_].
* Do not constrain the SPS age by default [`PR #132`_].
* Bug fix of emission-line subtracted Dn(4000) measurement [`PR #135`_].
* Update IGM attenuation coefficients [`PR #136`_].
* Several significant changes [`PR #137`_]:

  * Record the observed-space emission-line amplitude in ``_AMP`` and move the
    model-space amplitude to ``_MODELAMP``.
  * Demand at least 12 pixels to measure the scatter in the pixels under the
    line (therefore ``_AMP_IVAR`` should be more reliable for narrow lines).
  * Major bug fix whereby the model emission-line spectra were not being
    convolved with the resolution matrix.
  * Redefine ``_CHI2`` for an emission line as the observed not reduced chi2.
  * Switch from (deprecated) ``pkg_resources`` to ``importlib``.
  * Updated documentation (data model) and several non-negligible speed-ups.

* Improved modeling of galaxies with broad+narrow line-emission [`PR #142`_]:

.. _`PR #115`: https://github.com/desihub/fastspecfit/pull/115
.. _`PR #116`: https://github.com/desihub/fastspecfit/pull/116
.. _`PR #120`: https://github.com/desihub/fastspecfit/pull/120
.. _`PR #132`: https://github.com/desihub/fastspecfit/pull/132
.. _`PR #135`: https://github.com/desihub/fastspecfit/pull/135
.. _`PR #136`: https://github.com/desihub/fastspecfit/pull/136
.. _`PR #137`: https://github.com/desihub/fastspecfit/pull/137
.. _`PR #142`: https://github.com/desihub/fastspecfit/pull/142

2.1.2 (2023-04-01)
------------------

* Web-app updates needed for Fuji/v2.0 database load [`PR #107`_].
* Get target cutouts using image coadds on-disk [`PR #108`_].
* Initial hooks to fit stacked spectra [`PR #113`_].
* Updated documentation for v2.0 Fujilupe and v1.0 Iron VACs [`PR #114`_].

.. _`PR #107`: https://github.com/desihub/fastspecfit/pull/107
.. _`PR #108`: https://github.com/desihub/fastspecfit/pull/108
.. _`PR #113`: https://github.com/desihub/fastspecfit/pull/113
.. _`PR #114`: https://github.com/desihub/fastspecfit/pull/114

2.1.1 (2023-02-22)
------------------

* Be robust to synthesizing photometry of the highest-redshift targets [`PR #101`_].
* Fix another corner-case crash to the highest-redshift targets [`PR #102`_].
* Do not crash if there are no lines to optimize [`PR #104`_].

.. _`PR #101`: https://github.com/desihub/fastspecfit/pull/101
.. _`PR #102`: https://github.com/desihub/fastspecfit/pull/102
.. _`PR #104`: https://github.com/desihub/fastspecfit/pull/104

2.1.0 (2023-02-17)
------------------

* Tests, bug fixes, and speed-ups of version 2.0.0 [`PR #99`_].

.. _`PR #99`: https://github.com/desihub/fastspecfit/pull/99

2.0.0 (2023-01-23)
------------------

* Support custom coadds, update laboratory line-wavelengths, and fix major EW
  bug [`PR #87`_].
* Refactor fitting engine to not use fnnls or astropy.modeling [`PR #92`_].
* Additional Fujilupe documentation [`PR #93`_].
* Webapp updates to support latest data model [`PR #94`_].
* Joint spectrophotometric fitting and much more [`PR #95`_].
* Additional fujilupe v2.0 updates [`PR #96`_].

.. _`PR #87`: https://github.com/desihub/fastspecfit/pull/87
.. _`PR #92`: https://github.com/desihub/fastspecfit/pull/92
.. _`PR #93`: https://github.com/desihub/fastspecfit/pull/93
.. _`PR #94`: https://github.com/desihub/fastspecfit/pull/94
.. _`PR #95`: https://github.com/desihub/fastspecfit/pull/95
.. _`PR #96`: https://github.com/desihub/fastspecfit/pull/96

1.0.1 (2022-08-11)
------------------

* Additional cleanup needed to finish Fujilupe processing [`PR #78`_].
* Initial Fuji and Guadalupe VAC documentation [`PR #77`_].

.. _`PR #77`: https://github.com/desihub/fastspecfit/pull/77
.. _`PR #78`: https://github.com/desihub/fastspecfit/pull/78

1.0.0 (2022-08-01)
------------------

* Update Docker container and tag all dependencies [`PR #76`_].
* Numerous backwards-incompatible improvements and changes to the code engine
  and data model in preparation for processing Fuji (EDR)+Guadalupe [`PR #69`_].
* Initial set-up of GitHub Actions and unit tests [`PR #61`_].
* Initial version of the web-application [`PR #60`_].
* First round of development work in preparation for Fuji [`PR #55`_].

.. _`PR #55`: https://github.com/desihub/fastspecfit/pull/55
.. _`PR #60`: https://github.com/desihub/fastspecfit/pull/60
.. _`PR #61`: https://github.com/desihub/fastspecfit/pull/61
.. _`PR #69`: https://github.com/desihub/fastspecfit/pull/69
.. _`PR #76`: https://github.com/desihub/fastspecfit/pull/76

0.3 (2022-01-19)
----------------

* Additional updates needed to complete Everest release [`PR #44`_].

.. _`PR #44`: https://github.com/desihub/fastspecfit/pull/44

0.2 (2021-09-04)
----------------

* Major update to support Everest data release [`PR #40`_].

.. _`PR #40`: https://github.com/desihub/fastspecfit/pull/40

0.1 (2021-07-29
----------------

* Fix spectroscopic Dn(4000) calculation bug [`PR #35`_].
* Add UBV rest-frame photometry [`PR #34`_].
* Additional template work [`PR #24`_].
* Initial code to build spectrophotometric templates [`PR #20`_].
* Additional updates needed to finish fitting all of Denali [`PR #18`_].
* First set of updates for Denali data release [`PR #16`_].

.. _`PR #16`: https://github.com/desihub/fastspecfit/pull/16
.. _`PR #18`: https://github.com/desihub/fastspecfit/pull/18
.. _`PR #20`: https://github.com/desihub/fastspecfit/pull/20
.. _`PR #24`: https://github.com/desihub/fastspecfit/pull/24
.. _`PR #34`: https://github.com/desihub/fastspecfit/pull/34
.. _`PR #35`: https://github.com/desihub/fastspecfit/pull/35

0.0.2 (2021-04-10)
------------------

* More flexible line-fitting and data model updates to handle the Cascades data
  release [`PR #15`_].

.. _`PR #15`: https://github.com/desihub/fastspecfit/pull/15

.. _versioning policy:

Versioning Policy
-----------------

Version numbers are MAJOR.MINOR.PATCH, but ``FastSpecFit`` does not follow strict
semantic versioning, because its data model is still being developed.

* A patch release (e.g., 4.1.1) fixes bugs so that the code behaves as
  documented, without adding, removing, renaming, or redefining any
  command-line argument or output column.
* A minor release (e.g., 4.2.0) can add, remove, rename, or redefine
  command-line arguments, output columns, and header keywords, or change an
  algorithm such that the output values change. Every change to the data model
  or the command-line interface is listed in the change log.
* A major release (e.g., 5.0.0) marks a new generation of the code or catalogs,
  at the discretion of the developers.

Each value-added catalog is made with a single tagged version, which is recorded
in its header, and has its own documentation page. Before comparing catalogs
made with different versions, check the change log.

Releases before 4.2.0 used a stricter policy, or (before 3.7.1) none.
