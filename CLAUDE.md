# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

FastSpecFit performs fast spectral energy distribution (SED) modeling and emission-line fitting of [DESI](https://desi.lbl.gov) galaxy spectra and broadband photometry. It is a production astronomy pipeline used by DESI collaborators to generate value-added catalogs.

## Commands

### Installation
```bash
python -m pip install -e ".[test]"      # development install with test deps
python -m pip install -e ".[coverage]"  # with coverage tools
python -m pip install -e ".[doc]"       # with Sphinx documentation tools
```

### Running tests
```bash
pytest                            # run all tests
pytest py/fastspecfit/test/test_fastspecfit.py  # single test file
pytest py/fastspecfit/test/test_fastspecfit.py::test_fastphot  # single test
pytest --cov                      # with coverage
```

Note: The main integration tests (`test_fastphot`, `test_fastspec`) use the template file in `$FTEMPLATES_DIR` if there is one, and otherwise download it (~100 MB) from `data.desi.lbl.gov`. Set `FTEMPLATES_CACHE_DIR` to keep the download between runs.

### Building docs
```bash
sphinx-build -W --keep-going -b html doc doc/_build/html
```

Technical notes (LaTeX) are in `doc/technote/`. Build with `make` in that directory.

### Style check
CI runs `pycodestyle --count py/fastspecfit` (failures allowed); install with `python -m pip install pycodestyle`.

## Required Environment Variables

These must be set before running `fastspec` or `fastphot` (unless the corresponding CLI flags override them); `stackfit` only needs `FTEMPLATES_DIR`:

| Variable | Purpose |
|---|---|
| `DESI_SPECTRO_REDUX` | Root of DESI spectroscopic reduction outputs |
| `DUST_DIR` | Schlegel, Finkbeiner & Davis dust maps |
| `FPHOTO_DIR` | Legacy Survey DR9 broadband photometry |
| `FTEMPLATES_DIR` | Stellar population synthesis template files |

## CLI Entry Points

Defined in `pyproject.toml` and implemented in `py/fastspecfit/fastspecfit.py`:

- `fastspec` — full spectrophotometric fitting (continuum + emission lines)
- `fastphot` — photometry-only continuum fitting
- `fastqso` — like `fastspec`, but with a continuum model and line list for quasars (experimental; see `doc/fastqso.rst` and issue #360)
- `stackfit` — fit stacked/coadded spectra
- `fastqa` — generate QA figures from output catalogs
- `mpi-fastspecfit` (bin script) — MPI parallel execution across many files
- `generate-fast-slurm` (bin script) — generate load-balanced Slurm job scripts
- `parse-fast-logs` (bin script) — summarize the performance of a production from its log files
- `check-fast-catalog` (bin script) — count the detections, troughs, and parameters at a limit of each emission line, and find suspicious values, in one catalog
- `compare-fast-vacs` (bin script) — compare two catalogs or production directories
- `profile-fastspec` (bin script) — profiling tool for fastspec performance
- `build-mini-specprod` (bin script) — subset Redrock/coadd/afterburner/Tractor files for a sample of TARGETIDs into a mini `$DESI_ROOT`-like tree, for testing off-NERSC; `--select` chooses the pixels of a validation sample
- `vac-statistics` (bin script) — print summary statistics for a FastSpecFit VAC
- `validate-fast-vac` (bin script) — run fitsverify, HDF5 checksum, and NaN checks across a VAC directory, or write per-directory SHA-256 checksums
- `build-templates` (bin script) — build the SPS template files; requires `python-fsps` and PyNeb (see `doc/templates.rst`), except with `--update-dust` or `--update-agn`, which only replace the dust emission spectrum or the iron templates of an existing file
- `build-iron-templates` (bin script) — measure the `DESI` iron template of quasars, an input of `build-templates`, from a `fastqso` catalog and the coadds
- `get-cutouts` (bin script) — MPI wrapper to generate image cutouts ahead of a VAC release
- `fastbayes` (bin script) — grid-based Bayesian broadband-photometry-only fitting (see `fastspecfit.fastbayes`)
- `fastbayes-qa` (bin script) — regenerate `fastbayes` QA figures from an already-written output file
- `build-bayesian-templates` (bin script) — build the FSPS/python-fsps template grid consumed by `fastbayes`, from a YAML grid-axis config (`data/bayesian-grid.yaml`)
- `build-bayesian-photometry` (bin script) — pre-synthesize broadband photometry for a `build-bayesian-templates` grid on a fixed redshift grid

## Architecture

### Data Flow

1. **Input**: Redrock redshift catalogs + DESI coadded spectra (FITS files)
2. **`fastspec_one()`** in `fastspecfit.py` — processes a single object:
   - Calls `continuum_specfit()` to fit the stellar continuum and photometry
   - Calls `emline_specfit()` to fit emission lines on the residual spectrum
3. **Output**: Multi-extension FITS with `METADATA`, `SPECPHOT`, `FASTSPEC`, and (with `--write-models`) `MODELS` HDUs

### Single-Copy Global State (`singlecopy.py`)

The `sc_data` singleton (a `Singletons` instance) is initialized once per process and shared across all worker threads/processes. It holds:
- `sc_data.templates` — stellar population synthesis templates (`Templates`)
- `sc_data.emlines` — table of the emission lines to fit (`LineTable`)
- `sc_data.constraints` — emission-line constraints (`EmlineConstraints`)
- `sc_data.photometry` — filter curves and photometric parameters (`Photometry`)
- `sc_data.cosmology` — tabulated DESI fiducial cosmology (`TabulatedDESI`)
- `sc_data.igm` — Inoue+14 IGM attenuation model (`Inoue14`)

This pattern avoids re-reading large files in multiprocessing workers.

`fastbayes.py` is experimental and independent of the other fitting modes (it is not in `FITMODES`, and `mpi-fastspecfit`, `fastqa`, and `read_fastspecfit` do not support it). Its functions are used by the SGA project, so do not change their signatures or the `FASTBAYES` columns without asking. It has its own parallel singleton, `bg_data` (a `BayesianGrid` instance), holding the pre-synthesized Bayesian grid (metadata, per-axis grid values/dimensions, redshift-interpolated photometry, and a lazy handle to the raw template spectra). It's populated separately from `sc_data` (via `_initialize_fastbayes_workers`) since `fastbayes` never needs the stellar template basis or emission-line tables.

### Key Modules

| Module | Role |
|---|---|
| `fastspecfit.py` | CLI parsing, top-level `fastspec`/`fastphot` drivers, per-object dispatch |
| `modes.py` | `FitMode` registry of the fitting modes (`fastspec`, `fastphot`, `fastqso`, `stackfit`): driver, default line list, output HDU and file prefix, the companion file of each column in merged catalogs, and continuum components (which define the `SPECPHOT` columns) |
| `options.py` | Command-line options shared by all the drivers and `mpi-fastspecfit`, which forwards them automatically; add new fitting options here. `infer_model_options` gets the model options from a catalog header for `fastqa` and `build_models` |
| `continuum.py` | `ContinuumTools` class — stellar SED fitting against SPS templates with dust attenuation and velocity dispersion; `QuasarSolver`, `find_absorption`, and `continuum_fastqso` for quasars. `fastspec_one` in `fastspecfit.py` fits quasars more than once, to also find the absorption on top of the emission lines; the mask is `data['absorbed']` (bits in `ABSORPTION_BITS`) |
| `components.py` | Continuum components, i.e., linear combinations of templates which depend on a few nonlinear parameters (`StellarContinuum`, `QuasarContinuum`) |
| `varpro.py` | `VarProSolver` class — general variable-projection solver for the nonlinear parameters (up to about three) and non-negative coefficients of all the continuum fits, shared by all Monte Carlo realizations of an object; used by `ContinuumSolver` in `continuum.py` and `VdispSolver` |
| `vdisp.py` | `VdispSolver` class — solver for the stellar velocity dispersion and tau(V) |
| `emlines.py` | `EMFitTools` class — emission-line fitting orchestration |
| `emline_fit/` | Numba-accelerated emission-line model (Gaussian point evaluation at pixel centers), Jacobian, sparse representation, parameter mapping, variable-projection solver (`solver.py`), and public interface (`interface.py`, `utils.py`) |
| `models.py` | `build_models` — rebuilds the best-fit model spectra from a catalog; new continuum components are registered in `CONTINUUM_MODELS` |
| `hdf5.py` | Merged catalogs in HDF5 format: `CatalogWriter` (streaming), `read_catalog`, and `check_file`; use `io.read_fastspecfit` to read them |
| `io.py` | `DESISpectra` class for reading DESI spectra; output FITS writing |
| `photometry.py` | `Photometry` class — filter curves (via speclite), photometric bands, dust reddening |
| `templates.py` | `Templates` class — reads SPS template FITS files, in either the older (2.x) or newer (4.0.0 and later, separate components on a metallicity grid) layout, and the iron templates (4.1.0 and later; `fastqso` uses `DESI`, or `COMBINED` if the file is older than 4.2.0), and convolves them to a given velocity dispersion |
| `resolution.py` | DESI resolution matrix handling; deconvolution using Koposov/rvspecfit approach; defines `SIGMA0_ANGSTROM` pre-convolution Gaussian sigma |
| `linetable.py` | Reads `data/emlines.ecsv`, the table of all known emission lines; `EmlineConstraints` (in `emlines.py`) reads `data/emline-constraints.yaml`, which sets which of them are fit (`select_lines`) and their kinematic groups, doublet bounds, and fitting-strategy parameters |
| `igm.py` | `Inoue14` IGM attenuation (Ly-α forest) |
| `cosmo.py` | Tabulated DESI fiducial cosmology interpolation |
| `mpi.py` | MPI/multiprocessing utilities for large-scale production runs |
| `qa.py` | Quality assurance figure generation |
| `linemasker.py` | Masking of spectral regions around emission lines |
| `validation.py` | Checks of one catalog (`check-fast-catalog`); the thresholds for suspicious values are at the top |
| `compare.py` | Comparison of two catalogs (`compare-fast-vacs`); converts older catalogs to the current definitions, so update `update_definitions` if a column is renamed or redefined |
| `stacking.py` | Stacks DESI spectra into the format read by `stackfit` |
| `fastbayes.py` | `BayesianGrid` class (`bg_data` singleton) and grid-based Bayesian broadband-photometric SED fitting — closed-form per-template mass amplitude, full discrete posterior via likelihood weighting, sub-grid parabola refinement along each grid axis (axis list read per-grid-file from the templates' `AXES` FITS extension, not hard-coded) |

### Parallelism

- **Multiprocessing**: `--mp N` flag launches N worker processes per MPI rank via `MPPool` in `util.py`
- **MPI**: `mpi-fastspecfit` script (wraps `mpi.py`) distributes work across MPI ranks; requires `mpi4py`
- Workers are initialized with `sc_data` shared state via pool initializers

### Validating a Version

`etc/fastspecfit-validation.sh` clones the latest commit into a run directory, and `etc/fastspecfit-validation.slurm` fits the validation sample (`etc/validation-sample-loa.ecsv`). See `doc/validation.rst`.

### Bundled Data Files (`py/fastspecfit/data/`)

- `emlines.ecsv` — table of all known emission lines (wavelengths, references, labels); shared by all the line lists
- `emline-constraints.yaml` — default line list, including an optional [OIII] wing: a line is fit only if it is placed in this file. Also sets the role (narrow, broad, or broad_balmer) and priors of each line, doublet bounds, amplitude constraints, and per-group fitting-strategy parameters. Optional sections and settings (`components`, `combined`, and `initial` and `test` of a kinematic group) add components to a line and test whether they are needed (`select_linemodel` in `emlines.py`). Existing files must keep working with the same results
- `emline-constraints-qso.yaml` — default line list of `fastqso`; a copy of the default one with O I 1304, He II 1640, an optional C IV wing, tighter priors for some lines, and narrower masks for the weaker UV lines (none for O I), without the weakest optical lines, and with broad Balmer lines which are always fit (`required`) and narrow ones which are dropped if not needed (`optional_lines`). The narrow lines on top of broad ones do not affect the narrow-line kinematics (`followers`). Make any other changes in both files
- `emline-constraints-hii.yaml` — line list for HII-region fitting; select with `--constraintsfile`
- `emline-constraints-v3.yaml` — line list of the catalogs from before version 4.0.0, for `fastqa` and `build_models`; do not use it for new fits
- `legacysurvey-dr9.yaml` (default) / `legacysurvey-dr10.yaml` / `legacysurvey-dr11.yaml` — photometric filter/band configuration
- `stacked-phot.yaml` — photometric configuration for stacked spectra
- `desi_fiducial_cosmology.dat` — tabulated cosmology table
- `LAFcoeff.txt` / `DLAcoeff.txt` — IGM attenuation coefficients
- `bayesian-grid.yaml` — free-parameter grid-axis definitions for `bin/build-bayesian-templates` (axis kind/range/spacing, fixed FSPS params); select an alternate design via `--paramsfile`

### Performance-Critical Code

Read FITS tables with `util.read_table`, not `fitsio.read(columns=...)` or `rows=...`, which is very slow on the NERSC compute nodes (except for tables which may not fit in memory). `read_table` does not help with many small output files: `fitsio` takes about 0.4 s per table to parse the ~1000 columns, however few rows there are. To analyze thousands of objects, fit them with `mpi-fastspecfit --samplefile`, merge the catalogs (`--merge`), and read the result with `io.read_fastspecfit`.

Numba `@jit` decorators are used heavily in `emline_fit/`, `continuum.py`, `vdisp.py`, `resolution.py`, `igm.py`, and `util.py`. Expect JIT compilation overhead on first call.

## Output File Structure

`fastspec` output FITS extensions:
- `METADATA` — targeting metadata, redshifts, photometry from input catalogs
- `SPECPHOT` — stellar continuum and photometric measurements (e.g., stellar mass, velocity dispersion, synthesized photometry)
- `FASTSPEC` — emission-line and other spectroscopic measurements
- `ABSORPTION` — masked absorption, only for modes which fit quasars (`fastqso`). It has one row for each interval of wavelength, so it is not row-matched to the other tables; use `read_fastspecfit(..., read_absorption=True)` and `io.select_absorption`
- `MODELS` — best-fit model spectra arrays; only written with `--write-models` (use `models.build_models` instead)

`fastphot` output lacks `FASTSPEC` and `MODELS` (photometry-only mode).

`get_output_dtype` in `io.py` sets the type, units, and precision of every output column. Floating-point columns are rounded by default (`NBITS_DEFAULT`), so use `nbits=None` for anything which must be exact, e.g., model coefficients.

An inverse variance of zero means "not measured", so always write the best-fit value and use `monte_ivar` with a minimum uncertainty for parameters which can be at a bound. The minimum uncertainties are in `MIN_SIGMA` in `modes.py`, by continuum component; add an entry for each new component.

Merged catalogs (`mpi-fastspecfit --merge`) are row-matched HDF5 files: the main file (`METADATA` and `SPECPHOT`), and `-lines` and `-extra` companions with the `FASTSPEC` columns. `--merge-format fits` writes FITS files instead.

`fastbayes` output FITS extensions (distinct schema, written by `fastspecfit.fastbayes.write_fastbayes`):
- `METADATA` — targeting metadata, redshifts, observed/synthesized photometry
- `FASTBAYES` — per-grid-axis refined values + formal uncertainties + posterior mean/mode/percentiles, plus derived `LOGMSTAR` (surviving stellar mass)/`SFR`/`SSFR`/`T50` (half-mass assembly time)/`MSTARAGE` (mass-weighted age), K-corrections/absolute magnitudes, rest-frame luminosities, and `DN4000_MODEL`; `KCORR*_ERR_*`/`ABSMAG*_SYNTH_ERR_*` (present only when the grid file has a `RESTMAGGIES` extension) add a full-discrete-posterior weighted-variance uncertainty on `KCORR`/the model-only absolute magnitude, and also feed a corrected (no-double-counting) `ABSMAG*_IVAR_*` that combines observational and model uncertainty

No `WAVE`/`MODELS` extensions: the refined rest-frame model spectrum is cheap and deterministic to rebuild from the stored `FLUX_*`/`FLUX_IVAR_*`/`Z`/`PHOTSYS` columns (`fastspecfit.fastbayes._solve_grid` + `_build_refined_spectrum`), so `fastbayes-qa` always regenerates it on demand from the raw templates file rather than persisting it per object.
