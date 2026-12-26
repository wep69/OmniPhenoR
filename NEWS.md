# OmniPhenoR 1.1.0

* Presentation layer: package theme and colourblind-safe palette
  (`theme_pheno()`, `pheno_palette()`), `autoplot()`/`plot()` methods with
  titles, parameter subtitles, captions declaring missing values and
  uncertainty, and alt text; `tidy()`/`glance()` tibbles and interpretive
  `summary()` methods; `pheno_report()` Markdown reports with recorded
  parameters, QC, tables and an embedded figure. Secret-safe `print()`
  methods throughout.
* Inference layer (core base R/stats): posterior summaries with HDI,
  ESS, split-Rhat and MCSE (pd/ROPE only with declared thresholds),
  analytic Beta-binomial `pheno_bayes_proportion()` with declared prior
  and sensitivity table, posterior decisions under a declared loss, and
  a guarded `pheno_bayes_brms()` wrapper requiring an explicit prior.
* Calibration and conformal prediction: temperature/Platt/isotonic
  probability calibration (in-sample metrics declared), split-conformal
  sets and intervals with finite-sample correction and marginal
  coverage under exchangeability, calibration bootstrap with MCSE and
  counted failures, and `pheno_coverage_simulation()` with attempted
  denominator and undercoverage flagging.
* `pheno_dwt_shift_average()`: Haar energy fractions averaged over all
  parity shifts per axis, with across-shift sd declaring shift
  sensitivity.
* Blocker and correctness fixes from the 1.0.0 audit: Crofton
  perimeter/circularity, COM unit scaling, AUDPC relative scale
  declaration, explicit NA actions, REML/ML comparison guards,
  stratified bootstrap with BCa/MCSE/RNG preservation, probability
  input validation, ensemble tie policy, Haar DWT boundary/energy
  fractions, redacted BrAPI token printing, isotonic tie aggregation,
  temperature-search boundary flagging and exact-level empirical HDI.
* Documentation audit: all 239 exports and 106 registered S3 methods
  have help aliases (242 Rd topics); only 3 declared `\dontrun{}`
  examples remain (torch training, live BrAPI call, brms/Stan MCMC),
  no `\donttest{}`; vignette `eval = FALSE` chunks reduced to 35 with
  declared reasons; dynamic `inst/CITATION`; explicit pkgdown
  reference index with no orphan topics.
* Ships the 20-panel English infographic series (Scheme D, Herbarium
  Digital) with atlas PDF in `inst/infographics/image-en/` and the
  formatted English cheatsheet (239/239 exports) in `inst/cheatsheet/`.
  Panel illustrations are generated and schematic, not measured data.

# OmniPhenoR 1.0.0.9009 (development, Fase 4 - documentation audit)

* Documentation audit (Frente A): all 239 exports and all 106 registered
  S3 methods now have help aliases (the 21 core `print()` methods gained
  the `pheno-print-core` topic; 242 Rd topics in total).
* Examples: 23 of 26 `\dontrun{}` blocks converted to executed examples
  guarded by `requireNamespace()` for the optional Suggests they need
  (arrow, duckdb/DBI, jsonlite); the remaining 3 (torch training, live
  BrAPI network call, brms/Stan MCMC) stay `\dontrun{}` with the reason
  declared in the example. No `\donttest{}` anywhere.
* `inst/CITATION` added: dynamic, read from `DESCRIPTION` at
  `citation()` time, including both authors' ORCIDs as declared there.
* `_pkgdown.yml` gained an explicit reference index: all 242 topics in
  13 sections, each exactly once, no orphans (site not built).
* Vignettes: 16 `eval = FALSE` chunks converted to executed or
  capability-guarded chunks (reports written to `tempfile()`, sf/jsonlite/
  nlme/lme4/emmeans guards, torch-runtime guard for architecture
  construction, tiling on the teaching image, and two experiment chunks
  in v43 whose call signatures were corrected); 35 remain
  `eval = FALSE` with declared reasons (installation, model training,
  live Python/external backends, downloads, conceptual templates).
  The v00 tutorial now targets the 1.0.0 series.

# OmniPhenoR 1.0.0.9008 (development, Fase 3 - blind-verification fixes)

* Isotonic calibration aggregates tied probabilities before PAV (row-order
  invariant); wavelet shift average uses all parity shifts `0:(2^levels-1)`
  per axis (exact shift invariance at every level); temperature search
  widened to [0.01, 100] with boundary warning/flag; posterior decision
  evaluates the loss once per action with ESS-based MCSE; empirical HDI
  contains exactly `level` of the draws; `pd` counts threshold ties at
  half weight (range [0.5, 1]); ESS may exceed n for antithetic draws.

# OmniPhenoR 1.0.0.9007 (development, Fase 3 - bootstrap/Bayesian/wavelet/calibration)

* New inference layer (`R/inference.R`, core base R/stats only):
  `pheno_posterior_summary()` (HDI/equal-tail, ESS, split-Rhat, MCSE;
  pd/ROPE only with declared threshold/rope), analytic
  `pheno_bayes_proportion()` with declared Beta prior and prior-sensitivity
  table, `pheno_posterior_decision()` under a declared loss only, and
  `pheno_bayes_brms()` as a guarded Suggests wrapper requiring an explicit
  prior.
* Calibration: `pheno_calibrate_probability()` (temperature/Platt/isotonic,
  in-sample metrics declared) with `pheno_apply_calibration()`,
  split-conformal `pheno_conformal_sets()`/`pheno_conformal_interval()`
  (finite-sample corrected, marginal coverage under exchangeability, empty
  sets reported), and `pheno_calibration_bootstrap()` with MCSE and counted
  failures.
* `pheno_coverage_simulation()`: attempted denominator (failures count as
  non-coverage), MCSE, undercoverage flag.
* `pheno_dwt_shift_average()`: Haar energy fractions averaged over the four
  one-pixel circular shifts with across-shift sd (shift sensitivity declared).

# OmniPhenoR 1.0.0.9006 (development, Fase 2 - re-verification fixes)

* `pheno_report()` cleanup now removes a figure already moved into place
  on any failure of the Markdown write, including when the `.md` path
  itself is blocked by a directory under `overwrite = TRUE` (previously
  `q_figure.png` was left orphaned).
* Captions no longer run off the right edge of 7 x 5 in figures:
  `theme_pheno()` aligns title/caption to the whole plot
  (`plot.title.position`/`plot.caption.position = "plot"`, not the
  narrow `coord_equal()` panel of the empty detection/instances
  canvases), captions wrap at 88 characters, and the remaining plain
  captions (disease summary, repeated-fit coefficients, empty model
  fit) go through the same wrapping. Pipeline bar labels get axis
  room instead of clipping at the panel edge.
* Missing data declared in two more places: a tile with `NA` id is
  labelled `id NA` (not `TNA`) and counted in the tile caption; NA
  inside pipeline components (e.g. NA pixels in `results$mask`) is
  counted per component (`n_na_internal` in `tidy()`/`glance()`) and
  declared with its scope in the pipeline caption.
* Test presuppositions fixed for machines with a broken default
  graphics device (ragg, PC validation of 1.0.0.9005): the
  `.pres_save_figure()` default-device test accepts
  `fallback = TRUE/FALSE` while requiring a valid PNG, and direct
  `ggsave()` calls in tests pass `device = grDevices::png`.

# OmniPhenoR 1.0.0.9005 (development, Fase 2 - blind-verification fixes)

* `pheno_report()` now works for `pheno_mask` (settings read from
  attributes) and never leaves an orphan figure: everything is validated
  and rendered to temporary files first, the Markdown is moved into place
  last, and temporaries are cleaned up on failure. Report titles are
  sanitized as literal text (HTML entities for `&<>`, Markdown punctuation
  escaped).
* Mask overlays draw sparse foreground/missing pixels with `geom_tile()`
  at their own coordinates instead of an irregular `geom_raster()` grid
  that shifted or dropped pixels. Legend: background is light grey
  (transparent over an overlay image); missing (NA) is dark purple with a
  black outline, in the plot and in the legend swatch.
* Captions count and declare discarded NA in texture (all seven methods),
  tiles and pipeline figures. All-NA masks report the foreground fraction
  as undefined instead of `NaN%`; probabilities outside [0, 1] are flagged
  INVALID in title/caption with the colour scale widened, not clipped.
* PC-validation fixes: `pheno_report()` figure rendering falls back
  explicitly to the base `grDevices::png` device when the default device
  (e.g. a broken ragg) fails, instead of declaring no figure; torch
  examples and entry points test that the torch runtime (Lantern) actually
  works (`.pheno_torch_runtime_ok()`, never installing anything) instead
  of only `requireNamespace("torch")`, so they skip/fail gracefully where
  Lantern is absent.
* Empty detection and empty instances both give an honest empty-canvas
  figure (no raw ggplot2 messages). Tile captions claim padding only when
  a tile really is short of `tile_size`, with legible `T<id>`/valid-percent
  labels. Growth figures with more than 8 series declare palette recycling
  in the caption.

# OmniPhenoR 1.0.0.9004 (development, Fase 2)

* Presentation layer: package theme and colourblind-safe palette
  (`theme_pheno()`, `pheno_palette()`); `autoplot()`/`plot()` for mask,
  prediction, detection, instances, disease, texture (all stored methods),
  tiles, growth, growth fit, repeated fit, series, functional, pipeline and
  model fit, with titles, parameter subtitles, captions declaring missing
  values and uncertainty, and alt text. Large rasters are downsampled for
  display with a warning; 0-255 images are rescaled with a warning and
  out-of-range images are a package error.
* `tidy()`/`glance()` generics and methods for the same classes (tibbles
  declaring `n`, missing counts and units), and interpretive `summary()`
  methods returning a structured `pheno_summary` with reading and cautions.
* `pheno_plot()`: positional texture-method trap is now an error; all
  texture methods plot. `pheno_tidy()`: `minimum` consistent with/without
  trait, plus `n`/`n_na`/time span and a missing-value warning.
  `pheno_plot_series()`: call-time column validation, points, labelled
  mean +/- 95% t-interval band with `n`, colour + linetype by group.
* `pheno_report()` is a real report: recorded parameters, QC, glance/tidy
  Markdown tables, embedded PNG figure with alt text, interpretation
  generated from the object, refusal of unsupported objects, no overwrite
  without `overwrite = TRUE`, sanitized title.
* Secret-safe `print()` for access policy, augmentation, BrAPI request,
  catalog, events, FPCA, growth failure, Python model adapter, scale,
  schema, snapshot, storage, multiscale texture and variable objects.

# OmniPhenoR 1.0.0.9002 (development, Fase 1)

* Blocker fixes: Crofton perimeter/circularity, COM1/COM2 unit scaling, AUDPC relative requires declared severity scale, explicit NA actions, REML/ML compare guards, stratified bootstrap with BCa/MCSE/RNG preservation, probability input validation, ensemble tie policy and soft voting, Haar DWT reflect boundary/mask/energy fractions, redacted BrAPI token printing. Removed unused Suggests (EBImage, glmmTMB, zoo).

# OmniPhenoR 1.0.0

## Stable integrated release

* Consolidates all capabilities developed from 0.1.0 through 0.5.0.
* Preserves the complete public-export union observed across the five development generations.
* Restores eight longitudinal exports that were present in 0.4.0 but accidentally absent from the 0.5.0 development source: `pheno_correlation_structures()`, `pheno_curve_compare()`, `pheno_event()`, `pheno_event_response()`, `pheno_growth()`, `pheno_model_diagnostics()`, `pheno_phenology()`, and `pheno_series_qc()`.
* Restores `print.pheno_growth`, `print.pheno_repeated_fit`, and `print.pheno_functional`.
* Uses the richer 0.4.0 longitudinal interface as the stable canonical API where the 0.5.0 development branch had introduced incompatible simplified signatures.
* Retains non-conflicting 0.5.0 convenience entry points including `pheno_gdd()`, `pheno_growth_fit()`, `pheno_growth_predict()`, `pheno_audpc()`, `pheno_interpolate()`, `pheno_time_gaps()`, `pheno_time_since_event()`, `pheno_missing_time()`, `pheno_time_validate_model()`, and `pheno_curve_distance()`.
* Consolidates the 0.5.0 experiment, catalog, storage, manifest, MIAPPE, BrAPI, FAIR, privacy, lineage, snapshot, and reproducibility-bundle infrastructure on top of the 0.4.0 longitudinal core.
* Expands the implementation registry to 240 blocks: 32 from 0.1.0, 40 from 0.2.0, 50 from 0.3.0, 58 from 0.4.0, and 60 from 0.5.0.
* Adds the integrated `v43-omniphenor-1.0-integrated-workflow.Rmd` vignette.
* Maintains the precompiled-vignette installation policy.
* Adds an explicit API compatibility ledger and integrated cross-version validation report.

### Fixes during local validation (2026-08-24)

* `pheno_diff()` compared a nonexistent `file_id` column of the manifest, so every comparison silently reported zero changes; it is now keyed on registered file paths with SHA-256 change detection.
* `pheno_snapshot()` now freezes the current on-disk state (`refresh = TRUE`), making snapshots genuine point-in-time audit artifacts and enabling tampering detection through `pheno_diff()`.
* Fixed a parse error in the consolidation test caused by use of the reserved word `function` as an R column accessor.
* Updated the block-registry test to the consolidated expectation of 240 blocks (the previous assertion reflected the 0.2.0-era registry of 72 blocks).
* Added a regression test proving that modified registered files are detected by snapshot diffing.
* Hardened `print.pheno_series()` so printing a column-subset series (which loses the column-spec attribute through `[.data.frame`) no longer errors; unavailable summary lines are skipped.
* Fixed the integrated 1.0 workflow vignette, which assumed a long-format `drought_recovery` table; it now reshapes the wide source data explicitly before building the series.

### Physical image fixtures and I/O hardening (2026-08-24)

* Added ten deterministic synthetic image fixtures (`inst/extdata/images/`) with ground-truth tables (`inst/extdata/truth/`): RGB/gray photographs, leaf and lesion masks with exact areas, a 12-plant canopy scene with detection truth, YOLO round-trip text, 16-bit instance labels, an exact physical scale bar and a six-patch RGB reference chart. Generation and verification scripts live in `data-raw/image-fixtures/`.
* Added `tests/testthat/test-image-file-fixtures.R`, exercising physical file I/O end-to-end without optional backends; `magick` and `terra` paths are guarded by `skip_if_not_installed()`.
* Hardened `pheno_read()` (magick engine): some ImageMagick 6 builds return corrupted or inconsistently scaled buffers from `image_data()` for plain 8-bit PNG sources, silently corrupting pixel values. Decoding now goes through `image_raster()`, which reproduces the file bit-exactly (verified against independent libpng decoding).
* Fixed `pheno_detection_to_sf()` for current sf versions: the former `crs = NA` default is rejected by `sf::st_sfc()` input validation; the default now resolves to an unspecified CRS (`NA_character_`) while explicit EPSG codes and CRS strings keep working.
* Qualified `utils::capture.output()` calls and wrapped one over-long documentation example line to satisfy CRAN check NOTEs.

This source snapshot is not release-frozen until the exact source passes local `roxygen2`, `testthat`, complete R/knitr vignette rendering, `R CMD build`, `R CMD check`, and `R CMD check --as-cran`.

# OmniPhenoR 0.4.0

## Longitudinal phenotyping and dynamic agronomic traits

* Preserves the classical, native-R deep-learning, and external computer-vision layers from 0.1.0--0.3.0 while adding an explicit longitudinal phenotype layer.
* Expands the implementation registry from 122 to 180 blocks.
* Adds `pheno_series()`, validation/QC, common-grid alignment, explicit time origins and `pheno_thermal_time()`.
* Adds growth-model workflows, AGR, RGR, AUC, disease-progress/AUDPC, senescence, phenological landmarks, changepoints and derivatives.
* Adds repeated-measures interfaces with transparent `lm` fallback and optional `nlme`/`lme4`, correlation-structure inspection, model comparison, contrasts and diagnostics.
* Adds functional trajectory construction, FPCA, trajectory clustering, within-subject/lagged trait correlations, weather joins and environmental windows.
* Adds experimental-event, stress/recovery, cluster-bootstrap, sampling-sensitivity, dynamic-trait-table and longitudinal plotting helpers.
* Adds deterministic growth, disease, drought/recovery and weather teaching data.
* Adds ten focused instructional vignettes (`v23`--`v32`) and extends the long `v00` tutorial with an integrated image-to-trajectory-to-inference section.
* Distributes 33 precompiled vignette HTML artifacts for fast GitHub installation with `build_vignettes = FALSE`. Heavy computations remain separate from ordinary documentation access.
* Adds deterministic compact temporal reference artifacts plus an R regeneration script.
* Adds metadata-verified references for growth curves, growing degree days, longitudinal/mixed modeling, functional data, changepoints, smoothing, AUDPC, field phenotyping and phenomics. Every promoted 0.4.0 scientific reference has at least two recorded verification sources.

### Validation status

The 0.4.0 snapshot was assembled in an environment without R. Static source/documentation/reference checks and precompiled Pandoc previews are provided, but this version is **not frozen**. Before distribution, run the complete protocol in `LOCAL_VALIDATION.md`: regenerate roxygen documentation, rerender all 33 vignettes with R/knitr, execute tests, build and install the exact tarball, verify installed vignette availability, complete `R CMD check --as-cran`, and record the final SHA-256.

# OmniPhenoR 0.3.0

## Interoperable computer vision and precompiled documentation

* Adds an optional Python capability layer that is non-initializing by default and never installs Python packages during package load, checks, or ordinary vignette rendering.
* Adds `pheno_python_status()`, `pheno_python_packages()`, `pheno_python_require()`, `pheno_python_environment()`, `pheno_python_validate()`, and `pheno_environment_report()`.
* Adds a backend registry with explicit language, package, task, output class, status, and licensing metadata.
* Adds canonical `pheno_detection` and `pheno_instances` objects plus object detection, instance segmentation, coordinate conversion, NMS/merge, and validation metrics.
* Adds opt-in adapters for PlantCV, Ultralytics YOLO, LeafMachine2, custom Python/external models, and external command execution. Third-party code and model weights are not bundled.
* Adds COCO-style and YOLO bounding-box interchange plus annotation QC.
* Adds biological identity, object-to-plant linkage, trait aggregation, ensemble, cross-engine validation, and model-comparison helpers.
* Extends `pheno_morphology()` to accept `pheno_instances` while preserving the existing mask workflow.
* Adds model-cache and explicit-download helpers with SHA-256 verification and license acknowledgement.
* Expands the implementation registry from 72 to 122 blocks.
* Adds ten focused vignettes (`v13`--`v22`) covering Python backends, PlantCV, object detection, instance segmentation, YOLO, LeafMachine2, annotation formats, object-to-plant aggregation, cross-engine validation, and release reproducibility.
* Adopts precompiled vignette distribution: source Rmd remains in `vignettes/`, HTML is distributed in `inst/doc/`, compact frozen outputs are stored in `inst/extdata/vignette-results/`, and heavy regeneration scripts remain in `data-raw/vignette-results/`.
* Adds `pheno_vignettes()` and `pheno_example_result()` for installed documentation discovery and frozen teaching outputs.
* Adds metadata-verified references for PlantCV v4, LeafMachine2, YOLO, Mask R-CNN, and Microsoft COCO, plus a separate backend-license audit.

### Validation status

The 0.3.0 source snapshot was assembled in an environment without R. Static structure, documentation artifacts, source/output hashes, and non-R checks are provided, but the release is **not frozen**. Before distribution, run the full local validation protocol, rerender all 23 vignettes with R/knitr, regenerate roxygen documentation, execute all tests, build the exact tarball, and complete `R CMD check --as-cran`.

# OmniPhenoR 0.2.0

## Model-aware phenotyping release

* Preserves the 32-block 0.1.0 classical core and expands the implementation registry to 72 blocks.
* Adds a provenance-rich model registry, model save/load helpers, device detection, and deep-learning capability inspection.
* Adds `pheno_dl_dataset()`, biological group-aware `pheno_dl_split()`, and auditable augmentation with explicit protection against phenotype-altering photometric transforms.
* Adds compact native R `torch` U-Net and CNN reference models plus `pheno_train()` with explicit seeds, splits, learning history, engine/device metadata, and registry integration.
* Adds `pheno_prediction`, unified prediction, neural semantic segmentation, neural classification, retained class probabilities, QC, runtime, and model provenance.
* Adds conservative `engine = "auto"` behavior to `pheno_segment()`: model-based execution is used only when a model is explicitly supplied, and the engine-selection reason is recorded.
* Adds uncertainty, probability calibration, Brier/log-loss/ECE diagnostics, segmentation metrics, classical-versus-neural comparison, phenotype-level area bias, and benchmarking.
* Adds large-image tiling, overlap-aware merging, tiled prediction, RGB validation/comparison/correlation/ranking, texture-grid mapping, multiscale texture, stability, and method comparison.
* Adds deterministic validation objects and expands source-tree tests from the 0.1.0 baseline to 106 passing tests.
* Adds eight focused instructional vignettes (`v05`-`v12`) while retaining and integrating the five 0.1.0 vignettes.
* Adds two-source metadata verification for U-Net, image augmentation, dropout-based uncertainty, neural calibration, and machine-learning leakage references.

# OmniPhenoR 0.1.0

## Initial integrator release

* Introduces an R-first capability registry and `pheno_project` provenance
  object.
* Implements a 32-block public architecture covering project identity,
  acquisition, calibration, RGB indices, segmentation, morphometry,
  phytopathometry, texture, QC, validation, spatial linkage, workflows,
  graphics, reports, and reference verification.
* Adds 59 named RGB/color descriptors. Formula metadata and scale handling are
  explicit, and the canonical two-channel `NGRDI` is kept distinct from the
  three-channel denominator variant `NGRDI3`.
* Adds classical threshold segmentation, connected-component filtering,
  morphology, and disease-severity tools.
* Adds nine complementary texture families: first-order statistics,
  GLCM/Haralick, GLRLM, local binary patterns, HOG, Gabor filter banks, Haar
  DWT, Laws texture energy, and FFT-domain descriptors.
* Adds optional capability detection for `pliman`, locally installed
  `FIELDimageR`, `terra`, `sf`, `OpenImageR`, `waveslim`, `torch`, and
  `reticulate` without making Python or Julia mandatory.
* Adds deterministic teaching images, truth masks, user-facing scientific
  validation checks, input hashing, audit trails, and reproducible report
  skeletons.
* Adds five instructional vignettes: one long basic-to-advanced tutorial plus
  focused RGB, texture, leaf-health, and validation/reproducibility guides.
* Adds a release bibliography and a two-source metadata-verification ledger.
* Final source-tree unit-test baseline: 48 passing tests, no failures, warnings,
  or skips on the release-validation machine.
* Final `R CMD check --as-cran` baseline on Windows/R 4.6.0: no ERROR, no
  WARNING, and no package-caused NOTE; CRAN incoming reports only the expected
  administrative `New submission` NOTE for an unpublished package.

