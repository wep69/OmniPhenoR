# OmniPhenoR 0.4.0 validation state

Date: 2026-08-24

## Implementation state

The 0.4.0 source snapshot implements the planned longitudinal phenotyping layer on top of the 0.1.0--0.3.0 architecture.

Static inventory:

```text
R files                         43
exported functions             151
unique exports                 151
S3 registrations                18
Rd files                       151
test files                      31
test_that blocks               109
expectation calls              283
implementation blocks          180
Rmd vignettes                   33
precompiled HTML                33
installed Rmd copies            33
installed R code copies         33
reference records               37
vignette artifact records       33
compact 0.4 result records       4
```

Static source/documentation audit: **PASS**.

The audit found no duplicate exports, missing exported definitions, missing export documentation, missing export examples, exported functions with fewer than three roxygen example lines, unbalanced R-source delimiters, missing vignette metadata, missing vignette assets, missing BibTeX citation keys, reference records without two verification sources, duplicate reference keys, stale vignette hashes, stale compact-result hashes, or Rd example lines over 100 characters.

## 0.4.0 longitudinal capabilities

The new layer includes:

- `pheno_series` identity and QC;
- common-grid alignment and explicit time origins;
- growing degree days and cumulative thermal time;
- LOESS, spline and moving-average smoothing;
- linear, quadratic, exponential, logistic, Gompertz, Richards, spline and optional GAM growth workflows;
- dynamic growth traits, AGR, RGR and AUC;
- disease progress/AUDPC, senescence and phenological landmarks;
- changepoints and derivatives;
- repeated-measures modeling, residual-correlation registry, model comparison, contrasts and diagnostics;
- functional trajectory matrices, FPCA and trajectory clustering;
- within-subject/lagged trait correlations;
- weather joins and retrospective environmental windows;
- event, stress/recovery and resilience summaries;
- subject-cluster bootstrap, acquisition-frequency sensitivity and dynamic trait tables;
- longitudinal visualization;
- deterministic growth, disease, drought/recovery and weather teaching data.

## Vignette state

The source contains `v00` through `v32`. Version 0.4.0 adds `v23`--`v32` and substantially extends `v00` with a complete longitudinal Part XV.

All 33 HTML files are present in `inst/doc/` so the intended GitHub installation can use:

```r
remotes::install_github(
  "wep69/OmniPhenoR",
  build_vignettes = FALSE
)
```

The newly written/extended 0.4.0 HTML files in this transferred snapshot are **Pandoc precompiled previews**. They make the documentation inspectable and distributable in the source snapshot, but they are not a substitute for the authoritative R/knitr render required for release freeze.

## Reference verification

`inst/metadata/reference_verification.csv` contains 37 records, all with `source_1` and `source_2` populated and no duplicate keys. The 0.4.0 additions cover growth curves, Richards growth, GDD, mixed/longitudinal models, GEE, functional data analysis, FPCA, changepoints, smoothing, AUDPC, plant phenomics and field high-throughput phenotyping.

Entries with metadata discrepancies retain `verified_with_note` and describe the discrepancy instead of silently harmonizing it.

## Runtime limitation of this snapshot

R is not installed in the environment where this 0.4.0 snapshot was assembled. Therefore the following have **not** been claimed as completed:

```text
R parse runtime
roxygen2 runtime regeneration
actual testthat execution
R/knitr vignette execution
R CMD build
installation from exact R-built tarball
R CMD check
R CMD check --as-cran
final release SHA-256
```

The version must not be called frozen or CRAN-ready until the complete `LOCAL_VALIDATION.md` protocol is run locally.

## Required final local sequence

```text
parse R sources
  -> roxygen2
  -> load_all
  -> testthat
  -> deterministic scientific checks
  -> regenerate compact temporal reference outputs
  -> rerender all 33 Rmd files with R/knitr
  -> visually inspect HTML
  -> update artifact hashes/render modes
  -> R CMD build
  -> install exact tarball
  -> verify all installed vignettes without rebuilding
  -> R CMD check
  -> R CMD check --as-cran
  -> inspect tarball contents
  -> calculate SHA-256
  -> FREEZE_0.4.0.md
```
