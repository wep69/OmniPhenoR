# OmniPhenoR

## OmniPhenoR 1.0 consolidated release

OmniPhenoR 1.0.0 consolidates the complete 0.1.0-0.5.0 development series into
one stable R-first architecture. The stable release spans classical image
phenotyping, R-native deep learning, optional external computer-vision
backends, longitudinal phenotyping, experiment infrastructure, MIAPPE/BrAPI
interoperability, FAIR evidence auditing, and portable reproducibility bundles.

The integrated source contains the union of all public exports observed across
the five development generations. An audit detected an API regression in the
0.5.0 development source relative to 0.4.0; the missing functions and S3 methods
are restored in 1.0.0.

### Fast GitHub installation with precompiled vignettes

```r
remotes::install_github(
  "wep69/OmniPhenoR",
  build_vignettes = FALSE
)
```

Then:

```r
library(OmniPhenoR)
vignette(package = "OmniPhenoR")
vignette("v43-omniphenor-1.0-integrated-workflow", package = "OmniPhenoR")
```

See `MIGRATION_TO_1.0.md`, `INTEGRATED_VALIDATION_0.1_TO_1.0.md`, and
`LOCAL_VALIDATION_1.0.0.md` before freezing a release.

# OmniPhenoR

`OmniPhenoR` is an R-first integrator for auditable plant digital phenotyping. Version 1.0.0 preserves the classical image-analysis core, native R `torch` workflows, and optional external computer-vision adapters while adding a longitudinal phenotyping layer from repeated acquisitions to dynamic agronomic traits and repeated-measures inference.

Python, GPU hardware, PlantCV, Ultralytics YOLO, LeafMachine2, `nlme`, `lme4`, `emmeans`, `mgcv`, and `changepoint` remain optional capabilities. They are not required for ordinary package installation or access to the precompiled documentation.

## Version 1.0.0 at a glance

* 180 registered implementation blocks: 32 from 0.1.0, 40 from 0.2.0, 50 from 0.3.0, and 58 longitudinal/temporal blocks in 0.4.0.
* Canonical `pheno_series` representation preserving subject, time, trait, experimental grouping, source, units, and quality flags.
* Time validation, QC, common-grid alignment, explicit time origins, and growing-degree-day/thermal-time calculation.
* Linear, quadratic, exponential, logistic, Gompertz, Richards, spline, and optional GAM growth workflows plus AGR, RGR, AUC and dynamic growth traits.
* Longitudinal disease progress, AUDPC, senescence, phenological landmarks, changepoints, derivatives, event responses, stress/recovery and resilience summaries.
* Repeated-measures interfaces for transparent fixed-subject `lm` models and optional `nlme`/`lme4`, including residual-correlation registries, model comparison, contrasts and diagnostics.
* Functional trajectory matrices, functional PCA, trajectory clustering, within-subject/lagged trait correlations, environmental joins and retrospective weather windows.
* Cluster bootstrap by biological subject, acquisition-frequency sensitivity, and one-row-per-subject dynamic phenotype tables.
* Four deterministic temporal teaching data sets: growth, disease progress, drought/recovery, and weather.
* 33 vignette sources (`v00` through `v32`) with precompiled HTML in `inst/doc/` for fast installation.
* Heavy/optional analyses are separated from ordinary vignette rendering; compact reference outputs and regeneration scripts are explicit and auditable.

## Fast GitHub installation

```r
remotes::install_github(
  "wep69/OmniPhenoR",
  build_vignettes = FALSE
)
```

After installation:

```r
library(OmniPhenoR)
vignette(package = "OmniPhenoR")
pheno_vignettes()
```

The complete long-form documentation is distributed precompiled. Rebuilding every vignette is a maintainer/reproducibility operation, not an ordinary user-installation requirement.

## From an image to a longitudinal phenotype

```r
img <- pheno_data("leaf_rgb")
mask <- pheno_segment(img, index = "ExG")
shape <- pheno_morphology(mask)
```

Repeated plant-level traits can then be represented explicitly:

```r
d <- pheno_data("growth_series")
s <- pheno_series(
  d,
  id = "plant_id",
  time = "day",
  trait = "trait",
  value = "value",
  group = c("treatment", "block", "environment")
)

pheno_series_validate(s)
```

Dynamic traits are derived without losing the original trajectory:

```r
leaf <- subset(d, trait == "leaf_area")
fit <- pheno_growth(
  subset(leaf, plant_id == "P01"),
  "day", "value", model = "spline"
)
pheno_growth_traits(fit)

pheno_tidy(leaf, "plant_id", "day", "value")
```

Repeated-measures inference retains subject identity:

```r
m <- pheno_repeated(
  leaf,
  response = "value",
  time = "day",
  treatment = "treatment",
  subject = "plant_id",
  block = "block",
  engine = "lm"
)
pheno_model_diagnostics(m)$summary
```

## Documentation sequence

`v00-foundations-to-advanced-tutorial.Rmd` remains the long foundations-to-advanced tutorial. `v01`--`v12` cover the classical and native R deep-learning layers. `v13`--`v22` cover optional Python/external backends and reproducible precompiled documentation. The 0.4.0 layer adds:

* `v23-longitudinal-phenotyping.Rmd`
* `v24-growth-curves.Rmd`
* `v25-thermal-time.Rmd`
* `v26-repeated-measures.Rmd`
* `v27-functional-data-analysis.Rmd`
* `v28-disease-progress.Rmd`
* `v29-stress-and-recovery.Rmd`
* `v30-uav-time-series.Rmd`
* `v31-environmental-covariates.Rmd`
* `v32-temporal-validation.Rmd`

All release vignettes are intended to remain installed and available even when GitHub installation uses `build_vignettes = FALSE`.

## Release status

The 0.4.0 source snapshot includes precompiled documentation previews and static structural audits. It is **not frozen** until the complete local R validation protocol has regenerated roxygen documentation, rerendered all 33 Rmd sources with R/knitr, run the tests, built the exact source tarball, installed that exact tarball, verified installed vignette discovery, completed `R CMD check --as-cran`, and recorded the final SHA-256. See `LOCAL_VALIDATION.md`.
