# Standard Workflow for Precompiled, Extensive, Illustrated R Package Vignettes

## Purpose

This document defines the recommended package-development standard for keeping **extensive, illustrated, pedagogically rich vignettes fully available after package installation without rebuilding them during every GitHub installation**.

The goal is to combine four requirements that are often in tension:

1. **High pedagogical value**: vignettes may be long, heavily illustrated, and include complete workflows, tables, figures, interpretation, and advanced examples.
2. **Fast user installation**: installing from GitHub must not require rebuilding all vignettes.
3. **CRAN compatibility**: the package must still follow normal R package conventions and pass `R CMD build` and `R CMD check --as-cran`.
4. **Scientific reproducibility**: computationally expensive analyses must remain reproducible from explicit scripts, even when their outputs are precomputed for documentation.

The central principle is:

> **Render once for release, install many times without rerendering.**

This standard is especially important for packages whose vignettes involve deep learning, Python backends, GPU workflows, large image datasets, simulation studies, benchmarking, spatial processing, or other expensive computations.

---

# 1. Core architecture

The package must keep the **source vignette** and the **precompiled vignette output** as separate but linked artifacts.

Recommended structure:

```text
PackageName/
├── DESCRIPTION
├── NAMESPACE
├── R/
├── man/
├── tests/
├── vignettes/
│   ├── v00-foundations-to-advanced-tutorial.Rmd
│   ├── v01-topic-one.Rmd
│   ├── v02-topic-two.Rmd
│   └── ...
│
├── inst/
│   ├── doc/
│   │   ├── v00-foundations-to-advanced-tutorial.html
│   │   ├── v01-topic-one.html
│   │   ├── v02-topic-two.html
│   │   └── ...
│   │
│   ├── extdata/
│   │   ├── teaching/
│   │   └── vignette-results/
│   │
│   └── metadata/
│
├── data-raw/
│   └── vignette-results/
│       ├── build-v00-results.R
│       ├── build-v01-results.R
│       └── ...
│
└── tools/
    └── validate-vignettes/
```

The intended roles are:

- `vignettes/*.Rmd`: authoritative, editable, reproducible source.
- `inst/doc/*.html`: precompiled vignette output distributed with the package.
- `inst/extdata/vignette-results/`: compact frozen results used by vignettes.
- `data-raw/vignette-results/`: scripts that regenerate frozen results.
- `tools/validate-vignettes/`: optional development-only validation utilities.

Do **not** treat `inst/doc/` as a replacement for `vignettes/`. Both are needed.

---

# 2. Desired installation behavior

## 2.1 GitHub installation

The normal GitHub installation should **not rebuild vignettes**.

Recommended installation command:

```r
remotes::install_github(
  "OWNER/REPOSITORY",
  build_vignettes = FALSE
)
```

If `pak` is used, the package repository should already contain the precompiled vignette outputs so that users do not need to reconstruct them merely to access the documentation.

The package README should explicitly recommend the fast installation path.

Example:

```r
# Recommended GitHub installation
remotes::install_github(
  "OWNER/REPOSITORY",
  build_vignettes = FALSE
)
```

A separate development command may be documented:

```r
# Development/revalidation only
remotes::install_github(
  "OWNER/REPOSITORY",
  build_vignettes = TRUE,
  dependencies = TRUE
)
```

The second command should **not** be presented as the default user installation.

---

## 2.2 CRAN installation

For CRAN, users should receive already built documentation as part of the distributed source/binary package.

The release workflow must build and validate the vignettes before submission.

The user-facing installation:

```r
install.packages("PackageName")
```

must not trigger expensive scientific analyses, model training, internet downloads, Python setup, GPU processing, or benchmark regeneration.

Binary CRAN installations on Windows/macOS should be especially lightweight because documentation is already included in the binary package.

---

# 3. Vignettes must remain discoverable after installation

Precompiled vignettes must remain available through the standard R interface.

The installed package should support:

```r
vignette(package = "PackageName")
```

and:

```r
vignette(
  "v00-foundations-to-advanced-tutorial",
  package = "PackageName"
)
```

Every major vignette should have the standard vignette metadata header.

For R Markdown:

```yaml
---
title: "Foundations to Advanced Tutorial"
output: rmarkdown::html_vignette
vignette: >
  %\VignetteIndexEntry{Foundations to Advanced Tutorial}
  %\VignetteEngine{knitr::rmarkdown}
  %\VignetteEncoding{UTF-8}
---
```

The `DESCRIPTION` file should include:

```text
Suggests:
    knitr,
    rmarkdown

VignetteBuilder: knitr
```

Do not remove normal vignette metadata merely because outputs are precompiled.

---

# 4. Precompile the HTML outputs before release

During package development or release preparation, render all vignette sources intentionally.

Typical commands:

```r
devtools::build_vignettes()
```

or:

```r
tools::buildVignettes(dir = ".")
```

The generated HTML files should be placed in, or copied to:

```text
inst/doc/
```

and versioned in the release repository if the goal is fast GitHub installation without rebuilding.

The exact build procedure may vary, but the final package source tree intended for GitHub must contain both:

```text
vignettes/*.Rmd
inst/doc/*.html
```

The precompiled HTML files should correspond exactly to the current vignette source version used for the release.

---

# 5. Commit precompiled outputs to GitHub

For repositories intended to support fast vignette access after GitHub installation, commit:

```text
vignettes/*.Rmd
inst/doc/*.html
```

and, where needed:

```text
inst/extdata/vignette-results/*
```

Do **not** commit routine temporary build artifacts such as:

```text
.Rproj.user/
*.Rcheck/
knitr cache directories
temporary HTML dependencies
session temp files
render logs
```

unless a specific artifact is deliberately part of the package.

---

# 6. Do not rely on knitr cache as the release mechanism

`knitr` caching may be useful during local development, but it should not be the principal mechanism used to ship computationally expensive vignette results.

Reasons include:

- cache invalidation;
- platform dependence;
- sensitivity to package versions;
- large cache directories;
- fragile object serialization;
- difficult provenance;
- accidental dependence on local file paths.

Use explicit frozen results instead.

Recommended pattern:

```text
expensive computation
        ↓
explicit reproducible script
        ↓
small result artifact
        ↓
vignette
        ↓
precompiled HTML
```

---

# 7. Separate lightweight vignette code from expensive vignette code

Each vignette should distinguish two kinds of code.

## 7.1 Lightweight executable code

Small examples that are fast, deterministic, and independent of optional heavy infrastructure should remain executable during release validation.

Examples:

```r
img <- pheno_data("leaf_rgb")

idx <- pheno_rgb_indices(
  img,
  c("ExG", "GLI", "NGRDI")
)

mask <- pheno_segment(img)
```

These examples are useful because they verify the package API and keep the vignette trustworthy.

---

## 7.2 Expensive code

Do not execute during normal vignette build:

- deep-learning training;
- long simulations;
- large bootstrap loops;
- high-resolution image pipelines;
- UAV mosaics;
- model downloads;
- PlantCV execution;
- YOLO inference on large datasets;
- LeafMachine2 pipelines;
- Mask R-CNN training/inference at scale;
- CUDA benchmarks;
- external API calls;
- internet downloads.

The complete code should still be shown.

Example pattern:

```r
# Full reproducible code shown to the reader
fit <- pheno_train(
  dataset,
  architecture = "unet_small",
  epochs = 100,
  device = "cuda"
)
```

But the vignette should use a previously generated compact result:

```r
fit <- pheno_example_result("unet_leaf_fit")
```

This preserves instructional value without imposing computational cost on installation or release checks.

---

# 8. Use explicit frozen result artifacts

Create compact, versioned result objects for expensive examples.

Recommended location:

```text
inst/extdata/vignette-results/
```

Examples:

```text
unet_leaf_fit.rds
yolo_leaf_detection.rds
plantcv_leaf_metrics.rds
maskrcnn_instances.rds
leafmachine_measurements.rds
cross_engine_benchmark.rds
```

These artifacts should be small enough to distribute reasonably in an R package.

Do not include:

- multi-gigabyte checkpoints;
- full deep-learning model weights;
- large orthomosaics;
- full raw image collections;
- temporary training checkpoints;
- cache directories.

Store large model weights externally and use only compact derived outputs in package documentation.

---

# 9. Every frozen result must have provenance

A frozen result must not be an unexplained `.rds` file.

Record at least:

```text
artifact_id
source_script
OmniPhenoR/package version
R version
Python version, if applicable
backend name
backend version
model identifier
model/weights SHA-256
input-data hash
seed
operating system
execution date
important arguments
```

A result object may include metadata directly:

```r
attr(result, "provenance") <- list(
  package_version = "0.3.0",
  backend = "yolo",
  backend_version = "x.y.z",
  model_hash = "...",
  seed = 123
)
```

Alternatively, use a companion metadata file.

The exact storage format may differ, but provenance must be inspectable.

---

# 10. Provide reproduction scripts for every expensive result

Frozen output does not replace reproducibility.

For every expensive vignette result, provide an explicit regeneration script.

Recommended location:

```text
data-raw/vignette-results/
```

Examples:

```text
build-v14-plantcv.R
build-v17-yolo.R
build-v18-leafmachine2.R
build-v21-cross-engine.R
```

Each script should:

1. identify required optional packages/backends;
2. record version requirements;
3. set seeds where applicable;
4. verify input files;
5. execute the expensive analysis;
6. save compact results;
7. save relevant provenance;
8. optionally regenerate figures;
9. verify output hashes where appropriate.

These scripts are for developers and scientific reproduction, not installation.

---

# 11. Never download during vignette build or R CMD check

No vignette, example, test, or package-load hook should download content during:

```text
R CMD build
R CMD check
R CMD check --as-cran
```

Prohibited release-time behavior includes:

```text
pip install
conda install
git clone
wget/curl downloads
model-weight downloads
dataset downloads
internet API access
remote database calls
```

If external content is needed, either:

- ship a small legal demonstration artifact;
- use a mock/frozen result;
- instruct the user how to obtain it manually;
- provide a deliberate helper function that requires explicit user action.

---

# 12. Python and GPU must remain optional for documentation installation

A package with Python or GPU integrations must still install and expose its vignettes when:

```text
Python = absent
CUDA = absent
PlantCV = absent
YOLO backend = absent
LeafMachine2 = absent
```

The precompiled documentation makes this possible.

During source validation, Python-specific chunks should either:

- use frozen outputs;
- use lightweight mocks;
- or be conditionally skipped in a transparent way.

Example:

```r
if (pheno_python_status()$available) {
  # optional lightweight demonstration
}
```

But the vignette should remain useful even if that condition is `FALSE`.

---

# 13. Use mock backends for API validation

When the goal is to validate the R integration layer rather than the heavy backend itself, use compact mock functions.

Example:

```r
mock_yolo <- function(x) {
  data.frame(
    class = "leaf",
    confidence = 0.95,
    xmin = 10,
    ymin = 10,
    xmax = 80,
    ymax = 60
  )
}
```

The vignette/test can then verify:

```text
input
↓
adapter
↓
canonical package object
↓
metrics/summary
```

without requiring Python, internet access, or a large model.

Real backend validation should be maintained separately.

---

# 14. Maintain three validation levels

## Level 1 — Core/CRAN validation

Must work without Python or heavy optional dependencies.

Includes:

```text
documentation
examples
tests
small vignettes
precompiled vignette outputs
R CMD build
R CMD check
R CMD check --as-cran
```

This is the mandatory release layer.

---

## Level 2 — Optional backend validation

Run separately for configurations such as:

```text
R + reticulate + Python
R + PlantCV
R + YOLO
R + LeafMachine2
R + CUDA
```

Document:

- platform;
- versions;
- pass/fail;
- limitations.

These tests should not be required for ordinary package installation.

---

## Level 3 — Full scientific reproduction

This layer intentionally rebuilds:

```text
training runs
large benchmarks
large image analyses
cross-engine comparisons
all frozen vignette artifacts
```

It may take hours.

It should be an explicit developer or reproducibility workflow, never the default install path.

---

# 15. Share expensive outputs across vignettes

Do not retrain or recompute the same expensive analysis independently for several vignettes.

Example:

```text
one trained U-Net
   ├── segmentation vignette
   ├── uncertainty vignette
   ├── classical-vs-DL vignette
   └── cross-engine vignette
```

Generate the model output once, freeze it, and reuse it.

This reduces:

- runtime;
- package-development burden;
- accidental inconsistencies;
- reproducibility problems.

---

# 16. Keep vignettes extensive without making them computationally heavy

There is no need to reduce pedagogical depth merely to make installation faster.

A vignette may remain long and include:

- conceptual background;
- mathematical definitions;
- workflow diagrams;
- code;
- figures;
- tables;
- interpretation;
- common mistakes;
- agronomic examples;
- diagnostic discussion;
- reporting guidance;
- limitations;
- reproducibility notes.

Only the **expensive computation** should be separated from release-time execution.

The desired combination is:

```text
extensive documentation
+
full code visibility
+
precomputed heavy results
+
fast installation
```

---

# 17. Prefer self-contained HTML where practical

For normal package vignettes, `rmarkdown::html_vignette` is preferred because it is lightweight and integrates well with R package documentation.

Where practical, ensure that required figures and resources are available inside the installed package so the vignette works offline.

Do not require internet access merely to see figures.

If fully self-contained HTML becomes excessively large, use local package assets with stable relative references instead.

Always verify the final installed HTML, not only the source Rmd.

---

# 18. Figures from expensive analyses

Figures based on expensive analyses should be generated during the deliberate reproduction/build stage.

Recommended flow:

```text
expensive analysis
↓
frozen result
↓
figure-generation script
↓
validated figure
↓
vignette HTML
```

The vignette should not rerun the underlying expensive model merely to recreate a plot.

Where possible, regenerate the plot from the compact frozen result rather than embedding a static screenshot. This preserves flexibility and transparency while still avoiding the expensive upstream computation.

---

# 19. GitHub release tarballs

In addition to the GitHub repository, publish the validated package source tarball as a GitHub Release asset.

Recommended artifact:

```text
PackageName_0.3.0.tar.gz
```

This provides a frozen, auditable release distinct from the development branch.

Recommended conceptual distinction:

```text
GitHub repository
    → active development

GitHub Release tarball
    → frozen validated release

CRAN package
    → official distribution
```

A release tarball is preferable when users need the exact artifact that passed validation.

---

# 20. Fast build mode for development

Once `inst/doc/` contains current prebuilt vignettes, developers may use:

```bash
R CMD build --no-build-vignettes PackageName
```

for fast intermediate package builds.

This is suitable for development and some internal release-candidate iterations.

It should **not** replace the final release validation.

---

# 21. Final release build must still prove reproducibility

Even though users should not rebuild vignettes during installation, the package maintainer must rebuild them during final release validation.

Required final sequence:

```text
1. regenerate any frozen results intentionally changed
2. render all vignette sources
3. inspect precompiled HTML
4. verify inst/doc matches current sources
5. run tests
6. R CMD build
7. R CMD check
8. R CMD check --as-cran
9. verify vignette rebuild succeeds
10. freeze exact source tarball
11. calculate SHA-256
```

This distinction is mandatory:

> **Users install precompiled documentation. Maintainers must still prove that the documentation can be rebuilt for the release.**

---

# 22. Never claim frozen/release-ready after source changes

Any change to:

```text
R/
man/
DESCRIPTION
NAMESPACE
vignettes/
inst/doc/
inst/extdata/
tests/
```

that affects the package release invalidates the previous source tarball hash.

After such a change:

```text
rebuild
→ recheck
→ recalculate SHA-256
```

must be performed before declaring the release frozen.

---

# 23. Validate installed vignette availability

After installing the final package tarball into a clean library, explicitly verify:

```r
vignette(package = "PackageName")
```

and open several representative vignettes.

At minimum verify:

```r
vignette("v00-foundations-to-advanced-tutorial", package = "PackageName")
```

plus:

- one lightweight core vignette;
- one vignette containing frozen expensive results;
- one optional-backend vignette.

The validation should prove that precompiled documentation is actually installed and not merely present in the source tree.

---

# 24. Optional helper: package vignette registry

For packages with many vignettes, implement a helper such as:

```r
package_vignettes()
```

or, in a phenotyping package:

```r
pheno_vignettes()
```

Recommended fields:

```text
vignette
title
topic
backend
requires_python
requires_gpu
precompiled
reproduction_script
status
```

This improves discoverability.

Example conceptual output:

| vignette | topic | backend | precompiled | heavy reproduction |
|---|---|---|---:|---:|
| v00 | foundations | core | yes | no |
| v14 | PlantCV | Python | yes | optional |
| v17 | YOLO | Python | yes | optional |
| v18 | LeafMachine2 | Python | yes | optional |
| v21 | cross-engine | multiple | yes | optional |

---

# 25. Link functions to relevant vignettes

Exported functions should reference related vignettes where useful.

For example:

```text
See also:
vignette("v17-yolo-workflows", package = "PackageName")
```

This provides a path from:

```r
?pheno_detect
```

to the long-form tutorial without forcing the manual page itself to become excessively long.

---

# 26. Release README guidance

The README should explain the installation/documentation policy.

Suggested text:

> Package vignettes are distributed precompiled. Standard GitHub installation does not need to rebuild them. The complete vignette sources remain in `vignettes/`, and reproducibility scripts for expensive examples are stored separately. Rebuilding all vignette analyses is a developer/reproducibility operation, not an installation requirement.

Recommended GitHub command:

```r
remotes::install_github(
  "OWNER/REPOSITORY",
  build_vignettes = FALSE
)
```

Then:

```r
vignette(package = "PackageName")
```

---

# 27. `.Rbuildignore` policy

Do not accidentally exclude required vignette sources or installed documentation.

Normally do **not** exclude:

```text
vignettes/
inst/doc/
inst/extdata/vignette-results/
```

when those are intentionally part of the release strategy.

Do exclude temporary validation artifacts, for example:

```text
^validation_.*[.](log|out|err|txt)$
^.*[.]Rcheck$
^\.Rproj\.user$
```

Package-specific freeze reports may also be excluded if they are development-only.

Always inspect the final tarball contents.

---

# 28. Size control

Precompilation must not make the package unreasonably large.

Prefer:

```text
small example images
small masks
compressed RDS result tables
compact prediction objects
moderate-resolution figures
HTML vignette outputs
```

Avoid:

```text
large raw image archives
full model weights
large training checkpoints
entire benchmark datasets
orthomosaic TIFFs
uncompressed tensors
```

Large scientific assets should live outside the package and be referenced reproducibly.

---

# 29. Reproducibility metadata ledger

For packages with scientific documentation, maintain a ledger of expensive documentation artifacts.

Suggested file:

```text
inst/metadata/vignette_artifacts.csv
```

Suggested columns:

```text
artifact_id
vignette
source_script
created_on
package_version
backend
backend_version
model_id
model_hash
input_hash
seed
output_file
output_hash
notes
```

This makes precomputed documentation auditable.

---

# 30. Recommended release checklist

Before considering a release ready, confirm all items below.

## Source and documentation

- [ ] Every vignette source is present in `vignettes/`.
- [ ] Every release vignette has current precompiled HTML.
- [ ] `inst/doc/` contains the intended installed vignette outputs.
- [ ] Long vignettes remain pedagogically complete.
- [ ] Figures are available offline after installation.
- [ ] Expensive analyses are not rerun during ordinary installation.
- [ ] Heavy results have explicit provenance.
- [ ] Reproduction scripts exist for heavy results.

## Installation behavior

- [ ] GitHub installation works with `build_vignettes = FALSE`.
- [ ] Installed vignettes are visible through `vignette(package=...)`.
- [ ] CRAN/source tarball installation does not require Python.
- [ ] No internet access is required to read installed vignettes.
- [ ] No model download occurs during package installation.

## Validation

- [ ] All lightweight vignette code executes.
- [ ] Frozen results load correctly.
- [ ] Heavy backend absence is handled cleanly.
- [ ] Vignettes rebuild successfully during final release validation.
- [ ] `R CMD check` passes.
- [ ] `R CMD check --as-cran` has no package-caused ERROR/WARNING/NOTE.
- [ ] The exact final tarball has been inspected.
- [ ] SHA-256 has been recorded after the final check.

---

# 31. Recommended end-to-end workflow

The standard release workflow should be:

```text
WRITE/UPDATE VIGNETTES
        ↓
RUN EXPENSIVE ANALYSES ONCE
        ↓
FREEZE COMPACT RESULTS
        ↓
RECORD PROVENANCE
        ↓
RENDER ALL VIGNETTES
        ↓
STORE HTML IN inst/doc
        ↓
VISUALLY INSPECT HTML
        ↓
RUN UNIT/SCIENTIFIC TESTS
        ↓
R CMD build
        ↓
R CMD check
        ↓
R CMD check --as-cran
        ↓
INSTALL EXACT TARBALL
        ↓
VERIFY vignette(package = ...)
        ↓
CALCULATE SHA-256
        ↓
PUBLISH GITHUB RELEASE / CRAN
```

The standard user workflow should be:

```text
INSTALL PACKAGE
        ↓
NO VIGNETTE REBUILD
        ↓
NO HEAVY BACKEND EXECUTION
        ↓
NO DOWNLOAD
        ↓
library(PackageName)
        ↓
vignette(package = "PackageName")
        ↓
FULL DOCUMENTATION AVAILABLE
```

---

# 32. Mandatory design rule for future package-building skills

When building R packages with extensive instructional documentation, the package-building workflow should default to the following policy unless the user explicitly requests otherwise:

> **Keep vignette sources in `vignettes/`, distribute validated precompiled HTML in `inst/doc/`, store compact precomputed outputs for expensive examples, preserve explicit reproduction scripts, recommend GitHub installation with `build_vignettes = FALSE`, and rebuild all vignette sources only during release validation rather than during each user installation.**

For packages involving Python, deep learning, GPU computation, image analysis, large simulations, or other expensive operations:

> **Heavy vignette calculations must be separated from normal rendering. Vignettes should show complete reproducible code while using validated frozen outputs for release rendering.**

For every final release:

> **The fact that users receive precompiled vignettes does not remove the maintainer's obligation to demonstrate that all vignette sources rebuild successfully before freezing the exact release tarball.**

---

# 33. Expected benefits

This architecture provides all of the following simultaneously:

- extensive vignettes;
- illustrated tutorials;
- advanced worked examples;
- fast GitHub installation;
- fast CRAN installation;
- no mandatory Python for documentation access;
- no mandatory GPU;
- no repeated training;
- no internet dependency during package checks;
- full scientific reproducibility;
- auditable precomputed outputs;
- cleaner CI/CD;
- more reliable CRAN checks;
- stable documentation available immediately after installation.

The governing principle is simple:

> **Precompute expensive science, pre-render documentation, preserve full reproducibility, and never make ordinary package installation repeat work that belongs to release preparation.**


## 0.4.0 longitudinal documentation extension

Version 0.4.0 extends the precompiled-documentation standard to ten additional longitudinal tutorials (`v23`--`v32`). Their source Rmd files remain authoritative, while `inst/doc/` supplies immediately available HTML for ordinary GitHub installations with `build_vignettes = FALSE`.

The transferred 0.4.0 snapshot may contain static Pandoc previews for newly written or extended tutorials. These are installation/documentation previews only. Before freezing a release, rerender all 33 vignette sources with R/knitr, visually inspect the resulting HTML, update `inst/metadata/vignette_artifacts.csv`, build the exact tarball, and verify installed vignette discovery from that tarball.

Compact temporal reference outputs live in `inst/extdata/vignette-results/`; the regeneration script is `data-raw/vignette-results/build-temporal-reference-results.R`, and hashes are recorded in `inst/metadata/vignette_result_artifacts.csv`.


# OmniPhenoR 1.0.0 consolidated vignette policy

Version 1.0.0 contains **44 vignette sources (v00-v43)** and matching
precompiled HTML documents. The source Rmd files remain authoritative.

Normal GitHub installation:

```r
remotes::install_github(
  "wep69/OmniPhenoR",
  build_vignettes = FALSE
)
```

must install the documentation without rerunning model training, Python
backends, GPU workloads, large simulations, remote APIs, or internet downloads.

Before a release is frozen, the maintainer must delete/replace preview outputs
by rebuilding all Rmd files with the release R environment and then repeat
`R CMD build`, `R CMD check`, and `R CMD check --as-cran`.

The exact hashes of the current source/HTML pairs are recorded in:

```text
inst/metadata/vignette_artifacts.csv
```

Any change to a vignette source invalidates the corresponding HTML hash and
requires a new authoritative render before release freeze.
