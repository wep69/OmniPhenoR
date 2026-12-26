# OmniPhenoR

**Unified multiscale plant digital phenotyping workflows, R-first.**

`OmniPhenoR` keeps the whole phenotyping chain inside one auditable R
API: image segmentation and morphology, RGB vegetation indices, texture,
longitudinal growth and repeated measures, presentation tables and
figures, bootstrap and Bayesian inference, wavelet descriptors, and
probability calibration with split-conformal prediction sets. Its
scientific grammar is:

**image / series -> declared processing choices -> traits with units ->
tables and figures that declare their parameters -> uncertainty with its
source labelled -> calibration and coverage checked, not assumed.**

Uncertainty is never relabelled: bootstrap frequencies are not posterior
probabilities, priors are never defaulted, calibration metrics fitted
in-sample are declared in-sample, conformal coverage is marginal (not
per-class), and failed replicates stay in the denominator.

> **Status.** Version 1.1.0 (239 exports, 106 registered S3 methods,
> 44 precompiled vignettes). The eight numbered examples below are
> self-contained — each starts from `library(OmniPhenoR)` — and were
> proved in isolated clean R sessions against the 1.1.0 source
> (`EXAMPLE_OK 8/8`). All teaching data from `pheno_data()` are
> frozen simulations: they demonstrate the workflow and are not evidence
> about any real plant. Numbers quoted in the text were computed by
> running the example code, not typed by hand.

## Installation

Full install, with the suggested packages (optional backends such as
`torch`, `brms`, `terra`/`sf`, Arrow/DuckDB) and vignettes, with
`remotes`:

```r
# Installation (not executed in the example proof)
remotes::install_github(
  "wep69/OmniPhenoR",
  dependencies = TRUE,
  build_vignettes = TRUE,
  upgrade = "ask",
  force = FALSE
)
```

The same full install with `pak`:

```r
# Installation (not executed in the example proof)
pak::pak("wep69/OmniPhenoR", dependencies = TRUE)
```

Quick install (required dependencies only — `digest`, `ggplot2`,
`tibble` — the core workflows, including every example below, run
without any optional backend):

```r
# Installation (not executed in the example proof)
remotes::install_github("wep69/OmniPhenoR", dependencies = FALSE)
# or
pak::pak("wep69/OmniPhenoR")
```

`dependencies = TRUE` also pulls the `Suggests` list, which is large;
expect a long install and possible platform-specific failures in
optional backends. They are never required for installation,
documentation access, or the core workflows, and are never installed
automatically by the package. Use `pheno_capabilities()` to see which
optional engines are available on your machine. All 44 vignettes ship
precompiled inside the package, so they remain available even with the
quick installation:

```r
library(OmniPhenoR)
vignette(package = "OmniPhenoR")
vignette("v43-omniphenor-1.0-integrated-workflow", package = "OmniPhenoR")
```

## Examples

### Example 1 — Segmentation and morphology with a declared physical scale

Pixel counts are not physical areas until a scale calibration is
applied, so the scale is an explicit object: here 100 pixels correspond
to a known 50 mm reference. The segmentation index and Otsu threshold
are recorded in the mask itself.

```r
library(OmniPhenoR)

img  <- pheno_data("leaf_rgb")            # 96 x 128 x 3 simulated leaf image
mask <- pheno_segment(img, index = "ExG") # Otsu threshold, recorded in mask
mean(mask)                                # foreground fraction

scale <- pheno_calibrate_scale(100, 50, "mm")  # 100 px = 50 mm
pheno_morphology(mask, scale = scale)
```

The mask keeps 2,872 of 12,288 pixels (23.4% foreground; ExG threshold
-0.0458) as a single connected object. With the declared scale
(0.5 mm/px) that object measures 718 mm² in area, 107.6 mm in perimeter
(Crofton estimator, not exposed-edge counting), 30.2 mm equivalent
diameter, circularity 0.780, ellipse aspect ratio 2.28 and
eccentricity 0.899, inside a 92 x 40 px (46 x 20 mm) bounding box.
Change the index or threshold and the foreground fraction moves — which
is why both are stored in the object and printed by every table and
figure below.

### Example 2 — RGB vegetation indices, summarised inside the mask

The index catalog is explicit about formulas and scaling: some
historical indices are byte-scale (magnitude of order 10–100) and are
not comparable with unit-scale indices without checking the catalog's
`scaling` field.

```r
library(OmniPhenoR)

img  <- pheno_data("leaf_rgb")
mask <- pheno_segment(img, index = "ExG")

nrow(pheno_rgb_catalog())   # registered indices, with formula and scaling
pheno_rgb_summary(img, c("ExG", "NGRDI", "GLI", "VARI", "TGI"), mask = mask)

idx <- pheno_rgb_indices(img, c("ExG", "NGRDI", "GLI"))
dim(idx)                    # one layer per index, same H x W as the image
mean(idx[, , "ExG"])        # whole-image mean, background included
```

The catalog registers 59 indices. Inside the leaf mask (n = 2,872 px)
the means are ExG 0.781 (sd 0.306), NGRDI 0.435, GLI 0.478, VARI 0.554
and TGI 34.6 — TGI's magnitude is its declared byte-scale definition,
not a greener leaf. Over the whole image, background included, mean ExG
collapses to 0.026: index summaries without a declared mask mostly
describe the background. `NGRDI` is canonically `(G-R)/(G+R)` here; the
three-channel variant is exposed separately as `NGRDI3` rather than
silently changing definitions.

### Example 3 — Presentation: tidy/glance tables, summary, figure, report

Every result class has `tidy()` (one row per observation/component),
`glance()` (one row per object), an interpretive `summary()` that
states its cautions, and `autoplot()`/`plot()` figures whose subtitle
and caption declare the recorded parameters, missing values and the
presence or absence of an uncertainty band. Alt text is attached to
every figure.

```r
library(OmniPhenoR)

img  <- pheno_data("leaf_rgb")
mask <- pheno_segment(img, index = "ExG")

tidy(mask)     # background / foreground / missing (NA), explicitly
glance(mask)   # one row: n, n_na, dimensions, foreground %, index, threshold
summary(mask)  # reading generated from the numbers, with cautions

report <- tempfile(fileext = ".md")
pheno_report(mask, report, title = "Leaf mask")  # Markdown + figure PNG
file.exists(report)
readLines(report, n = 4)

fig <- autoplot(mask, image = img)
ggplot2::get_alt_text(fig)
fig
```

`tidy(mask)` reports background 9,416 px (76.6%), foreground 2,872 px
(23.4%) and missing (NA) 0 px — missing is a declared category, never
dropped silently. The summary reads the same numbers back ("Foreground
covers 23.4% of 12288 pixels (0 missing); index ExG, threshold
-0.04577") and warns that a binary mask carries no per-pixel uncertainty
and that pixel counts are not physical areas without a scale.
`pheno_report()` writes a Markdown report with the recorded parameters,
QC, both tables, an embedded figure with alt text and the generated
interpretation; it refuses to overwrite without `overwrite = TRUE`.

![ExG segmentation mask overlaid on the simulated leaf image; foreground covers 23.4% of the 96 by 128 pixel image](man/figures/example3-mask-overlay.png)

### Example 4 — Longitudinal series and growth curves

Repeated plant-level traits keep subject identity, treatment, block and
environment explicit. Growth models are fitted per plant, and dynamic
traits (AUC, maximum growth rate, times to 25/50/75% of the asymptote)
are derived without discarding the original trajectory.

```r
library(OmniPhenoR)

d    <- pheno_data("growth_series")  # 12 plants, 2 traits, days 0-28
leaf <- subset(d, trait == "leaf_area")

s <- pheno_series(d, id = "plant_id", time = "day", trait = "trait",
                  value = "value",
                  group = c("treatment", "block", "environment"))
glance(s)

g <- pheno_growth(leaf, "day", "value", model = "logistic",
                  group = "plant_id")
glance(g)               # 12 series, failures counted, not hidden
pheno_growth_traits(g)  # AUC, max rate, t25/t50/t75 per plant

fig <- autoplot(g)
ggplot2::get_alt_text(fig)
fig
```

The series object holds 120 observations from 12 subjects over days
0–28 with 0 missing values. All 12 logistic fits converge
(`n_failed = 0`, declared in `glance()`); per-plant AUC ranges from
1,717 to 2,047 value·days, maximum growth rate from 4.70 to 6.27
value/day, and time to half the asymptote (t50) from day 12.3 to 13.4.
The figure shows observed points and fitted curves for all 12 series;
with more than 8 series the caption declares that the 8-colour
Okabe–Ito palette is recycled, rather than letting colours silently
repeat.

![Observed leaf-area points and fitted logistic growth curves for 12 simulated plants over days 0 to 28](man/figures/example4-growth-curves.png)

### Example 5 — Cluster bootstrap over plants, not over rows

Rows from the same plant are not independent, so the bootstrap
resamples whole plants (clusters) and recomputes the statistic — here
the AUC of the mean leaf-area trajectory — on each resample. Interval
method, replicate count, Monte Carlo SE and failed replicates are all
reported.

```r
library(OmniPhenoR)

leaf <- subset(pheno_data("growth_series"), trait == "leaf_area")

stat_auc <- function(z) {
  day_mean <- aggregate(value ~ day, z, mean)
  c(auc = pheno_auc(day_mean, "day", "value"),
    mean_value = mean(z$value))
}

boot <- pheno_time_bootstrap(leaf, "plant_id", stat_auc,
                             R = 200, seed = 1, method = "bca")
boot$interval
```

The AUC estimate is 1,894 value·days with a 95% BCa interval of
[1,832, 1,957] (bootstrap SE 33.2, Monte Carlo SE 2.35 at R = 200);
mean leaf area is 67.1 [65.0, 69.2]. The function warns, correctly,
that with only 12 subjects BCa intervals at 95% can undercover and
should be read as approximate: more subjects help more than more
replicates. A bootstrap interval is a statement about resampling
variability — it is not a posterior probability, and the package never
renames it as one.

### Example 6 — Bayesian proportion with a declared prior, and a declared loss

There is no default prior: the Beta prior is a required argument, a
prior-sensitivity table is always returned, and `pd`/ROPE are only
computed for a declared threshold/ROPE. Decisions are only made under a
declared loss function.

```r
library(OmniPhenoR)

# 18 of 20 plants classified as healthy; prior declared, not defaulted
bp <- pheno_bayes_proportion(18, 2, prior = c(1, 1), threshold = 0.5)
bp$summary
bp$sensitivity   # same data under prior concentration x 0.5 and x 2

set.seed(1)
draws <- rbeta(4000, 19, 3)  # posterior draws, e.g. from an MCMC fit
pheno_posterior_summary(draws, threshold = 0.5, rope = c(0.45, 0.55))

pheno_posterior_decision(
  draws - 0.5, c("adopt", "wait"),
  loss = function(draw, action)
    if (action == "adopt") pmax(0, -draw) + 0.02 else pmax(0, draw)
)$table

grid <- data.frame(p = seq(0.3, 1, length.out = 400))
grid$density <- dbeta(grid$p, bp$summary$post_alpha, bp$summary$post_beta)
hdi <- subset(grid, p >= bp$summary$hdi_lower & p <= bp$summary$hdi_upper)
fig <- ggplot2::ggplot(grid, ggplot2::aes(p, density)) +
  ggplot2::geom_area(data = hdi, fill = pheno_palette()[1], alpha = 0.35) +
  ggplot2::geom_line(colour = pheno_palette()[1], linewidth = 0.9) +
  ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed") +
  ggplot2::labs(
    title = "Posterior for the healthy-plant proportion",
    subtitle = "Beta(19, 3) from 18/20 with declared Beta(1, 1) prior; shading = 95% HDI",
    x = "Proportion", y = "Posterior density",
    caption = "Dashed line: declared threshold 0.5. Simulated teaching example.",
    alt = "Beta posterior density for the healthy proportion, centred near 0.87 with the 95% highest-density interval shaded, well above the 0.5 threshold line."
  ) +
  theme_pheno()
fig
```

With a declared Beta(1, 1) prior, 18 successes and 2 failures give a
Beta(19, 3) posterior: mean 0.864, median 0.875, 95% HDI [0.723,
0.982], and probability above the declared 0.5 threshold essentially 1.
Halving or doubling the prior concentration moves the mean to 0.881 or
0.833 — the sensitivity table makes that prior influence visible
instead of hiding it. Summarising 4,000 posterior draws reports the
same centre with ESS 3,733 and Monte Carlo SE 0.0012 for the mean, so
simulation noise is quantified, not ignored. Under the declared loss
(adopting costs a fixed 0.02 plus any shortfall below 0.5; waiting
costs the forgone excess), expected loss is 0.020 for "adopt" versus
0.364 for "wait" — a conclusion conditional on that loss, as the
returned note states. For regression models, `pheno_bayes_brms()` is a
guarded `brms` wrapper (Suggests) that likewise requires an explicit
prior.

![Beta(19, 3) posterior density for the healthy-plant proportion with the 95% highest-density interval shaded, centred near 0.87 and well above the dashed 0.5 threshold](man/figures/example6-posterior.png)

### Example 7 — Wavelet texture: DWT energy and shift-averaged descriptors

The decimated Haar transform is not shift-invariant: shifting the image
by one pixel can move energy between bands. `pheno_dwt()` reports the
plain decomposition; `pheno_dwt_shift_average()` averages energy
fractions over all parity circular shifts and reports the across-shift
sd, so shift sensitivity is visible instead of hidden.

```r
library(OmniPhenoR)

gray <- pheno_data("leaf_gray")
mask <- pheno_data("leaf_mask")

pheno_dwt(gray, levels = 2, mask = mask)$summary

ws <- pheno_dwt_shift_average(gray, levels = 2, mask = mask)
ws

ws$band_label <- factor(paste0("L", ws$level, " ", ws$band),
                        levels = paste0("L", ws$level, " ", ws$band))
fig <- ggplot2::ggplot(
    ws, ggplot2::aes(band_label, 100 * energy_fraction_mean)) +
  ggplot2::geom_col(fill = pheno_palette()[1], width = 0.65) +
  ggplot2::geom_errorbar(
    ggplot2::aes(ymin = 100 * (energy_fraction_mean - energy_fraction_sd),
                 ymax = 100 * (energy_fraction_mean + energy_fraction_sd)),
    width = 0.2) +
  ggplot2::labs(
    title = "Haar wavelet detail-band energy, shift-averaged",
    subtitle = "Mean over all 16 parity circular shifts; bars = mean, whiskers = sd across shifts",
    x = "Level and band (LH/HL/HH)", y = "Energy fraction (%)",
    caption = "Detail bands only; the LL approximation carries the remaining energy. Circular shifts wrap the image edge.",
    alt = "Bar chart of shift-averaged Haar detail-band energy fractions; level-2 LH is largest at about 0.40 percent, followed by level-1 LH at about 0.27 percent, with across-shift standard deviations shown as whiskers."
  ) +
  theme_pheno()
fig
```

Detail bands carry a small share of total energy — the LL approximation
holds the rest — and the largest detail contribution is the level-2 LH
(coarse horizontal-detail) band: shift-averaged fraction 0.00403
(0.40%), versus 0.00335 unshifted, with across-shift sd 0.00056. That
gap between unshifted and shift-averaged values is exactly the shift
sensitivity a single decimated transform would hide. Circular shifting
wraps the image edge; that declared convention is the price of parity
averaging without inventing pixels.

![Shift-averaged Haar wavelet detail-band energy fractions for the simulated leaf image; level-2 LH largest at about 0.40 percent, whiskers show the standard deviation across 16 parity shifts](man/figures/example7-wavelet-energy.png)

### Example 8 — Calibration and conformal prediction, checked on held-out data

A classifier can rank well and still report dishonest probabilities.
Here the truth is known by construction: raw probabilities are
overconfident by a factor of 2 on the logit scale, temperature scaling
is fitted on a calibration split only, and metrics are assessed on
held-out data. Split-conformal sets and intervals then give
finite-sample marginal coverage under exchangeability.

```r
library(OmniPhenoR)

set.seed(42)
n <- 600
logit_true <- rnorm(n, 0, 1.2)
y <- rbinom(n, 1, plogis(logit_true))
p_raw <- plogis(2 * logit_true)   # overconfident: true temperature = 2
cal <- 1:300; tst <- 301:600

fit <- pheno_calibrate_probability(y[cal], p_raw[cal], method = "temperature")
fit$parameter                     # recovered temperature
fit$metrics_before; fit$metrics_after   # declared in-sample

p_cal <- pheno_apply_calibration(fit, p_raw[tst])
pheno_probability_calibration(y[tst], p_raw[tst])$metrics  # held out, raw
pheno_probability_calibration(y[tst], p_cal)$metrics       # held out, calibrated
pheno_calibration_bootstrap(y[tst], p_cal, R = 200, seed = 1)$interval

pheno_conformal_sets(y[cal], pheno_apply_calibration(fit, p_raw[cal]),
                     c(0.5, 0.95, 0.05), alpha = 0.1)$sets

set.seed(7)
y_c <- rnorm(200)
pheno_conformal_interval(y_c, y_c + rnorm(200, 0, 0.5),
                         c(-1, 0, 1), alpha = 0.1)$interval

pheno_coverage_simulation(
  function(i) {
    x <- rnorm(30)
    c(lower = mean(x) - 1.96 / sqrt(30),
      upper = mean(x) + 1.96 / sqrt(30), truth = 0)
  }, reps = 200, seed = 1)$summary

grid <- data.frame(p_raw = seq(0.01, 0.99, length.out = 200))
grid$p_cal <- pheno_apply_calibration(fit, grid$p_raw)
fig <- ggplot2::ggplot(grid, ggplot2::aes(p_raw, p_cal)) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  ggplot2::geom_line(colour = pheno_palette()[1], linewidth = 0.9) +
  ggplot2::labs(
    title = "Temperature calibration map",
    subtitle = sprintf("Fitted temperature %.2f (true value 2 by construction)",
                       fit$parameter),
    x = "Raw probability", y = "Calibrated probability",
    caption = "Dashed line: identity (already calibrated). Overconfident probabilities are pulled toward 0.5.",
    alt = "Calibration map pulling raw probabilities toward 0.5: a raw 0.95 becomes about 0.81 and a raw 0.05 becomes about 0.19, with the identity line dashed for reference."
  ) +
  theme_pheno()
fig
```

Temperature scaling recovers T = 2.08 against the true value 2. The
in-sample ECE improvement (0.106 to 0.025) is declared in-sample; the
honest check is held out, where ECE falls from 0.101 (raw) to 0.022
(calibrated), log loss from 0.666 to 0.588 and Brier score from 0.428
to 0.402, at unchanged accuracy 0.693 — calibration fixes the
probabilities, not the ranking. (The Brier score here is the sum over
classes, range [0, 2]; for binary vector input it is twice the
conventional `mean((p - y)^2)`, as returned in `brier_definition`.) The
calibration bootstrap puts a 95% percentile interval of [0.363, 0.441]
on the held-out Brier score, with Monte Carlo SE reported and failed
replicates counted. At alpha = 0.1 the conformal sets are {0, 1} for a
calibrated probability of 0.5 — honest ambiguity, reported rather than
forced — {1} at 0.95 and {0} at 0.05; the conformal interval half-width
is 0.879. Coverage is marginal under exchangeability, not conditional
or per-class, and `pheno_coverage_simulation()` checks any interval
procedure against known truth with failures counted as non-coverage
(here 0.945 over 200 attempted replicates at nominal 0.95).

![Temperature calibration map with fitted temperature 2.08 pulling overconfident raw probabilities toward 0.5, against the dashed identity line](man/figures/example8-calibration-map.png)

## What else is in the package

Beyond the examples, the 239 exports cover: texture analysis (first
order, GLCM, GLRLM, LBP, HOG, Laws, Gabor, FFT, multiscale); disease
severity and AUDPC; object detection, instances and tiling; native R
`torch` deep learning (classification, semantic/instance segmentation,
U-Net) with leakage-aware data splitting; optional external backends
(PlantCV, Ultralytics YOLO, LeafMachine2, Python via `reticulate`)
behind a capability registry — `pheno_capabilities()` reports what is
actually available, and unavailable engines fail with a declared reason
rather than silently substituting another method; longitudinal models
(repeated measures, functional data/FPCA, changepoints, thermal time,
stress/recovery); experiment-level data infrastructure (catalogs,
checksums, lineage, manifests); MIAPPE 1.2 and BrAPI v2 interoperability;
FAIR evidence audits; and portable reproducibility bundles. The 44
precompiled vignettes (`v00`–`v43`) walk through each layer, ending in
an integrated end-to-end workflow.

## Safeguards and limitations

- **Declared choices.** Index, threshold, direction, scale, prior, loss,
  threshold/ROPE and calibration method are explicit arguments recorded
  in the returned objects; nothing consequential is defaulted silently.
- **Missing data.** NA is a declared category in tables and figures,
  counted in `glance()` and captions, never dropped without a trace.
- **Uncertainty labels.** Bootstrap, posterior, conformal and
  calibration statements keep their own names and assumptions
  (cluster resampling; declared prior; marginal coverage under
  exchangeability; in-sample versus held-out metrics).
- **Optional backends.** `torch`, Python engines, `brms`, Arrow/DuckDB
  and spatial packages are Suggests: the core installs and runs without
  them, and the Bayesian regression wrapper was not numerically
  executed in the validation environment — the analytic/draws layer is
  the verified core.
- **Teaching data.** `pheno_data()` objects are frozen simulations for
  examples and tests, not field evidence; example numbers demonstrate
  the workflow only.

## Documentation

- Online documentation: <https://wep69.github.io/OmniPhenoR/>
- `v00` — foundations-to-advanced tutorial (long form)
- `v01`–`v12` — classical image analysis and native R deep learning
- `v13`–`v22` — optional Python/external backends, detection and
  interoperability
- `v23`–`v32` — longitudinal phenotyping, growth, thermal time, repeated
  measures, functional data, disease progress, stress/recovery, UAV
  time series, environmental covariates, temporal validation
- `v33`–`v42` — experiment data model, catalogs/storage,
  Parquet-Arrow-DuckDB, MIAPPE, BrAPI, FAIR, provenance/checksums/
  lineage, controlled vocabularies, portable research packages,
  publication and reuse
- `v43` — integrated end-to-end workflow

## Validation status

Version 1.1.0 consolidates the audited development series
1.0.0.9002-1.0.0.9009 with no API change relative to 1.0.0.9009
(documentation, README figures, infographics and cheatsheet aside).
For 1.0.0.9009: test suite PASS 1234 / FAIL 0 / SKIP 2 on the
validation PC; `R CMD check --as-cran` 0 ERROR / 0 WARNING / 1 NOTE
(new submission / development version / README URL). Known-truth
calibration checks include 95% HDI coverage 0.958 (MCSE 0.009) under
a correct prior and a flagged 0.602 under a sceptical prior,
split-conformal coverage 0.900 at alpha = 0.1 (MCSE 0.003), and
recovery of a true temperature of 2 as 2.03. The eight examples above
were proved in isolated clean sessions against the 1.1.0 source:
`EXAMPLE_OK 8/8`. Publication, tag, site, CRAN and CI are separate
maintainer decisions.

## Infographics and cheatsheet

The 20-panel English infographic series (Scheme D, Herbarium Digital;
239/239 exports, generated illustrations declared schematic on every
panel) ships in
[`inst/infographics/image-en/`](inst/infographics/image-en/index.md),
with the single-file atlas
[`OmniPhenoR-1.1.0-infographics-atlas.pdf`](inst/infographics/image-en/OmniPhenoR-1.1.0-infographics-atlas.pdf).
The formatted English cheatsheet (239/239 exported functions, exact
`formals()` signatures) ships in
[`inst/cheatsheet/`](inst/cheatsheet/OmniPhenoR_cheatsheet_EN.html)
(HTML and PDF). After installation both are available under
`system.file("infographics", package = "OmniPhenoR")` and
`system.file("cheatsheet", package = "OmniPhenoR")`.

## Citation and licence

Please cite the package as shown by `citation("OmniPhenoR")` /
`pheno_citation()`. Licence: MIT (see `LICENSE`).
