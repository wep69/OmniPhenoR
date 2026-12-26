# Fase 1 (escopo A): morphology perimeter/circularity/aspect, COM1/COM2
# scales, relative AUDPC scale declaration, declared NA handling in
# AUC/GDD, and repeated-measures comparison guards. All expectations are
# against known geometric/arithmetic truth, not against previous output.

test_that("large disc recovers Euclidean perimeter and circularity near 1", {
  r <- 40
  n <- 2 * r + 21
  ij <- expand.grid(1:n, 1:n)
  ctr <- r + 11
  m <- matrix((ij[, 1] - ctr)^2 + (ij[, 2] - ctr)^2 <= r^2, n, n)
  z <- pheno_morphology(m)
  expect_equal(nrow(z), 1)
  # 4-neighbour edge counting gave perimeter ~324 and circularity ~0.60 here.
  expect_equal(z$perimeter_px, 2 * pi * r, tolerance = 0.02)
  expect_gt(z$circularity, 0.97)
  expect_lte(z$circularity, 1)
  expect_equal(z$aspect_ratio, 1, tolerance = 0.05)
})

test_that("square and rectangle geometry stay close to truth", {
  sq <- matrix(FALSE, 60, 60); sq[11:50, 11:50] <- TRUE  # 40 x 40
  z <- pheno_morphology(sq, connectivity = 4)
  expect_equal(z$area_px, 1600)
  expect_equal(z$perimeter_px, 160, tolerance = 0.04)
  # Crofton underestimates axis-aligned square perimeter by ~2.5% at this
  # size (declared discretisation bias), inflating circularity accordingly.
  expect_equal(z$circularity, pi / 4, tolerance = 0.07)
  expect_equal(z$aspect_ratio, 1, tolerance = 0.01)
  expect_equal(z$bbox_aspect_ratio, 1)

  rect <- matrix(FALSE, 40, 50); rect[11:20, 11:30] <- TRUE  # 10 x 20
  zr <- pheno_morphology(rect, connectivity = 4)
  expect_equal(zr$perimeter_px, 60, tolerance = 0.06)
  expect_equal(zr$aspect_ratio, 2, tolerance = 0.1)
  expect_equal(zr$bbox_aspect_ratio, 2)
})

test_that("aspect_ratio is rotation invariant, bbox ratio is not", {
  n <- 160
  ij <- expand.grid(x = 1:n, y = 1:n)
  th <- pi / 6
  u <- (ij$x - 80) * cos(th) + (ij$y - 80) * sin(th)
  v <- -(ij$x - 80) * sin(th) + (ij$y - 80) * cos(th)
  m <- matrix(abs(u) <= 40 & abs(v) <= 15, n, n)  # 80 x 30 rotated 30 degrees
  z <- pheno_morphology(m)
  expect_equal(z$aspect_ratio, 80 / 30, tolerance = 0.15)
  expect_gt(abs(z$bbox_aspect_ratio - z$aspect_ratio), 0.3)
  expect_equal(z$perimeter_px, 220, tolerance = 0.03)
})

test_that("COM1/COM2 use unit-scale CIVE, not byte-scale CIVE", {
  x <- data.frame(R = 0.2, G = 0.6, B = 0.1)
  z <- pheno_rgb_indices(x, c("ExG", "ExGR", "VEG", "CIVE", "COM1", "COM2"),
                         scale = "unit")
  r <- 0.2 / 0.9; g <- 0.6 / 0.9; b <- 0.1 / 0.9
  exg <- 2 * g - r - b
  exgr <- 3 * g - 2.4 * r - b
  veg <- 0.6 / (0.2^0.667 * 0.1^0.333)
  cive_byte <- 0.441 * 51 - 0.811 * 153 + 0.385 * 25.5 + 18.78745
  expect_equal(z$CIVE, cive_byte, tolerance = 1e-10)
  expect_equal(z$COM1, exg + cive_byte / 255 + exgr + veg, tolerance = 1e-10)
  expect_equal(z$COM2, 0.36 * exg + 0.47 * (cive_byte / 255) + 0.17 * veg,
               tolerance = 1e-10)
  # Every term is order 1: the composite must not be dominated by CIVE (~-73).
  expect_lt(abs(z$COM1), 10)
  expect_lt(abs(z$COM2), 5)
  # Representation consistency: byte input gives the same composites.
  zb <- pheno_rgb_indices(data.frame(R = 51, G = 153, B = 25.5),
                          c("COM1", "COM2"), scale = "byte")
  expect_equal(zb$COM1, z$COM1, tolerance = 1e-10)
  expect_equal(zb$COM2, z$COM2, tolerance = 1e-10)
  cat <- pheno_rgb_catalog()
  expect_equal(cat$scaling[cat$index %in% c("COM1", "COM2")], c("unit", "unit"))
  expect_true(all(grepl("CIVE/255", cat$formula[cat$index %in% c("COM1", "COM2")],
                        fixed = TRUE)))
})

test_that("relative AUDPC requires a declared severity scale", {
  # Severity peaks at 20 on a 0-100 scale: normalising by the observed
  # maximum would give 0.50, five times the true relative AUDPC of 0.10.
  expect_equal(pheno_audpc(c(0, 7, 14), c(0, 10, 20)), 140)
  expect_equal(pheno_audpc(c(0, 7, 14), c(0, 10, 20),
                           relative = TRUE, severity_max = 100), 0.10)
  expect_equal(pheno_audpc(c(0, 7, 14), c(0, 10, 20),
                           relative = TRUE, severity_scale = "percent"), 0.10)
  expect_equal(pheno_audpc(c(0, 7, 14), c(0, 0.1, 0.2),
                           relative = TRUE, severity_scale = "proportion"), 0.10)
  expect_error(pheno_audpc(c(0, 7, 14), c(0, 10, 20), relative = TRUE),
               "declared severity scale")
  expect_error(pheno_audpc(c(0, 7, 14), c(0, 10, 120),
                           relative = TRUE, severity_max = 100),
               "exceeds the declared scale maximum")
  expect_error(pheno_audpc(c(0, 7, 14), c(0, 10, 20), relative = TRUE,
                           severity_max = 100, severity_scale = "proportion"),
               "disagree")
})

test_that("disease progress relative AUDPC only under declared scale", {
  d <- data.frame(plant = rep(c("A", "B"), each = 3),
                  day = rep(c(0, 7, 14), 2),
                  severity = c(0, 10, 20, 0, 20, 40))
  z <- pheno_disease_progress(d, "day", "severity", group = "plant")
  expect_true(all(is.na(z$relative_audpc)))
  expect_equal(z$audpc, c(140, 280))
  expect_equal(z$standardized_audpc, c(10, 20))  # audpc / duration
  z2 <- pheno_disease_progress(d, "day", "severity", group = "plant",
                               severity_scale = "percent")
  expect_equal(z2$relative_audpc, c(0.10, 0.20))
})

test_that("NA in AUC/AUDPC is declared, not silently dropped", {
  expect_warning(v <- pheno_auc(c(0, NA, 2), c(0, 1, 2)), "non-finite")
  expect_equal(v, 2)  # trapezoid bridges (0,0)-(2,2)
  expect_error(pheno_auc(c(0, NA, 2), c(0, 1, 2), na_action = "error"),
               "non-finite")
  expect_equal(pheno_auc(c(0, NA, 2), c(0, 1, 2), na_action = "omit"), 2)
  expect_warning(pheno_audpc(c(0, 7, 14), c(0, NA, 20)), "non-finite")
  d <- data.frame(day = c(0, 7, 14), severity = c(0, NA, 20))
  expect_warning(pheno_disease_progress(d, "day", "severity"), "non-finite")
  expect_error(pheno_disease_progress(d, "day", "severity", na_action = "error"),
               "non-finite")
})

test_that("NA in GDD propagates with warning instead of counting as zero", {
  expect_warning(v <- pheno_gdd(c(8, NA, 12), c(20, 22, 25), base = 10),
                 "non-finite")
  expect_equal(v, c(4, NA, NA))
  expect_warning(v0 <- pheno_gdd(c(8, NA, 12), c(20, 22, 25), base = 10,
                                 na_action = "zero"),
                 "zero degree-days")
  expect_equal(v0, c(4, 4, 12.5))
  expect_error(pheno_gdd(c(8, NA, 12), c(20, 22, 25), base = 10,
                         na_action = "error"),
               "non-finite")
  expect_equal(pheno_gdd(c(8, 12), c(20, 24), base = 10, cumulative = FALSE),
               c(4, 8))
})

# Repeated-measures fixtures: treatment/block are numeric codes, constant
# within subject; time varies within subject.
.repeated_fixture <- function() {
  set.seed(42)
  subj <- rep(1:12, each = 4)
  data.frame(
    subject = subj,
    treatment = rep(rep(0:1, each = 6), each = 4),
    block = rep(rep(1:3, 4), each = 4),
    day = rep(c(0, 7, 14, 21), 12),
    value = 10 + rep(rnorm(12, 0, 1), each = 4) +
      rep(c(0, 3), each = 24) +
      (0.5 + 0.2 * rep(rep(0:1, each = 6), each = 4)) *
        rep(c(0, 7, 14, 21), 12) + rnorm(48, 0, 0.5)
  )
}

test_that("treatment and block codes are modelled as factors", {
  d <- .repeated_fixture()
  expect_warning(
    m <- pheno_repeated(d, "value", "day", "treatment", "subject",
                        block = "block", engine = "lm"),
    "aliased")
  expect_true(is.factor(m$fit$model$treatment))
  expect_true(is.factor(m$fit$model$block))
  expect_true(any(grepl("^treatment1$", names(coef(m$fit)))))
  expect_equal(m$method, "ML")
})

test_that("lm aliasing of between-subject treatment is declared", {
  d <- .repeated_fixture()
  expect_warning(
    pheno_repeated(d, "value", "day", "treatment", "subject", engine = "lm"),
    "constant within subject and aliased")
})

test_that("repeated compare bars ML/REML mixing and REML fixed-effect changes", {
  skip_if_not_installed("nlme")
  d <- .repeated_fixture()
  reml_full <- pheno_repeated(d, "value", "day", "treatment", "subject",
                              engine = "nlme", random_slope = FALSE,
                              method = "REML")
  reml_reduced <- pheno_repeated(d, "value", "day", subject = "subject",
                                 engine = "nlme", random_slope = FALSE,
                                 method = "REML")
  ml_full <- pheno_repeated(d, "value", "day", "treatment", "subject",
                            engine = "nlme", random_slope = FALSE,
                            method = "ML")
  ml_reduced <- pheno_repeated(d, "value", "day", subject = "subject",
                               engine = "nlme", random_slope = FALSE,
                               method = "ML")
  expect_error(pheno_repeated_compare(reml_full, reml_reduced),
               "REML fits with different fixed-effects")
  expect_error(pheno_repeated_compare(ml_full, reml_full),
               "Cannot compare ML and REML")
  # ML comparison of different fixed effects is legitimate.
  z <- pheno_repeated_compare(ml_full, ml_reduced)
  expect_equal(nrow(z), 2)
  expect_true(all(is.finite(z$AIC)))
  expect_equal(z$method, c("ML", "ML"))
  # REML comparison under identical fixed effects (correlation structure
  # change) is legitimate.
  reml_ar1 <- pheno_repeated(d, "value", "day", "treatment", "subject",
                             engine = "nlme", correlation = "ar1",
                             random_slope = FALSE, method = "REML")
  z2 <- pheno_repeated_compare(reml_full, reml_ar1)
  expect_equal(nrow(z2), 2)
  expect_equal(z2$method, c("REML", "REML"))
})

test_that("COM1/COM2 floor the VEG singularity at 1/255 (pixel B = 0)", {
  # Known truth, computed by hand. Byte pixel R=51, G=153, B=0, i.e.
  # unit (0.2, 0.6, 0) and chromatic (r, g, b) = (0.25, 0.75, 0).
  z <- pheno_rgb_indices(data.frame(R = 51, G = 153, B = 0),
                         c("ExG", "ExGR", "VEG", "CIVE", "COM1", "COM2"),
                         scale = "byte")
  exg <- 2 * 0.75 - 0.25 - 0
  exgr <- 3 * 0.75 - 2.4 * 0.25 - 0
  cive_byte <- 0.441 * 51 - 0.811 * 153 + 0.385 * 0 + 18.78745
  # Composite VEG term: denominator channels floored at 1/255 (unit scale).
  veg_q <- 0.6 / (0.2^0.667 * (1 / 255)^0.333)
  expect_equal(z$COM1, exg + cive_byte / 255 + exgr + veg_q,
               tolerance = 1e-10)
  expect_equal(z$COM2, 0.36 * exg + 0.47 * (cive_byte / 255) + 0.17 * veg_q,
               tolerance = 1e-10)
  # Bounded: the singular raw VEG (order 1e4 here) must not dominate.
  expect_gt(z$VEG, 1000)
  expect_lt(abs(z$COM1), 15)
  expect_lt(abs(z$COM2), 5)
  # Standalone VEG keeps its original unfloored definition.
  expect_equal(z$VEG, 153 / ((51 + 1e-12)^0.667 * (0 + 1e-12)^0.333),
               tolerance = 1e-6)
  # Representation consistency at the singularity: unit input, same COM.
  zu <- pheno_rgb_indices(data.frame(R = 0.2, G = 0.6, B = 0),
                          c("COM1", "COM2"), scale = "unit")
  expect_equal(zu$COM1, z$COM1, tolerance = 1e-10)
  expect_equal(zu$COM2, z$COM2, tolerance = 1e-10)
  # R = 0 is floored the same way (veg_q = 0.6/((1/255)^0.667 * 0.2^0.333)).
  zr <- pheno_rgb_indices(data.frame(R = 0, G = 0.6, B = 0.2),
                          c("VEG", "COM1", "COM2"), scale = "unit")
  veg_q_r <- 0.6 / ((1 / 255)^0.667 * 0.2^0.333)
  cive_r <- (0.441 * 0 - 0.811 * 153 + 0.385 * 51 + 18.78745) / 255
  expect_equal(zr$COM1, (2 * 0.75 - 0 - 0.25) + cive_r +
                 (3 * 0.75 - 0 - 0.25) + veg_q_r, tolerance = 1e-10)
  expect_gt(zr$VEG, 1000)
  expect_lt(abs(zr$COM1), 50)
  # Worst case R = B = 0, G = 1: veg_q attains its declared bound 255.
  zw <- pheno_rgb_indices(data.frame(R = 0, G = 1, B = 0),
                          c("COM1", "COM2"), scale = "unit")
  cive_w <- (-0.811 * 255 + 18.78745) / 255
  expect_equal(zw$COM1, 2 + cive_w + 3 + 255, tolerance = 1e-10)
  expect_equal(zw$COM2, 0.36 * 2 + 0.47 * cive_w + 0.17 * 255,
               tolerance = 1e-10)
  cat <- pheno_rgb_catalog()
  expect_true(all(grepl("floored at 1/255",
                        cat$formula[cat$index %in% c("COM1", "COM2")],
                        fixed = TRUE)))
})

test_that("repeated compare canonicalises interaction order and I()", {
  skip_if_not_installed("nlme")
  d <- .repeated_fixture()
  d$trt <- factor(d$treatment)
  # Same REML fixed structure spelled two ways: day:trt vs trt:day.
  a <- nlme::gls(value ~ day * trt, data = d, method = "REML")
  b <- nlme::gls(value ~ trt * day, data = d, method = "REML")
  z <- pheno_repeated_compare(a, b)
  expect_equal(nrow(z), 2)
  expect_equal(z$method, c("REML", "REML"))
  expect_equal(z$fixed_formula[1], z$fixed_formula[2])
  # I() wrappers do not make a different fixed structure.
  c1 <- nlme::gls(value ~ I(day) + trt + I(day):trt, data = d,
                  method = "REML")
  expect_equal(pheno_repeated_compare(a, c1)$fixed_formula[1],
               pheno_repeated_compare(a, c1)$fixed_formula[2])
  d1 <- nlme::gls(value ~ day + I(day^2), data = d, method = "REML")
  d2 <- nlme::gls(value ~ I(day^2) + day, data = d, method = "REML")
  expect_equal(nrow(pheno_repeated_compare(d1, d2)), 2)
  # A genuinely different REML fixed structure is still refused.
  e <- nlme::gls(value ~ day + trt, data = d, method = "REML")
  expect_error(pheno_repeated_compare(a, e),
               "REML fits with different fixed-effects")
})

test_that("repeated compare bars different data/weights at same n", {
  set.seed(7)
  d <- data.frame(day = rep(c(0, 7, 14, 21), 10),
                  trt = rep(0:1, each = 20))
  d$value <- 10 + 0.5 * d$day + rnorm(40, 0, 0.5)
  d$w <- runif(40, 0.5, 2)
  a <- lm(value ~ day * trt, data = d)
  # Same response name, same n, different response values: refused.
  d_shift <- d; d_shift$value <- d$value + 5
  expect_error(pheno_repeated_compare(a, lm(value ~ day, data = d_shift)),
               "different response values")
  d_perm <- d; d_perm$value <- rev(d$value)
  expect_error(pheno_repeated_compare(a, lm(value ~ day, data = d_perm)),
               "different response values")
  # Different prior weights on the same data: refused.
  expect_error(pheno_repeated_compare(
    a, lm(value ~ day, data = d, weights = w)), "different prior weights")
  expect_error(pheno_repeated_compare(
    lm(value ~ day, data = d, weights = w),
    lm(value ~ day, data = d, weights = 2 * w)),
    "different prior weights")
  # Same data and same weights, different fixed effects under ML: allowed.
  z <- pheno_repeated_compare(lm(value ~ day * trt, data = d, weights = w),
                              lm(value ~ day, data = d, weights = w))
  expect_equal(nrow(z), 2)
  # Explicit unit weights match an unweighted fit.
  expect_equal(nrow(pheno_repeated_compare(
    a, lm(value ~ day, data = d, weights = rep(1, 40)))), 2)
  # The fingerprint also guards nlme fits (model frame rebuilt via getData).
  skip_if_not_installed("nlme")
  g1 <- nlme::gls(value ~ day, data = d, method = "ML")
  g2 <- nlme::gls(value ~ day, data = d_shift, method = "ML")
  expect_error(pheno_repeated_compare(g1, g2), "different response values")
  expect_equal(nrow(pheno_repeated_compare(
    g1, nlme::gls(value ~ day * trt, data = d, method = "ML"))), 2)
})

test_that("mgcv gam REML is classified REML, not ML", {
  skip_if_not_installed("mgcv")
  set.seed(11)
  d <- data.frame(day = runif(60, 0, 28), trt = rep(0:1, each = 30))
  d$value <- 10 + sin(d$day / 5) + d$trt + rnorm(60, 0, 0.4)
  gam_reml <- mgcv::gam(value ~ s(day) + trt, data = d, method = "REML")
  gam_reml2 <- mgcv::gam(value ~ s(day) + trt, data = d, method = "REML")
  gam_ml <- mgcv::gam(value ~ s(day) + trt, data = d, method = "ML")
  # REML gam vs ML lm is ML/REML mixing, despite gam inheriting from lm.
  expect_error(pheno_repeated_compare(
    gam_reml, lm(value ~ day + trt, data = d)), "Cannot compare ML and REML")
  expect_error(pheno_repeated_compare(gam_reml, gam_ml),
               "Cannot compare ML and REML")
  z <- pheno_repeated_compare(gam_reml, gam_reml2)
  expect_equal(z$method, c("REML", "REML"))
  # REML gam with a different fixed/smooth structure is refused.
  gam_lin <- mgcv::gam(value ~ day + trt, data = d, method = "REML")
  expect_error(pheno_repeated_compare(gam_reml, gam_lin),
               "REML fits with different fixed-effects")
  # GCV-fitted gam: method unknown, warned, not silently called ML.
  gam_gcv <- mgcv::gam(value ~ s(day) + trt, data = d)
  expect_warning(zg <- pheno_repeated_compare(
    gam_gcv, lm(value ~ day + trt, data = d)), "Could not determine")
  expect_true(is.na(zg$method[1]))
})
