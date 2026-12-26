test_that("posterior summary: HDI/pd/ROPE only when declared", {
  set.seed(1); x <- rnorm(4000, 0.4, 0.1)
  s <- pheno_posterior_summary(x)
  expect_true(is.na(s$pd)); expect_true(is.na(s$rope_proportion))
  expect_true(s$hdi_lower < 0.4 && s$hdi_upper > 0.4)
  expect_true((s$hdi_upper - s$hdi_lower) <= (s$et_upper - s$et_lower) + 0.02)
  s2 <- pheno_posterior_summary(x, threshold = 0, rope = c(0.35, 0.45))
  expect_gt(s2$pd, 0.99); expect_gt(s2$prob_above_threshold, 0.99)
  expect_true(s2$rope_proportion > 0.3 && s2$rope_proportion < 0.7)
  expect_error(pheno_posterior_summary(c(x, NA)), "NA")
  ch <- pheno_posterior_summary(list(rnorm(500), rnorm(500, 0.05)))
  expect_equal(ch$n_chains, 2L); expect_true(is.finite(ch$rhat))
  expect_true(ch$ess > 100)
})

test_that("bayes proportion analytic and prior declared", {
  expect_error(pheno_bayes_proportion(5, 5), "prior")
  b <- pheno_bayes_proportion(18, 2, prior = c(1, 1), threshold = 0.5)
  expect_equal(b$summary$mean, 19 / 22, tolerance = 1e-9)
  expect_gt(b$summary$prob_above_threshold, 0.99)
  expect_equal(nrow(b$sensitivity), 3L)
  # Weaker prior -> posterior mean closer to raw 0.9 from below/above declared
  expect_true(all(b$sensitivity$mean > 0.8 & b$sensitivity$mean < 0.95))
})

test_that("posterior decision requires declared loss", {
  set.seed(1); d <- rnorm(2000, 0.3, 0.2)
  expect_error(pheno_posterior_decision(d, c("a", "b")), "loss")
  dec <- pheno_posterior_decision(d, c("treat", "wait"),
    loss = function(draw, action)
      if (action == "treat") pmax(0, -draw) + 0.05 else pmax(0, draw))
  expect_equal(dec$action, "treat")
})

test_that("calibration temperature/platt/isotonic improve or hold in-sample", {
  set.seed(2); p <- plogis(rnorm(400, 0, 1.5)); y <- rbinom(400, 1, plogis(qlogis(p) / 2))
  for (m in c("temperature", "platt", "isotonic")) {
    fit <- pheno_calibrate_probability(y, p, m)
    expect_lte(fit$metrics_after$log_loss, fit$metrics_before$log_loss + 1e-6)
    newp <- pheno_apply_calibration(fit, c(0.1, 0.5, 0.9))
    expect_true(all(newp >= 0 & newp <= 1))
    expect_true(newp[1] <= newp[2] && newp[2] <= newp[3])
  }
  pr <- cbind(p, 1 - p); ylab <- ifelse(y == 1, "A", "B")
  fit <- pheno_calibrate_probability(ylab, pr, "temperature", classes = c("A", "B"))
  out <- pheno_apply_calibration(fit, pr[1:3, ])
  expect_equal(rowSums(out), rep(1, 3), tolerance = 1e-8)
  expect_error(pheno_calibrate_probability(ylab, pr, "platt",
                                           classes = c("A", "B")), "binary")
})

test_that("conformal sets/intervals finite-sample corrected", {
  set.seed(3); p <- plogis(rnorm(500)); y <- rbinom(500, 1, p)
  cs <- pheno_conformal_sets(y[1:400], p[1:400], p[401:500], alpha = 0.1)
  covered <- mapply(function(s, yy) as.character(yy) %in% s, cs$sets, y[401:500])
  expect_gte(mean(covered), 0.8)
  expect_equal(cs$n_calibration, 400L)
  ci <- pheno_conformal_interval(y[1:400], p[1:400], 0.5, alpha = 0.1)
  expect_true(ci$interval$lower < 0.5 && ci$interval$upper > 0.5)
})

test_that("coverage simulation attempted denominator + MCSE", {
  sim <- function(i) {
    if (i %% 10 == 0) stop("boom")
    x <- rnorm(30); c(lower = mean(x) - 1.96 / sqrt(30),
                      upper = mean(x) + 1.96 / sqrt(30), truth = 0)
  }
  out <- suppressWarnings(pheno_coverage_simulation(sim, reps = 200, seed = 1))
  expect_equal(out$summary$reps_attempted, 200L)
  expect_equal(out$summary$reps_failed, 20L)
  expect_lt(out$summary$coverage_attempted, out$summary$coverage_conditional)
  expect_true(out$summary$mcse > 0)
  # RNG preserved
  set.seed(42); a <- runif(1)
  set.seed(42); invisible(suppressWarnings(
    pheno_coverage_simulation(sim, reps = 20, seed = 7))); b <- runif(1)
  expect_equal(a, b)
})

test_that("calibration bootstrap MCSE and counted failures", {
  set.seed(4); p <- plogis(rnorm(120)); y <- rbinom(120, 1, p)
  out <- pheno_calibration_bootstrap(y, p, R = 50, seed = 1)
  expect_equal(nrow(out$interval), 4L)
  expect_true(all(out$interval$mcse >= 0))
  expect_true(all(out$interval$lower <= out$interval$upper))
})

test_that("wavelet shift average is scale invariant in fractions", {
  z <- outer(1:32, 1:32, function(i, j) as.numeric(j > 16) + (i %% 3) / 10)
  a <- pheno_dwt_shift_average(z, levels = 2)
  b <- pheno_dwt_shift_average(z * 10, levels = 2)
  expect_equal(a$energy_fraction_mean, b$energy_fraction_mean, tolerance = 1e-10)
  expect_true(all(a$n_shifts == 16L))
  expect_true(all(a$energy_fraction_sd >= 0))
})

test_that("brms wrapper requires declared prior", {
  expect_error(pheno_bayes_brms(y ~ x, data.frame(x = 1, y = 1)), "prior")
})

test_that("blind-verification regressions B1-B7", {
  # B5 HDI contains level of points
  s <- pheno_posterior_summary(1:100, level = 0.95)
  expect_equal(s$hdi_upper - s$hdi_lower, 94)
  # B6 pd with point mass at threshold in [0.5, 1]
  s2 <- pheno_posterior_summary(c(rep(0, 60), rep(1, 40)), threshold = 0)
  expect_equal(s2$pd, 0.7)
  # B1 isotonic ties order-invariant
  set.seed(5); p <- rep(c(0.2, 0.5, 0.8), each = 200)
  y <- rbinom(600, 1, rep(c(0.3, 0.55, 0.7), each = 200))
  f1 <- pheno_calibrate_probability(y, p, "isotonic")
  o <- sample(600)
  f2 <- pheno_calibrate_probability(y[o], p[o], "isotonic")
  expect_equal(pheno_apply_calibration(f1, c(.2, .5, .8)),
               pheno_apply_calibration(f2, c(.2, .5, .8)))
  # B2 wavelet shift invariance levels=2
  z <- matrix(rnorm(32 * 32), 32, 32); set.seed(6); z <- matrix(rnorm(1024), 32)
  a <- pheno_dwt_shift_average(z, levels = 2)
  z1 <- z[c(2:32, 1), c(2:32, 1)]
  b <- pheno_dwt_shift_average(z1, levels = 2)
  expect_equal(a$energy_fraction_mean, b$energy_fraction_mean, tolerance = 1e-10)
  expect_true(all(a$n_shifts == 16L))
  # B4 loss evaluated once per action
  calls <- 0
  invisible(pheno_posterior_decision(rnorm(100), c("a", "b"),
    loss = function(d, a) { calls <<- calls + 1; abs(d) }))
  expect_equal(calls, 2L)
  # coverage positional return accepted
  out <- pheno_coverage_simulation(function(i) c(-1, 1, 0), reps = 10)
  expect_equal(out$summary$coverage_attempted, 1)
})
