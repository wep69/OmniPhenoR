# Fase 1 (escopo B): bootstrap por sujeito, incerteza/calibracao e ensemble.
# Valores esperados sao de verdade conhecida (calculados a mao), nao copiados
# da saida das funcoes.

collect_warnings <- function(expr) {
  msgs <- character()
  value <- withCallingHandlers(
    expr,
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(value = value, warnings = msgs)
}

boot_data <- function(n = 24) {
  data.frame(id = paste0("s", seq_len(n)), y = as.numeric(seq_len(n)))
}

test_that("bootstrap validates R, level, subject, seed and statistic", {
  d <- boot_data()
  stat <- function(z) c(m = mean(z$y))
  expect_error(pheno_time_bootstrap(d, "id", stat, R = 0), "positive integer")
  expect_error(pheno_time_bootstrap(d, "id", stat, R = 2.5), "positive integer")
  expect_error(pheno_time_bootstrap(d, "id", stat, R = c(10, 20)),
               "positive integer")
  expect_error(pheno_time_bootstrap(d, "id", stat, level = 1), "level")
  expect_error(pheno_time_bootstrap(d, "id", stat, level = 0), "level")
  expect_error(pheno_time_bootstrap(d, "id", stat, level = NA_real_), "level")
  expect_error(pheno_time_bootstrap(d, "missing", stat), "subject")
  expect_error(pheno_time_bootstrap(d, "id", stat, seed = "a"), "seed")
  expect_error(pheno_time_bootstrap(d, "id", "not a function"), "statistic")
  expect_error(pheno_time_bootstrap(d, "id", function(z) "x"), "numeric")
  expect_error(pheno_time_bootstrap(d, "id", function(z) c(m = NA_real_)),
               "finite")
  d_na <- d; d_na$id[1] <- NA
  expect_error(pheno_time_bootstrap(d_na, "id", stat), "NA")
  expect_error(pheno_time_bootstrap(d[1, ], "id", stat), "two subjects")
})

test_that("bootstrap errors when statistic length or names change", {
  d <- boot_data()
  calls <- new.env(); calls$n <- 0L
  varying <- function(z) {
    calls$n <- calls$n + 1L
    if (calls$n == 1L) c(a = 1) else c(a = 1, b = 2)
  }
  expect_error(pheno_time_bootstrap(d, "id", varying, R = 10, seed = 1),
               "length 1")
  calls$n <- 0L
  renamed <- function(z) {
    calls$n <- calls$n + 1L
    if (calls$n == 1L) c(a = 1) else c(b = 1)
  }
  expect_error(pheno_time_bootstrap(d, "id", renamed, R = 10, seed = 1),
               "names changed")
})

test_that("bootstrap preserves the caller's RNG state", {
  d <- boot_data()
  stat <- function(z) c(m = mean(z$y))
  set.seed(42); expected <- runif(3)
  set.seed(42)
  invisible(pheno_time_bootstrap(d, "id", stat, R = 50, seed = 1))
  expect_identical(runif(3), expected)

  # Absence of .Random.seed is preserved too.
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv)
  if (had_seed) rm(".Random.seed", envir = .GlobalEnv)
  invisible(pheno_time_bootstrap(d, "id", stat, R = 50, seed = 1))
  still_absent <- !exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
  expect_true(still_absent)

  # Same seed, same replicates.
  a <- pheno_time_bootstrap(d, "id", stat, R = 50, seed = 9)$replicates
  b <- pheno_time_bootstrap(d, "id", stat, R = 50, seed = 9)$replicates
  expect_identical(a, b)
})

test_that("bootstrap interval methods, level and MCSE are coherent", {
  d <- boot_data(30)
  stat <- function(z) c(m = mean(z$y))
  for (method in c("percentile", "basic", "bca")) {
    out <- pheno_time_bootstrap(d, "id", stat, R = 400, seed = 3,
                                method = method)
    iv <- out$interval
    expect_equal(iv$method, method)
    expect_equal(iv$method_used, method)
    expect_lt(iv$lower, iv$estimate)
    expect_gt(iv$upper, iv$estimate)
    expect_equal(iv$R_effective, 400L)
    expect_equal(iv$R_failed, 0L)
    expect_equal(iv$se, sd(out$replicates[, "m"]))
    expect_equal(iv$mcse, iv$se / sqrt(iv$R_effective))
    expect_equal(out$n_subjects, 30L)
  }
  # Same seed: a 90% percentile interval is narrower than the 95% one.
  iv90 <- pheno_time_bootstrap(d, "id", stat, R = 400, seed = 3,
                               level = 0.90)$interval
  iv95 <- pheno_time_bootstrap(d, "id", stat, R = 400, seed = 3,
                               level = 0.95)$interval
  expect_lt(iv90$upper - iv90$lower, iv95$upper - iv95$lower)
  expect_equal(iv90$level, 0.90)
})

test_that("BCa falls back to percentile, with warning, when degenerate", {
  d <- boot_data()
  out <- collect_warnings(
    pheno_time_bootstrap(d, "id", function(z) c(k = 1), R = 50, seed = 1,
                         method = "bca"))
  expect_true(any(grepl("BCa interval not computable", out$warnings)))
  expect_equal(out$value$interval$method_used, "percentile (BCa fallback)")
  expect_equal(out$value$interval$lower, 1)
  expect_equal(out$value$interval$upper, 1)
})

test_that("few subjects warn about undercoverage; enough subjects do not", {
  stat <- function(z) c(m = mean(z$y))
  small <- collect_warnings(
    pheno_time_bootstrap(boot_data(6), "id", stat, R = 50, seed = 1))
  expect_true(any(grepl("undercover", small$warnings)))
  expect_no_warning(
    pheno_time_bootstrap(boot_data(24), "id", stat, R = 50, seed = 1))
})

test_that("strata keep a 3+3 contrast estimable; without strata NA is reported", {
  d <- data.frame(id = paste0("s", 1:6), grp = rep(c("A", "B"), each = 3),
                  y = c(1, 2, 3, 5, 6, 7))
  stat <- function(z) {
    a <- z$y[z$grp == "A"]; b <- z$y[z$grp == "B"]
    c(diff = if (length(a) && length(b)) mean(b) - mean(a) else NA_real_,
      n_a = length(a))
  }
  plain <- collect_warnings(
    pheno_time_bootstrap(d, "id", stat, R = 200, seed = 7))
  iv <- plain$value$interval
  # A group vanishes in some replicates: counted and warned, not silent.
  expect_true(any(grepl("effective replicates", plain$warnings)))
  expect_lt(iv$R_effective[iv$statistic == "diff"], 200L)
  expect_gt(iv$R_failed[iv$statistic == "diff"], 0L)
  expect_equal(iv$R_effective + iv$R_failed, c(200L, 200L))

  strat <- collect_warnings(
    pheno_time_bootstrap(d, "id", stat, R = 200, seed = 7, strata = "grp"))
  ivs <- strat$value$interval
  expect_true(any(grepl("undercover", strat$warnings)))
  expect_false(any(grepl("effective replicates", strat$warnings)))
  expect_equal(ivs$R_effective, c(200L, 200L))
  expect_true(all(strat$value$replicates[, "n_a"] == 3))
  expect_equal(strat$value$strata_sizes, c(A = 3L, B = 3L))
  expect_equal(unname(strat$value$estimate["diff"]), 4)
})

test_that("strata must be constant within subject with >= 2 subjects each", {
  d <- data.frame(id = rep(c("a", "b", "c", "d"), each = 2), y = 1:8)
  stat <- function(z) c(m = mean(z$y))
  expect_error(
    pheno_time_bootstrap(d, "id", stat, R = 10,
                         strata = c("A", "B", "A", "A", "B", "B", "B", "B")),
    "constant within subject")
  expect_error(pheno_time_bootstrap(d, "id", stat, R = 10, strata = "nope"),
               "not found")
  expect_error(pheno_time_bootstrap(d, "id", stat, R = 10, strata = c("A", "B")),
               "nrow")
  d1 <- data.frame(id = c("a", "b", "c"), grp = c("A", "A", "B"), y = 1:3)
  expect_error(pheno_time_bootstrap(d1, "id", stat, R = 10, strata = "grp"),
               "at least two subjects")
})

test_that("percentile interval coverage is near nominal (known truth)", {
  # Truth: mean of N(5, 2^2) is 5. Wide tolerance: with S = 100 simulations
  # the Monte Carlo sd of coverage near 0.95 is about 0.022, so 0.84 is
  # roughly 5 sd below nominal; this catches gross undercoverage, not noise.
  set.seed(2026)
  simulations <- 100L
  covered <- 0L
  for (s in seq_len(simulations)) {
    d <- data.frame(id = paste0("s", 1:40), y = rnorm(40, mean = 5, sd = 2))
    iv <- pheno_time_bootstrap(d, "id", function(z) c(m = mean(z$y)),
                               R = 200, seed = 1000 + s)$interval
    covered <- covered + (iv$lower <= 5 && 5 <= iv$upper)
  }
  coverage <- covered / simulations
  expect_gte(coverage, 0.84)
  expect_lte(coverage, 1)
})

test_that("uncertainty matches hand-computed values", {
  expect_equal(pheno_uncertainty(c(.5, .5), "entropy"), 1)
  expect_equal(pheno_uncertainty(c(1, 0), "entropy"), 0)
  expect_equal(pheno_uncertainty(c(.8, .2), "entropy"),
               -(.8 * log(.8) + .2 * log(.2)) / log(2))
  expect_equal(pheno_uncertainty(c(.55, .45), "margin"), 0.9)
  expect_equal(pheno_uncertainty(c(.55, .45), "confidence"), 0.45)
  expect_equal(as.numeric(pheno_uncertainty(matrix(c(0, .5, 1), nrow = 1),
                                            "entropy")),
               c(0, 1, 0))
  arr <- array(c(.5, .5, .5, .5), dim = c(1, 2, 2))
  expect_equal(as.numeric(pheno_uncertainty(arr, "entropy")), c(1, 1))
})

test_that("uncertainty rejects invalid probabilities instead of repairing", {
  expect_error(pheno_uncertainty(c(0, 0)), "sum to 1")
  expect_error(pheno_uncertainty(c(-.1, 1.1)), "\\[0, 1\\]")
  expect_error(pheno_uncertainty(c(.6, .3)), "sum to 1")
  expect_error(pheno_uncertainty(c(.5, NA_real_)), "NA")
  expect_error(pheno_uncertainty(c(.5, Inf)), "NA|infinite")
  expect_error(pheno_uncertainty(numeric(0)), "empty")
  expect_error(pheno_uncertainty(matrix(c(.5, 1.2), nrow = 1)), "\\[0, 1\\]")
  expect_error(pheno_uncertainty(matrix(c(.5, NA_real_), nrow = 1)), "NA")
  # Negative array entries used to produce entropy below zero.
  bad <- array(c(1.5, -.5, .5, .5), dim = c(1, 2, 2))
  expect_error(pheno_uncertainty(bad, "entropy"), "\\[0, 1\\]")
  bad_sum <- array(c(.9, .1, .9, .1), dim = c(1, 2, 2))  # pixel sums 1.8, 0.2
  expect_error(pheno_uncertainty(bad_sum, "entropy"), "sum to 1")
  expect_error(pheno_uncertainty(c(.8, .2), eps = 0), "eps")
})

test_that("calibration Brier is the declared sum over classes", {
  # By hand: rows (.9,.1) vs (1,0) -> .02; (.2,.8) vs (0,1) -> .08;
  # mean of the class-summed squares is .05, twice mean((p-y)^2) = .025.
  cal <- pheno_probability_calibration(c(0, 1), c(.1, .8), bins = 2)
  expect_equal(cal$metrics$brier, 0.05)
  expect_equal(cal$metrics$log_loss, -mean(log(c(.9, .8))))
  expect_equal(cal$metrics$accuracy, 1)
  expect_equal(cal$metrics$ece, 0.15)
  expect_match(cal$brier_definition, "sum over classes")
  # Multiclass: .08 and .18 by hand, mean .13.
  pr <- rbind(c(.8, .2), c(.3, .7))
  cal2 <- pheno_probability_calibration(c("A", "B"), pr, classes = c("A", "B"))
  expect_equal(cal2$metrics$brier, 0.13)
  # All-ones binary truth is the positive class, not column index 1.
  cal3 <- pheno_probability_calibration(c(1, 1), c(.9, .8))
  expect_equal(cal3$metrics$accuracy, 1)
  expect_equal(cal3$metrics$brier, 0.05)
})

test_that("calibration rejects invalid probabilities instead of clipping", {
  expect_error(pheno_probability_calibration(c(0, 1), c(.1, 1.2)), "\\[0, 1\\]")
  expect_error(pheno_probability_calibration(c(0, 1), c(.1, NA_real_)), "NA")
  expect_error(
    pheno_probability_calibration(c("A", "B"),
                                  rbind(c(.8, .1), c(.3, .7)),
                                  classes = c("A", "B")),
    "sum to 1")
  expect_error(pheno_probability_calibration(c(0, 1), c(.2, .8), bins = 0),
               "bins")
  expect_error(pheno_probability_calibration(c(0, NA), c(.2, .8)), "truth")
  expect_error(pheno_probability_calibration(c(0, 1, 1), c(.2, .8)),
               "same number")
})

test_that("ensemble threshold and iou_threshold are validated", {
  m <- matrix(TRUE, 1, 1)
  expect_error(pheno_ensemble(m, m, threshold = 0), "threshold")
  expect_error(pheno_ensemble(m, m, threshold = 1.5), "threshold")
  expect_error(pheno_ensemble(m, m, threshold = NA_real_), "threshold")
  expect_error(pheno_ensemble(m, m, threshold = c(.4, .6)), "threshold")
  expect_error(pheno_ensemble(m, m, iou_threshold = -.1), "iou_threshold")
  expect_error(pheno_ensemble(m, m, iou_threshold = 2), "iou_threshold")
  expect_error(pheno_ensemble(matrix(2, 1, 1), matrix(0, 1, 1)), "\\[0, 1\\]")
  expect_error(pheno_ensemble(matrix(NA_real_, 1, 1), m), "NA")
})

test_that("ensemble ties are explicit and not silently positive", {
  m1 <- matrix(c(TRUE, FALSE), nrow = 1)
  m2 <- matrix(c(FALSE, FALSE), nrow = 1)
  out <- collect_warnings(pheno_ensemble(m1, m2, threshold = .5))
  expect_true(any(grepl("tie exactly at threshold", out$warnings)))
  expect_equal(out$value$mask, matrix(c(FALSE, FALSE), nrow = 1))
  expect_equal(out$value$provenance$n_ties, 1L)
  expect_equal(out$value$provenance$ties, "negative")

  old <- collect_warnings(pheno_ensemble(m1, m2, threshold = .5,
                                         ties = "positive"))
  expect_equal(old$value$mask, matrix(c(TRUE, FALSE), nrow = 1))
  expect_error(pheno_ensemble(m1, m2, threshold = .5, ties = "error"),
               "ties")
  # Unanimous masks have no tie and keep the old result.
  expect_no_warning(z <- pheno_ensemble(m1, m1, threshold = .5))
  expect_equal(z$mask, m1)
  expect_equal(z$probability, matrix(c(1, 0), nrow = 1))
})

test_that("ensemble accepts probabilities as soft votes", {
  z <- pheno_ensemble(matrix(.9, 1, 1), matrix(.7, 1, 1))
  expect_equal(as.numeric(z$probability), 0.8)
  expect_true(z$mask[1, 1])
  # Two weak probabilities no longer count as two positive votes.
  z2 <- pheno_ensemble(matrix(.4, 1, 1), matrix(.4, 1, 1))
  expect_false(z2$mask[1, 1])
  # pheno_prediction with an H x W x 2 probability array: channel 2 votes.
  prob <- array(c(.1, .9), dim = c(1, 1, 2))
  pred <- pheno_prediction(matrix(TRUE, 1, 1), probability = prob,
                           classes = c("background", "leaf"))
  z3 <- pheno_ensemble(pred, pred)
  expect_equal(as.numeric(z3$probability), 0.9)
  expect_true(z3$mask[1, 1])
  expect_equal(z3$classes, c("background", "leaf"))
})

test_that("ensemble averages multiclass probabilities and marks argmax ties", {
  # Pixel 1: (.7,.2,.1) -> class 1. Pixel 2: (.5,.5,0) -> tie -> NA.
  a <- array(c(.7, .5, .2, .5, .1, 0), dim = c(1, 2, 3))
  out <- collect_warnings(pheno_ensemble(a, a))
  expect_true(any(grepl("tie between classes", out$warnings)))
  expect_equal(out$value$mask[1, 1], 1L)
  expect_true(is.na(out$value$mask[1, 2]))
  expect_equal(out$value$provenance$n_ties, 1L)
  expect_error(pheno_ensemble(a, a, ties = "error"), "tie")
  bad <- array(c(.9, .9, .9, .9), dim = c(1, 1, 4))
  expect_error(pheno_ensemble(bad, bad), "sum to 1")
})

test_that("ensemble threshold = 1 makes unanimity positive, not a tie", {
  m1 <- matrix(c(TRUE, FALSE), nrow = 1)
  # Unanimous foreground pixel is positive; the other is negative.
  # No tie warning, and no ties are recorded.
  expect_no_warning(z <- pheno_ensemble(m1, m1, threshold = 1))
  expect_equal(z$mask, m1)
  expect_equal(z$probability, matrix(c(1, 0), nrow = 1))
  expect_equal(z$provenance$n_ties, 0L)
  # The exception holds under every ties policy, including "error".
  expect_no_warning(z_err <- pheno_ensemble(m1, m1, threshold = 1,
                                            ties = "error"))
  expect_equal(z_err$mask, m1)
  expect_equal(pheno_ensemble(m1, m1, threshold = 1,
                              ties = "positive")$mask, m1)
  expect_equal(pheno_ensemble(m1, m1, threshold = 1,
                              ties = "negative")$mask, m1)
  # Anything short of unanimity is negative at threshold = 1.
  m2 <- matrix(c(TRUE, TRUE), nrow = 1)
  expect_equal(pheno_ensemble(m1, m2, threshold = 1)$mask,
               matrix(c(TRUE, FALSE), nrow = 1))
  expect_false(pheno_ensemble(matrix(1, 1, 1), matrix(0.99, 1, 1),
                              threshold = 1)$mask[1, 1])
  expect_true(pheno_ensemble(matrix(1, 1, 1), matrix(1, 1, 1),
                             threshold = 1)$mask[1, 1])
  # Three unanimous models likewise; one dissent breaks it.
  expect_true(pheno_ensemble(m2, m2, m2, threshold = 1)$mask[1, 1])
  expect_false(pheno_ensemble(m2, m2, m1, threshold = 1)$mask[1, 2])
})
