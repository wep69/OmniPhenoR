# Bootstrap/Bayesian/wavelet/calibration layer (Phase 3) -------------------
# Core uses only base R/stats. Heavy Bayesian engines (brms) are Suggests-only
# and require an explicitly declared prior; nothing here invents a threshold,
# ROPE, loss, or prior on the user's behalf.

.inf_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1)
    stop("level must be a single number in (0, 1).", call. = FALSE)
  level
}
.inf_seed_preserve <- function(seed) {
  if (is.null(seed)) return(function() NULL)
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed))
    stop("seed must be NULL or a single finite number.", call. = FALSE)
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  set.seed(seed)
  function() {
    if (had) assign(".Random.seed", old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }
}
.inf_hdi <- function(x, level) {
  x <- sort(x); n <- length(x)
  k <- max(1L, ceiling(level * n))  # points contained
  if (k >= n) return(c(x[1], x[n]))
  widths <- x[k:n] - x[1:(n - k + 1L)]
  i <- which.min(widths)
  c(x[i], x[i + k - 1L])
}
.inf_ess <- function(x) {
  n <- length(x); if (n < 4L || stats::sd(x) == 0) return(NA_real_)
  ac <- stats::acf(x, lag.max = min(n - 1L, 200L), plot = FALSE)$acf[-1]
  # Geyer initial positive sequence on paired sums.
  s <- 0; j <- 1L
  while (j + 1L <= length(ac)) {
    pair <- ac[j] + ac[j + 1L]; if (pair < 0) break
    s <- s + pair; j <- j + 2L
  }
  tau <- max(1 / n, 1 + 2 * s)  # antithetic draws may give ESS > n
  n / tau
}
.inf_rhat <- function(chains) {
  # Split-Rhat (rank-free classic form) over >=2 chains.
  halves <- unlist(lapply(chains, function(x) {
    n <- length(x); h <- floor(n / 2)
    list(x[seq_len(h)], x[(n - h + 1L):n])
  }), recursive = FALSE)
  m <- length(halves); n <- length(halves[[1]])
  if (n < 2L) return(NA_real_)
  means <- vapply(halves, mean, numeric(1))
  vars <- vapply(halves, stats::var, numeric(1))
  W <- mean(vars); B <- n * stats::var(means)
  if (W == 0) return(if (B == 0) 1 else Inf)
  sqrt(((n - 1) / n * W + B / n) / W)
}

#' Summarise posterior draws with declared threshold/ROPE
#'
#' Reports mean, median, sd, equal-tail interval, highest-density interval
#' (HDI, shortest interval containing `level` of the draws), Monte Carlo
#' standard error of the mean, effective sample size (Geyer initial positive
#' sequence) and, for multiple chains, split-Rhat. Probability of direction
#' (`pd`) is computed **only** when `threshold` is declared, and the ROPE
#' proportion **only** when `rope = c(lower, upper)` is declared; neither is
#' invented. Draws must be finite; `NA` draws are an error, never dropped
#' silently.
#'
#' @param draws Numeric vector, matrix (columns = parameters, or with
#'   `chains = TRUE` columns = chains of one parameter), or list of chain
#'   vectors for one parameter.
#' @param level Credible level in (0, 1).
#' @param threshold Optional declared reference value for `pd`.
#' @param rope Optional declared `c(lower, upper)` region of practical
#'   equivalence.
#' @param chains Set `TRUE` when matrix columns are chains.
#' @return Tibble, one row per parameter.
#' @export
#' @examples
#' set.seed(1); pheno_posterior_summary(rnorm(2000, 0.4, 0.1), threshold = 0,
#'                                      rope = c(-0.05, 0.05))
#' pheno_posterior_summary(list(rnorm(500), rnorm(500, 0.1)))
pheno_posterior_summary <- function(draws, level = 0.95, threshold = NULL,
                                    rope = NULL, chains = FALSE) {
  level <- .inf_level(level)
  if (!is.null(threshold) &&
      (!is.numeric(threshold) || length(threshold) != 1L ||
       !is.finite(threshold)))
    stop("threshold must be NULL or a single finite number.", call. = FALSE)
  if (!is.null(rope) &&
      (!is.numeric(rope) || length(rope) != 2L || anyNA(rope) || any(!is.finite(rope)) ||
       rope[1] > rope[2]))
    stop("rope must be NULL or c(lower, upper) with lower <= upper.",
         call. = FALSE)
  params <- list(); chain_list <- list()
  if (is.list(draws) && !is.data.frame(draws)) {
    if (!length(draws) ||
        !all(vapply(draws, function(z) is.numeric(z) && is.null(dim(z)),
                    logical(1))))
      stop("draws list must contain numeric chain vectors.", call. = FALSE)
    params <- list(parameter = unlist(draws, use.names = FALSE))
    chain_list <- list(parameter = draws)
  } else if (is.matrix(draws) && chains) {
    if (ncol(draws) < 2L) stop("chains = TRUE needs >= 2 columns.", call. = FALSE)
    ch <- lapply(seq_len(ncol(draws)), function(j) draws[, j])
    params <- list(parameter = as.numeric(draws)); chain_list <- list(parameter = ch)
  } else if (is.matrix(draws) || is.data.frame(draws)) {
    m <- as.matrix(draws)
    if (!is.numeric(m)) stop("draws must be numeric.", call. = FALSE)
    nm <- colnames(m) %||% paste0("V", seq_len(ncol(m)))
    params <- stats::setNames(lapply(seq_len(ncol(m)), function(j) m[, j]), nm)
    chain_list <- stats::setNames(lapply(params, list), nm)
  } else if (is.numeric(draws)) {
    params <- list(parameter = as.numeric(draws))
    chain_list <- list(parameter = list(as.numeric(draws)))
  } else stop("draws must be numeric vector/matrix/list of chains.", call. = FALSE)

  rows <- lapply(names(params), function(nm) {
    x <- params[[nm]]
    if (length(x) < 10L) stop("at least 10 draws are required.", call. = FALSE)
    if (any(!is.finite(x)))
      stop("draws for '", nm, "' contain NA/NaN/Inf; fix the sampler output ",
           "instead of dropping draws silently.", call. = FALSE)
    a <- (1 - level) / 2
    et <- stats::quantile(x, c(a, 1 - a), names = FALSE)
    hdi <- .inf_hdi(x, level)
    ess <- sum(vapply(chain_list[[nm]], .inf_ess, numeric(1)), na.rm = TRUE)
    if (!is.finite(ess) || ess == 0) ess <- NA_real_
    data.frame(
      parameter = nm, n_draws = length(x),
      n_chains = length(chain_list[[nm]]),
      mean = mean(x), median = stats::median(x), sd = stats::sd(x),
      et_lower = et[1], et_upper = et[2],
      hdi_lower = hdi[1], hdi_upper = hdi[2], level = level,
      mcse_mean = if (is.na(ess)) NA_real_ else stats::sd(x) / sqrt(ess),
      ess = ess,
      rhat = if (length(chain_list[[nm]]) >= 2L)
        .inf_rhat(chain_list[[nm]]) else NA_real_,
      threshold = if (is.null(threshold)) NA_real_ else threshold,
      pd = if (is.null(threshold)) NA_real_
           else max(mean(x > threshold), mean(x < threshold)) +
             0.5 * mean(x == threshold),
      prob_above_threshold = if (is.null(threshold)) NA_real_
                             else mean(x > threshold),
      rope_lower = if (is.null(rope)) NA_real_ else rope[1],
      rope_upper = if (is.null(rope)) NA_real_ else rope[2],
      rope_proportion = if (is.null(rope)) NA_real_
                        else mean(x >= rope[1] & x <= rope[2]),
      stringsAsFactors = FALSE)
  })
  tibble::as_tibble(do.call(rbind, rows))
}

#' Bayesian proportion with declared Beta prior (analytic)
#'
#' Conjugate Beta-Binomial posterior. The prior `c(alpha, beta)` must be
#' declared by the user; there is no hidden default prior. Returns posterior
#' summaries (analytic quantiles; HDI by shortest interval on a fine grid)
#' and, only when declared, `pd` against `threshold` and the ROPE proportion.
#' A prior-sensitivity table refits with the prior scaled by `sensitivity`
#' factors (same prior mean, weaker/stronger concentration).
#'
#' @param successes,failures Non-negative counts.
#' @param prior Declared `c(alpha, beta)`, both > 0.
#' @param level Credible level.
#' @param threshold,rope Optional declared values, as in
#'   [pheno_posterior_summary()].
#' @param sensitivity Prior concentration multipliers for the sensitivity
#'   table.
#' @return List with `summary`, `sensitivity`, `prior`, `data`.
#' @export
#' @examples
#' pheno_bayes_proportion(18, 2, prior = c(1, 1), threshold = 0.5)
#' pheno_bayes_proportion(3, 7, prior = c(2, 2), rope = c(0.45, 0.55))
pheno_bayes_proportion <- function(successes, failures, prior, level = 0.95,
                                   threshold = NULL, rope = NULL,
                                   sensitivity = c(0.5, 1, 2)) {
  level <- .inf_level(level)
  if (missing(prior) || !is.numeric(prior) || length(prior) != 2L ||
      any(!is.finite(prior)) || any(prior <= 0))
    stop("prior must be declared as c(alpha, beta) with both > 0; ",
         "no default prior is invented.", call. = FALSE)
  for (v in list(successes, failures))
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 0 ||
        v != round(v))
      stop("successes/failures must be single non-negative counts.",
           call. = FALSE)
  if (!is.null(threshold) &&
      (!is.numeric(threshold) || length(threshold) != 1L ||
       threshold < 0 || threshold > 1))
    stop("threshold must lie in [0, 1].", call. = FALSE)
  if (!is.null(rope) &&
      (!is.numeric(rope) || length(rope) != 2L || rope[1] < 0 ||
       rope[2] > 1 || rope[1] > rope[2]))
    stop("rope must be c(lower, upper) inside [0, 1].", call. = FALSE)
  summarise_beta <- function(a, b) {
    al <- (1 - level) / 2
    grid <- seq(0, 1, length.out = 20001L)
    # Shortest grid interval holding `level` posterior mass (vectorised).
    cdf <- stats::pbeta(grid, a, b)
    hi <- findInterval(cdf + level, cdf) + 1L
    ok <- hi <= length(grid)
    lo_idx <- seq_len(length(grid))[ok]; hi <- hi[ok]
    i <- lo_idx[which.min(grid[hi] - grid[lo_idx])]
    hi <- hi[match(i, lo_idx)]
    data.frame(
      post_alpha = a, post_beta = b,
      mean = a / (a + b), median = stats::qbeta(0.5, a, b),
      sd = sqrt(a * b / ((a + b)^2 * (a + b + 1))),
      et_lower = stats::qbeta(al, a, b),
      et_upper = stats::qbeta(1 - al, a, b),
      hdi_lower = grid[i], hdi_upper = grid[hi], level = level,
      pd = if (is.null(threshold)) NA_real_ else
        max(1 - stats::pbeta(threshold, a, b),
            stats::pbeta(threshold, a, b)),
      prob_above_threshold = if (is.null(threshold)) NA_real_ else
        1 - stats::pbeta(threshold, a, b),
      rope_proportion = if (is.null(rope)) NA_real_ else
        stats::pbeta(rope[2], a, b) - stats::pbeta(rope[1], a, b))
  }
  main <- summarise_beta(prior[1] + successes, prior[2] + failures)
  sens <- do.call(rbind, lapply(sensitivity, function(s) {
    if (!is.numeric(s) || s <= 0) stop("sensitivity factors must be > 0.",
                                        call. = FALSE)
    cbind(prior_scale = s,
          summarise_beta(prior[1] * s + successes, prior[2] * s + failures))
  }))
  list(summary = tibble::as_tibble(main),
       sensitivity = tibble::as_tibble(sens),
       prior = prior,
       data = c(successes = successes, failures = failures),
       note = paste("Analytic Beta posterior; HDI on a 20001-point grid.",
                    "pd/ROPE only for declared threshold/rope."))
}

#' Posterior decision under a declared loss
#'
#' Chooses the action minimising posterior expected loss. The loss must be
#' declared as a function `loss(draw, action)` returning a numeric vector;
#' no default loss (and therefore no default decision) is invented.
#'
#' @param draws Numeric posterior draws (finite).
#' @param actions Candidate actions (atomic vector).
#' @param loss Declared loss function.
#' @return List with per-action `expected_loss` tibble and chosen `action`.
#' @export
#' @examples
#' set.seed(1); d <- rnorm(2000, 0.3, 0.2)
#' pheno_posterior_decision(d, c("treat", "wait"),
#'   loss = function(draw, action) if (action == "treat") pmax(0, -draw) + 0.05 else pmax(0, draw))
pheno_posterior_decision <- function(draws, actions, loss) {
  if (!is.numeric(draws) || length(draws) < 10L || any(!is.finite(draws)))
    stop("draws must be >= 10 finite numeric values.", call. = FALSE)
  if (!length(actions) || anyNA(actions)) stop("actions must not be empty or contain NA.", call. = FALSE)
  if (missing(loss) || !is.function(loss))
    stop("loss must be declared as function(draw, action); ",
         "no default loss is invented.", call. = FALSE)
  loss_values <- lapply(actions, function(a) {
    v <- loss(draws, a)
    if (!is.numeric(v) || length(v) != length(draws) || any(!is.finite(v)))
      stop("loss(draw, action) must return finite numeric of length(draws).",
           call. = FALSE)
    v
  })
  el <- vapply(loss_values, mean, numeric(1))
  tab <- tibble::tibble(action = as.character(actions), expected_loss = el,
                        mcse = vapply(loss_values, function(v) {
                          ess <- .inf_ess(v)
                          if (is.na(ess)) stats::sd(v) / sqrt(length(v))
                          else stats::sd(v) / sqrt(ess)
                        }, numeric(1)))
  list(table = tab, action = actions[which.min(el)],
       note = "Decision is conditional on the declared loss; ties take the first action.")
}

#' Fit probability calibration (temperature / Platt / isotonic)
#'
#' Fits a recalibration map on labelled data and reports Brier/log-loss/ECE
#' before and after **on the fitting data** (declared in-sample; use held-out
#' data for honest assessment, e.g. via [pheno_conformal_sets()]).
#' `temperature` (multiclass or binary) scales logits by `1/T`, `T > 0`
#' chosen by log-loss. `platt` and `isotonic` are binary-only; isotonic uses
#' pool-adjacent-violators and is a step function. Probabilities are
#' validated, not repaired (see [pheno_probability_calibration()]).
#'
#' @param truth True labels/indices, as in [pheno_probability_calibration()].
#' @param probability Vector (binary) or N x C matrix.
#' @param method `"temperature"`, `"platt"`, or `"isotonic"`.
#' @param classes Optional class labels.
#' @return Object of class `pheno_calibration_fit`; apply with
#'   [pheno_apply_calibration()].
#' @export
#' @examples
#' set.seed(1); p <- plogis(rnorm(200)); y <- rbinom(200, 1, p^0.5)
#' fit <- pheno_calibrate_probability(y, p, "temperature"); fit$parameter
#' pheno_apply_calibration(fit, c(0.2, 0.8))
pheno_calibrate_probability <- function(truth, probability,
                                        method = c("temperature", "platt",
                                                   "isotonic"),
                                        classes = NULL) {
  method <- match.arg(method)
  base <- pheno_probability_calibration(truth, probability, classes = classes)
  binary <- is.vector(probability)
  if (method != "temperature" && !binary)
    stop(method, " calibration is binary-only; supply a probability vector.",
         call. = FALSE)
  eps <- 1e-12
  if (binary) {
    p1 <- .pheno_check_prob_values(probability, .pheno_prob_tol(eps))
    cls <- base$classes
    y <- as.integer(as.character(truth) == as.character(cls[2]))
    if (length(unique(y)) < 2L)
      stop("calibration needs both classes present in truth.", call. = FALSE)
    prob_mat <- cbind(1 - p1, p1)
  } else {
    prob_mat <- as.matrix(probability) / rowSums(as.matrix(probability))
    cls <- base$classes
    idx <- if (is.numeric(truth) && all(truth %in% seq_len(ncol(prob_mat))))
      as.integer(truth) else match(as.character(truth), as.character(cls))
    y <- idx
  }
  fit <- list(method = method, classes = cls, binary = binary)
  if (method == "temperature") {
    logits <- log(pmax(prob_mat, eps))
    nll <- function(logT) {
      z <- logits / exp(logT)
      z <- z - apply(z, 1, max)
      pr <- exp(z) / rowSums(exp(z))
      -mean(log(pmax(pr[cbind(seq_len(nrow(pr)), if (binary) y + 1L else y)], eps)))
    }
    opt <- stats::optimize(nll, c(log(0.01), log(100)))
    fit$parameter <- c(temperature = exp(opt$minimum))
    fit$boundary <- opt$minimum <= log(0.01) + 1e-4 ||
      opt$minimum >= log(100) - 1e-4
    if (fit$boundary)
      warning("temperature optimum at the search boundary [0.01, 100] ",
              "(T = ", format(fit$parameter, digits = 4),
              "); the unconstrained optimum may lie outside -- ",
              "read the calibrated probabilities with that caveat.",
              call. = FALSE)
  } else if (method == "platt") {
    if (length(unique(p1)) < 2L)
      stop("Platt calibration needs at least two distinct probability ",
           "values; constant probabilities carry no ranking information.",
           call. = FALSE)
    x <- stats::qlogis(pmin(pmax(p1, eps), 1 - eps))
    g <- suppressWarnings(stats::glm(y ~ x, family = stats::binomial()))
    if (any(abs(stats::coef(g)) > 10, na.rm = TRUE))
      warning("Platt fit shows (near-)separation (large coefficients); ",
              "calibrated probabilities will be extreme.", call. = FALSE)
    fit$parameter <- stats::coef(g); names(fit$parameter) <- c("intercept", "slope")
    fit$glm <- g
  } else {
    # Aggregate ties first: PAV must not depend on row order within a tie.
    agg <- tapply(y, p1, mean); wagg <- tapply(y, p1, length)
    xs <- as.numeric(names(agg)); ys <- as.numeric(agg)
    o <- order(xs); xs <- xs[o]; ys <- ys[o]; wagg <- as.numeric(wagg)[o]
    # Pool-adjacent-violators for non-decreasing fit.
    vals <- as.numeric(ys); wts <- rep(1, length(ys)); starts <- seq_along(ys)
    i <- 1L
    blocks <- lapply(seq_along(ys), function(j) list(v = vals[j], w = wagg[j], idx = j))
    changed <- TRUE
    while (changed) {
      changed <- FALSE
      if (length(blocks) < 2L) break
      for (j in seq_len(length(blocks) - 1L)) {
        if (blocks[[j]]$v > blocks[[j + 1L]]$v) {
          w <- blocks[[j]]$w + blocks[[j + 1L]]$w
          v <- (blocks[[j]]$v * blocks[[j]]$w +
                blocks[[j + 1L]]$v * blocks[[j + 1L]]$w) / w
          blocks[[j]] <- list(v = v, w = w,
                              idx = c(blocks[[j]]$idx, blocks[[j + 1L]]$idx))
          blocks <- blocks[-(j + 1L)]; changed <- TRUE; break
        }
      }
    }
    fitted_sorted <- numeric(length(ys))
    knots_x <- numeric(length(blocks)); knots_y <- numeric(length(blocks))
    for (j in seq_along(blocks)) {
      fitted_sorted[blocks[[j]]$idx] <- blocks[[j]]$v
      knots_x[j] <- max(xs[blocks[[j]]$idx]); knots_y[j] <- blocks[[j]]$v
    }
    fit$parameter <- c(n_blocks = length(blocks))
    fit$knots <- data.frame(x = knots_x, y = knots_y)
  }
  calibrated <- pheno_apply_calibration(
    structure(fit, class = "pheno_calibration_fit"), probability)
  after <- pheno_probability_calibration(truth, calibrated, classes = cls)
  fit$metrics_before <- base$metrics
  fit$metrics_after <- after$metrics
  fit$note <- paste("metrics_after are in-sample (fitting data);",
                    "assess on held-out data for honest calibration.")
  structure(fit, class = "pheno_calibration_fit")
}

#' Apply a fitted calibration map to new probabilities
#' @param fit Object from [pheno_calibrate_probability()].
#' @param probability Vector (binary fit) or matrix with the same classes.
#' @return Calibrated probabilities, same shape as input.
#' @export
#' @examples
#' set.seed(1); p <- plogis(rnorm(100)); y <- rbinom(100, 1, p)
#' pheno_apply_calibration(pheno_calibrate_probability(y, p, "platt"), 0.7)
pheno_apply_calibration <- function(fit, probability) {
  if (!inherits(fit, "pheno_calibration_fit"))
    stop("fit must come from pheno_calibrate_probability().", call. = FALSE)
  eps <- 1e-12
  if (fit$binary) {
    if (!is.vector(probability))
      stop("binary calibration fit needs a probability vector.", call. = FALSE)
    p1 <- .pheno_check_prob_values(probability, .pheno_prob_tol(eps))
    if (fit$method == "temperature") {
      z <- cbind(log(pmax(1 - p1, eps)), log(pmax(p1, eps))) /
        fit$parameter[["temperature"]]
      pr <- exp(z - apply(z, 1, max)); pr <- pr / rowSums(pr)
      return(pr[, 2])
    }
    if (fit$method == "platt") {
      x <- stats::qlogis(pmin(pmax(p1, eps), 1 - eps))
      return(as.numeric(stats::plogis(fit$parameter[1] +
                                      fit$parameter[2] * x)))
    }
    # Isotonic step function; outside knot range takes the end block value.
    idx <- findInterval(p1, fit$knots$x, left.open = TRUE) + 1L
    idx <- pmin(idx, nrow(fit$knots))
    return(fit$knots$y[idx])
  }
  if (!is.matrix(probability) || ncol(probability) != length(fit$classes))
    stop("probability matrix must have ", length(fit$classes),
         " class columns.", call. = FALSE)
  vals <- .pheno_check_prob_values(probability, .pheno_prob_tol(eps))
  prob <- matrix(vals, nrow(probability), ncol(probability),
                 dimnames = dimnames(probability))
  .pheno_check_prob_sums(rowSums(prob), .pheno_prob_tol(eps),
                         "probability (per row)")
  prob <- prob / rowSums(prob)
  z <- log(pmax(prob, eps)) / fit$parameter[["temperature"]]
  pr <- exp(z - apply(z, 1, max)); pr / rowSums(pr)
}

#' Split-conformal classification sets (LAC)
#'
#' Least-ambiguous-classifier conformal sets: score `1 - p_true` on a
#' calibration set, finite-sample corrected quantile at level `1 - alpha`,
#' include every class with `p >= 1 - q`. Marginal coverage `>= 1 - alpha`
#' holds under exchangeability of calibration and test data; it is not a
#' per-class or conditional guarantee. Empty sets are possible and reported,
#' never silently filled.
#'
#' @param cal_truth,cal_probability Calibration labels and probabilities
#'   (vector binary or matrix).
#' @param test_probability Test probabilities, same form/classes.
#' @param alpha Miscoverage level in (0, 1).
#' @param classes Optional class labels.
#' @return List with `sets` (list of class labels), `quantile`, `alpha`,
#'   `n_calibration`, `set_sizes`.
#' @export
#' @examples
#' set.seed(1); p <- plogis(rnorm(300)); y <- rbinom(300, 1, p)
#' pheno_conformal_sets(y, p, c(0.5, 0.95), alpha = 0.1)$sets
pheno_conformal_sets <- function(cal_truth, cal_probability, test_probability,
                                 alpha = 0.1, classes = NULL) {
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1)
    stop("alpha must be a single number in (0, 1).", call. = FALSE)
  cal <- pheno_probability_calibration(cal_truth, cal_probability,
                                       classes = classes)
  cls <- cal$classes; binary <- is.vector(cal_probability)
  to_mat <- function(prob, what) {
    if (binary) {
      if (!is.vector(prob)) stop(what, " must be a probability vector.",
                                 call. = FALSE)
      p1 <- .pheno_check_prob_values(prob, .pheno_prob_tol(1e-12))
      cbind(1 - p1, p1)
    } else {
      if (!is.matrix(prob) || ncol(prob) != length(cls))
        stop(what, " must be a matrix with ", length(cls), " columns.",
             call. = FALSE)
      m <- matrix(.pheno_check_prob_values(prob, .pheno_prob_tol(1e-12)),
                  nrow(prob), ncol(prob))
      .pheno_check_prob_sums(rowSums(m), .pheno_prob_tol(1e-12), what)
      m / rowSums(m)
    }
  }
  cm <- to_mat(cal_probability, "cal_probability")
  tm <- to_mat(test_probability, "test_probability")
  if (nrow(cm) != length(cal_truth))
    stop("cal_truth and cal_probability lengths differ.", call. = FALSE)
  idx <- if (!binary && is.numeric(cal_truth) &&
             all(cal_truth %in% seq_len(ncol(cm)))) as.integer(cal_truth)
         else match(as.character(cal_truth), as.character(cls))
  scores <- 1 - cm[cbind(seq_len(nrow(cm)), idx)]
  n <- length(scores)
  k <- ceiling((n + 1) * (1 - alpha))
  q <- if (k > n) 1 else sort(scores)[k]
  threshold <- 1 - q
  sets <- lapply(seq_len(nrow(tm)), function(i)
    cls[tm[i, ] >= threshold])
  list(sets = sets, quantile = q, threshold = threshold, alpha = alpha,
       n_calibration = n, classes = cls,
       set_sizes = lengths(sets),
       note = paste("Marginal coverage >= 1-alpha under exchangeability;",
                    "empty sets are reported, not filled."))
}

#' Split-conformal regression intervals
#'
#' Absolute-residual conformal intervals with the finite-sample corrected
#' quantile. Marginal coverage `>= 1 - alpha` under exchangeability.
#'
#' @param cal_truth,cal_prediction Calibration outcomes/predictions.
#' @param test_prediction Test predictions.
#' @param alpha Miscoverage level.
#' @return List with interval tibble, `quantile`, `alpha`, `n_calibration`.
#' @export
#' @examples
#' set.seed(1); y <- rnorm(200); pheno_conformal_interval(y, y + rnorm(200, 0, .5), 0)
pheno_conformal_interval <- function(cal_truth, cal_prediction,
                                     test_prediction, alpha = 0.1) {
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1)
    stop("alpha must be a single number in (0, 1).", call. = FALSE)
  if (!is.numeric(cal_truth) || !is.numeric(cal_prediction) ||
      length(cal_truth) != length(cal_prediction) || !length(cal_truth) ||
      any(!is.finite(cal_truth)) || any(!is.finite(cal_prediction)))
    stop("calibration truth/prediction must be finite numeric, equal length.",
         call. = FALSE)
  if (!is.numeric(test_prediction) || any(!is.finite(test_prediction)))
    stop("test_prediction must be finite numeric.", call. = FALSE)
  scores <- abs(cal_truth - cal_prediction); n <- length(scores)
  k <- ceiling((n + 1) * (1 - alpha))
  q <- if (k > n) Inf else sort(scores)[k]
  list(interval = tibble::tibble(prediction = test_prediction,
                                 lower = test_prediction - q,
                                 upper = test_prediction + q),
       quantile = q, alpha = alpha, n_calibration = n,
       note = "Marginal coverage >= 1-alpha under exchangeability.")
}

#' Coverage simulation with attempted denominator and MCSE
#'
#' Runs `simulator(i)` `reps` times; each run must return
#' `c(lower, upper, truth)` (or a named list). Errors and non-finite/invalid
#' intervals are **counted in the attempted denominator** as non-coverage
#' (and also reported separately), never dropped. Coverage is reported with
#' its Monte Carlo standard error and a flag when coverage is below nominal
#' by more than 1.96 MCSE.
#'
#' @param simulator Function of replicate index returning interval + truth.
#' @param reps Number of attempted replicates.
#' @param level Nominal level.
#' @param seed Optional seed; caller RNG state is preserved.
#' @return List with summary tibble and per-replicate results.
#' @export
#' @examples
#' pheno_coverage_simulation(function(i) { x <- rnorm(30)
#'   c(lower = mean(x) - 1.96/sqrt(30), upper = mean(x) + 1.96/sqrt(30),
#'     truth = 0) }, reps = 200, seed = 1)$summary
pheno_coverage_simulation <- function(simulator, reps = 1000L, level = 0.95,
                                      seed = NULL) {
  level <- .inf_level(level)
  if (!is.function(simulator)) stop("simulator must be a function.",
                                     call. = FALSE)
  if (!is.numeric(reps) || length(reps) != 1L || reps < 1 ||
      reps != round(reps))
    stop("reps must be a single positive integer.", call. = FALSE)
  restore <- .inf_seed_preserve(seed); on.exit(restore(), add = TRUE)
  rows <- vector("list", reps)
  for (i in seq_len(reps)) {
    res <- tryCatch(simulator(i), error = function(e) e)
    if (inherits(res, "error")) {
      rows[[i]] <- data.frame(rep = i, lower = NA_real_, upper = NA_real_,
                              truth = NA_real_, covered = FALSE,
                              failed = TRUE,
                              error = conditionMessage(res),
                              stringsAsFactors = FALSE)
    } else {
      v <- if (is.list(res)) c(res$lower, res$upper, res$truth)
           else if (!is.null(names(res)) &&
                    all(c("lower", "upper", "truth") %in% names(res)))
             as.numeric(res[c("lower", "upper", "truth")])
           else as.numeric(res)  # positional c(lower, upper, truth)
      if (length(v) != 3L || any(!is.finite(v)) || v[1] > v[2]) {
        rows[[i]] <- data.frame(rep = i, lower = NA_real_, upper = NA_real_,
                                truth = NA_real_, covered = FALSE,
                                failed = TRUE,
                                error = "invalid interval/truth returned",
                                stringsAsFactors = FALSE)
      } else {
        rows[[i]] <- data.frame(rep = i, lower = v[1], upper = v[2],
                                truth = v[3],
                                covered = v[1] <= v[3] && v[3] <= v[2],
                                failed = FALSE, error = "",
                                stringsAsFactors = FALSE)
      }
    }
  }
  tab <- do.call(rbind, rows)
  cov_attempted <- mean(tab$covered)
  mcse <- sqrt(cov_attempted * (1 - cov_attempted) / reps)
  ok <- !tab$failed
  summary <- tibble::tibble(
    level = level, reps_attempted = reps, reps_failed = sum(tab$failed),
    coverage_attempted = cov_attempted,
    coverage_conditional = if (any(ok)) mean(tab$covered[ok]) else NA_real_,
    mcse = mcse,
    mean_width = if (any(ok)) mean(tab$upper[ok] - tab$lower[ok]) else NA_real_,
    undercoverage_flag = cov_attempted < level - 1.96 * mcse)
  if (summary$undercoverage_flag)
    warning("coverage ", format(cov_attempted, digits = 3),
            " is below nominal ", level, " by more than 1.96 MCSE (",
            format(mcse, digits = 3), "); interval undercovers in this ",
            "simulation.", call. = FALSE)
  list(summary = summary, replicates = tibble::as_tibble(tab))
}

#' Bootstrap calibration metrics with MCSE
#'
#' Nonparametric bootstrap (resampling observations) of Brier score, log loss
#' and ECE, with percentile intervals, bootstrap SE and MCSE. Failed
#' replicates (e.g. a resample missing a class) are counted, not dropped
#' silently. Caller RNG state is preserved when `seed` is given.
#'
#' @param truth,probability,classes As in [pheno_probability_calibration()].
#' @param R Bootstrap replicates.
#' @param level Interval level.
#' @param seed Optional seed.
#' @param bins ECE bins.
#' @return List with interval tibble and replicate matrix.
#' @export
#' @examples
#' set.seed(1); p <- plogis(rnorm(100)); y <- rbinom(100, 1, p)
#' pheno_calibration_bootstrap(y, p, R = 50, seed = 1)$interval
pheno_calibration_bootstrap <- function(truth, probability, R = 500L,
                                        level = 0.95, seed = NULL,
                                        classes = NULL, bins = 10L) {
  level <- .inf_level(level)
  base <- pheno_probability_calibration(truth, probability, classes = classes,
                                        bins = bins)
  n <- length(truth)
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) || R < 10 || R != round(R))
    stop("R must be an integer >= 10.", call. = FALSE)
  restore <- .inf_seed_preserve(seed); on.exit(restore(), add = TRUE)
  metrics <- c("brier", "log_loss", "ece", "accuracy")
  reps <- matrix(NA_real_, R, length(metrics), dimnames = list(NULL, metrics))
  failed <- 0L
  for (r in seq_len(R)) {
    ii <- sample.int(n, n, replace = TRUE)
    prob_r <- if (is.vector(probability)) probability[ii]
              else probability[ii, , drop = FALSE]
    m <- tryCatch(pheno_probability_calibration(
      truth[ii], prob_r, classes = base$classes, bins = bins)$metrics,
      error = function(e) NULL)
    if (is.null(m)) failed <- failed + 1L
    else reps[r, ] <- as.numeric(m[1, metrics])
  }
  if (failed) warning(failed, " of ", R, " bootstrap replicates failed ",
                      "(counted in R_failed; intervals use the rest).",
                      call. = FALSE)
  a <- (1 - level) / 2
  rows <- lapply(metrics, function(mn) {
    v <- reps[, mn]; v <- v[is.finite(v)]
    data.frame(metric = mn, estimate = base$metrics[[mn]],
               lower = stats::quantile(v, a, names = FALSE),
               upper = stats::quantile(v, 1 - a, names = FALSE),
               level = level, se = stats::sd(v),
               mcse = stats::sd(v) / sqrt(length(v)),
               R = R, R_effective = length(v), R_failed = failed,
               stringsAsFactors = FALSE)
  })
  list(interval = tibble::as_tibble(do.call(rbind, rows)),
       replicates = reps, classes = base$classes)
}

#' Shift-averaged Haar wavelet descriptors
#'
#' The decimated Haar transform is not shift-invariant (see [pheno_dwt()]).
#' This averages `energy_fraction` over all `2^levels` circular shifts
#' per axis (every row/column parity combination at the coarsest level), reporting the across-shift sd so the
#' shift sensitivity is visible instead of hidden. Circular shifting wraps
#' the image edge; that declared convention is the price of parity averaging
#' without inventing pixels.
#'
#' @param x Numeric gray matrix or RGB input.
#' @param levels Decomposition levels, as in [pheno_dwt()].
#' @param mask Optional mask (shifted together with the image).
#' @return Tibble per level/band with mean/sd/min/max energy fraction over
#'   shifts, plus the unshifted fraction.
#' @export
#' @examples
#' z <- outer(1:32, 1:32, function(i, j) as.numeric(j > 16))
#' pheno_dwt_shift_average(z, levels = 2)
pheno_dwt_shift_average <- function(x, levels = 2L, mask = NULL) {
  shift_mat <- function(M, dr, dc) {
    nr <- nrow(M); nc <- ncol(M)
    ri <- ((seq_len(nr) - 1L + dr) %% nr) + 1L
    ci <- ((seq_len(nc) - 1L + dc) %% nc) + 1L
    M[ri, ci, drop = FALSE]
  }
  gray <- .pheno_gray(x)
  if (!is.numeric(levels) || length(levels) != 1L || levels < 1 ||
      levels != round(levels))
    stop("levels must be a single positive integer.", call. = FALSE)
  # Parity at level L needs shifts 0:(2^L - 1) per axis for exact
  # shift invariance of the averaged fractions.
  shifts <- seq_len(2^levels) - 1L
  summaries <- list(); k <- 0L
  for (dr in shifts) for (dc in shifts) {
    k <- k + 1L
    m <- if (is.null(mask)) NULL
         else shift_mat(as.matrix(mask) != 0, dr, dc)
    s <- pheno_dwt(shift_mat(gray, dr, dc), levels = levels, mask = m)$summary
    s$shift_row <- dr; s$shift_col <- dc
    summaries[[k]] <- s
  }
  all_s <- do.call(rbind, summaries)
  keys <- unique(all_s[, c("level", "band")])
  rows <- lapply(seq_len(nrow(keys)), function(i) {
    sel <- all_s$level == keys$level[i] & all_s$band == keys$band[i]
    v <- all_s$energy_fraction[sel]
    un <- all_s$energy_fraction[sel & all_s$shift_row == 0 &
                                all_s$shift_col == 0]
    data.frame(level = keys$level[i], band = keys$band[i],
               energy_fraction_mean = mean(v), energy_fraction_sd = stats::sd(v),
               energy_fraction_min = min(v), energy_fraction_max = max(v),
               energy_fraction_unshifted = un[1], n_shifts = length(v),
               stringsAsFactors = FALSE)
  })
  out <- tibble::as_tibble(do.call(rbind, rows))
  attr(out, "note") <- paste("Mean over all parity circular shifts;",
                             "sd across shifts measures shift sensitivity.",
                             "Circular shift wraps the image edge.")
  out
}

#' Bayesian regression via brms (Suggests layer, declared prior required)
#'
#' Thin guarded wrapper: `brms` must be installed (Suggests) and `prior`
#' must be declared explicitly -- no default prior is supplied. Summarise
#' the returned fit's draws with [pheno_posterior_summary()] (threshold/ROPE
#' only when declared there). Note: classes not covered by the declared
#' `prior` still receive brms' own default priors inside `brm()`; declare
#' priors for every class that matters to the conclusion.
#'
#' @param formula Model formula.
#' @param data Data frame.
#' @param prior Declared `brms::prior()` specification (required).
#' @param ... Passed to `brms::brm()`.
#' @return The `brmsfit` object.
#' @export
#' @examples
#' # MCMC fit via brms/Stan (not run in checks; needs brms and a Stan
#' # toolchain and is time-consuming):
#' \dontrun{
#' pheno_bayes_brms(y ~ x, data.frame(x = 1:10, y = rnorm(10)),
#'                  prior = brms::prior(normal(0, 1), class = "b"))
#' }
pheno_bayes_brms <- function(formula, data, prior, ...) {
  if (missing(prior) || is.null(prior))
    stop("prior must be declared explicitly (brms::prior(...)); ",
         "no default prior is invented.", call. = FALSE)
  if (!requireNamespace("brms", quietly = TRUE))
    stop("package 'brms' (Suggests) is required for pheno_bayes_brms(); ",
         "the analytic/draws layer works without it.", call. = FALSE)
  brms::brm(formula = formula, data = data, prior = prior, ...)
}
