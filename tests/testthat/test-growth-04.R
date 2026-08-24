test_that("smoothing returns aligned values", {
  d <- subset(pheno_data("growth_series"),plant_id=="P01" & trait=="leaf_area")
  z <- pheno_smooth(d,"day","value","spline")
  expect_equal(nrow(z),nrow(d))
  expect_true(all(c("raw","smoothed") %in% names(z)))
  expect_true(all(is.finite(z$smoothed)))
})

test_that("linear growth model fits teaching trajectory", {
  d <- subset(pheno_data("growth_series"),plant_id=="P01" & trait=="leaf_area")
  g <- pheno_growth(d,"day","value","linear")
  expect_s3_class(g,"pheno_growth")
  expect_equal(length(g$fits),1)
  expect_false(inherits(g$fits[[1]],"pheno_growth_failure"))
})

test_that("spline growth traits are interpretable", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area" & plant_id %in% c("P01","P02"))
  g <- pheno_growth(d,"day","value","spline",group="plant_id")
  tr <- pheno_growth_traits(g)
  expect_equal(nrow(tr),2)
  expect_true(all(tr$maximum>tr$minimum))
  expect_true(all(tr$auc>0))
})

test_that("AGR and RGR have one fewer interval", {
  a <- pheno_agr(c(10,14,21),c(0,2,5))
  r <- pheno_rgr(c(10,14,21),c(0,2,5))
  expect_equal(nrow(a),2)
  expect_equal(nrow(r),2)
  expect_true(all(is.finite(r$rgr)))
})

test_that("AUC implements trapezoidal integration", {
  expect_equal(pheno_auc(c(0,1,2),c(0,1,2)),2)
  expect_equal(pheno_auc(c(0,1,2),c(0,1,2),standardized=TRUE),1)
  expect_equal(pheno_auc(c(0,1,2),c(0,1,2),from=1,to=2),1.5)
})

test_that("derivatives recover linear slope", {
  z <- pheno_derivative(c(1,3,5,7),0:3)
  expect_equal(z$derivative,c(2,2,2,2),tolerance=1e-8)
  z2 <- pheno_derivative(c(1,3,5,7),0:3,order=2)
  expect_equal(z2$derivative,rep(0,4),tolerance=1e-8)
})

test_that("failed growth series remain representable in trait output", {
  d <- data.frame(day = 0:2, value = c(1, 2, 3), plant_id = "P01")
  g <- pheno_growth(d, "day", "value", "logistic", group = "plant_id")
  tr <- pheno_growth_traits(g)
  expect_equal(nrow(tr), 1)
  expect_equal(tr$status, "failed")
  expect_true(is.na(tr$auc))
})

test_that("multi-column growth grouping preserves distinct series", {
  d <- subset(pheno_data("growth_series"), trait == "leaf_area")
  g <- pheno_growth(d, "day", "value", "linear", group = c("treatment", "block"))
  expect_equal(length(g$fits), length(unique(interaction(d$treatment, d$block))))
  expect_true(all(pheno_growth_traits(g)$status == "ok"))
})
