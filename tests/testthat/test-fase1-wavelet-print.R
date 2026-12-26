# Fase 1 (Escopo C): Haar DWT boundary/mask/normalization and BrAPI print.
# All expectations are known-truth values for hand-built signals, not
# snapshots of whatever the implementation happens to return.

test_that("Haar DWT satisfies Parseval and fractions including LL sum to 1", {
  z <- outer(1:32, 1:32, function(i, j) sin(i / 3) + cos(j / 4) + i / 100)
  w <- pheno_dwt(z, levels = 3)
  # Orthonormal transform, even dimensions: terminal energy is conserved.
  expect_equal(w$total_energy, sum(z^2), tolerance = 1e-10)
  expect_equal(sum(w$summary$total_energy) + w$ll_total_energy,
               sum(z^2), tolerance = 1e-10)
  expect_equal(sum(w$summary$energy_fraction) + w$ll_energy_fraction, 1,
               tolerance = 1e-12)
  # Existing summary columns/rows are preserved; new columns are appended.
  expect_equal(names(w$summary)[1:6],
               c("level", "band", "energy", "mean_abs", "sd", "max_abs"))
  expect_equal(nrow(w$summary), 9L)
  expect_equal(w$summary$band, rep(c("LH", "HL", "HH"), 3))
  expect_true(all(c("n_coefficients", "total_energy", "energy_fraction",
                    "support_mask_fraction") %in% names(w$summary)))
})

test_that("constant and checkerboard images have exact known band energies", {
  const <- pheno_dwt(matrix(2, 16, 16), levels = 2)
  expect_true(all(const$summary$energy == 0))
  expect_equal(const$ll_energy_fraction, 1)
  expect_equal(const$total_energy, 16 * 16 * 4)

  checker <- outer(1:8, 1:8, function(i, j) (i + j) %% 2)
  w <- pheno_dwt(checker, levels = 1)
  # Each 2 x 2 block is [[0,1],[1,0]] or [[1,0],[0,1]]: LL = 1, HH = +/-1.
  expect_equal(w$summary$energy[w$summary$band == "HH"], 1)
  expect_equal(w$summary$energy[w$summary$band %in% c("LH", "HL")], c(0, 0))
  expect_equal(w$summary$energy_fraction[w$summary$band == "HH"], 0.5)
  expect_equal(w$ll_energy_fraction, 0.5)
})

test_that("LH/HL convention: LH sees row variation, HL column variation", {
  rows_only <- matrix(rep(1:16, 16), 16, 16)          # varies down rows
  cols_only <- matrix(rep(1:16, each = 16), 16, 16)   # varies across cols
  wr <- pheno_dwt(rows_only, levels = 1)$summary
  wc <- pheno_dwt(cols_only, levels = 1)$summary
  expect_gt(wr$energy[wr$band == "LH"], 0)
  expect_equal(wr$energy[wr$band %in% c("HL", "HH")], c(0, 0))
  expect_gt(wc$energy[wc$band == "HL"], 0)
  expect_equal(wc$energy[wc$band %in% c("LH", "HH")], c(0, 0))
})

test_that("odd-size edge signal is preserved by reflect, never silently cropped", {
  z <- matrix(0, 33, 33); z[33, 33] <- 1
  w <- pheno_dwt(z, levels = 1)
  expect_equal(dim(w$approximation), c(17L, 17L))
  expect_equal(w$boundary, "reflect")
  # Reflected row/column are zero here, so terminal energy is exactly 1,
  # split evenly over LL/LH/HL/HH (each terminal coefficient is +/-0.5).
  expect_equal(w$total_energy, 1, tolerance = 1e-12)
  expect_true(all(w$summary$total_energy > 0))
  expect_equal(w$summary$energy_fraction, rep(0.25, 3), tolerance = 1e-12)
  expect_equal(w$ll_energy_fraction, 0.25, tolerance = 1e-12)

  # Signal living only in the last row also survives.
  z2 <- matrix(0, 33, 33); z2[33, ] <- 1
  expect_gt(pheno_dwt(z2, levels = 1)$total_energy, 0)

  # Explicit crop warns and (for this signal) loses everything; error stops.
  expect_warning(cropped <- pheno_dwt(z, levels = 1, boundary = "crop"),
                 "crop")
  expect_equal(cropped$total_energy, 0)
  expect_error(pheno_dwt(z, levels = 1, boundary = "error"), "odd")
})

test_that("energy_fraction is scale invariant while raw energy scales by 100", {
  z <- outer(1:16, 1:16, function(i, j) sin(i / 2) + (i * j) / 50)
  a <- pheno_dwt(z, levels = 2)
  b <- pheno_dwt(10 * z, levels = 2)
  expect_equal(b$summary$energy, 100 * a$summary$energy, tolerance = 1e-10)
  expect_equal(b$summary$energy_fraction, a$summary$energy_fraction,
               tolerance = 1e-12)
  expect_equal(b$ll_energy_fraction, a$ll_energy_fraction, tolerance = 1e-12)
})

test_that("mask restricts the summary and is propagated by any-overlap", {
  z <- matrix(0, 16, 16); z[, 9:16] <- 100
  mask <- matrix(FALSE, 16, 16); mask[, 1:8] <- TRUE
  w <- pheno_dwt(z, levels = 1, mask = mask)
  # Only the 4 of 8 coefficient columns touching the mask are summarized,
  # and they are all zero: the unmasked 100s contribute nothing.
  expect_equal(w$summary$n_coefficients, rep(32L, 3))
  expect_equal(w$summary$support_mask_fraction, rep(1, 3))
  expect_equal(w$total_energy, 0)
  expect_true(all(is.na(w$summary$energy_fraction)))
  expect_equal(w$mask_fraction, 0.5)
  expect_gt(pheno_dwt(z, levels = 1)$total_energy, 0)

  # A one-pixel mask on the odd corner still captures the edge signal.
  z2 <- matrix(0, 33, 33); z2[33, 33] <- 1
  m2 <- matrix(FALSE, 33, 33); m2[33, 33] <- TRUE
  w2 <- pheno_dwt(z2, levels = 1, mask = m2)
  expect_equal(w2$summary$n_coefficients, rep(1L, 3))
  expect_equal(w2$total_energy, 1, tolerance = 1e-12)
  expect_equal(w2$summary$energy_fraction, rep(0.25, 3), tolerance = 1e-12)
})

test_that("pheno_dwt validates levels, non-finite input, and mask", {
  z <- matrix(1, 8, 8)
  expect_error(pheno_dwt(z, levels = 0), "positive integer")
  expect_error(pheno_dwt(z, levels = 1.5), "positive integer")
  expect_error(pheno_dwt(z, levels = NA), "positive integer")
  expect_error(pheno_dwt(z, levels = c(1, 2)), "positive integer")
  z_na <- z; z_na[1, 1] <- NA
  expect_error(pheno_dwt(z_na), "non-finite")
  z_inf <- z; z_inf[1, 1] <- Inf
  expect_error(pheno_dwt(z_inf), "non-finite")
  expect_error(pheno_dwt(matrix(1, 1, 8)), "2 x 2")
  expect_error(pheno_dwt(z, mask = matrix(TRUE, 4, 4)), "same dimensions")
  m_na <- matrix(TRUE, 8, 8); m_na[1, 1] <- NA
  expect_error(pheno_dwt(z, mask = m_na), "must not contain NA")
  expect_error(pheno_dwt(z, mask = matrix(FALSE, 8, 8)), "no pixels")
  # Too many levels for the image size warns instead of truncating silently.
  expect_warning(w <- pheno_dwt(matrix(1, 4, 4), levels = 5), "supports only")
  expect_equal(w$levels_used, 2L)
  expect_equal(w$levels_requested, 5L)
})

test_that("print.pheno_brapi never shows the token", {
  secret <- "dummy-secret-token-for-test"
  client <- pheno_brapi("https://example.org", token = secret,
                        version = "2.1")
  out <- capture.output(printed <- print(client))
  expect_false(any(grepl(secret, out, fixed = TRUE)))
  expect_true(any(grepl("<redacted>", out, fixed = TRUE)))
  expect_true(any(grepl("https://example.org", out, fixed = TRUE)))
  expect_true(any(grepl("2.1", out, fixed = TRUE)))
  expect_identical(printed, client)
  expect_false(withVisible(print(client))$visible)

  out_none <- capture.output(print(pheno_brapi("https://example.org")))
  expect_true(any(grepl("<none>", out_none, fixed = TRUE)))

  # Credentials embedded in the URL are masked too.
  sneaky <- pheno_brapi("https://user:dummy-pass@example.org/brapi?token=x",
                        token = secret)
  out_sneaky <- capture.output(print(sneaky))
  expect_false(any(grepl("dummy-pass", out_sneaky, fixed = TRUE)))
  expect_false(any(grepl(secret, out_sneaky, fixed = TRUE)))
})

test_that("odd-size raw energy is the reflected signal's energy", {
  z <- outer(1:33, 1:33, function(i, j) sin(i / 3) + cos(j / 4) + i / 100)
  w <- pheno_dwt(z, levels = 1)
  # Whole-sample reflection appends row/column 32; Parseval then holds
  # for that extended 34 x 34 signal, not for the 33 x 33 input.
  ext <- rbind(cbind(z, z[, 32]), c(z[32, ], z[32, 32]))
  expect_equal(w$total_energy, sum(ext^2), tolerance = 1e-10)
  expect_false(isTRUE(all.equal(w$total_energy, sum(z^2))))
  # Hence raw energy/total_energy are not even-vs-odd comparable; the
  # fractions are the comparable summary and still sum to 1 with LL.
  expect_equal(sum(w$summary$energy_fraction) + w$ll_energy_fraction, 1,
               tolerance = 1e-12)
  const_odd <- pheno_dwt(matrix(2, 33, 33), levels = 1)
  expect_equal(const_odd$total_energy, 34 * 34 * 4)
  expect_equal(const_odd$ll_energy_fraction, 1)
})

test_that("decimated Haar is sensitive to a one-pixel shift", {
  # Vertical edge aligned with the 2 x 2 block boundary (columns 5-8):
  # every block is homogeneous, so level-1 detail energy is exactly 0.
  aligned <- matrix(0, 8, 8); aligned[, 5:8] <- 1
  wa <- pheno_dwt(aligned, levels = 1)$summary
  expect_equal(wa$energy, c(0, 0, 0))
  # The same edge shifted one pixel left (columns 4-8) straddles the
  # column pair (3, 4): each of the 4 row-pair blocks there has
  # HL = -1, the other 12 coefficients are 0, so HL energy = 4/16.
  shifted <- matrix(0, 8, 8); shifted[, 4:8] <- 1
  ws <- pheno_dwt(shifted, levels = 1)
  expect_equal(ws$summary$energy[ws$summary$band == "HL"], 0.25)
  expect_equal(ws$summary$energy[ws$summary$band %in% c("LH", "HH")],
               c(0, 0))
  expect_equal(ws$summary$total_energy[ws$summary$band == "HL"], 4)
  expect_equal(ws$total_energy, sum(shifted^2))
})
