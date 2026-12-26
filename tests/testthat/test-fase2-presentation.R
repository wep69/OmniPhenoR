# Fase 2 (presentation): autoplot/plot, tidy/glance, summary, report, print.
fase2_objs <- function() {
  img <- pheno_data("leaf_rgb")
  m <- pheno_segment(img)
  d <- pheno_data("growth_series")
  m1 <- matrix(FALSE, 20, 30); m1[3:10, 4:15] <- TRUE
  m2 <- matrix(FALSE, 20, 30); m2[8:18, 16:28] <- TRUE
  list(
    img = img, mask = m,
    prediction = pheno_prediction(as.matrix(m),
      probability = matrix(0.5, nrow(m), ncol(m))),
    detection = pheno_detection(
      data.frame(class = c("leaf", "lesion"), confidence = c(.9, .7),
                 xmin = c(5, 20), ymin = c(5, 20),
                 xmax = c(50, 60), ymax = c(40, 55)),
      image_size = c(128, 96)),
    instances = pheno_instances(list(m1, m2), classes = c("leaf", "leaf"),
                                confidence = c(.9, .8)),
    disease = pheno_disease(img, leaf_mask = m),
    texture = pheno_texture(pheno_data("leaf_gray"),
      c("first_order", "lbp", "hog", "laws", "glrlm", "glcm", "gabor")),
    tiles = pheno_tile(img, tile_size = c(48L, 64L), overlap = 8L),
    growth = pheno_growth(subset(d, trait == "leaf_area"), "day", "value",
                          group = "plant_id"),
    growth_fit = suppressWarnings(pheno_growth_fit(
      0:10, 100 / (1 + exp(-(0:10 - 5))) + c(0, .2, -.1, .3, 0, -.2, .1, 0, .2, -.1, 0),
      "logistic")),
    repeated = pheno_repeated(subset(d, trait == "leaf_area"), "value",
                              "day", "treatment", "plant_id"),
    series = pheno_series(d, "plant_id", "day", "trait", "value"),
    functional = pheno_functional(subset(d, trait == "leaf_area"),
                                  "plant_id", "day", "value"),
    pipeline = pheno_pipeline(img, "leaf_health"),
    model_fit = structure(list(model_id = "m1", task = "classification",
      architecture = "tiny",
      history = tibble::tibble(epoch = 1:3, train_loss = c(1, .6, .4),
                               validation_loss = c(1.1, .7, .5))),
      class = "pheno_model_fit"))
}

test_that("autoplot builds for every main class with title/caption/alt", {
  o <- fase2_objs()
  for (nm in setdiff(names(o), "img")) {
    p <- autoplot(o[[nm]])
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
    expect_true(nzchar(p$labels$title))
    expect_true(nzchar(p$labels$caption))
    expect_true(nzchar(ggplot2::get_alt_text(p)))
    expect_gte(length(p$layers), 1)
  }
  # mask subtitle carries recorded index/threshold
  expect_match(autoplot(o$mask)$labels$subtitle, "ExG")
  expect_match(autoplot(o$mask)$labels$subtitle, "threshold")
  # overlay adds a layer; detection boxes are rects with labels
  expect_gt(length(autoplot(o$mask, image = o$img)$layers),
            length(autoplot(o$mask)$layers))
  geoms <- vapply(autoplot(o$detection)$layers,
                  function(l) class(l$geom)[1], character(1))
  expect_true(any(grepl("Rect", geoms)))
  # growth caption declares absent interval; repeated declares its band
  expect_match(autoplot(o$growth)$labels$caption, "No confidence band")
  expect_match(autoplot(o$repeated)$labels$caption, "95%")
  # plot() delegates and returns the ggplot invisibly
  pdf(NULL); on.exit(dev.off())
  expect_s3_class(plot(o$disease), "ggplot")
})

test_that("texture plots cover all seven methods, generically", {
  o <- fase2_objs()
  for (mth in c("first_order", "lbp", "hog", "laws", "glrlm", "glcm",
                "gabor")) {
    p <- autoplot(o$texture, method = mth)
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
    expect_match(p$labels$title, mth, fixed = TRUE)
    expect_s3_class(pheno_plot(o$texture, "texture",
                               texture_method = mth), "ggplot")
  }
  expect_error(autoplot(o$texture, method = "nope"), "was not calculated")
})

test_that("pheno_plot positional trap, 0-255, NA and downsampling", {
  o <- fase2_objs()
  expect_error(pheno_plot(o$texture, "texture", "glcm"), "texture_method")
  img255 <- round(o$img * 255)
  expect_warning(p <- pheno_plot(img255, "image"), "0-255")
  expect_s3_class(p, "ggplot")
  img_na <- o$img; img_na[1, 1, 1] <- NA
  expect_warning(pheno_plot(img_na, "image"), "non-finite")
  img_bad <- o$img; img_bad[1, 1, 1] <- 999
  expect_error(pheno_plot(img_bad, "image"), "OmniPhenoR:")
  # NA in mask is an explicit category, counted in caption
  mm <- matrix(c(TRUE, FALSE, NA, TRUE), 2, 2)
  p <- pheno_plot(mm, "mask")
  expect_match(gsub("\\s+", " ", p$labels$caption), "Missing \\(NA\\): 1")
  built <- ggplot2::ggplot_build(p)
  expect_true("missing (NA)" %in% as.character(built$data[[1]]$fill) ||
              length(built$data[[1]]$fill) == 4)
  # large raster downsamples with warning instead of 1 row/pixel
  big <- matrix(FALSE, 1200, 1200); big[100:500, 100:500] <- TRUE
  expect_warning(pbig <- pheno_plot(big, "mask"), "downsampled")
  expect_lt(nrow(pbig$layers[[1]]$data), 1200 * 1200)
  expect_false(any(grepl("0.1.0", p$labels$title)))
})

test_that("tidy/glance return declared tibbles for main classes", {
  o <- fase2_objs()
  for (nm in setdiff(names(o), "img")) {
    td <- tidy(o[[nm]]); gl <- glance(o[[nm]])
    expect_s3_class(td, "tbl_df")
    expect_s3_class(gl, "tbl_df")
    expect_equal(nrow(gl), 1)
    expect_true(all(c("object_class", "n", "n_na") %in% names(gl)))
  }
  expect_equal(tidy(o$mask)$category,
               c("background", "foreground", "missing (NA)"))
  expect_true("unit" %in% names(tidy(o$mask)))
  expect_true(all(c("method", "feature", "value") %in% names(tidy(o$texture))))
  expect_setequal(unique(tidy(o$texture)$method),
                  c("first_order", "lbp", "hog", "laws", "glrlm", "glcm",
                    "gabor"))
  expect_true("severity_percent" %in% names(glance(o$disease)))
  expect_error(tidy(data.frame(x = 1)), "no applicable method")
})

test_that("pheno_tidy minimum/n/NA consistency", {
  d <- pheno_data("growth_series")
  with_trait <- pheno_tidy(d, "plant_id", "day", "value", "trait")
  expect_true(all(c("leaf_area_minimum", "leaf_area_n", "leaf_area_n_na",
                    "leaf_area_time_min", "leaf_area_time_max") %in%
                  names(with_trait)))
  without <- pheno_tidy(subset(d, trait == "leaf_area"),
                        "plant_id", "day", "value")
  expect_true(all(c("minimum", "n", "n_na", "time_min", "time_max") %in%
                  names(without)))
  expect_equal(with_trait$leaf_area_minimum, without$minimum)
  bad <- data.frame(id = "A", day = 0:2, value = c(1, NA, 3))
  expect_warning(z <- pheno_tidy(bad, "id", "day", "value"), "non-finite")
  expect_equal(z$n_na, 1)
  expect_equal(z$minimum, 1)
  expect_error(pheno_tidy(d, "plant_id", "day", "nope"), "not found")
})

test_that("pheno_plot_series validates, bands and declares NA", {
  d <- subset(pheno_data("growth_series"), trait == "leaf_area")
  expect_error(pheno_plot_series(d, "day", "bogus", "plant_id"),
               "not found")
  p <- pheno_plot_series(d, "day", "value", "plant_id", "treatment")
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true(any(grepl("Point", geoms)))
  expect_true(any(grepl("Ribbon", geoms)))
  expect_match(p$labels$caption, "95% t interval")
  expect_match(p$labels$caption, "n per point")
  d2 <- d; d2$value[1] <- NA
  p2 <- pheno_plot_series(d2, "day", "value", "plant_id", "treatment")
  expect_match(gsub("\\s+", " ", p2$labels$caption), "Missing \\(NA\\): 1")
})

test_that("summary is structured with reading and cautions", {
  o <- fase2_objs()
  for (nm in c("mask", "disease", "texture", "growth", "pipeline",
               "repeated", "series")) {
    s <- summary(o[[nm]])
    expect_s3_class(s, "pheno_summary")
    expect_true(nzchar(s$reading))
    expect_true(length(s$cautions) >= 1)
    expect_equal(nrow(s$glance), 1)
    out <- capture.output(print(s))
    expect_true(any(grepl("Reading:", out)))
    expect_true(any(grepl("Cautions:", out)))
  }
})

test_that("pheno_report embeds results/figure and guards misuse", {
  o <- fase2_objs()
  f <- tempfile(fileext = ".md")
  pheno_report(o$pipeline, f, title = "Trial\n# INJECTED")
  txt <- paste(readLines(f), collapse = "\n")
  expect_false(grepl("\n# INJECTED", txt, fixed = TRUE))
  expect_match(txt, "Interpretation \\(generated from this object\\)")
  expect_match(txt, "Processing parameters recorded")
  expect_match(txt, "leaf_health|segment")
  expect_match(txt, "\\| object_class \\|")
  expect_match(txt, "!\\[")
  expect_match(txt, "Alt text:")
  fig <- sub("\\.md$", "_figure.png", f)
  expect_true(file.exists(fig))
  expect_gt(file.info(fig)$size, 1000)
  # no overwrite without flag; overwrite works
  expect_error(pheno_report(o$pipeline, f), "overwrite")
  expect_no_error(pheno_report(o$disease, f, overwrite = TRUE))
  txt2 <- paste(readLines(f), collapse = "\n")
  expect_match(txt2, "Severity")
  # unsupported object and bad path are package errors
  expect_error(pheno_report(data.frame(x = 1), tempfile(fileext = ".md")),
               "does not support")
  expect_error(pheno_report(o$mask, file.path(tempdir(), "no_such_dir_xyz",
                                              "r.md")),
               "does not exist")
})

test_that("print methods exist and never leak secrets", {
  objs <- list(
    pheno_access_policy("restricted"),
    structure(list(image = array(0, c(2, 2, 3)), target = NULL,
                   log = data.frame(operation = "flip_h", applied = TRUE),
                   seed = 1, phenotype_preserving = TRUE),
              class = "pheno_augmentation"),
    structure(list(url = "https://user:SECRETTOKEN@example.org/brapi?token=SECRETTOKEN",
                   method = "GET", version = "2", authenticated = TRUE),
              class = "pheno_brapi_request"),
    structure(list(root = tempdir(), index = "index.csv"),
              class = "pheno_catalog"),
    pheno_events(data.frame(id = "A", day = 1, event = "flowering"),
                 "id", "day"),
    structure(list(scores = tibble::tibble(id = "A", PC1 = 1),
                   loadings = matrix(1), explained = 0.8, grid = 1:3),
              class = "pheno_fpca"),
    structure(list(error = "did not converge"),
              class = "pheno_growth_failure"),
    pheno_python_model(function(z) z, "classification", c("a", "b"),
                       metadata = list(api_key = "SECRETTOKEN")),
    pheno_calibrate_scale(100, 50, "mm"),
    pheno_schema(c(id = "character", value = "numeric")),
    structure(list(label = "s1", experiment_id = "e1", study = "trial",
                   schema_version = "1", n_files = 2L, created = "now"),
              class = "pheno_snapshot"),
    pheno_storage("memory"),
    structure(list(results = list(), features = tibble::tibble(x = 1),
                   scales = c(1L, 2L), methods = "glcm"),
              class = "pheno_texture_multiscale"),
    pheno_variable("v1", "leaf_area", "imaging", "ratio", "cm2"))
  for (ob in objs) {
    out <- paste(capture.output(print(ob)), collapse = "\n")
    expect_true(nzchar(out))
    expect_false(grepl("SECRETTOKEN", out, fixed = TRUE))
    expect_match(out, class(ob)[1], fixed = TRUE)
  }
})

# ---- blind-verification contestations (1.0.0.9005) -------------------------
fase2_flat <- function(z) gsub("\\s+", " ", z)
fase2_mk_mask <- function(m) { class(m) <- c("pheno_mask", "matrix"); m }

test_that("contestation 1: pheno_report works for pheno_mask, no orphan PNG", {
  o <- fase2_objs()
  f <- tempfile(fileext = ".md")
  expect_no_error(pheno_report(o$mask, f))
  txt <- paste(readLines(f), collapse = "\n")
  expect_match(txt, "pheno_mask")
  expect_match(txt, "threshold")          # settings read from attributes
  expect_match(txt, "!\\[")
  fig <- sub("\\.md$", "_figure.png", f)
  expect_true(file.exists(fig)); expect_gt(file.info(fig)$size, 1000)
  # failure after validation (figure path blocked by a directory) must not
  # leave an orphan figure or a partial Markdown behind
  d <- tempfile(); dir.create(d)
  f2 <- file.path(d, "r.md"); dir.create(file.path(d, "r_figure.png"))
  expect_error(pheno_report(o$mask, f2, overwrite = TRUE),
               "could not write figure")
  expect_false(file.exists(f2))
  expect_setequal(list.files(d), "r_figure.png")  # no temporaries left
  # invalid title is refused before anything is written
  f3 <- file.path(d, "r3.md")
  expect_error(pheno_report(o$mask, f3, title = NA_character_), "title")
  expect_false(file.exists(f3))
  expect_false(file.exists(file.path(d, "r3_figure.png")))
})

test_that("contestation 2: sparse overlay foreground/NA are drawn, no warning", {
  img <- array(1, c(20, 100, 3))
  mm <- matrix(FALSE, 20, 100); mm[10, 50:51] <- TRUE   # 2 px in 20x100
  p <- autoplot(fase2_mk_mask(mm), image = img)
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true(any(grepl("Tile", geoms)))
  expect_no_warning(ggplot2::ggplot_build(p))
  expect_no_message(ggplot2::ggplot_build(p))
  tile_data <- do.call(rbind, lapply(p$layers, function(l)
    if (is.data.frame(l$data) && "value" %in% names(l$data)) l$data))
  tile_data <- tile_data[tile_data$col > 0.5, ]  # drop legend dummy tiles
  fg <- tile_data[tile_data$value == "foreground", ]
  expect_equal(nrow(fg), 2)
  expect_setequal(fg$col, c(50, 51)); expect_true(all(fg$row == 10))
  png_f <- tempfile(fileext = ".png")
  # explicit base device: the default (ragg) may be broken on some
  # machines, and this test is about the drawn pixels, not the device
  expect_no_warning(ggplot2::ggsave(png_f, p, width = 10, height = 3,
                                    dpi = 100, device = grDevices::png))
  expect_gt(file.info(png_f)$size, 1000)
  # diagonal corners (previously removed by geom_raster) and an NA block
  mm2 <- matrix(FALSE, 20, 100); mm2[2, 2] <- TRUE; mm2[19, 99] <- TRUE
  mm2[5:8, 10:13] <- NA
  p2 <- autoplot(fase2_mk_mask(mm2), image = img)
  expect_no_warning(ggplot2::ggplot_build(p2))
  expect_no_message(ggplot2::ggplot_build(p2))
  td2 <- do.call(rbind, lapply(p2$layers, function(l)
    if (is.data.frame(l$data) && "value" %in% names(l$data)) l$data))
  td2 <- td2[td2$col > 0.5, ]
  expect_equal(sum(td2$value == "foreground"), 2)
  expect_equal(sum(td2$value == "missing (NA)"), 16)
  expect_match(fase2_flat(p2$labels$caption), "Missing \\(NA\\): 16")
})

test_that("contestation 3: NA counted/declared in texture 7/7, tiles, pipeline", {
  o <- fase2_objs()
  for (mth in c("first_order", "lbp", "hog", "laws", "glrlm", "glcm",
                "gabor")) {
    tx <- o$texture; z <- tx$results[[mth]]
    if (is.data.frame(z)) {
      num <- names(z)[vapply(z, is.numeric, logical(1))]
      z[[num[length(num)]]][1] <- NA; tx$results[[mth]] <- z
    } else {
      z$histogram$probability[1] <- NA; tx$results[[mth]] <- z
    }
    p <- autoplot(tx, method = mth)
    expect_no_warning(ggplot2::ggplot_build(p))
    expect_match(fase2_flat(p$labels$caption),
                 "Missing \\(NA\\): 1 .*discarded", info = mth)
  }
  t_na <- o$tiles; t_na$index$valid_width[1] <- NA
  p <- autoplot(t_na)
  expect_no_warning(ggplot2::ggplot_build(p))
  expect_match(fase2_flat(p$labels$caption), "Missing \\(NA\\): 1")
  pl <- o$pipeline; pl$results$cover_fraction <- NA_real_
  pl$results$mask <- fase2_mk_mask(matrix(NA, 10, 10))
  p <- autoplot(pl)
  expect_no_warning(ggplot2::ggplot_build(p))
  expect_match(fase2_flat(p$labels$caption),
               "Missing \\(NA\\): 2 component value\\(s\\) discarded")
})

test_that("contestation 4: report title is sanitized to literal text", {
  o <- fase2_objs()
  f <- tempfile(fileext = ".md")
  pheno_report(o$mask, f,
               title = "# A <script>alert(1)</script> & B | *x* `c` [l](u) ![i](v) _u_ ~s~ {h}")
  first <- readLines(f, n = 1)
  expect_false(grepl("<script>", first, fixed = TRUE))
  expect_match(first, "&lt;script&gt;", fixed = TRUE)
  expect_match(first, "&amp;", fixed = TRUE)
  for (esc in c("\\#", "\\|", "\\*", "\\`", "\\[", "\\]", "\\(", "\\)",
                "\\_", "\\~", "\\{", "\\}"))
    expect_match(first, esc, fixed = TRUE)
})

test_that("contestation 5: background vs missing swatches are distinguishable", {
  o <- fase2_objs()
  for (p in list(autoplot(o$mask, image = o$img), autoplot(o$instances),
                 autoplot(o$disease))) {
    cap <- fase2_flat(p$labels$caption)
    expect_match(cap, "background' is light grey")
    expect_match(cap, "missing \\(NA\\)' is dark purple with a black outline")
    sc <- p$scales$get_scales("fill")
    ov <- sc$guide$params$override.aes
    expect_true("black" %in% ov$colour)     # missing swatch outline
    expect_true("#666666" %in% ov$colour)   # background swatch outline
    expect_true("#D9D9D9" %in% ov$fill)     # background swatch fill
    expect_true("#762A83" %in% ov$fill)     # missing swatch fill
  }
  # actual fills differ, and missing cells carry a black outline layer
  mm <- matrix(c(FALSE, TRUE, NA, FALSE), 2, 2)
  p <- autoplot(fase2_mk_mask(mm))
  built <- ggplot2::ggplot_build(p)
  fills <- unique(built$data[[1]]$fill)
  expect_true("#D9D9D9" %in% fills)         # background
  expect_true("#762A83" %in% fills)         # missing (NA)
  outline <- Filter(function(l) is.data.frame(l$data) &&
                      identical(l$aes_params$colour, "black"), p$layers)
  expect_gte(length(outline), 1)
})

test_that("contestation 6: all-NA mask undefined; invalid probability flagged", {
  mm <- fase2_mk_mask(matrix(NA, 5, 5))
  p <- autoplot(mm)
  expect_no_warning(ggplot2::ggplot_build(p))
  expect_match(fase2_flat(p$labels$caption), "fraction is undefined")
  expect_false(grepl("NaN", p$labels$caption, fixed = TRUE))
  expect_false(grepl("NaN", ggplot2::get_alt_text(p), fixed = TRUE))
  expect_true(is.na(glance(mm)$foreground_percent))
  expect_false(grepl("NaN", summary(mm)$reading, fixed = TRUE))
  pr <- pheno_prediction(matrix(TRUE, 5, 5),
                         probability = matrix(c(1.5, -0.2, rep(.5, 23)), 5, 5))
  p <- autoplot(pr)
  expect_match(p$labels$title, "INVALID")
  expect_match(fase2_flat(p$labels$caption),
               "INVALID probability: 2 of 25 .*outside \\[0, 1\\]")
  expect_equal(p$scales$get_scales("fill")$limits, c(-0.2, 1.5))
  ok <- pheno_prediction(matrix(TRUE, 5, 5),
                         probability = matrix(0.5, 5, 5))
  expect_false(grepl("INVALID", autoplot(ok)$labels$title, fixed = TRUE))
  pr_na <- pheno_prediction(matrix(TRUE, 5, 5),
                            probability = matrix(NA_real_, 5, 5))
  expect_no_warning(p_na <- autoplot(pr_na))
  expect_match(fase2_flat(p_na$labels$caption), "no finite pixels")
})

test_that("contestation 7: empty detection/instances are honest figures", {
  empty_det <- data.frame(class = character(), confidence = numeric(),
                          xmin = numeric(), ymin = numeric(),
                          xmax = numeric(), ymax = numeric())
  for (ob in list(pheno_detection(empty_det, image_size = c(100, 80)),
                  pheno_detection(empty_det),
                  pheno_instances(list(), image_size = c(20, 30)),
                  pheno_instances(list()))) {
    expect_no_message(p <- autoplot(ob))
    expect_no_warning(ggplot2::ggplot_build(p))
    expect_s3_class(p, "ggplot")
    expect_match(fase2_flat(p$labels$caption), "No (detections|instances) stored")
    expect_true(nzchar(ggplot2::get_alt_text(p)))
  }
  expect_match(fase2_flat(autoplot(pheno_detection(empty_det))$labels$caption),
               "defaulted")
  expect_match(fase2_flat(autoplot(pheno_instances(list()))$labels$caption),
               "defaulted")
})

test_that("contestation 8: tiles claim padding only when real; legible labels", {
  exact <- pheno_tile(array(0, c(96, 128, 3)), tile_size = c(48L, 64L),
                      overlap = 0L)   # padded=TRUE but exact fit
  cap <- fase2_flat(autoplot(exact)$labels$caption)
  expect_match(cap, "No padding: every tile is fully valid")
  expect_false(grepl("padded = TRUE", cap, fixed = TRUE))
  built <- ggplot2::ggplot_build(autoplot(exact))
  labels <- built$data[[2]]$label
  expect_true(all(grepl("^T[0-9]+$", labels)))
  small <- pheno_tile(array(0, c(30, 40, 3)), tile_size = c(48L, 64L),
                      overlap = 0L, pad = TRUE)
  expect_match(fase2_flat(autoplot(small)$labels$caption),
               "1 of 1 tile\\(s\\) include padded pixels")
  small_np <- pheno_tile(array(0, c(30, 40, 3)), tile_size = c(48L, 64L),
                         overlap = 0L, pad = FALSE)
  expect_match(fase2_flat(autoplot(small_np)$labels$caption),
               "smaller than tile_size \\(pad = FALSE")
})

test_that("contestation 9: growth with >8 series declares palette recycling", {
  d <- data.frame(day = rep(0:5, 10),
                  value = rep(1:6, 10) + rep(0:9, each = 6),
                  plant_id = rep(paste0("p", 1:10), each = 6))
  g <- pheno_growth(d, "day", "value", group = "plant_id")
  expect_match(fase2_flat(autoplot(g)$labels$caption),
               "Palette recycled: 10 series exceed the 8-colour palette")
  g2 <- pheno_growth(d[d$plant_id %in% c("p1", "p2"), ], "day", "value",
                     group = "plant_id")
  expect_false(grepl("Palette recycled",
                     autoplot(g2)$labels$caption, fixed = TRUE))
})

test_that("PC validation: report figure falls back to base PNG device", {
  o <- fase2_objs()
  p <- autoplot(o$mask)
  f <- tempfile(fileext = ".png")
  broken <- function(...) stop("simulated broken default device (ragg)")
  saved <- OmniPhenoR:::.pres_save_figure(p, f, device = broken)
  expect_true(saved$ok)
  expect_true(saved$fallback)
  expect_gt(file.info(f)$size, 1000)
  magic <- readBin(f, "raw", n = 4)
  expect_equal(as.integer(magic), c(137L, 80L, 78L, 71L))  # PNG signature
  # Default-device path must end with a valid PNG whether the default
  # device works (fallback = FALSE) or is broken, e.g. ragg on the PC
  # validation machine, and the fallback rescues it (fallback = TRUE):
  # either is a pass, a missing/invalid figure is not.
  f2 <- tempfile(fileext = ".png")
  saved2 <- OmniPhenoR:::.pres_save_figure(p, f2)
  expect_true(saved2$ok)
  expect_true(isTRUE(saved2$fallback) || identical(saved2$fallback, FALSE))
  expect_gt(file.info(f2)$size, 1000)
  expect_equal(as.integer(readBin(f2, "raw", n = 4)),
               c(137L, 80L, 78L, 71L))  # PNG signature
})

test_that("PC validation: torch guard tests runtime, skips gracefully", {
  ok <- OmniPhenoR:::.pheno_torch_runtime_ok()
  expect_type(ok, "logical"); expect_length(ok, 1); expect_false(is.na(ok))
  if (!ok) {
    # namespace may load without Lantern: the guard, not requireNamespace,
    # decides, and torch entry points fail with a declared package error
    expect_error(pheno_cnn(3, 2, base_channels = 4),
                 "torch|runtime")
    caps <- pheno_model_capabilities()
    expect_false(caps$available[caps$capability == "torch"])
  } else {
    expect_s3_class(pheno_cnn(3, 2, base_channels = 4), "nn_module")
  }
  # the example guard expression itself never errors and never installs
  expect_no_error(if (OmniPhenoR:::.pheno_torch_runtime_ok()) TRUE else FALSE)
  if (!ok) expect_equal(pheno_device("auto"), "cpu")
})

# ---- re-verification contestations (1.0.0.9006) ----------------------------

test_that("re-verification 1: .md blocked by directory leaves no orphan PNG", {
  o <- fase2_objs()
  d <- tempfile(); dir.create(d)
  dir.create(file.path(d, "q.md"))        # Markdown path blocked by a dir
  expect_error(pheno_report(o$mask, file.path(d, "q.md"), overwrite = TRUE),
               "could not write report")
  expect_false(file.exists(file.path(d, "q_figure.png")))
  expect_setequal(list.files(d), "q.md")  # no figure, no temporaries
  # and a normal overwrite still replaces both files
  f <- file.path(d, "ok.md")
  expect_no_error(pheno_report(o$mask, f))
  expect_no_error(pheno_report(o$mask, f, overwrite = TRUE))
  expect_true(file.exists(file.path(d, "ok_figure.png")))
})

test_that("re-verification 2: empty detection/instances captions fit 7x5 in", {
  empty_det <- data.frame(class = character(), confidence = numeric(),
                          xmin = numeric(), ymin = numeric(),
                          xmax = numeric(), ymax = numeric())
  for (ob in list(pheno_detection(empty_det), pheno_instances(list()))) {
    p <- autoplot(ob)
    # caption/title span the plot, not the narrow coord_equal() panel
    expect_equal(p$theme$plot.caption.position, "plot")
    expect_equal(p$theme$plot.title.position, "plot")
    lines <- strsplit(p$labels$caption, "\n", fixed = TRUE)[[1]]
    expect_true(all(nchar(lines) <= 88))
    expect_match(fase2_flat(p$labels$caption), "defaulted")
    # rendered caption grob is narrower than the 7 in figure
    grDevices::png(tempfile(fileext = ".png"), width = 7, height = 5,
                   units = "in", res = 150)
    g <- ggplot2::ggplotGrob(p)
    i <- which(g$layout$name == "caption")
    w <- grid::convertWidth(grid::grobWidth(g$grobs[[i]]), "in",
                            valueOnly = TRUE)
    grDevices::dev.off()
    expect_lt(w, 6.5)
    png_f <- tempfile(fileext = ".png")
    expect_no_warning(ggplot2::ggsave(png_f, p, width = 7, height = 5,
                                      dpi = 150, device = grDevices::png))
    expect_gt(file.info(png_f)$size, 1000)
  }
  # no other figure's caption exceeds the wrap width either
  o <- fase2_objs()
  for (nm in setdiff(names(o), "img")) {
    cap <- autoplot(o[[nm]])$labels$caption
    expect_true(all(nchar(strsplit(cap, "\n", fixed = TRUE)[[1]]) <= 88),
                info = nm)
  }
})

test_that("re-verification 3: tile id NA and pipeline internal NA declared", {
  o <- fase2_objs()
  t_na <- o$tiles; t_na$index$tile[1] <- NA
  p <- autoplot(t_na)
  expect_no_warning(b <- ggplot2::ggplot_build(p))
  labels <- b$data[[2]]$label
  expect_false(any(grepl("TNA", labels, fixed = TRUE)))
  expect_true(any(grepl("^id NA", labels)))
  cap <- fase2_flat(p$labels$caption)
  expect_match(cap, "Missing \\(NA\\) tile id: 1 tile\\(s\\) have no recorded id")
  expect_match(cap, "labels read 'id NA' \\(not 'TNA'\\)")
  expect_false(grepl("Missing (NA): 0", cap, fixed = TRUE))
  # two missing ids are counted as two
  t_na2 <- o$tiles; t_na2$index$tile[1:2] <- NA
  expect_match(fase2_flat(autoplot(t_na2)$labels$caption),
               "Missing \\(NA\\) tile id: 2")
  # pipeline: NA pixels inside results$mask are counted/declared
  pl <- o$pipeline
  mm <- as.matrix(pl$results$mask); mm[1:3, 1:4] <- NA
  pl$results$mask <- fase2_mk_mask(mm)
  p <- autoplot(pl)
  expect_no_warning(ggplot2::ggplot_build(p))
  cap <- fase2_flat(p$labels$caption)
  expect_match(cap, "Missing \\(NA\\) inside component\\(s\\): 12 .*\\(mask: 12\\)")
  expect_match(cap, "Scope: mask/prediction pixels")
  expect_false(grepl("Missing (NA): 0 in the plotted data", cap,
                     fixed = TRUE))
  inv <- tidy(pl)
  expect_equal(inv$n_na_internal[inv$component == "mask"], 12L)
  expect_equal(glance(pl)$n_na_internal, 12L)
  expect_gte(glance(pl)$n_na, 12L)
  # clean pipeline declares the scope with a zero count
  cap0 <- fase2_flat(autoplot(o$pipeline)$labels$caption)
  expect_match(cap0, "Missing \\(NA\\) inside components: 0 \\(scope:")
  expect_match(cap0, "Missing \\(NA\\) component values: 0")
})
