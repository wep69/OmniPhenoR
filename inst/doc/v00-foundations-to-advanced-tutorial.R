knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 5,
  out.width = "100%"
)
library(OmniPhenoR)

pheno_capabilities()
pheno_blocks()
pheno_blocks("RGB|texture")

img <- pheno_data("leaf_rgb")
gray <- pheno_data("leaf_gray")
truth_leaf <- pheno_data("leaf_mask")
truth_lesion <- pheno_data("lesion_mask")
canopy <- pheno_data("canopy_rgb")

c(
  image_height = dim(img)[1],
  image_width = dim(img)[2],
  leaf_fraction = mean(truth_leaf),
  lesion_fraction_of_leaf = sum(truth_lesion) / sum(truth_leaf)
)

design <- data.frame(
  plot_id = sprintf("P%02d", 1:6),
  treatment = rep(c("control", "stress"), each = 3),
  block = rep(1:3, times = 2)
)

project <- pheno_project(
  study = "soybean_water_stress_2026",
  metadata = list(
    sensor = "RGB",
    acquisition = "controlled bench",
    operator = "teaching example"
  ),
  design = design
)

project

# The built-in teaching image is already an in-memory RGB array.
str(img)
range(img)

scale_mm <- pheno_calibrate_scale(
  pixel_distance = 200,
  known_distance = 50,
  unit = "mm"
)

scale_mm

scale_mm$units_per_pixel
scale_mm$pixels_per_unit

shape_scaled <- pheno_morphology(truth_leaf, scale = scale_mm)
shape_scaled[, c("area_px", "perimeter_px", "area", "perimeter")]

calibrated <- pheno_calibrate_rgb(
  img,
  observed = c(R = 0.80, G = 0.76, B = 0.74),
  target = c(R = 0.90, G = 0.90, B = 0.90),
  clip = c(0, 1)
)

dim(calibrated)

cat_rgb <- pheno_rgb_catalog()
cat_rgb

as.data.frame(table(cat_rgb$family))

pix <- data.frame(R = 0.20, G = 0.60, B = 0.10)
pheno_rgb_indices(
  pix,
  c("NGRDI", "GRVI", "NGRDI3")
)

coords <- pheno_rgb_indices(
  img,
  c("r", "g", "b")
)

summary(as.vector(coords[, , "r"] + coords[, , "g"] + coords[, , "b"]))

green_stack <- pheno_rgb_indices(
  img,
  c("ExG", "NGRDI", "GLI", "VARI", "RGBVI", "MGRVI", "TGI")
)

dim(green_stack)

pheno_rgb_summary(
  img,
  indices = c("ExG", "NGRDI", "GLI", "VARI", "RGBVI", "MGRVI", "TGI"),
  mask = truth_leaf
)

pheno_rgb_indices(
  data.frame(R = c(40, 80), G = c(120, 95), B = c(30, 60)),
  c("GRD", "RGD", "GBD", "RBD"),
  scale = "byte"
)

pheno_rgb_indices(
  data.frame(R = c(40, 80), G = c(120, 95), B = c(30, 60)),
  c("GRRI", "GBRI", "RGRI", "BRRI"),
  scale = "byte"
)

a <- pheno_rgb_indices(
  data.frame(R = 0.20, G = 0.60, B = 0.10),
  c("CIVE", "TGI", "MxEG"),
  scale = "unit"
)

b <- pheno_rgb_indices(
  data.frame(R = 51, G = 153, B = 25.5),
  c("CIVE", "TGI", "MxEG"),
  scale = "byte"
)

rbind(unit_input = a, byte_input = b)

leaf_mask <- pheno_segment(
  img,
  index = "ExG",
  threshold = "otsu",
  direction = "above",
  min_size = 50
)

leaf_mask

intersection <- sum(leaf_mask & truth_leaf)
union <- sum(leaf_mask | truth_leaf)

iou <- intersection / union
dice <- 2 * intersection / (sum(leaf_mask) + sum(truth_leaf))

c(IoU = iou, Dice = dice)

m_otsu <- pheno_segment(img, "ExG", "otsu", min_size = 50)

thr0 <- attr(m_otsu, "threshold")
m_low <- pheno_segment(img, "ExG", thr0 - 0.05, min_size = 50)
m_high <- pheno_segment(img, "ExG", thr0 + 0.05, min_size = 50)

c(
  low = mean(m_low),
  otsu = mean(m_otsu),
  high = mean(m_high)
)

canopy_mask <- pheno_segment(
  canopy,
  index = "ExG",
  threshold = "otsu",
  min_size = 20
)

canopy_shapes <- pheno_morphology(canopy_mask)
head(canopy_shapes)

leaf_traits <- pheno_morphology(leaf_mask)
leaf_traits

square <- matrix(FALSE, 20, 20)
square[6:15, 6:15] <- TRUE
pheno_morphology(square, connectivity = 4)[, c("area_px", "perimeter_px")]

disease_truth <- pheno_disease(
  leaf_mask = truth_leaf,
  lesion_mask = truth_lesion
)

disease_truth$summary

disease_est <- pheno_disease(
  x = img,
  leaf_mask = leaf_mask,
  lesion_index = "ExR",
  lesion_threshold = 0.15,
  lesion_direction = "above"
)

disease_est$summary

leaf100 <- matrix(TRUE, 10, 10)
lesion20 <- matrix(FALSE, 10, 10)
lesion20[1:2, ] <- TRUE

pheno_disease(
  leaf_mask = leaf100,
  lesion_mask = lesion20
)$summary

first_all <- pheno_first_order(gray)
first_leaf <- pheno_first_order(gray, mask = truth_leaf, bins = 32)

first_all
first_leaf

set.seed(260823)
shuffled <- matrix(sample(as.vector(gray)), nrow(gray), ncol(gray))

rbind(
  original = pheno_first_order(gray)[, c("mean", "sd", "entropy")],
  shuffled = pheno_first_order(shuffled)[, c("mean", "sd", "entropy")]
)

glcm_leaf <- pheno_glcm(
  gray,
  levels = 16,
  distances = c(1, 2),
  angles = c(0, 45, 90, 135),
  mask = truth_leaf
)

glcm_leaf

g8 <- pheno_glcm(gray, levels = 8, distances = 1, angles = 0, mask = truth_leaf)
g32 <- pheno_glcm(gray, levels = 32, distances = 1, angles = 0, mask = truth_leaf)

rbind(levels8 = g8, levels32 = g32)

constant <- matrix(0, 16, 16)
checker <- outer(1:16, 1:16, function(i, j) (i + j) %% 2)

rbind(
  constant = pheno_glcm(constant, levels = 2, angles = 0),
  checker = pheno_glcm(checker, levels = 2, angles = 0)
)

runs <- pheno_glrlm(
  gray,
  levels = 16,
  angles = c(0, 45, 90, 135),
  mask = truth_leaf
)

runs

lbp_leaf <- pheno_lbp(
  gray,
  rotation_invariant = FALSE,
  mask = truth_leaf
)

lbp_leaf$summary
head(lbp_leaf$histogram)

pheno_lbp(
  gray,
  rotation_invariant = TRUE,
  mask = truth_leaf
)$summary

hog_leaf <- pheno_hog(
  gray,
  bins = 9,
  signed = FALSE,
  mask = truth_leaf
)

hog_leaf$summary
hog_leaf$histogram

small_gray <- gray[25:70, 35:95]
small_mask <- truth_leaf[25:70, 35:95]

gabor <- pheno_gabor(
  small_gray,
  wavelengths = c(4, 8),
  angles = c(0, 45, 90, 135),
  mask = small_mask
)

gabor

dwt <- pheno_dwt(gray, levels = 3)
dwt$summary

laws <- pheno_laws(
  small_gray,
  mask = small_mask
)

laws

pheno_fft_texture(gray)

texture <- pheno_texture(
  small_gray,
  methods = c(
    "first_order",
    "glcm",
    "glrlm",
    "lbp",
    "hog",
    "gabor",
    "dwt",
    "laws",
    "fft"
  ),
  mask = small_mask,
  levels = 16,
  distances = c(1, 2),
  angles = c(0, 90),
  wavelengths = c(4, 8),
  dwt_levels = 2
)

texture
names(texture$results)

pheno_workflow("leaf_area")
pheno_workflow("leaf_health")
pheno_workflow("leaf_texture")

area_pipe <- pheno_pipeline(
  img,
  workflow = "leaf_area"
)

area_pipe
area_pipe$results$morphology

health_pipe <- pheno_pipeline(
  img,
  workflow = "leaf_health"
)

names(health_pipe$results)
health_pipe$results$rgb
health_pipe$results$disease$summary

custom_pipe <- pheno_pipeline(
  img,
  workflow = "leaf_health",
  overrides = list(
    segment = list(index = "GLI", min_size = 100),
    rgb = list(indices = c("ExG", "GLI", "VARI", "TGI")),
    texture = list(methods = c("first_order", "glcm"), levels = 16)
  )
)

custom_pipe$settings

qc_rgb <- pheno_qc(img)
qc_gray <- pheno_qc(gray)

qc_rgb
qc_gray

validation <- pheno_validate("all")
validation

base <- attr(pheno_segment(img, "ExG"), "threshold")
thresholds <- base + seq(-0.08, 0.08, length.out = 9)

sens <- data.frame(
  threshold = thresholds,
  foreground_fraction = vapply(
    thresholds,
    function(th) mean(pheno_segment(img, "ExG", threshold = th, min_size = 50)),
    numeric(1)
  )
)

sens

traits <- data.frame(
  plant_id = c("PL01", "PL02", "PL03"),
  leaf_area = c(22.4, 19.8, 27.1),
  severity = c(4.1, 11.7, 2.5)
)

traits

pts <- sf::st_as_sf(
  data.frame(
    plant_id = c("PL01", "PL02", "PL03"),
    x = c(0, 1, 2),
    y = c(0, 1, 0)
  ),
  coords = c("x", "y"),
  crs = 31985
)

linked <- pheno_spatialize(
  traits,
  pts,
  id = "plant_id"
)

linked

r <- terra::rast(nrows = 10, ncols = 10)
terra::values(r) <- seq_len(terra::ncell(r))
names(r) <- "trait_surface"

poly <- terra::as.polygons(terra::ext(r))
pheno_spatial_extract(r, poly, fun = mean)

audit <- pheno_audit(health_pipe)
audit$R
audit$package
audit$settings

f <- tempfile(fileext = ".txt")
writeLines("OmniPhenoR teaching input", f)
pheno_audit(files = f)$files

pheno_plot(img, "image")
pheno_plot(leaf_mask, "mask")
pheno_plot(img, "index", index = "ExG")

tex_plot_obj <- pheno_texture(
  small_gray,
  methods = c("glcm", "gabor"),
  mask = small_mask,
  levels = 16,
  distances = c(1, 2),
  angles = c(0, 90),
  wavelengths = c(4, 8)
)

pheno_plot(tex_plot_obj, "texture", texture_method = "gabor")

pheno_report(
  health_pipe,
  file = "leaf_health_report.md",
  title = "Soybean leaf-health phenotyping"
)

pheno_engines()
pheno_engines("plant_image|orthomosaic|gabor|wavelet")

pheno_rgb_indices(
  data.frame(R = 51, G = 153, B = 25),
  c("ExG", "CIVE", "TGI"),
  scale = "byte"
)

pheno_blocks()

library(OmniPhenoR)

# 1. Inspect available capabilities.
pheno_capabilities()

# 2. Create a study object and load a teaching image.
project <- pheno_project(
  "leaf_health_demo",
  metadata = list(sensor = "RGB")
)
img <- pheno_data("leaf_rgb")

# 3. Screen acquisition quality.
pheno_qc(img)

# 4. Inspect exact RGB formulas before using them.
pheno_rgb_catalog("vegetation")

# 5. Compute visible traits.
rgb <- pheno_rgb_summary(
  img,
  c("ExG", "NGRDI", "GLI", "VARI", "TGI")
)
print(rgb)

# 6. Segment the leaf and inspect the mask.
mask <- pheno_segment(
  img,
  index = "ExG",
  threshold = "otsu",
  min_size = 50
)
pheno_plot(mask, "mask")

# 7. Measure morphology.
shape <- pheno_morphology(mask)
print(shape)

# 8. Extract complementary texture traits.
texture <- pheno_texture(
  img,
  methods = c("first_order", "glcm", "lbp", "gabor", "dwt"),
  mask = mask,
  levels = 16,
  distances = c(1, 2),
  angles = c(0, 90),
  wavelengths = c(4, 8)
)
print(texture)

# 9. Validate frozen numerical truths.
pheno_validate("all")

# 10. Freeze provenance.
audit <- pheno_audit(texture)
print(audit$settings)

# 11. Generate a report skeleton.
pheno_report(
  pheno_pipeline(img, "leaf_health"),
  "leaf_health_report.md",
  "Leaf health phenotyping"
)

subset(
  pheno_rgb_catalog(),
  scaling %in% c("byte", "mixed")
)[, c("index", "formula", "scaling")]

pheno_python_status()
pheno_backend_registry("detection|segmentation")

mock_detector <- function(img) {
  data.frame(
    class = c("leaf", "leaf"),
    confidence = c(.95, .86),
    xmin = c(8, 60), ymin = c(10, 15),
    xmax = c(50, 112), ymax = c(85, 92)
  )
}

det <- pheno_detect(
  pheno_data("leaf_rgb"),
  model = mock_detector,
  image_id = "teaching_plant"
)
det

m1 <- matrix(FALSE, 40, 40); m1[4:20, 5:22] <- TRUE
m2 <- matrix(FALSE, 40, 40); m2[18:36, 22:37] <- TRUE
instances <- pheno_instances(
  list(m1, m2),
  classes = c("leaf", "leaf"),
  confidence = c(.96, .90)
)
pheno_morphology(instances)

yolo_lines <- pheno_to_yolo(
  det,
  image_width = 128,
  image_height = 128,
  class_map = "leaf"
)
yolo_lines

identity <- pheno_identity(
  image_id = "teaching_plant",
  study_id = "demo",
  plot_id = "P01",
  plant_id = "P01_01"
)
linked <- pheno_link_objects(det, identity)
linked

truth <- pheno_data("leaf_mask")
pheno_cross_engine_validate(
  truth,
  reference = truth,
  native = pheno_segment(pheno_data("leaf_rgb"), "ExG"),
  type = "segmentation"
)

pheno_vignettes("Python|YOLO|PlantCV")

growth <- pheno_data("growth_series")
head(growth)

series <- pheno_series(
  growth,
  id = "plant_id",
  time = "day",
  trait = "trait",
  value = "value",
  group = c("treatment", "block", "environment")
)
series

pheno_series_validate(series)
qc_series <- pheno_series_qc(series)
table(qc_series$quality_flag)

series_event <- pheno_set_time_origin(
  series,
  origin = 7,
  new_time = "days_after_treatment"
)
head(series_event[c("plant_id", "day", "days_after_treatment", "trait", "value")])

weather <- pheno_data("weather_series")
thermal <- pheno_thermal_time(
  weather,
  tmin = "tmin",
  tmax = "tmax",
  base = 10,
  by = "environment"
)
head(thermal[c("environment", "day", "tmin", "tmax", "gdd", "thermal_time")])

thermal_clamped <- pheno_thermal_time(
  weather,
  "tmin", "tmax",
  base = 10,
  upper = 30,
  method = "minmax_clamp",
  by = "environment"
)
aggregate(thermal_time ~ environment, thermal_clamped, max)

leaf_area <- series[series$trait == "leaf_area", ]
aligned <- pheno_time_align(
  pheno_series(leaf_area, "plant_id", "day", "trait", "value",
               group = c("treatment", "block", "environment")),
  grid = seq(0, 28, by = 4),
  method = "linear"
)
head(aligned)

leaf <- subset(growth, trait == "leaf_area")
pheno_plot_series(
  leaf,
  time = "day",
  value = "value",
  subject = "plant_id",
  group = "treatment"
)

one_plant <- subset(leaf, plant_id == unique(plant_id)[1])
sm_loess <- pheno_smooth(one_plant, "day", "value", method = "loess")
sm_spline <- pheno_smooth(one_plant, "day", "value", method = "spline")
head(sm_loess)

g_lin <- pheno_growth(
  one_plant,
  time = "day",
  value = "value",
  model = "linear"
)

g_spline <- pheno_growth(
  one_plant,
  time = "day",
  value = "value",
  model = "spline"
)

g_lin
g_spline

pheno_growth_traits(g_spline)

pheno_agr(one_plant, "day", "value")
pheno_rgr(one_plant, "day", "value")

pheno_auc(one_plant, "day", "value")
pheno_auc(one_plant, "day", "value", standardized = TRUE)
pheno_auc(one_plant, "day", "value", from = 7, to = 21)

disease <- pheno_data("disease_series")
dprog <- pheno_disease_progress(
  disease,
  time = "day",
  severity = "severity",
  group = c("genotype", "plant_id"),
  onset_threshold = 10
)
head(dprog)

green <- subset(growth, plant_id == unique(plant_id)[1] & trait == "green_fraction")
pheno_senescence(green, "day", "value")

pheno_phenology(one_plant, "day", "value", levels = c(.2, .5, .8))

y <- c(1, 1.1, 1.2, 1.3, 3.0, 3.1, 3.2, 3.3)
pheno_changepoints(y, 1:8, method = "mean")

pheno_derivative(one_plant, "day", "value", order = 1, smooth = "spline")
pheno_derivative(one_plant, "day", "value", order = 2, smooth = "spline")

rep_fit <- pheno_repeated(
  leaf,
  response = "value",
  time = "day",
  treatment = "treatment",
  subject = "plant_id",
  block = "block",
  engine = "lm"
)
rep_fit
pheno_model_diagnostics(rep_fit)$summary

pheno_correlation_structures()

rep_reduced <- pheno_repeated(
  leaf,
  "value", "day",
  subject = "plant_id",
  engine = "lm"
)
pheno_repeated_compare(rep_fit, rep_reduced)

cts <- pheno_time_contrasts(
  leaf,
  response = "value",
  time = "day",
  treatment = "treatment",
  at = c(14, 28)
)
cts$means
cts$contrasts

fun <- pheno_functional(
  leaf,
  id = "plant_id",
  time = "day",
  value = "value",
  grid = seq(0, 28, by = 2)
)
fun

fp <- pheno_fpca(fun, ncomp = 3)
head(fp$scores)
fp$explained

cl <- pheno_trajectory_cluster(fp, centers = 3, seed = 123)
head(cl$clusters)

leaf_env <- pheno_weather_join(
  leaf,
  weather,
  pheno_time = "day",
  weather_time = "day",
  by = "environment",
  method = "exact"
)
head(leaf_env[c("plant_id", "environment", "day", "value", "tmean", "vpd")])

win7 <- pheno_environment_window(
  weather,
  time = "day",
  variables = c("tmean", "rain", "vpd"),
  window = 7,
  by = "environment"
)
head(win7)

# Same-time and lagged association between two repeatedly measured phenotypes
pheno_time_cor(
  growth, "plant_id", "day", "trait", "value",
  "leaf_area", "green_fraction", lag = 0
)
pheno_time_cor(
  growth, "plant_id", "day", "trait", "value",
  "leaf_area", "green_fraction", lag = 7
)

events <- pheno_event(
  c("stress_start", "rewatering"),
  c(14, 24),
  type = c("stress", "recovery")
)
events

drought <- pheno_data("drought_recovery")
response <- pheno_stress_response(
  subset(drought, treatment == "stress"),
  time = "day",
  value = "canopy_cover",
  stress_start = 14,
  recovery_start = 24,
  group = "plant_id"
)
head(response)

stat_fun <- function(z) {
  daily <- aggregate(value ~ day, z, mean)
  c(auc = pheno_auc(daily, "day", "value"), maximum = max(daily$value))
}

boot <- pheno_time_bootstrap(
  leaf,
  subject = "plant_id",
  statistic = stat_fun,
  R = 20,
  seed = 123
)
boot$estimate
boot$interval

samp <- pheno_sampling_sensitivity(
  one_plant,
  time = "day",
  value = "value",
  every = c(1, 2),
  metric = "auc"
)
samp

dynamic <- pheno_tidy(
  growth,
  subject = "plant_id",
  time = "day",
  trait = "trait",
  value = "value"
)
head(dynamic)

# 1. preserve identity
s <- pheno_series(
  pheno_data("growth_series"),
  "plant_id", "day", "trait", "value",
  group = c("treatment", "block", "environment")
)

# 2. validate before processing
stopifnot(all(pheno_series_validate(s)$pass))

# 3. inspect individual trajectories
leaf <- subset(s, trait == "leaf_area")

# 4. derive subject-level dynamic traits
traits <- pheno_tidy(leaf, "plant_id", "day", "trait", "value")

# 5. model repeated observations with subject identity retained
fit <- pheno_repeated(
  leaf, "value", "day", "treatment", "plant_id",
  block = "block", engine = "lm"
)

# 6. report assumptions and diagnostics
pheno_model_diagnostics(fit)$summary

