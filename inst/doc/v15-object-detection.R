d <- pheno_detection(
  data.frame(
    class = c("flower", "flower", "fruit"),
    confidence = c(.97, .91, .88),
    xmin = c(20, 130, 250),
    ymin = c(40, 55, 100),
    xmax = c(75, 185, 330),
    ymax = c(105, 125, 190)
  ),
  image_size = c(240, 400),
  image_id = "plot07_plant03"
)
d

mock_detector <- function(img) {
  data.frame(
    class = c("leaf", "leaf"),
    confidence = c(.95, .84),
    xmin = c(10, 65),
    ymin = c(15, 20),
    xmax = c(55, 115),
    ymax = c(80, 90)
  )
}

pred <- pheno_detect(
  pheno_data("leaf_rgb"),
  model = mock_detector,
  confidence = .80,
  image_id = "plant01"
)
pred

normalized <- pheno_coordinates(
  d,
  width = 400,
  height = 240,
  to = "normalized_xy"
)
head(normalized$data)

pheno_coordinates(
  normalized,
  width = 400,
  height = 240,
  to = "pixel_xy"
)$data

a <- pheno_detection(data.frame(
  class="fruit", confidence=.95,
  xmin=20, ymin=20, xmax=80, ymax=90
))
b <- pheno_detection(data.frame(
  class="fruit", confidence=.80,
  xmin=23, ymin=22, xmax=82, ymax=91
))
pheno_merge_detections(a, b, iou_threshold=.5)

truth <- pheno_detection(data.frame(
  class=c("flower","flower"), confidence=1,
  xmin=c(10,80), ymin=c(10,20),
  xmax=c(40,115), ymax=c(45,60)
))

estimate <- pheno_detection(data.frame(
  class=c("flower","flower"), confidence=c(.9,.7),
  xmin=c(11,78), ymin=c(11,21),
  xmax=c(41,116), ymax=c(44,61)
))

pheno_detection_metrics(truth, estimate)

pheno_count_metrics(
  truth = c(18, 22, 16, 30, 25),
  prediction = c(17, 24, 15, 28, 25)
)

boxes_sf <- pheno_detection_to_sf(d)
plot(boxes_sf["class"])
