pheno_backend_info("ultralytics_yolo")

pheno_python_require("yolo", action="check")
pheno_backend_validate("ultralytics_yolo", initialize_python=FALSE)

pheno_python_require("yolo", action="declare")
pheno_backend_validate("ultralytics_yolo", initialize_python=TRUE)

det <- pheno_detect(
  "images/plant_001.jpg",
  model = "models/leaf_detector.pt",
  engine = "yolo",
  confidence = .35,
  iou = .50,
  classes = c("leaf", "flower"),
  image_id = "plant_001"
)

inst <- pheno_segment_instances(
  "images/plant_001.jpg",
  model = "models/leaf_segmentation.pt",
  engine = "yolo",
  confidence = .30,
  iou = .50,
  image_id = "plant_001"
)

pheno_morphology(inst)

tiles <- pheno_tile(
  image,
  tile_size = c(1024, 1024),
  overlap = c(128, 128)
)

# Run detection per tile with the external model.
# Then convert tile-local coordinates to full-image coordinates
# before duplicate suppression.

a <- pheno_detection(data.frame(
  class="flower", confidence=.94,
  xmin=100, ymin=80, xmax=150, ymax=140
))
b <- pheno_detection(data.frame(
  class="flower", confidence=.83,
  xmin=103, ymin=82, xmax=152, ymax=141
))

pheno_merge_detections(a, b, iou_threshold=.5)

pheno_count_metrics(
  truth = c(12, 18, 20, 9, 16, 14),
  prediction = c(12, 17, 22, 8, 15, 14)
)

pheno_example_result("mock_yolo_leaf_detection")
