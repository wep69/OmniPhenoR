# Deterministic lightweight reconstruction of the documentation-only detection table.
out <- data.frame(
  image_id="plant_001", object_id=1:3, class=c("leaf","leaf","flower"),
  confidence=c(.96,.89,.84), xmin=c(18,78,52), ymin=c(14,19,8),
  xmax=c(72,126,70), ymax=c(93,98,27), engine="mock_yolo",
  model_id="frozen_teaching_model"
)
utils::write.csv(out, "inst/extdata/vignette-results/mock_yolo_leaf_detection.csv", row.names=FALSE)
