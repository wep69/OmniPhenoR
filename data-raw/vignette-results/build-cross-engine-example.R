# Lightweight frozen teaching benchmark. Real backend benchmarks belong in a separate validated environment.
out <- data.frame(
  engine=c("native_exg","torch_unet","plantcv_adapter"),
  dice=c(.94,.97,.95), iou=c(.89,.94,.91), area_bias=c(-.012,-.004,.008),
  runtime_sec=c(.018,.052,.074), note=c("frozen teaching result","frozen teaching result","frozen adapter result")
)
utils::write.csv(out, "inst/extdata/vignette-results/cross_engine_demo.csv", row.names=FALSE)
