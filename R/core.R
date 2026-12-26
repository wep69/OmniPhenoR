#' Create an OmniPhenoR project
#'
#' Creates the central provenance object used to keep study, acquisition,
#' experimental, spatial, and processing identifiers together.
#'
#' @param study Short study identifier.
#' @param metadata Named list with project metadata.
#' @param design Optional data frame describing plots, plants, or treatments.
#' @param root Optional project root directory.
#' @return An object of class `pheno_project`.
#' @export
#' @examples
#' pheno_project("soybean_drought")
#' pheno_project("maize_nitrogen", metadata = list(sensor = "RGB", year = 2026))
#' pheno_project("bean_disease", design = data.frame(plot = 1:3, treatment = c("A","B","C")))
pheno_project <- function(study, metadata = list(), design = NULL, root = NULL) {
  stopifnot(is.character(study), length(study) == 1L, nzchar(study))
  structure(list(
    study = study, metadata = metadata, design = design, root = root,
    acquisitions = list(), results = list(),
    provenance = list(
      created = format(Sys.time(), tz = "UTC", usetz = TRUE),
      R = R.version.string,
      package = tryCatch(as.character(utils::packageVersion("OmniPhenoR")), error = function(e) "development")
    )
  ), class = "pheno_project")
}

#' @rdname pheno-print-core
#' @export
print.pheno_project <- function(x, ...) {
  cat("<pheno_project>", x$study, "\n")
  cat("  design rows:", if (is.null(x$design)) 0L else nrow(x$design), "\n")
  cat("  metadata:", length(x$metadata), "fields\n")
  cat("  results:", length(x$results), "objects\n")
  invisible(x)
}

#' Inspect available phenotyping capabilities
#'
#' Reports native and optional engines without installing or downloading
#' anything. Availability means the R package/engine is locally available, not
#' that a particular external model has been scientifically validated.
#'
#' @return A tibble with capability, engine, package, and availability.
#' @export
#' @examples
#' pheno_capabilities()
#' subset(pheno_capabilities(), capability == "deep_learning")
#' subset(pheno_capabilities(), available)
pheno_capabilities <- function() {
  x <- data.frame(
    capability = c(
      "rgb_indices","segmentation","morphology","texture","plant_image",
      "orthomosaic","spatial_vector","gabor","wavelet","deep_learning",
      "neural_segmentation","image_classification","model_registry",
      "uncertainty","tiling","benchmarking","torchvision","python_bridge",
      "python_environment","backend_registry","object_detection","instance_segmentation",
      "plantcv","ultralytics_yolo","leafmachine2","coco_interchange",
      "yolo_interchange","annotation_qc","biological_identity","cross_engine_validation",
      "precompiled_vignettes","longitudinal_series","thermal_time","growth_models",
      "disease_progress","repeated_measures","functional_data","environment_windows",
      "event_response","temporal_validation"
    ),
    engine = c(
      "native","native/torch","native","native","pliman","FIELDimageR","sf/terra",
      "native/OpenImageR","native/waveslim","torch","torch","torch","native",
      "native","native","native","torchvision","reticulate",
      "reticulate","native","function/yolo","function/yolo/external",
      "plantcv","ultralytics","LeafMachine2","native/jsonlite",
      "native","native","native","native","native",
      "native","native","native/mgcv","native","nlme/lme4/lm","native","native",
      "native","native"
    ),
    package = c(NA,NA,NA,NA,"pliman","FIELDimageR","terra","OpenImageR","waveslim",
                "torch","torch","torch",NA,NA,NA,NA,"torchvision","reticulate",
                "reticulate",NA,NA,NA,"reticulate","reticulate","reticulate","jsonlite",
                NA,NA,NA,NA,NA,
                NA,NA,NA,NA,"nlme",NA,NA,NA,NA),
    stringsAsFactors = FALSE
  )
  x$available <- vapply(x$package, function(p) is.na(p) || .pheno_pkg_available(p), logical(1))
  x$status <- ifelse(x$available, "available", "not installed")
  tibble::as_tibble(x)
}

#' List registered engines
#'
#' @param capability Optional capability regular expression.
#' @return A filtered capability table.
#' @export
#' @examples
#' pheno_engines()
#' pheno_engines("texture")
#' pheno_engines("deep|class|segment")
pheno_engines <- function(capability = NULL) {
  x <- pheno_capabilities()
  if (!is.null(capability)) x <- x[grepl(capability, x$capability, ignore.case = TRUE), , drop = FALSE]
  x
}

#' Show the OmniPhenoR implementation blocks
#'
#' Version 1.0.0 consolidates 240 implementation blocks across five development
#' generations: classical phenotyping (0.1.0), R-native deep learning (0.2.0),
#' external computer-vision interoperability (0.3.0), longitudinal phenotyping
#' (0.4.0), and experiment/data infrastructure with MIAPPE, BrAPI, FAIR,
#' provenance, and portable research bundles (0.5.0).
#'
#' @param pattern Optional regular expression applied to module and function.
#' @return A tibble describing the implementation registry.
#' @export
#' @examples
#' pheno_blocks()
#' pheno_blocks("model|torch|uncertainty")
#' pheno_blocks("RGB|texture")
pheno_blocks <- function(pattern = NULL) {
  x <- .pheno_block_registry()
  if (!is.null(pattern)) {
    keep <- grepl(pattern, paste(x$module, x$primary_function), ignore.case = TRUE)
    x <- x[keep, , drop = FALSE]
  }
  tibble::as_tibble(x)
}

.pheno_block_registry <- function() {
  modules_01 <- c(
    "Project object","Capability registry","Teaching data","Image ingestion",
    "Scale calibration","RGB calibration","RGB index catalog","RGB index engine",
    "Index segmentation","Otsu segmentation","Morphometry","Disease severity",
    "First-order texture","GLCM/Haralick","GLRLM","Local binary patterns",
    "HOG","Gabor filter bank","Haar DWT","Laws texture energy","FFT texture",
    "Unified texture engine","Quality control","Synthetic validation","Audit trail",
    "Spatial extraction","Spatial linkage","Workflow registry","Pipeline orchestration",
    "Scientific plots","Markdown reporting","Reference verification"
  )
  fun_01 <- c(
    "pheno_project","pheno_capabilities","pheno_data","pheno_read",
    "pheno_calibrate_scale","pheno_calibrate_rgb","pheno_rgb_catalog","pheno_rgb_indices",
    "pheno_segment","pheno_segment","pheno_morphology","pheno_disease",
    "pheno_first_order","pheno_glcm","pheno_glrlm","pheno_lbp",
    "pheno_hog","pheno_gabor","pheno_dwt","pheno_laws","pheno_fft_texture",
    "pheno_texture","pheno_qc","pheno_validate","pheno_audit",
    "pheno_spatial_extract","pheno_spatialize","pheno_workflow","pheno_pipeline",
    "pheno_plot","pheno_report","reference_verification.csv"
  )
  modules_02 <- c(
    "Model registry table","Model registration","Model metadata inspection","Model serialization","Model deserialization",
    "Compute-device resolution","DL capability inspection","DL dataset specification","Biological group splitting","Augmentation logging",
    "Geometry-preserving augmentation","Photometric augmentation guard","Reference U-Net","Reference CNN","Torch training loop",
    "Training provenance","Prediction object","Unified model prediction","Neural semantic segmentation","Neural image classification",
    "Pixel probability retention","Predictive entropy","Confidence/margin uncertainty","Probability calibration","Brier/log-loss diagnostics",
    "Segmentation confusion metrics","IoU/Dice metrics","Boundary disagreement","Classical-vs-DL comparison","Phenotype-bias comparison",
    "Method benchmarking","Large-image tiling","Overlap-aware tile merge","Tiled neural prediction","RGB numerical validation",
    "RGB grouped comparison","RGB correlation diagnostics","RGB target ranking","Texture grid mapping","Multiscale texture analysis"
  )
  fun_02 <- c(
    "pheno_model_registry","pheno_model_register","pheno_model_info","pheno_model_save","pheno_model_load",
    "pheno_device","pheno_model_capabilities","pheno_dl_dataset","pheno_dl_split","pheno_dl_augment",
    "pheno_dl_augment","pheno_dl_augment","pheno_unet","pheno_cnn","pheno_train",
    "pheno_train","pheno_prediction","pheno_predict","pheno_segment_dl","pheno_classify_dl",
    "pheno_prediction","pheno_uncertainty","pheno_uncertainty","pheno_probability_calibration","pheno_probability_calibration",
    "pheno_segmentation_metrics","pheno_segmentation_metrics","pheno_segmentation_metrics","pheno_compare_segmentation","pheno_compare_segmentation",
    "pheno_benchmark","pheno_tile","pheno_merge_tiles","pheno_predict_tiles","pheno_rgb_validate",
    "pheno_rgb_compare","pheno_rgb_cor","pheno_rgb_rank","pheno_texture_grid","pheno_texture_multiscale"
  )
  modules_03 <- c(
    "Python status",
    "Python package inspection",
    "Python requirement declaration",
    "Python environment policy",
    "Python backend validation",
    "Environment report",
    "Backend registry",
    "Backend metadata",
    "Backend validation",
    "Bounding-box conversion",
    "Coordinate normalization",
    "Detection object",
    "Unified object detection",
    "YOLO adapter",
    "Detection NMS/merge",
    "Detection metrics",
    "Count metrics",
    "Trait agreement metrics",
    "Instance object",
    "Unified instance segmentation",
    "YOLO instance adapter",
    "Instance merge",
    "Instance morphology",
    "Instance disease severity",
    "YOLO export",
    "YOLO import",
    "COCO export",
    "COCO import",
    "Annotation quality control",
    "PlantCV dispatcher",
    "PlantCV segmentation adapter",
    "PlantCV morphology bridge",
    "Custom Python adapter",
    "LeafMachine2 status",
    "LeafMachine2 external run",
    "LeafMachine2 import",
    "Generic external backend run",
    "Biological identity",
    "Object-identity linkage",
    "Trait aggregation",
    "Prediction ensemble",
    "Cross-engine validation",
    "Model comparison",
    "Pretrained-model templates",
    "Model cache",
    "Explicit model download",
    "Installed vignette registry",
    "Frozen vignette results",
    "Detection to sf",
    "Mask to polygon"
  )
  fun_03 <- c(
    "pheno_python_status",
    "pheno_python_packages",
    "pheno_python_require",
    "pheno_python_environment",
    "pheno_python_validate",
    "pheno_environment_report",
    "pheno_backend_registry",
    "pheno_backend_info",
    "pheno_backend_validate",
    "pheno_bbox",
    "pheno_coordinates",
    "pheno_detection",
    "pheno_detect",
    "pheno_detect",
    "pheno_merge_detections",
    "pheno_detection_metrics",
    "pheno_count_metrics",
    "pheno_trait_metrics",
    "pheno_instances",
    "pheno_segment_instances",
    "pheno_segment_instances",
    "pheno_merge_instances",
    "pheno_morphology",
    "pheno_disease_instances",
    "pheno_to_yolo",
    "pheno_from_yolo",
    "pheno_to_coco",
    "pheno_from_coco",
    "pheno_annotation_qc",
    "pheno_plantcv",
    "pheno_plantcv_segment",
    "pheno_plantcv_morphology",
    "pheno_python_model",
    "pheno_leafmachine_status",
    "pheno_leafmachine_run",
    "pheno_leafmachine_import",
    "pheno_backend_run",
    "pheno_identity",
    "pheno_link_objects",
    "pheno_aggregate_traits",
    "pheno_ensemble",
    "pheno_cross_engine_validate",
    "pheno_compare_models",
    "pheno_pretrained_models",
    "pheno_model_cache",
    "pheno_model_download",
    "pheno_vignettes",
    "pheno_example_result",
    "pheno_detection_to_sf",
    "pheno_mask_to_polygon"
  )
  modules_04 <- c(
    "Longitudinal series object","Longitudinal print/inspection","Identity validation","Duplicate-time validation",
    "Temporal QC flags","Common-grid alignment","Nearest-time alignment","Explicit time origin",
    "Growing degree-days","Thermal-time accumulation","LOESS smoothing","Spline smoothing",
    "Moving-average smoothing","Empirical growth fitting","Logistic growth","Gompertz growth",
    "Richards growth","Spline/GAM growth","Dynamic growth traits","Absolute growth rate",
    "Relative growth rate","Trajectory AUC","Partial/standardized AUC","Disease progress",
    "AUDPC","Senescence traits","Phenological landmarks","Changepoint detection",
    "Temporal outlier flags","Repeated-measures model","Residual correlation registry","Mixed-model correlation structures",
    "Repeated-model comparison","Time-specific contrasts","Whole-curve comparison","Temporal model diagnostics",
    "Functional trajectory matrix","Functional PCA","Trajectory clustering","Within-subject time correlation",
    "Lagged trait correlation","Weather linkage","Environmental exposure windows","Experimental event object",
    "Event-centered response","Stress response","Recovery/resilience traits","Temporal derivatives",
    "Clustered time bootstrap","Acquisition sensitivity","Dynamic trait table","Longitudinal visualization",
    "Synthetic growth teaching data","Synthetic disease teaching data","Synthetic stress-recovery data","Synthetic weather data",
    "Temporal reference verification","Precompiled longitudinal vignettes"
  )
  fun_04 <- c(
    "pheno_series","pheno_series","pheno_series_validate","pheno_series_validate",
    "pheno_series_qc","pheno_time_align","pheno_time_align","pheno_set_time_origin",
    "pheno_thermal_time","pheno_thermal_time","pheno_smooth","pheno_smooth",
    "pheno_smooth","pheno_growth","pheno_growth","pheno_growth",
    "pheno_growth","pheno_growth","pheno_growth_traits","pheno_agr",
    "pheno_rgr","pheno_auc","pheno_auc","pheno_disease_progress",
    "pheno_disease_progress","pheno_senescence","pheno_phenology","pheno_changepoints",
    "pheno_time_outliers","pheno_repeated","pheno_correlation_structures","pheno_repeated",
    "pheno_repeated_compare","pheno_time_contrasts","pheno_curve_compare","pheno_model_diagnostics",
    "pheno_functional","pheno_fpca","pheno_trajectory_cluster","pheno_time_cor",
    "pheno_time_cor","pheno_weather_join","pheno_environment_window","pheno_event",
    "pheno_event_response","pheno_stress_response","pheno_stress_response","pheno_derivative",
    "pheno_time_bootstrap","pheno_sampling_sensitivity","pheno_tidy","pheno_plot_series",
    "pheno_data","pheno_data","pheno_data","pheno_data",
    "reference_verification.csv","pheno_vignettes"
  )
  modules_05 <- c(
    "Experiment-level object",
    "Legacy project conversion",
    "Experiment catalog",
    "Catalog registration",
    "Catalog search",
    "Catalog removal",
    "Catalog summary",
    "SHA-256 integrity",
    "Portable file registry",
    "File information",
    "File verification",
    "Relocatable experiment roots",
    "Experiment manifests",
    "Manifest verification",
    "Storage profiles",
    "Table writing",
    "Table reading",
    "Arrow dataset adapter",
    "DuckDB connection",
    "DuckDB table registration",
    "DuckDB queries",
    "Unified table query",
    "Data lineage registration",
    "Data lineage inspection",
    "Schema objects",
    "Schema validation",
    "Schema migration",
    "Observed-variable registry",
    "Germplasm registry",
    "Location registry",
    "Sensor registry",
    "Protocol registry",
    "Contributor registry",
    "License registry",
    "Access-policy registry",
    "Unit validation",
    "Experiment registry integration",
    "JSON export",
    "JSON import",
    "JSON-LD discovery metadata",
    "MIAPPE 1.2 mapping",
    "MIAPPE validation",
    "MIAPPE export",
    "MIAPPE import",
    "Missing-metadata diagnostics",
    "BrAPI client",
    "BrAPI status",
    "BrAPI capability discovery",
    "BrAPI dry-run request",
    "BrAPI export mapping",
    "BrAPI import mapping",
    "FAIR evidence audit",
    "Privacy audit",
    "Publication readiness",
    "Dataset snapshots",
    "Snapshot differences",
    "Portable data packing",
    "Portable bundle opening",
    "Dataset README",
    "Reproducibility bundle"
  )
  fun_05 <- c(
    "pheno_experiment",
    "pheno_as_experiment",
    "pheno_catalog",
    "pheno_catalog_add",
    "pheno_catalog_find",
    "pheno_catalog_remove",
    "pheno_catalog_summary",
    "pheno_checksum",
    "pheno_file_register",
    "pheno_file_info",
    "pheno_file_verify",
    "pheno_relocate",
    "pheno_manifest",
    "pheno_verify_manifest",
    "pheno_storage",
    "pheno_table_write",
    "pheno_table_read",
    "pheno_dataset",
    "pheno_db",
    "pheno_db_register",
    "pheno_db_query",
    "pheno_query",
    "pheno_lineage_add",
    "pheno_lineage",
    "pheno_schema",
    "pheno_schema_validate",
    "pheno_migrate",
    "pheno_variable",
    "pheno_germplasm",
    "pheno_location",
    "pheno_sensor",
    "pheno_protocol",
    "pheno_person",
    "pheno_license",
    "pheno_access_policy",
    "pheno_unit_validate",
    "pheno_register",
    "pheno_to_json",
    "pheno_from_json",
    "pheno_to_jsonld",
    "pheno_miappe_mapping",
    "pheno_miappe_validate",
    "pheno_miappe_export",
    "pheno_miappe_import",
    "pheno_metadata_missing",
    "pheno_brapi",
    "pheno_brapi_status",
    "pheno_brapi_capabilities",
    "pheno_brapi_call",
    "pheno_brapi_export",
    "pheno_brapi_import",
    "pheno_fair_audit",
    "pheno_privacy_audit",
    "pheno_publish_check",
    "pheno_snapshot",
    "pheno_diff",
    "pheno_pack",
    "pheno_pack_open",
    "pheno_dataset_readme",
    "pheno_reproducibility_bundle"
  )
  data.frame(block=seq_len(240L), module=c(modules_01,modules_02,modules_03,modules_04,modules_05),
             primary_function=c(fun_01,fun_02,fun_03,fun_04,fun_05),
             introduced=c(rep("0.1.0",32),rep("0.2.0",40),rep("0.3.0",50),rep("0.4.0",58),rep("0.5.0",60)),
             status="implemented", stringsAsFactors=FALSE)
}
