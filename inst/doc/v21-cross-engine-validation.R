knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

truth <- pheno_data("leaf_mask")
img <- pheno_data("leaf_rgb")

native <- pheno_segment(img, "ExG")
perfect <- truth

pheno_cross_engine_validate(
  truth,
  native=native,
  reference=perfect,
  type="segmentation"
)

truth_d <- pheno_detection(data.frame(
  class="flower",confidence=1,
  xmin=10,ymin=10,xmax=40,ymax=45
))

model_a <- pheno_detection(data.frame(
  class="flower",confidence=.9,
  xmin=11,ymin=11,xmax=41,ymax=44
))

model_b <- pheno_detection(data.frame(
  class="flower",confidence=.8,
  xmin=8,ymin=9,xmax=38,ymax=46
))

pheno_cross_engine_validate(
  truth_d,
  A=model_a,
  B=model_b,
  type="detection"
)

pheno_trait_metrics(
  truth=c(100,120,90,135,110),
  prediction=c(98,123,88,132,111)
)

img <- pheno_data("leaf_rgb")
pheno_benchmark(
  img,
  methods=list(
    native=function(z) pheno_segment(z,"ExG"),
    rgb=function(z) pheno_rgb_indices(z,c("ExG","GLI"))
  ),
  repetitions=1
)

m <- pheno_data("leaf_mask")
consensus <- pheno_ensemble(m, m, threshold=.5)
consensus

pheno_example_result("cross_engine_demo")
