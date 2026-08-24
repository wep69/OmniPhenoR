knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

d <- pheno_detection(data.frame(
  class=c("leaf","flower"),
  confidence=c(1,1),
  xmin=c(10,70), ymin=c(20,30),
  xmax=c(50,95), ymax=c(80,60)
))

labels <- pheno_to_yolo(
  d,
  image_width=120,
  image_height=100,
  class_map=c("leaf","flower")
)
labels

back <- pheno_from_yolo(
  labels,
  image_width=120,
  image_height=100,
  class_map=c("leaf","flower")
)
back

co <- pheno_to_coco(
  d,
  image_id=1,
  image_width=120,
  image_height=100
)
names(co)
co$annotations[[1]]

pheno_to_coco(
  d,
  image_id=1,
  image_width=120,
  image_height=100,
  file="annotations.json"
)

pheno_from_coco(co)

bad <- pheno_detection(data.frame(
  class=c("leaf","leaf"),
  confidence=c(1,1),
  xmin=c(-5,0), ymin=c(0,0),
  xmax=c(105,100), ymax=c(100,100)
))

pheno_annotation_qc(
  bad,
  image_width=100,
  image_height=100
)
