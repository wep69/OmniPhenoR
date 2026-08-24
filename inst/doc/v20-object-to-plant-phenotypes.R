id <- pheno_identity(
  image_id = c("img01","img02","img03"),
  study_id = "nitrogen_2026",
  environment_id = "field_A",
  plot_id = c("P01","P01","P02"),
  plant_id = c("P01_01","P01_02","P02_01")
)
id

det <- pheno_detection(
  data.frame(
    class=c("flower","flower"), confidence=c(.95,.90),
    xmin=c(10,40), ymin=c(10,12),
    xmax=c(25,55), ymax=c(35,38)
  ),
  image_id="img01"
)

pheno_link_objects(det, id)

objects <- data.frame(
  plant_id=c("A","A","A","B","B"),
  leaf_area=c(18,22,20,25,27),
  severity=c(2,4,1,7,6)
)

pheno_aggregate_traits(
  objects,
  by="plant_id",
  traits=c("leaf_area","severity"),
  functions=c("mean","median","sum")
)

leaf_level <- data.frame(
  plant_id="A",
  leaf_area_px=c(1000, 500, 250),
  lesion_area_px=c(100, 100, 50)
)

with(leaf_level, 100 * sum(lesion_area_px) / sum(leaf_area_px))

pheno_trait_metrics(
  truth=c(210, 180, 250, 225),
  prediction=c(205, 190, 243, 231)
)

pheno_count_metrics(
  truth=c(12,9,18,15),
  prediction=c(11,10,18,14)
)
