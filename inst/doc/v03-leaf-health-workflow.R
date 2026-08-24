## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----data---------------------------------------------------------------------
img <- pheno_data("leaf_rgb")
truth_leaf <- pheno_data("leaf_mask")
truth_lesion <- pheno_data("lesion_mask")
pheno_qc(img)

## ----project------------------------------------------------------------------
project <- pheno_project(
  "leaf_health_demo",
  metadata=list(crop="teaching leaf",sensor="RGB",acquisition="controlled synthetic example"),
  design=data.frame(plant_id="PL01",leaf_id="L01",treatment="demo")
)
project

## ----rgb----------------------------------------------------------------------
pheno_rgb_summary(img,c("ExG","NGRDI","GLI","VARI","TGI"),mask=truth_leaf)

## ----segment------------------------------------------------------------------
mask <- pheno_segment(img,index="ExG",threshold="otsu",min_size=50)
mask

## ----agreement----------------------------------------------------------------
i <- sum(mask & truth_leaf)
u <- sum(mask | truth_leaf)
c(IoU=i/u,Dice=2*i/(sum(mask)+sum(truth_leaf)))

## ----morphology---------------------------------------------------------------
shape <- pheno_morphology(mask)
shape

## ----morphology-scale---------------------------------------------------------
sc <- pheno_calibrate_scale(200,50,"mm")
pheno_morphology(mask,scale=sc)[,c("area_px","perimeter_px","area","perimeter")]

## ----disease-truth------------------------------------------------------------
truth <- pheno_disease(leaf_mask=truth_leaf,lesion_mask=truth_lesion)
truth$summary

## ----disease-est--------------------------------------------------------------
est <- pheno_disease(
  x=img,
  leaf_mask=mask,
  lesion_index="ExR",
  lesion_threshold=.15,
  lesion_direction="above"
)
est$summary

## ----compare-severity---------------------------------------------------------
data.frame(
  source=c("truth mask","image rule"),
  severity=c(truth$summary$severity_percent,est$summary$severity_percent)
)

## ----texture------------------------------------------------------------------
tex <- pheno_texture(
  pheno_data("leaf_gray"),
  methods=c("first_order","glcm","lbp","gabor","dwt"),
  mask=mask,
  levels=16,
  distances=c(1,2),
  angles=c(0,90),
  wavelengths=c(4,8),
  dwt_levels=2
)
tex

## ----workflow-----------------------------------------------------------------
wf <- pheno_workflow("leaf_health")
wf

## ----pipeline-----------------------------------------------------------------
p <- pheno_pipeline(img,"leaf_health")
p
names(p$results)

## ----override-----------------------------------------------------------------
p2 <- pheno_pipeline(
  img,
  "leaf_health",
  overrides=list(
    segment=list(index="GLI",min_size=100),
    rgb=list(indices=c("ExG","GLI","VARI","TGI")),
    texture=list(methods=c("first_order","glcm"),levels=16)
  )
)
p2$settings

## ----sensitivity--------------------------------------------------------------
base <- attr(pheno_segment(img,"ExG"),"threshold")
th <- base + seq(-.08,.08,length.out=9)
sens <- data.frame(
 threshold=th,
 leaf_fraction=vapply(th,function(z)mean(pheno_segment(img,"ExG",threshold=z,min_size=50)),numeric(1))
)
sens

## ----qc-----------------------------------------------------------------------
pheno_qc(img)
pheno_qc(mask)

## ----validate-----------------------------------------------------------------
pheno_validate("all")

## ----audit--------------------------------------------------------------------
a <- pheno_audit(p)
a$R
a$package
a$settings

## ----figures, fig.show='hold'-------------------------------------------------
pheno_plot(img,"image")
pheno_plot(mask,"mask")
pheno_plot(img,"index",index="ExG")

## ----report, eval=FALSE-------------------------------------------------------
# pheno_report(p,"leaf_health_report.md","Leaf health phenotyping")

## ----minimal------------------------------------------------------------------
img <- pheno_data("leaf_rgb")
mask <- pheno_segment(img,"ExG","otsu",min_size=50)
shape <- pheno_morphology(mask)
disease <- pheno_disease(img,leaf_mask=mask,lesion_index="ExR",lesion_threshold=.15)
texture <- pheno_texture(pheno_data("leaf_gray"),c("first_order","glcm","lbp"),mask=mask,levels=16)
list(shape=shape,disease=disease$summary,texture=texture$results)

