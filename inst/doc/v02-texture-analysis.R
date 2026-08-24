## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----data---------------------------------------------------------------------
gray <- pheno_data("leaf_gray")
mask <- pheno_data("leaf_mask")
small <- gray[25:70,35:95]
small_mask <- mask[25:70,35:95]
pheno_qc(gray)

## ----first--------------------------------------------------------------------
pheno_first_order(gray)
pheno_first_order(gray,mask=mask,bins=32)

## ----shuffle------------------------------------------------------------------
set.seed(260823)
shuffled <- matrix(sample(as.vector(gray)),nrow(gray),ncol(gray))
rbind(
 original=pheno_first_order(gray)[,c("mean","sd","entropy")],
 shuffled=pheno_first_order(shuffled)[,c("mean","sd","entropy")]
)

## ----glcm---------------------------------------------------------------------
g <- pheno_glcm(gray,levels=16,distances=c(1,2),angles=c(0,45,90,135),mask=mask)
g

## ----quant--------------------------------------------------------------------
rbind(
 levels8=pheno_glcm(gray,levels=8,distances=1,angles=0,mask=mask),
 levels32=pheno_glcm(gray,levels=32,distances=1,angles=0,mask=mask)
)

## ----angle--------------------------------------------------------------------
pheno_glcm(gray,levels=16,distances=1,angles=c(0,45,90,135),mask=mask)[,c("angle","contrast","homogeneity","correlation")]

## ----checker------------------------------------------------------------------
constant <- matrix(0,16,16)
checker <- outer(1:16,1:16,function(i,j)(i+j)%%2)
rbind(
 constant=pheno_glcm(constant,levels=2,angles=0),
 checker=pheno_glcm(checker,levels=2,angles=0)
)

## ----glrlm--------------------------------------------------------------------
r <- pheno_glrlm(gray,levels=16,angles=c(0,45,90,135),mask=mask)
r

## ----glrlm-direction----------------------------------------------------------
stripes <- matrix(rep(rep(c(0,1),4),each=16),8,16,byrow=TRUE)
pheno_glrlm(stripes,levels=2,angles=c(0,90))

## ----lbp----------------------------------------------------------------------
l <- pheno_lbp(gray,mask=mask)
l$summary
head(l$histogram)
pheno_lbp(gray,rotation_invariant=TRUE,mask=mask)$summary

## ----hog----------------------------------------------------------------------
h <- pheno_hog(gray,bins=9,signed=FALSE,mask=mask)
h$summary
h$histogram

## ----gabor--------------------------------------------------------------------
gab <- pheno_gabor(small,wavelengths=c(4,8),angles=c(0,45,90,135),mask=small_mask)
gab

## ----dwt----------------------------------------------------------------------
w <- pheno_dwt(gray,levels=3)
w$summary

## ----laws---------------------------------------------------------------------
pheno_laws(small,mask=small_mask)

## ----fft----------------------------------------------------------------------
pheno_fft_texture(gray)

## ----unified------------------------------------------------------------------
t <- pheno_texture(
  small,
  methods=c("first_order","glcm","glrlm","lbp","hog","gabor","dwt","laws","fft"),
  mask=small_mask,
  levels=16,
  distances=c(1,2),
  angles=c(0,90),
  wavelengths=c(4,8),
  dwt_levels=2
)
t
names(t$results)
t$settings

## ----scale--------------------------------------------------------------------
pheno_calibrate_scale(200,50,"mm")

## ----qc-----------------------------------------------------------------------
pheno_qc(gray)

## ----validate-----------------------------------------------------------------
pheno_validate("texture")

## ----minimal------------------------------------------------------------------
gray <- pheno_data("leaf_gray")
mask <- pheno_data("leaf_mask")
tex <- pheno_texture(gray,c("first_order","glcm","lbp","gabor","dwt"),mask=mask,levels=16,distances=c(1,2),angles=c(0,90),wavelengths=c(4,8),dwt_levels=2)
tex

