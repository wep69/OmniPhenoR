## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----registry-----------------------------------------------------------------
cat <- pheno_rgb_catalog()
cat
as.data.frame(table(cat$family))

## ----image--------------------------------------------------------------------
img <- pheno_data("leaf_rgb")
leaf <- pheno_data("leaf_mask")
pheno_qc(img)

## ----ngrdi--------------------------------------------------------------------
p <- data.frame(R=.20,G=.60,B=.10)
pheno_rgb_indices(p,c("NGRDI","GRVI","NGRDI3"))

## ----chromatic----------------------------------------------------------------
z <- pheno_rgb_indices(img,c("r","g","b"))
summary(as.vector(z[, , "r"] + z[, , "g"] + z[, , "b"]))

## ----core---------------------------------------------------------------------
pheno_rgb_summary(
  img,
  c("ExG","NGRDI","GLI","VARI","RGBVI","MGRVI","TGI"),
  mask=leaf
)

## ----differences--------------------------------------------------------------
pix <- data.frame(R=c(40,80,120),G=c(120,95,70),B=c(30,60,100))
pheno_rgb_indices(pix,c("GRD","RGD","GBD","RBD","BGD","BRD"),scale="byte")

## ----ratios-------------------------------------------------------------------
pheno_rgb_indices(pix,c("GRRI","GBRI","RBRI","RGRI","BGRI","BRRI"),scale="byte")
pheno_rgb_indices(data.frame(R=0,G=.5,B=.1),c("GRRI","RGRI"))

## ----scale-aware--------------------------------------------------------------
a <- pheno_rgb_indices(data.frame(R=.2,G=.6,B=.1),c("CIVE","TGI","MxEG"),scale="unit")
b <- pheno_rgb_indices(data.frame(R=51,G=153,B=25.5),c("CIVE","TGI","MxEG"),scale="byte")
rbind(unit=a,byte=b)

## ----invariant----------------------------------------------------------------
a <- pheno_rgb_indices(data.frame(R=.2,G=.6,B=.1),c("ExG","NGRDI","GLI","VARI","RGBVI"))
b <- pheno_rgb_indices(data.frame(R=51,G=153,B=25.5),c("ExG","NGRDI","GLI","VARI","RGBVI"),scale="byte")
rbind(unit=a,byte=b)
pheno_validate("rgb")

## ----fg-bg--------------------------------------------------------------------
inds <- c("ExG","NGRDI","GLI","VARI","RGBVI","MGRVI")
stack <- pheno_rgb_indices(img,inds)
sep <- do.call(rbind,lapply(seq_along(inds),function(k){
  v <- stack[, , k]
  data.frame(index=inds[k],leaf_mean=mean(v[leaf],na.rm=TRUE),background_mean=mean(v[!leaf],na.rm=TRUE),standardized_difference=(mean(v[leaf],na.rm=TRUE)-mean(v[!leaf],na.rm=TRUE))/stats::sd(as.vector(v),na.rm=TRUE))
}))
sep

## ----exposure-----------------------------------------------------------------
base <- data.frame(R=.20,G=.60,B=.10)
bright <- transform(base,R=R*1.25,G=G*1.25,B=B*1.25)
rbind(
 base=pheno_rgb_indices(base,c("GRD","ExG","NGRDI","GLI","VARI")),
 bright=pheno_rgb_indices(bright,c("GRD","ExG","NGRDI","GLI","VARI"),scale="unit")
)

## ----calibration--------------------------------------------------------------
cal <- pheno_calibrate_rgb(img,observed=c(.80,.76,.74),target=c(.90,.90,.90),clip=c(0,1))
rbind(
 original=pheno_rgb_summary(img,c("NGRDI","GLI","TGI"),mask=leaf),
 calibrated=pheno_rgb_summary(cal,c("NGRDI","GLI","TGI"),mask=leaf)
)

## ----minimal------------------------------------------------------------------
img <- pheno_data("leaf_rgb")
leaf <- pheno_segment(img,index="ExG",threshold="otsu",min_size=50)
traits <- pheno_rgb_summary(img,c("ExG","NGRDI","GLI","VARI","TGI"),mask=leaf)
traits
pheno_validate("rgb")

