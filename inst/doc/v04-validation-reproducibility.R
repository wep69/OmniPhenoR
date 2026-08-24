## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----capabilities-------------------------------------------------------------
pheno_capabilities()
pheno_engines()

## ----blocks-------------------------------------------------------------------
pheno_blocks()

## ----validation---------------------------------------------------------------
v <- pheno_validate("all")
v

## ----geometry-----------------------------------------------------------------
m <- matrix(FALSE,20,20)
m[6:15,6:15] <- TRUE
pheno_morphology(m,connectivity=4)[,c("area_px","perimeter_px")]

## ----disease------------------------------------------------------------------
leaf <- matrix(TRUE,10,10)
lesion <- matrix(FALSE,10,10)
lesion[1:2,] <- TRUE
pheno_disease(leaf_mask=leaf,lesion_mask=lesion)$summary

## ----rgb----------------------------------------------------------------------
a <- pheno_rgb_indices(data.frame(R=.2,G=.6,B=.1),c("ExG","NGRDI","GLI","VARI","RGBVI"))
b <- pheno_rgb_indices(data.frame(R=51,G=153,B=25.5),c("ExG","NGRDI","GLI","VARI","RGBVI"),scale="byte")
rbind(unit=a,byte=b)

## ----texture------------------------------------------------------------------
constant <- matrix(1,16,16)
pheno_first_order(constant)
pheno_fft_texture(constant)

## ----audit--------------------------------------------------------------------
p <- pheno_pipeline(pheno_data("leaf_rgb"),"leaf_health")
a <- pheno_audit(p)
a$settings
a$R
a$package

## ----hash---------------------------------------------------------------------
f <- tempfile(fileext=".txt")
writeLines("frozen input",f)
pheno_audit(files=f)$files

## ----commands, eval=FALSE-----------------------------------------------------
# setwd("D:/temp/OmniPhenoR")
# roxygen2::roxygenise()
# testthat::test_local()
# devtools::check(document=FALSE,manual=TRUE,vignettes=TRUE)
# 
# setwd("D:/temp")
# system2(file.path(R.home("bin"),"R.exe"),c("CMD","build","OmniPhenoR"))
# system2(file.path(R.home("bin"),"R.exe"),c("CMD","check","--as-cran","OmniPhenoR_0.1.0.tar.gz"))

## ----minimal------------------------------------------------------------------
img <- pheno_data("leaf_rgb")
p <- pheno_pipeline(img,"leaf_area")
pheno_validate("all")
pheno_audit(p)

