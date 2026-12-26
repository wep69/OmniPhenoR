#' Unified texture-analysis interface
#'
#' Runs complementary texture families through a single API. Version 0.1.0
#' includes first-order distribution summaries, GLCM/Haralick, GLRLM, LBP, HOG,
#' Gabor, Haar DWT, Laws energy, and FFT-domain descriptors.
#'
#' @param x Numeric gray matrix or RGB input.
#' @param methods Character methods. Use `"all"` for all implemented families.
#' @param mask Optional region-of-interest mask.
#' @param levels Quantization levels for GLCM/GLRLM.
#' @param distances GLCM pixel distances.
#' @param angles Directions for GLCM, GLRLM, and Gabor.
#' @param wavelengths Gabor wavelengths.
#' @param dwt_levels Number of Haar DWT levels.
#' @param ... Reserved for compatible future controls.
#' @return A `pheno_texture` list with method-specific results and settings.
#' @export
#' @examples
#' t1 <- pheno_texture(pheno_data("leaf_gray"), c("first_order","glcm","lbp")); names(t1$results)
#' t2 <- pheno_texture(
#'   pheno_data("leaf_gray"),
#'   c("glrlm", "gabor", "dwt"),
#'   mask = pheno_data("leaf_mask"),
#'   levels = 16
#' )
#' t2
#' z <- outer(1:32, 1:32, function(i, j) sin(i / 2) + cos(j / 3))
#' pheno_texture(z, c("hog", "laws", "fft"))$results$fft
pheno_texture <- function(x, methods=c("first_order","glcm","glrlm","lbp","hog","gabor","dwt","laws","fft"),
                          mask=NULL, levels=32L, distances=1L, angles=c(0,45,90,135),
                          wavelengths=c(4,8), dwt_levels=2L, ...) {
  if(length(methods)==1L && identical(methods,"all")) methods<-c("first_order","glcm","glrlm","lbp","hog","gabor","dwt","laws","fft")
  allowed<-c("first_order","glcm","glrlm","lbp","hog","gabor","dwt","laws","fft")
  bad<-setdiff(methods,allowed); if(length(bad)) stop("Unknown texture method: ",paste(bad,collapse=", "),call.=FALSE)
  res<-list()
  for(m in methods){
    res[[m]]<-switch(m,
      first_order=pheno_first_order(x,mask=mask),
      glcm=pheno_glcm(x,levels=levels,distances=distances,angles=angles,mask=mask),
      glrlm=pheno_glrlm(x,levels=levels,angles=angles,mask=mask),
      lbp=pheno_lbp(x,mask=mask),
      hog=pheno_hog(x,mask=mask),
      gabor=pheno_gabor(x,wavelengths=wavelengths,angles=angles,mask=mask),
      dwt=pheno_dwt(x,levels=dwt_levels),
      laws=pheno_laws(x,mask=mask),
      fft=pheno_fft_texture(x)
    )
  }
  structure(list(results=res,settings=list(methods=methods,levels=levels,distances=distances,angles=angles,
                                           wavelengths=wavelengths,dwt_levels=dwt_levels),
                 provenance=list(engine="native",timestamp=format(Sys.time(),tz="UTC",usetz=TRUE))),class="pheno_texture")
}

#' @rdname pheno-print-core
#' @export
print.pheno_texture <- function(x,...) {
  cat("<pheno_texture>\n  methods:",paste(names(x$results),collapse=", "),"\n")
  invisible(x)
}
