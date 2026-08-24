#' Plot common phenotyping objects
#'
#' Creates publication-oriented diagnostic plots while preserving the numeric
#' result object separately. Version 0.1.0 supports RGB images, masks, one RGB
#' index layer, and Gabor/GLCM texture summaries.
#'
#' @param x Input image or result object.
#' @param type Plot type: `"image"`, `"mask"`, `"index"`, or `"texture"`.
#' @param index RGB index when `type = "index"`.
#' @param texture_method Texture result name when `type = "texture"`.
#' @return A ggplot object.
#' @export
#' @examples
#' pheno_plot(pheno_data("leaf_rgb"),"image")
#' pheno_plot(pheno_segment(pheno_data("leaf_rgb")),"mask")
#' pheno_plot(pheno_data("leaf_rgb"),"index",index="ExG")
pheno_plot <- function(x,type=c("image","mask","index","texture"),index="ExG",texture_method="gabor") {
  type<-match.arg(type)
  if(type=="image"){
    if(!is.array(x)||length(dim(x))!=3L) stop("image plotting expects an RGB array.",call.=FALSE)
    nr<-dim(x)[1];nc<-dim(x)[2];df<-data.frame(row=rep(seq_len(nr),nc),col=rep(seq_len(nc),each=nr),
      fill=grDevices::rgb(as.vector(x[,,1]),as.vector(x[,,2]),as.vector(x[,,3]),maxColorValue=1))
    return(ggplot2::ggplot(df,ggplot2::aes(x=.data$col,y=-.data$row))+ggplot2::geom_raster(ggplot2::aes(fill=.data$fill))+ggplot2::scale_fill_identity()+ggplot2::coord_equal()+ggplot2::theme_void())
  }
  if(type=="mask"){
    m<-as.matrix(x);df<-data.frame(row=rep(seq_len(nrow(m)),ncol(m)),col=rep(seq_len(ncol(m)),each=nrow(m)),value=as.vector(m!=0))
    return(ggplot2::ggplot(df,ggplot2::aes(x=.data$col,y=-.data$row,fill=.data$value))+ggplot2::geom_raster()+ggplot2::coord_equal()+ggplot2::theme_minimal()+ggplot2::labs(fill="foreground",x=NULL,y=NULL))
  }
  if(type=="index"){
    m<-.pheno_index_matrix(x,index);df<-data.frame(row=rep(seq_len(nrow(m)),ncol(m)),col=rep(seq_len(ncol(m)),each=nrow(m)),value=as.vector(m))
    return(ggplot2::ggplot(df,ggplot2::aes(x=.data$col,y=-.data$row,fill=.data$value))+ggplot2::geom_raster()+ggplot2::coord_equal()+ggplot2::theme_minimal()+ggplot2::labs(fill=index,x=NULL,y=NULL))
  }
  if(!inherits(x,"pheno_texture")) stop("texture plotting expects pheno_texture().",call.=FALSE)
  d<-x$results[[texture_method]];if(is.null(d)) stop("Requested texture method was not calculated.",call.=FALSE)
  if(texture_method=="gabor") return(ggplot2::ggplot(d,ggplot2::aes(x=factor(.data$angle),y=.data$energy,group=factor(.data$wavelength)))+ggplot2::geom_line(ggplot2::aes(linetype=factor(.data$wavelength)))+ggplot2::geom_point()+ggplot2::labs(x="orientation (degrees)",linetype="wavelength"))
  if(texture_method=="glcm") return(ggplot2::ggplot(d,ggplot2::aes(x=factor(.data$angle),y=.data$contrast,group=factor(.data$distance)))+ggplot2::geom_line(ggplot2::aes(linetype=factor(.data$distance)))+ggplot2::geom_point()+ggplot2::labs(x="orientation (degrees)",linetype="distance"))
  stop("Version 0.1.0 texture plots support 'gabor' and 'glcm'.",call.=FALSE)
}

#' Write a reproducible Markdown phenotyping report skeleton
#'
#' @param x A `pheno_pipeline`, `pheno_texture`, or `pheno_project` object.
#' @param file Output `.md` file.
#' @param title Report title.
#' @return Invisibly, the normalized file path.
#' @export
#' @examples
#' f <- tempfile(fileext = ".md")
#' p <- pheno_pipeline(pheno_data("leaf_rgb"), "leaf_area")
#' pheno_report(p, f)
#' file.exists(f)
#' f2 <- tempfile(fileext = ".md")
#' t2 <- pheno_texture(pheno_data("leaf_gray"), "first_order")
#' pheno_report(t2, f2, "Leaf texture")
#' readLines(f2, n = 4)
#' f3 <- tempfile(fileext = ".md")
#' pheno_report(pheno_project("trial"), f3, "Trial phenotyping")
#' file.info(f3)$size
pheno_report <- function(x,file="OmniPhenoR_report.md",title="OmniPhenoR phenotyping report") {
  audit<-pheno_audit(x); cls<-paste(class(x),collapse=", ")
  lines<-c(paste0("# ",title),"",paste0("**Generated:** ",audit$timestamp),paste0("**Object class:** `",cls,"`"),
           paste0("**R:** ",audit$R),paste0("**OmniPhenoR:** ",audit$package),"",
           "## Acquisition and experimental context","","Document sensor, illumination, calibration target, scale, experimental unit, treatment, replicate, and acquisition time.","",
           "## Processing decisions","","Report segmentation index and threshold, RGB-index definitions and scaling, texture quantization, distances, orientations, wavelengths, region of interest, and optional backend versions.","",
           "## Quality control","","Report clipping, missing pixels, dynamic range, segmentation quality, and any exclusions with their scientific justification.","",
           "## Phenotypic results","","Report observed data together with extracted traits and uncertainty where available. Preserve plot, plant, organ, region, and image identifiers.","",
           "## Validation and sensitivity","","Run `pheno_validate()` and compare scientifically consequential processing choices rather than selecting thresholds only because they maximize a downstream p-value.","",
           "## Reproducibility","","Store `pheno_audit()` output, source-image hashes, package versions, and frozen workflow settings with the analysis.")
  writeLines(lines,file,useBytes=TRUE);invisible(normalizePath(file,winslash="/",mustWork=TRUE))
}
