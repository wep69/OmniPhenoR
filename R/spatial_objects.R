# Canonical image objects to spatial features ------------------------------

#' Convert detection boxes to simple features
#' @param x `pheno_detection`.
#' @param crs Optional CRS.
#' @return `sf` object when sf is installed.
#' @export
#' @examples
#' d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=1,ymin=2,xmax=5,ymax=7))
#' if (requireNamespace("sf",quietly=TRUE)) pheno_detection_to_sf(d)
#' if (requireNamespace("sf",quietly=TRUE)) { dn <- pheno_coordinates(d, 10, 10, "normalized_xy"); 
#'     pheno_detection_to_sf(pheno_coordinates(dn, 10, 10, "pixel_xy")) }
pheno_detection_to_sf <- function(x,crs=NULL){if(!inherits(x,"pheno_detection"))stop("x must be pheno_detection.",call.=FALSE);if(!.pheno_pkg_available("sf"))stop("sf is required.",call.=FALSE);if(is.null(crs))crs<-NA_character_;z<-as.data.frame(x$data);geoms<-lapply(seq_len(nrow(z)),function(i){m<-matrix(c(z$xmin[i],z$ymin[i],z$xmax[i],z$ymin[i],z$xmax[i],z$ymax[i],z$xmin[i],z$ymax[i],z$xmin[i],z$ymin[i]),ncol=2,byrow=TRUE);sf::st_polygon(list(m))});sf::st_sf(z,geometry=sf::st_sfc(geoms,crs=crs))}

#' Convert a binary mask to polygons using terra
#' @param mask Binary matrix.
#' @param crs Optional CRS string.
#' @return `sf` polygon object.
#' @export
#' @examples
#' if (requireNamespace("terra",quietly=TRUE) &&
#'     requireNamespace("sf",quietly=TRUE)) pheno_mask_to_polygon(pheno_data("leaf_mask"))
#' if (requireNamespace("terra",quietly=TRUE) &&
#'     requireNamespace("sf",quietly=TRUE)) pheno_mask_to_polygon(matrix(c(0,1,1,0),2,2))
#' if (requireNamespace("terra",quietly=TRUE) &&
#'     requireNamespace("sf",quietly=TRUE)) pheno_mask_to_polygon(pheno_data("leaf_mask"),
#'     crs = "EPSG:3857")
pheno_mask_to_polygon <- function(mask,crs=""){if(!.pheno_pkg_available("terra")||!.pheno_pkg_available("sf"))stop("terra and sf are required.",call.=FALSE);m<-as.matrix(mask)!=0;r<-terra::rast(nrows=nrow(m),ncols=ncol(m),xmin=0,xmax=ncol(m),ymin=0,ymax=nrow(m),crs=crs);terra::values(r)<-as.vector(t(m[nrow(m):1,,drop=FALSE]));p<-terra::as.polygons(r,dissolve=TRUE,values=TRUE,na.rm=TRUE);p<-p[p[[1]]==1,];sf::st_as_sf(p)}
