#' Extract raster traits by spatial geometry
#'
#' Thin, explicit wrapper around `terra::extract()` for phenotyping rasters.
#' The original geometry identifier is preserved so extracted image traits can
#' be joined back to experimental units.
#'
#' @param raster A `terra::SpatRaster`.
#' @param geometry A `SpatVector` or an object coercible through `terra::vect()`.
#' @param fun Summary function, such as `mean`, `median`, or `sum`.
#' @param na.rm Passed to `terra::extract()`.
#' @param ... Additional arguments passed to `terra::extract()`.
#' @return A tibble.
#' @export
#' @examples
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   r <- terra::rast(nrows = 10, ncols = 10)
#'   terra::values(r) <- 1:100
#'   p <- terra::as.polygons(terra::ext(r))
#'   pheno_spatial_extract(r, p)
#' }
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   r <- terra::rast(nrows = 4, ncols = 4, nlyrs = 2)
#'   terra::values(r) <- matrix(1:32, 16, 2)
#'   p <- terra::as.polygons(terra::ext(r))
#'   pheno_spatial_extract(r, p, fun = stats::median)
#' }
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   r <- terra::rast(nrows = 5, ncols = 5)
#'   terra::values(r) <- stats::runif(25)
#'   p <- terra::as.polygons(terra::ext(r))
#'   pheno_spatial_extract(r, p, fun = sum)
#' }
pheno_spatial_extract <- function(raster,geometry,fun=mean,na.rm=TRUE,...) {
  if(!.pheno_pkg_available("terra")) stop("terra is required.",call.=FALSE)
  if(!inherits(raster,"SpatRaster")) stop("raster must be a terra SpatRaster.",call.=FALSE)
  if(!inherits(geometry,"SpatVector")) geometry<-terra::vect(geometry)
  tibble::as_tibble(terra::extract(raster,geometry,fun=fun,na.rm=na.rm,...))
}

#' Link phenotypic traits to spatial experimental units
#'
#' Joins trait rows to `sf` geometries using an explicit identifier. Duplicate
#' identifiers are rejected by default because silent many-to-many joins can
#' destroy plot/plant identity.
#'
#' @param traits Data frame of phenotypic traits.
#' @param geometry `sf` object.
#' @param id Trait/geometry identifier column.
#' @param allow_duplicates Allow duplicate IDs if scientifically intentional.
#' @return An `sf` object.
#' @export
#' @examples
#' if (requireNamespace("sf", quietly = TRUE)) {
#'   g <- sf::st_as_sf(
#'     data.frame(id = 1:2, x = c(0, 1), y = c(0, 1)),
#'     coords = c("x", "y")
#'   )
#'   pheno_spatialize(data.frame(id = 1:2, area = c(20, 25)), g, "id")
#' }
#' if (requireNamespace("sf", quietly = TRUE)) {
#'   g <- sf::st_as_sf(
#'     data.frame(plot = c("P1", "P2"), x = 1:2, y = 1:2),
#'     coords = c("x", "y")
#'   )
#'   traits <- data.frame(plot = c("P1", "P2"), ExG = c(.2, .3))
#'   pheno_spatialize(traits, g, "plot")
#' }
#' if (requireNamespace("sf", quietly = TRUE)) {
#'   g <- sf::st_as_sf(
#'     data.frame(plant = 1:3, x = 1:3, y = 1:3),
#'     coords = c("x", "y")
#'   )
#'   traits <- data.frame(plant = 1:3, severity = c(2, 5, 1))
#'   pheno_spatialize(traits, g, "plant")
#' }
pheno_spatialize <- function(traits,geometry,id,allow_duplicates=FALSE) {
  if(!.pheno_pkg_available("sf")||!inherits(geometry,"sf")) stop("geometry must be an sf object and sf must be installed.",call.=FALSE)
  if(!id%in%names(traits)||!id%in%names(geometry)) stop("id must exist in both objects.",call.=FALSE)
  if(!allow_duplicates&&(anyDuplicated(traits[[id]])||anyDuplicated(geometry[[id]]))) stop("Duplicate identifiers detected; resolve them or set allow_duplicates=TRUE explicitly.",call.=FALSE)
  idx<-match(geometry[[id]],traits[[id]]); extra<-traits[idx,setdiff(names(traits),id),drop=FALSE]
  cbind(geometry,extra)
}
