# Frozen validation scenarios --------------------------------------------

#' Frozen synthetic validation scenarios for OmniPhenoR 0.2.0
#'
#' Generates deterministic ground-truth geometry, disease, texture, and
#' model-probability scenarios. These simulations validate software behaviour;
#' they are not substitutes for independent field validation.
#'
#' @param domain `"geometry"`, `"disease"`, `"texture"`, or `"ml"`.
#' @return A named list of deterministic matrices/arrays and truth metadata.
#' @export
#' @examples
#' names(pheno_validation_data("geometry"))
#' pheno_validation_data("disease")$truth_percent
#' dim(pheno_validation_data("ml")$probability)
pheno_validation_data <- function(domain = c("geometry","disease","texture","ml")) {
  domain <- match.arg(domain)
  set.seed(260824)
  nr <- 100L; nc <- 120L
  Y <- row(matrix(0,nr,nc)); X <- col(matrix(0,nr,nc))
  if (domain == "geometry") {
    circle <- (X-35)^2 + (Y-45)^2 <= 15^2
    ellipse <- ((X-80)/22)^2 + ((Y-55)/12)^2 <= 1
    rectangle <- matrix(FALSE,nr,nc); rectangle[20:49,15:54] <- TRUE
    irregular <- ((X-62)/30)^2 + ((Y-50)/20)^2 <= 1 & !(X>65 & Y<45 & (X-75)^2+(Y-35)^2<100)
    overlap <- circle | ellipse
    return(list(circle=circle, ellipse=ellipse, rectangle=rectangle,
                irregular_leaf=irregular, overlapping_leaves=overlap))
  }
  if (domain == "disease") {
    leaf <- ((X-60)/45)^2 + ((Y-50)/32)^2 <= 1
    nleaf <- sum(leaf)
    ord <- order((X[leaf]-60)^2 + (Y[leaf]-50)^2)
    levels <- c(5,10,25,50,75)
    masks <- lapply(levels,function(p){m<-matrix(FALSE,nr,nc);idx<-which(leaf)[ord[seq_len(round(nleaf*p/100))]];m[idx]<-TRUE;m})
    names(masks)<-paste0("severity_",levels)
    return(list(leaf_mask=leaf, lesion_masks=masks, truth_percent=levels))
  }
  if (domain == "texture") {
    horizontal <- matrix(rep(rep(c(0,1),each=5),length.out=nr*nc),nr,nc)
    vertical <- t(matrix(rep(rep(c(0,1),each=5),length.out=nr*nc),nc,nr))
    diagonal <- outer(seq_len(nr),seq_len(nc),function(i,j)((i+j)%/%6)%%2)
    checkerboard <- outer(seq_len(nr),seq_len(nc),function(i,j)((i%/%6+j%/%6)%%2))
    periodic <- outer(seq_len(nr),seq_len(nc),function(i,j)sin(i/4)+cos(j/7))
    isotropic_noise <- matrix(stats::rnorm(nr*nc),nr,nc)
    multiscale <- periodic + .35*outer(seq_len(nr),seq_len(nc),function(i,j)sin(i/18)+cos(j/25))
    return(list(horizontal=horizontal,vertical=vertical,diagonal=diagonal,
                checkerboard=checkerboard,periodic=periodic,
                isotropic_noise=isotropic_noise,multiscale=multiscale))
  }
  truth <- pheno_data("leaf_mask")
  p <- array(NA_real_,c(nrow(truth),ncol(truth),2),dimnames=list(NULL,NULL,c("background","leaf")))
  p[,,2] <- ifelse(truth,.95,.05); p[,,1] <- 1-p[,,2]
  ambiguous <- p; ambiguous[,,1] <- .5; ambiguous[,,2] <- .5
  list(truth_mask=truth, probability=p, ambiguous_probability=ambiguous,
       classes=c("background","leaf"))
}
