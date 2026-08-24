# Multiscale texture utilities -------------------------------------------

.pheno_texture_numeric <- function(x, prefix = NULL) {
  if (inherits(x, "pheno_texture")) x <- x$results
  out <- numeric()
  walk <- function(z, nm = "") {
    if (is.numeric(z) && length(z) == 1L && is.finite(z)) {
      out[[nm]] <<- as.numeric(z)
    } else if (is.data.frame(z) && nrow(z) >= 1L) {
      setting_cols <- c("distance", "angle", "direction", "wavelength", "scale",
                        "rotation", "level", "levels", "bin", "lower", "upper",
                        "n", "row", "col")
      numeric_cols <- names(z)[vapply(z, is.numeric, logical(1))]
      feature_cols <- setdiff(numeric_cols, setting_cols)
      for (k in feature_cols) {
        vals <- z[[k]]
        for (r in seq_along(vals)) {
          if (is.finite(vals[r])) {
            suffix <- if (length(vals) == 1L) k else paste0(k, "_r", r)
            out[[paste0(nm, if (nzchar(nm)) "_" else "", suffix)]] <<- as.numeric(vals[r])
          }
        }
      }
    } else if (is.numeric(z) && is.null(dim(z)) && length(z) > 1L && !is.null(names(z))) {
      for (k in seq_along(z)) if (is.finite(z[k])) {
        key <- names(z)[k]
        out[[paste0(nm, if (nzchar(nm)) "_" else "", key)]] <<- as.numeric(z[k])
      }
    } else if (is.list(z)) {
      nms <- names(z); if (is.null(nms)) nms <- seq_along(z)
      for (i in seq_along(z)) walk(z[[i]], paste0(nm, if(nzchar(nm)) "_" else "", nms[i]))
    }
  }
  walk(x, prefix %||% "")
  out
}

.pheno_downsample <- function(x, factor = 2L) {
  factor <- as.integer(factor)
  if (factor <= 1L) return(x)
  rr <- seq(1, dim(x)[1], by = factor); cc <- seq(1, dim(x)[2], by = factor)
  if (is.matrix(x)) x[rr,cc,drop=FALSE] else x[rr,cc,,drop=FALSE]
}

#' Multiscale texture extraction
#'
#' Evaluates the same texture methods at several deterministic spatial scales
#' created by integer down-sampling. This exposes scale sensitivity instead of
#' silently mixing resolutions.
#'
#' @param x Image/gray matrix.
#' @param scales Integer down-sampling factors; 1 is the original resolution.
#' @param methods Texture methods passed to `pheno_texture()`.
#' @param mask Optional ROI mask, down-sampled with the same factors.
#' @param ... Passed to `pheno_texture()`.
#' @return A `pheno_texture_multiscale` list and long feature table.
#' @export
#' @examples
#' m1 <- pheno_texture_multiscale(
#'   pheno_data("leaf_gray"), scales = c(1, 2),
#'   methods = c("first_order", "glcm")
#' )
#' head(m1$features)
#' m2 <- pheno_texture_multiscale(pheno_data("leaf_gray"), scales=c(1,2,4), methods="fft")
#' m3 <- pheno_texture_multiscale(
#'   pheno_data("leaf_rgb"), scales = c(1, 2), methods = "lbp",
#'   mask = pheno_data("leaf_mask")
#' )
pheno_texture_multiscale <- function(x, scales = c(1L,2L,4L), methods = c("first_order","glcm","lbp","fft"), mask = NULL, ...) {
  scales <- unique(as.integer(scales)); if(any(scales<1L))stop("scales must be positive integers.",call.=FALSE)
  results<-list();rows<-list()
  for(s in scales){xs<-.pheno_downsample(x,s);ms<-if(is.null(mask))NULL else .pheno_downsample(as.matrix(mask),s);z<-pheno_texture(xs,methods=methods,mask=ms,...);results[[as.character(s)]]<-z;fv<-.pheno_texture_numeric(z);if(length(fv))rows[[length(rows)+1L]]<-data.frame(scale=s,feature=names(fv),value=as.numeric(fv),stringsAsFactors=FALSE)}
  structure(list(results=results,features=tibble::as_tibble(do.call(rbind,rows)),scales=scales,methods=methods),class="pheno_texture_multiscale")
}

.pheno_rbind_fill <- function(rows) {
  if (!length(rows)) return(data.frame())
  all_names <- unique(unlist(lapply(rows, names), use.names = FALSE))
  filled <- lapply(rows, function(z) {
    miss <- setdiff(all_names, names(z))
    for (nm in miss) z[[nm]] <- NA
    z[all_names]
  })
  do.call(rbind, filled)
}

#' Map texture over an image grid
#'
#' @param x Gray matrix or RGB image.
#' @param window Window size in pixels.
#' @param step Grid step in pixels.
#' @param methods Texture methods.
#' @param mask Optional ROI mask; windows with less than `min_fraction` selected
#'   pixels are skipped.
#' @param min_fraction Minimum ROI fraction for a window.
#' @param ... Passed to `pheno_texture()`.
#' @return A tibble with window coordinates and flattened texture features.
#' @export
#' @examples
#' g1 <- pheno_texture_grid(pheno_data("leaf_gray"), window=32, step=32, methods="first_order")
#' head(g1)
#' g2 <- pheno_texture_grid(pheno_data("leaf_gray"), window=32, step=24, methods="glcm", levels=8)
#' g3 <- pheno_texture_grid(
#'   pheno_data("leaf_rgb"), window = 32, step = 32, methods = "lbp",
#'   mask = pheno_data("leaf_mask"), min_fraction = .2
#' )
pheno_texture_grid <- function(x, window = 64L, step = window, methods = c("first_order","glcm"),
                               mask = NULL, min_fraction = 0, ...) {
  if(length(window)==1L)window<-rep(window,2);if(length(step)==1L)step<-rep(step,2);window<-as.integer(window);step<-as.integer(step)
  nr<-dim(x)[1];nc<-dim(x)[2];rs<-seq.int(1L,max(1L,nr-window[1]+1L),by=step[1]);cs<-seq.int(1L,max(1L,nc-window[2]+1L),by=step[2]);rows<-list()
  for(r in rs)for(c in cs){r2<-min(nr,r+window[1]-1L);c2<-min(nc,c+window[2]-1L);ms<-if(is.null(mask))NULL else as.matrix(mask)[r:r2,c:c2,drop=FALSE];frac<-if(is.null(ms))1 else mean(ms!=0,na.rm=TRUE);if(frac<min_fraction)next;xx<-if(is.matrix(x))x[r:r2,c:c2,drop=FALSE] else x[r:r2,c:c2,,drop=FALSE];z<-pheno_texture(xx,methods=methods,mask=ms,...);fv<-.pheno_texture_numeric(z);base<-data.frame(row_start=r,row_end=r2,col_start=c,col_end=c2,roi_fraction=frac);if(length(fv))for(nm in names(fv))base[[nm]]<-as.numeric(fv[[nm]]);rows[[length(rows)+1L]]<-base}
  if(!length(rows))return(tibble::tibble());tibble::as_tibble(.pheno_rbind_fill(rows))
}

#' Assess texture stability to orientation and scale
#'
#' @param x Gray matrix or RGB image.
#' @param methods Texture methods.
#' @param rotations Rotations in multiples of 90 degrees.
#' @param scales Integer down-sampling factors.
#' @param ... Passed to `pheno_texture()`.
#' @return A list with transformed feature values and feature-level coefficient
#'   of variation/range summaries.
#' @export
#' @examples
#' s1 <- pheno_texture_stability(
#'   pheno_data("leaf_gray"), methods = "first_order",
#'   rotations = c(0, 90), scales = 1
#' )
#' head(s1$summary)
#' s2 <- pheno_texture_stability(
#'   pheno_data("leaf_gray"), methods = "glcm", rotations = c(0, 90, 180),
#'   scales = c(1, 2), levels = 8
#' )
#' s3 <- pheno_texture_stability(
#'   outer(1:32, 1:32, function(i, j) sin(i / 3)), methods = "fft",
#'   rotations = c(0, 90), scales = c(1, 2)
#' )
pheno_texture_stability <- function(x, methods = c("first_order","glcm","lbp"), rotations=c(0,90,180,270), scales=c(1L,2L), ...) {
  rotate<-function(z,k){k<-(as.integer(k/90))%%4L;for(i in seq_len(k)){if(is.matrix(z))z<-t(z[nrow(z):1,,drop=FALSE])else{a<-array(NA_real_,c(dim(z)[2],dim(z)[1],dim(z)[3]));for(ch in seq_len(dim(z)[3]))a[,,ch]<-t(z[dim(z)[1]:1,,ch,drop=TRUE]);z<-a}};z}
  rows<-list();for(rot in rotations)for(sc in scales){z<-.pheno_downsample(rotate(x,rot),sc);f<-.pheno_texture_numeric(pheno_texture(z,methods=methods,...));if(length(f))rows[[length(rows)+1L]]<-data.frame(rotation=rot,scale=sc,feature=names(f),value=as.numeric(f),stringsAsFactors=FALSE)}
  vals<-do.call(rbind,rows);sp<-split(vals$value,vals$feature);summ<-do.call(rbind,lapply(names(sp),function(nm){v<-sp[[nm]];data.frame(feature=nm,mean=mean(v),sd=stats::sd(v),cv=if(abs(mean(v))<.pheno_eps)NA_real_ else stats::sd(v)/abs(mean(v)),range=diff(range(v)),n=length(v))}));list(values=tibble::as_tibble(vals),summary=tibble::as_tibble(summ),methods=methods)
}

#' Compare texture feature vectors between images
#'
#' @param x First image.
#' @param y Second image.
#' @param methods Texture methods.
#' @param ... Passed to `pheno_texture()`.
#' @return A list with paired feature table, correlation, RMSE, and cosine
#'   similarity over features common to both images.
#' @export
#' @examples
#' x <- pheno_data("leaf_gray"); y <- x + matrix(stats::rnorm(length(x), 0, .01), nrow(x))
#' pheno_texture_compare(x,y,methods="first_order")$metrics
#' pheno_texture_compare(x,t(x),methods="fft")$metrics
#' pheno_texture_compare(x,x,methods=c("first_order","glcm"),levels=8)$metrics
pheno_texture_compare <- function(x, y, methods=c("first_order","glcm","lbp","fft"), ...) {
  a<-.pheno_texture_numeric(pheno_texture(x,methods=methods,...));b<-.pheno_texture_numeric(pheno_texture(y,methods=methods,...));nm<-intersect(names(a),names(b));if(!length(nm))stop("No common numeric texture features.",call.=FALSE);av<-as.numeric(a[nm]);bv<-as.numeric(b[nm]);rmse<-sqrt(mean((av-bv)^2));corv<-if(length(nm)>1)stats::cor(av,bv)else NA_real_;den<-sqrt(sum(av^2))*sqrt(sum(bv^2));cos<-if(den==0)NA_real_ else sum(av*bv)/den;list(features=tibble::tibble(feature=nm,x=av,y=bv,difference=bv-av),metrics=tibble::tibble(n=length(nm),correlation=corv,rmse=rmse,cosine_similarity=cos))
}
