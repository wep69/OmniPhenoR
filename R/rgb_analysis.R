# RGB index diagnostics ---------------------------------------------------

#' Validate RGB index numerical behaviour
#'
#' Runs scale-representation checks for selected indices and reports finite
#' fractions and discrepancies between equivalent unit and byte RGB inputs.
#' This validates software behaviour, not biological validity of an index.
#'
#' @param indices RGB index names.
#' @param rgb Reference RGB triplets on unit scale.
#' @param tolerance Absolute unit-vs-byte tolerance.
#' @return A tibble with numerical validation diagnostics.
#' @export
#' @examples
#' pheno_rgb_validate(c("ExG","NGRDI","GLI"))
#' pheno_rgb_validate(c("TGI","CIVE"), tolerance = 1e-8)
#' pheno_rgb_validate("VARI", rgb = data.frame(R=c(.2,.3),G=c(.6,.5),B=c(.1,.2)))
pheno_rgb_validate <- function(indices = c("ExG","NGRDI","GLI","VARI","TGI","CIVE"),
                               rgb = data.frame(R=c(.2,.4,.6), G=c(.6,.5,.7), B=c(.1,.2,.3)),
                               tolerance = 1e-10) {
  unit <- pheno_rgb_indices(rgb, indices, scale = "unit")
  rgb_byte <- rgb
  rgb_byte[c("R", "G", "B")] <- lapply(rgb_byte[c("R", "G", "B")], function(z) 255 * z)
  byte <- pheno_rgb_indices(rgb_byte, indices, scale = "byte")
  cat <- pheno_rgb_catalog()
  rows <- lapply(indices, function(nm) {
    a <- unit[[nm]]; b <- byte[[nm]]
    scaling <- cat$scaling[match(nm, cat$index)]
    discrepancy <- max(abs(a-b), na.rm=TRUE)
    expected_equal <- scaling %in% c("invariant","unit","byte","mixed")
    data.frame(index=nm, scaling=scaling, finite_fraction=mean(is.finite(a)),
               unit_byte_max_abs_diff=discrepancy,
               expected_representation_consistency=expected_equal,
               pass=!expected_equal || discrepancy <= tolerance,
               tolerance=tolerance, stringsAsFactors=FALSE)
  })
  tibble::as_tibble(do.call(rbind, rows))
}

#' Compare RGB index summaries across regions or groups
#'
#' @param x RGB input.
#' @param indices Index names.
#' @param groups Optional vector aligned with pixels for tabular input, or matrix
#'   aligned with an image.
#' @return A tibble with group-wise mean, SD, median, and robust spread.
#' @export
#' @examples
#' img <- pheno_data("leaf_rgb"); g <- ifelse(pheno_data("leaf_mask"), "leaf", "background")
#' pheno_rgb_compare(img, c("ExG","GLI"), g)
#' tab <- data.frame(R=c(.2,.3,.7,.8),G=c(.6,.5,.4,.3),B=c(.1,.2,.2,.2))
#' pheno_rgb_compare(tab, c("NGRDI","VARI"), c("A","A","B","B"))
#' pheno_rgb_compare(img, "TGI")
pheno_rgb_compare <- function(x, indices = c("ExG","NGRDI","GLI","VARI"), groups = NULL) {
  z <- pheno_rgb_indices(x, indices)
  if (is.array(z) && length(dim(z)) == 3L) {
    n <- dim(z)[1]*dim(z)[2]
    g <- if (is.null(groups)) rep("all", n) else as.vector(groups)
    if (length(g) != n) stop("groups must align with image pixels.", call.=FALSE)
    vals <- lapply(seq_along(indices), function(k) data.frame(index=indices[k], value=as.vector(z[,,k]), group=as.character(g)))
  } else if (is.data.frame(z)) {
    n <- nrow(z); g <- if(is.null(groups)) rep("all",n) else as.character(groups)
    if(length(g)!=n) stop("groups must align with rows.",call.=FALSE)
    vals <- lapply(indices,function(nm)data.frame(index=nm,value=z[[nm]],group=g))
  } else stop("pheno_rgb_compare currently supports image arrays and tabular inputs.",call.=FALSE)
  long <- do.call(rbind, vals)
  sp <- split(long$value, interaction(long$index,long$group,drop=TRUE))
  keys <- unique(long[,c("index","group")])
  rows <- lapply(seq_len(nrow(keys)), function(i){v<-long$value[long$index==keys$index[i]&long$group==keys$group[i]];v<-v[is.finite(v)];data.frame(index=keys$index[i],group=keys$group[i],n=length(v),mean=mean(v),sd=stats::sd(v),median=stats::median(v),mad=stats::mad(v))})
  tibble::as_tibble(do.call(rbind,rows))
}

#' Correlation among RGB indices
#'
#' @param x RGB input.
#' @param indices Index names.
#' @param mask Optional image mask.
#' @param method Correlation method.
#' @return Correlation matrix.
#' @export
#' @examples
#' pheno_rgb_cor(pheno_data("leaf_rgb"), c("ExG","NGRDI","GLI","VARI"))
#' pheno_rgb_cor(pheno_data("leaf_rgb"), c("ExG","TGI","CIVE"), pheno_data("leaf_mask"))
#' pheno_rgb_cor(data.frame(R=1:10,G=10:1,B=rep(5,10)), c("GRD","NGRDI"), method="spearman")
pheno_rgb_cor <- function(x, indices = c("ExG","NGRDI","GLI","VARI","RGBVI","MGRVI"), mask = NULL,
                          method = c("pearson","spearman","kendall")) {
  method <- match.arg(method)
  z <- pheno_rgb_indices(x, indices)
  if (is.array(z) && length(dim(z)) == 3L) {
    m <- matrix(NA_real_, nrow=dim(z)[1]*dim(z)[2], ncol=dim(z)[3])
    for(k in seq_len(dim(z)[3]))m[,k]<-as.vector(z[,,k]);colnames(m)<-indices
    if(!is.null(mask))m<-m[as.vector(mask)!=0,,drop=FALSE]
  } else if(is.data.frame(z)) m<-as.matrix(z) else stop("Unsupported representation.",call.=FALSE)
  stats::cor(m,use="pairwise.complete.obs",method=method)
}

#' Rank RGB indices against a binary mask or numeric target
#'
#' For a binary target, ranking uses absolute standardized mean difference. For
#' a numeric target, ranking uses absolute correlation. The result is a
#' screening aid and does not replace independent validation.
#'
#' @param x RGB input.
#' @param target Binary mask/vector or numeric target aligned with pixels/rows.
#' @param indices Indices to assess.
#' @param method Correlation method for numeric targets.
#' @return Ranked tibble.
#' @export
#' @examples
#' pheno_rgb_rank(pheno_data("leaf_rgb"), pheno_data("leaf_mask"), c("ExG","NGRDI","GLI","VARI"))
#' tab <- data.frame(R=c(.2,.3,.7,.8),G=c(.6,.5,.4,.3),B=c(.1,.2,.2,.2))
#' pheno_rgb_rank(tab, c(1,1,0,0), c("ExG","NGRDI","TGI"))
#' pheno_rgb_rank(tab, c(.9,.8,.3,.1), c("ExG","GLI"), method="spearman")
pheno_rgb_rank <- function(x, target, indices = pheno_rgb_catalog()$index,
                           method = c("pearson","spearman")) {
  method<-match.arg(method);z<-pheno_rgb_indices(x,indices)
  if(is.array(z)&&length(dim(z))==3L){m<-sapply(seq_along(indices),function(k)as.vector(z[,,k]));colnames(m)<-indices}
  else if(is.data.frame(z))m<-as.matrix(z) else stop("Unsupported representation.",call.=FALSE)
  y<-as.vector(target);if(length(y)!=nrow(m))stop("target must align with pixels/rows.",call.=FALSE)
  uy<-unique(y[!is.na(y)])
  binary<-length(uy)==2L
  rows<-lapply(seq_along(indices),function(j){v<-m[,j];ok<-is.finite(v)&!is.na(y);vv<-v[ok];yy<-y[ok];
    if(binary){g1<-vv[yy==uy[1]];g2<-vv[yy==uy[2]];pooled<-sqrt(((length(g1)-1)*stats::var(g1)+(length(g2)-1)*stats::var(g2))/max(1,length(g1)+length(g2)-2));score<-if(!is.finite(pooled)||pooled==0)0 else abs(mean(g2)-mean(g1))/pooled;metric<-"abs_standardized_mean_difference"}
    else{score<-abs(stats::cor(vv,as.numeric(yy),method=method,use="complete.obs"));metric<-paste0("abs_",method,"_correlation")}
    data.frame(index=indices[j],metric=metric,score=score,n=sum(ok),stringsAsFactors=FALSE)})
  out<-do.call(rbind,rows);out<-out[order(out$score,decreasing=TRUE),,drop=FALSE];rownames(out)<-NULL;tibble::as_tibble(out)
}
