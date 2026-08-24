#' Local binary pattern texture descriptor
#'
#' Computes the classic 8-neighbour, radius-one local binary pattern (LBP) and
#' returns both a normalized histogram and compact summary statistics. Optional
#' rotation invariance uses the minimum circular bit rotation.
#'
#' @param x Numeric gray matrix or RGB input.
#' @param rotation_invariant If `TRUE`, replace each 8-bit code by the minimum
#'   circular rotation of that code.
#' @param mask Optional region-of-interest mask.
#' @return A list with `summary`, `histogram`, and `codes`.
#' @references
#' Ojala T, Pietikainen M, Maenpaa T (2002). Multiresolution gray-scale and
#' rotation invariant texture classification with local binary patterns. *IEEE
#' Transactions on Pattern Analysis and Machine Intelligence*, 24(7), 971-987.
#' \doi{10.1109/TPAMI.2002.1017623}.
#' @export
#' @examples
#' pheno_lbp(pheno_data("leaf_gray"))$summary
#' pheno_lbp(pheno_data("leaf_gray"), rotation_invariant=TRUE, mask=pheno_data("leaf_mask"))$summary
#' z <- outer(1:16,1:16,"+"); pheno_lbp(z)$histogram[1:8,]
pheno_lbp <- function(x, rotation_invariant=FALSE, mask=NULL) {
  g<-.pheno_gray(x); nr<-nrow(g);nc<-ncol(g)
  if(nr<3||nc<3) stop("LBP requires at least a 3 x 3 matrix.",call.=FALSE)
  if(is.null(mask)) mask<-matrix(TRUE,nr,nc) else mask<-as.matrix(mask)!=0
  codes<-matrix(NA_integer_,nr,nc)
  off<-rbind(c(-1,-1),c(-1,0),c(-1,1),c(0,1),c(1,1),c(1,0),c(1,-1),c(0,-1))
  rotmin<-function(code){
    bits<-as.integer(intToBits(code))[1:8]; vals<-numeric(8)
    for(k in 0:7){b<-bits[c((k+1):8, if(k>0) 1:k else integer(0))];vals[k+1]<-sum(b*2^(0:7))};min(vals)
  }
  for(i in 2:(nr-1)) for(j in 2:(nc-1)) {
    if(!mask[i,j]) next
    c0<-g[i,j]; bits<-integer(8); valid<-TRUE
    for(k in 1:8){ni<-i+off[k,1];nj<-j+off[k,2]; if(!mask[ni,nj]||!is.finite(g[ni,nj])){valid<-FALSE;break};bits[k]<-as.integer(g[ni,nj]>=c0)}
    if(valid){code<-sum(bits*2^(0:7)); if(rotation_invariant) code<-rotmin(code);codes[i,j]<-code}
  }
  v<-codes[is.finite(codes)]; h<-tabulate(v+1L,nbins=256); p<-if(sum(h)>0) h/sum(h) else h
  histo<-tibble::tibble(code=0:255,count=h,probability=p)
  # transition count in the circular bit string: <=2 is the classic uniform criterion
  trans<-vapply(0:255,function(code){b<-as.integer(intToBits(code))[1:8];sum(b!=b[c(2:8,1)])},numeric(1))
  uniform_prob<-sum(p[trans<=2])
  list(summary=tibble::tibble(n=length(v),entropy=.pheno_entropy(p),uniformity=sum(p^2),
                              uniform_pattern_probability=uniform_prob,dominant_code=which.max(p)-1L),
       histogram=histo,codes=codes,settings=list(rotation_invariant=rotation_invariant))
}

#' Histogram of oriented gradients texture descriptor
#'
#' Calculates Sobel gradients and a global orientation histogram weighted by
#' gradient magnitude. The global form is intentionally transparent; it is
#' suited to phenotypic texture summaries rather than object-detection HOG
#' block normalization.
#'
#' @param x Numeric gray matrix or RGB input.
#' @param bins Number of orientation bins.
#' @param signed If `FALSE`, use orientations in [0,180); otherwise [0,360).
#' @param mask Optional region-of-interest mask.
#' @return A list with summary and normalized histogram.
#' @references
#' Dalal N, Triggs B (2005). Histograms of Oriented Gradients for Human
#' Detection. *Proceedings of CVPR 2005*, 1, 886-893.
#' \doi{10.1109/CVPR.2005.177}.
#' @export
#' @examples
#' pheno_hog(pheno_data("leaf_gray"))$summary
#' pheno_hog(pheno_data("leaf_gray"), bins=18, mask=pheno_data("leaf_mask"))$histogram
#' z <- matrix(rep(1:20,each=20),20); pheno_hog(z,bins=9)$summary
pheno_hog <- function(x,bins=9L,signed=FALSE,mask=NULL) {
  g<-.pheno_gray(x); kx<-matrix(c(-1,0,1,-2,0,2,-1,0,1),3,3,byrow=TRUE); ky<-t(kx)
  gx<-.pheno_convolve2d(g,kx);gy<-.pheno_convolve2d(g,ky);mag<-sqrt(gx^2+gy^2)
  ang<-atan2(gy,gx)*180/pi; period<-if(signed)360 else 180;ang<-ang%%period
  if(is.null(mask)) mask<-matrix(TRUE,nrow(g),ncol(g)) else mask<-as.matrix(mask)!=0
  keep<-mask&is.finite(ang)&is.finite(mag); edges<-seq(0,period,length.out=bins+1); h<-numeric(bins)
  idx<-findInterval(ang[keep],edges,all.inside=TRUE); for(k in seq_len(bins)) h[k]<-sum(mag[keep][idx==k])
  p<-if(sum(h)>0) h/sum(h) else h
  list(summary=tibble::tibble(total_gradient=sum(mag[keep]),mean_gradient=mean(mag[keep]),
                              orientation_entropy=.pheno_entropy(p),dominant_orientation=edges[which.max(p)]+diff(edges)[1]/2),
       histogram=tibble::tibble(bin=seq_len(bins),angle_mid=edges[-length(edges)]+diff(edges)[1]/2,weight=h,probability=p),
       gradient_magnitude=mag)
}
