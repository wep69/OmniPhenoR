#' First-order image texture statistics
#'
#' Summarizes the marginal gray-level distribution independently of spatial
#' adjacency. These features complement, rather than replace, second-order or
#' multiscale texture descriptors.
#'
#' @param x Numeric gray matrix or RGB array/list.
#' @param mask Optional logical matrix selecting a region of interest.
#' @param bins Number of histogram bins used for entropy and uniformity.
#' @return A one-row tibble.
#' @export
#' @examples
#' pheno_first_order(pheno_data("leaf_gray"))
#' pheno_first_order(pheno_data("leaf_gray"), mask=pheno_data("leaf_mask"), bins=32)
#' pheno_first_order(matrix(seq(0,1,length.out=100),10), bins=10)
pheno_first_order <- function(x, mask = NULL, bins = 64L) {
  g <- .pheno_gray(x)
  v <- if (is.null(mask)) as.numeric(g) else g[as.matrix(mask)!=0]
  v <- v[is.finite(v)]
  if (!length(v)) stop("No finite pixels available.", call.=FALSE)
  if (diff(range(v))==0) {
    p <- 1
  } else {
    h <- graphics::hist(v, breaks=seq(min(v),max(v),length.out=bins+1L),plot=FALSE)
    p <- h$counts/sum(h$counts)
  }
  qs <- stats::quantile(v,c(.05,.25,.5,.75,.95),names=FALSE,na.rm=TRUE)
  tibble::tibble(
    n=length(v), min=min(v), q05=qs[1], q25=qs[2], median=qs[3], q75=qs[4], q95=qs[5], max=max(v),
    mean=mean(v), sd=stats::sd(v), variance=stats::var(v), cv=if (mean(v)!=0) stats::sd(v)/abs(mean(v)) else NA_real_,
    skewness=.pheno_skewness(v), kurtosis_excess=.pheno_kurtosis(v),
    entropy=.pheno_entropy(p), uniformity=sum(p^2), iqr=stats::IQR(v), mad=stats::mad(v)
  )
}

.pheno_glcm_matrix <- function(q, dr, dc, levels, symmetric=TRUE, mask=NULL) {
  nr<-nrow(q); nc<-ncol(q); P<-matrix(0,levels,levels)
  if (is.null(mask)) mask<-matrix(TRUE,nr,nc) else mask<-as.matrix(mask)!=0
  for (i in seq_len(nr)) for (j in seq_len(nc)) {
    ni<-i+dr; nj<-j+dc
    if (ni<1||ni>nr||nj<1||nj>nc||!mask[i,j]||!mask[ni,nj]) next
    a<-q[i,j]+1L; b<-q[ni,nj]+1L
    P[a,b]<-P[a,b]+1
    if (symmetric) P[b,a]<-P[b,a]+1
  }
  if (sum(P)>0) P/sum(P) else P
}

.pheno_glcm_features <- function(P) {
  L<-nrow(P); ii<-matrix(rep(0:(L-1),L),L,L); jj<-t(ii)
  pi<-rowSums(P); pj<-colSums(P); mui<-sum((0:(L-1))*pi); muj<-sum((0:(L-1))*pj)
  sdi<-sqrt(sum(((0:(L-1))-mui)^2*pi)); sdj<-sqrt(sum(((0:(L-1))-muj)^2*pj))
  contrast<-sum((ii-jj)^2*P); dissim<-sum(abs(ii-jj)*P); asm<-sum(P^2)
  corr<-if (sdi>0&&sdj>0) sum((ii-mui)*(jj-muj)*P)/(sdi*sdj) else NA_real_
  c(contrast=contrast,dissimilarity=dissim,homogeneity=sum(P/(1+(ii-jj)^2)),
    ASM=asm,energy=sqrt(asm),entropy=.pheno_entropy(P),correlation=corr,
    max_probability=max(P),mean_i=mui,variance_i=sum((ii-mui)^2*P))
}

#' Gray-level co-occurrence matrix texture features
#'
#' Computes Haralick-style second-order descriptors for user-declared pixel
#' distances and directions. Quantization, direction, distance, symmetry, and
#' region of interest are always returned with the result.
#'
#' @param x Numeric gray matrix or RGB input.
#' @param levels Number of gray levels after quantization.
#' @param distances Positive integer pixel distances.
#' @param angles Angles in degrees. Version 0.1.0 supports 0, 45, 90, and 135.
#' @param symmetric If `TRUE`, count both directions for each pair.
#' @param mask Optional region-of-interest mask.
#' @return A tibble with one row per distance-angle combination.
#' @references
#' Haralick RM, Shanmugam K, Dinstein I (1973). Textural Features for Image
#' Classification. *IEEE Transactions on Systems, Man, and Cybernetics*,
#' SMC-3(6), 610-621. \doi{10.1109/TSMC.1973.4309314}.
#' @export
#' @examples
#' pheno_glcm(pheno_data("leaf_gray"), levels=16, angles=c(0,90))
#' pheno_glcm(pheno_data("leaf_gray"), mask=pheno_data("leaf_mask"), distances=c(1,2), levels=32)
#' z <- matrix(rep(c(0,1),50),10); pheno_glcm(z, levels=2, angles=c(0,90))
pheno_glcm <- function(x, levels=32L, distances=1L, angles=c(0,45,90,135), symmetric=TRUE, mask=NULL) {
  g<-.pheno_gray(x); q<-.pheno_quantize(g,levels)
  amap<-list(`0`=c(0,1),`45`=c(-1,1),`90`=c(-1,0),`135`=c(-1,-1))
  bad<-setdiff(as.character(angles),names(amap)); if(length(bad)) stop("Supported GLCM angles are 0, 45, 90, and 135 degrees.",call.=FALSE)
  out<-list(); n<-0L
  for(d in distances) for(a in angles) {
    off<-amap[[as.character(a)]]*as.integer(d); P<-.pheno_glcm_matrix(q,off[1],off[2],levels,symmetric,mask)
    f<-.pheno_glcm_features(P); n<-n+1L
    out[[n]]<-data.frame(distance=d,angle=a,t(f),check.names=FALSE)
  }
  tibble::as_tibble(do.call(rbind,out))
}

.pheno_direction_lines <- function(nr,nc,dr,dc) {
  starts<-list(); k<-0L
  for(i in seq_len(nr)) for(j in seq_len(nc)) {
    pi<-i-dr; pj<-j-dc
    if(pi>=1&&pi<=nr&&pj>=1&&pj<=nc) next
    inds<-matrix(numeric(0),ncol=2); ci<-i;cj<-j
    while(ci>=1&&ci<=nr&&cj>=1&&cj<=nc) { inds<-rbind(inds,c(ci,cj)); ci<-ci+dr;cj<-cj+dc }
    if(nrow(inds)>0){k<-k+1L;starts[[k]]<-inds}
  }
  starts
}

#' Gray-level run-length matrix texture features
#'
#' Calculates directional run-length matrices and commonly used run-length
#' descriptors, including short- and long-run emphasis, gray-level and
#' run-length non-uniformity, run percentage, and low/high gray-level emphasis.
#'
#' @param x Numeric gray matrix or RGB input.
#' @param levels Number of quantized gray levels.
#' @param angles Directions in degrees: 0, 45, 90, or 135.
#' @param mask Optional region-of-interest mask.
#' @return A tibble with one row per direction.
#' @references
#' Galloway MM (1975). Texture analysis using gray level run lengths. *Computer
#' Graphics and Image Processing*, 4(2), 172-179.
#' \doi{10.1016/S0146-664X(75)80008-6}.
#' @export
#' @examples
#' pheno_glrlm(pheno_data("leaf_gray"), levels=16)
#' pheno_glrlm(pheno_data("leaf_gray"), levels=16, angles=c(0,90), mask=pheno_data("leaf_mask"))
#' z <- matrix(rep(c(0,0,1,1),25),10); pheno_glrlm(z, levels=2, angles=c(0,90))
pheno_glrlm <- function(x, levels=32L, angles=c(0,45,90,135), mask=NULL) {
  g<-.pheno_gray(x); q<-.pheno_quantize(g,levels); nr<-nrow(q);nc<-ncol(q)
  if(is.null(mask)) mask<-matrix(TRUE,nr,nc) else mask<-as.matrix(mask)!=0
  amap<-list(`0`=c(0,1),`45`=c(-1,1),`90`=c(-1,0),`135`=c(-1,-1))
  out<-list(); kk<-0L
  for(a in angles){
    if(!as.character(a)%in%names(amap)) stop("Supported GLRLM angles are 0,45,90,135.",call.=FALSE)
    off<-amap[[as.character(a)]]; lines<-.pheno_direction_lines(nr,nc,off[1],off[2]); runs<-list(); rr<-0L; maxrun<-0L
    for(ind in lines){
      vals<-integer(0); valid<-logical(0)
      for(z in seq_len(nrow(ind))){ vals[z]<-q[ind[z,1],ind[z,2]]; valid[z]<-mask[ind[z,1],ind[z,2]] }
      cur<-NA_integer_; len<-0L
      flush<-function(){NULL}
      for(z in seq_along(vals)){
        if(!valid[z]){ if(len>0){rr<-rr+1L;runs[[rr]]<-c(cur,len);maxrun<-max(maxrun,len)};cur<-NA_integer_;len<-0L;next }
        if(len==0L){cur<-vals[z];len<-1L} else if(vals[z]==cur){len<-len+1L} else {rr<-rr+1L;runs[[rr]]<-c(cur,len);maxrun<-max(maxrun,len);cur<-vals[z];len<-1L}
      }
      if(len>0){rr<-rr+1L;runs[[rr]]<-c(cur,len);maxrun<-max(maxrun,len)}
    }
    P<-matrix(0,levels,max(1,maxrun)); if(length(runs)) for(rn in runs) P[rn[1]+1L,rn[2]]<-P[rn[1]+1L,rn[2]]+1
    Nrun<-sum(P); Npix<-sum(mask); i<-matrix(rep(1:levels,ncol(P)),levels,ncol(P)); j<-matrix(rep(1:ncol(P),each=levels),levels,ncol(P))
    if(Nrun==0){feat<-rep(NA_real_,7)} else {
      feat<-c(SRE=sum(P/j^2)/Nrun,LRE=sum(P*j^2)/Nrun,GLN=sum(rowSums(P)^2)/Nrun,
              RLN=sum(colSums(P)^2)/Nrun,RP=Nrun/Npix,LGRE=sum(P/i^2)/Nrun,HGRE=sum(P*i^2)/Nrun)
    }
    kk<-kk+1L;out[[kk]]<-data.frame(angle=a,runs=Nrun,t(feat),check.names=FALSE)
  }
  tibble::as_tibble(do.call(rbind,out))
}
