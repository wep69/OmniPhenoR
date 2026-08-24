#' Gabor filter-bank texture descriptors
#'
#' Applies real and imaginary Gabor kernels over declared wavelengths and
#' orientations, then summarizes response magnitude. This native implementation
#' is deterministic and designed for transparent feature extraction. The
#' optional `OpenImageR` backend is exposed through the capability registry for
#' future/high-performance extensions.
#'
#' @param x Numeric gray matrix or RGB input.
#' @param wavelengths Positive wavelengths in pixels.
#' @param angles Orientations in degrees.
#' @param sigma Gaussian envelope standard deviation. By default `0.56*lambda`.
#' @param gamma Spatial aspect ratio.
#' @param size Odd kernel size. If `NULL`, it is chosen from sigma and capped.
#' @param mask Optional region-of-interest mask.
#' @return A tibble with one row per wavelength-angle pair.
#' @references
#' Gabor D (1946). Theory of communication. Part 1: The analysis of information.
#' *Journal of the Institution of Electrical Engineers - Part III: Radio and
#' Communication Engineering*, 93(26), 429-441.
#' \doi{10.1049/ji-3-2.1946.0074}.
#' @export
#' @examples
#' pheno_gabor(pheno_data("leaf_gray"), wavelengths=c(4,8), angles=c(0,90))
#' pheno_gabor(
#'   pheno_data("leaf_gray"),
#'   wavelengths = 6,
#'   angles = c(0, 45, 90, 135),
#'   mask = pheno_data("leaf_mask")
#' )
#' z <- outer(1:32,1:32,function(i,j) sin(j/2)); pheno_gabor(z,wavelengths=4,angles=c(0,90))
pheno_gabor <- function(x,wavelengths=c(4,8),angles=c(0,45,90,135),sigma=NULL,gamma=.5,size=NULL,mask=NULL) {
  g<-.pheno_gray(x); if(is.null(mask)) mask<-matrix(TRUE,nrow(g),ncol(g)) else mask<-as.matrix(mask)!=0
  make_kernel<-function(lambda,theta,sig,phase=0){
    if(is.null(sig)) sig<-0.56*lambda
    ks<-if(is.null(size)) min(15L,max(5L,2L*ceiling(2*sig)+1L)) else as.integer(size)
    if(ks%%2==0) ks<-ks+1L; h<-(ks-1)/2; xy<-expand.grid(x=-h:h,y=-h:h)
    th<-theta*pi/180; xp<-xy$x*cos(th)+xy$y*sin(th);yp<--xy$x*sin(th)+xy$y*cos(th)
    k<-exp(-(xp^2+gamma^2*yp^2)/(2*sig^2))*cos(2*pi*xp/lambda+phase)
    k<-matrix(k,ks,ks); k-mean(k)
  }
  out<-list();n<-0L
  for(lam in wavelengths) for(a in angles){
    kr<-make_kernel(lam,a,sigma,0);ki<-make_kernel(lam,a,sigma,pi/2)
    rr<-.pheno_convolve2d(g,kr);ii<-.pheno_convolve2d(g,ki);mag<-sqrt(rr^2+ii^2);v<-mag[mask&is.finite(mag)]
    n<-n+1L;out[[n]]<-data.frame(wavelength=lam,angle=a,mean_response=mean(v),sd_response=stats::sd(v),
                                  energy=mean(v^2),q90=unname(stats::quantile(v,.9)),max_response=max(v))
  }
  tibble::as_tibble(do.call(rbind,out))
}

.pheno_haar_level <- function(A) {
  nr<-nrow(A);nc<-ncol(A);nr2<-floor(nr/2)*2;nc2<-floor(nc/2)*2;A<-A[1:nr2,1:nc2,drop=FALSE]
  lo_r<-(A[,seq(1,nc2,2),drop=FALSE]+A[,seq(2,nc2,2),drop=FALSE])/sqrt(2)
  hi_r<-(A[,seq(1,nc2,2),drop=FALSE]-A[,seq(2,nc2,2),drop=FALSE])/sqrt(2)
  LL<-(lo_r[seq(1,nr2,2),,drop=FALSE]+lo_r[seq(2,nr2,2),,drop=FALSE])/sqrt(2)
  LH<-(lo_r[seq(1,nr2,2),,drop=FALSE]-lo_r[seq(2,nr2,2),,drop=FALSE])/sqrt(2)
  HL<-(hi_r[seq(1,nr2,2),,drop=FALSE]+hi_r[seq(2,nr2,2),,drop=FALSE])/sqrt(2)
  HH<-(hi_r[seq(1,nr2,2),,drop=FALSE]-hi_r[seq(2,nr2,2),,drop=FALSE])/sqrt(2)
  list(LL=LL,LH=LH,HL=HL,HH=HH)
}

#' Two-dimensional Haar discrete-wavelet texture descriptors
#'
#' Decomposes an image into approximation and horizontal, vertical, and diagonal
#' detail sub-bands. Energy and absolute-coefficient summaries are returned for
#' each level and orientation.
#'
#' @param x Numeric gray matrix or RGB input.
#' @param levels Number of decomposition levels.
#' @return A list containing a summary tibble and coefficient lists.
#' @references
#' Mallat SG (1989). A theory for multiresolution signal decomposition: the
#' wavelet representation. *IEEE Transactions on Pattern Analysis and Machine
#' Intelligence*, 11(7), 674-693. \doi{10.1109/34.192463}.
#' @export
#' @examples
#' pheno_dwt(pheno_data("leaf_gray"), levels=2)$summary
#' pheno_dwt(pheno_data("leaf_gray"), levels=3)$summary
#' z <- outer(1:32,1:32,function(i,j) sin(i/3)+cos(j/4)); pheno_dwt(z,2)$summary
pheno_dwt <- function(x,levels=2L) {
  A<-.pheno_gray(x); coeff<-list();rows<-list()
  for(lv in seq_len(levels)){
    if(nrow(A)<2||ncol(A)<2) break
    w<-.pheno_haar_level(A);coeff[[lv]]<-w
    for(b in c("LH","HL","HH")){v<-as.numeric(w[[b]]);rows[[length(rows)+1L]]<-data.frame(level=lv,band=b,energy=mean(v^2),mean_abs=mean(abs(v)),sd=stats::sd(v),max_abs=max(abs(v)))}
    A<-w$LL
  }
  list(summary=tibble::as_tibble(do.call(rbind,rows)),coefficients=coeff,approximation=A,wavelet="haar")
}

#' Laws texture-energy descriptors
#'
#' Applies the classic separable five-element Laws masks and summarizes local
#' response energy. Pairwise symmetric masks are averaged by name to reduce
#' orientation duplication while retaining edge, spot, wave, and ripple content.
#'
#' @param x Numeric gray matrix or RGB input.
#' @param mask Optional region-of-interest mask.
#' @return A tibble of filter-response energies.
#' @references
#' Laws KI (1980). Rapid texture identification. *Proceedings of SPIE*, 238,
#' 376-381. Bibliographic page ranges vary across secondary databases; see the
#' package metadata-verification ledger.
#' @export
#' @examples
#' pheno_laws(pheno_data("leaf_gray"))
#' pheno_laws(pheno_data("leaf_gray"), mask=pheno_data("leaf_mask"))
#' z <- matrix(rep(c(0,1),512),32); pheno_laws(z)
pheno_laws <- function(x,mask=NULL) {
  g<-.pheno_gray(x); if(is.null(mask)) mask<-matrix(TRUE,nrow(g),ncol(g)) else mask<-as.matrix(mask)!=0
  vec<-list(L5=c(1,4,6,4,1),E5=c(-1,-2,0,2,1),S5=c(-1,0,2,0,-1),W5=c(-1,2,0,-2,1),R5=c(1,-4,6,-4,1))
  pairs<-list(L5E5=c("L5","E5"),L5S5=c("L5","S5"),L5W5=c("L5","W5"),L5R5=c("L5","R5"),
              E5S5=c("E5","S5"),E5W5=c("E5","W5"),E5R5=c("E5","R5"),S5W5=c("S5","W5"),S5R5=c("S5","R5"),W5R5=c("W5","R5"))
  out<-lapply(names(pairs),function(nm){p<-pairs[[nm]];k1<-outer(vec[[p[1]]],vec[[p[2]]]);k2<-outer(vec[[p[2]]],vec[[p[1]]]);r1<-.pheno_convolve2d(g,k1);r2<-.pheno_convolve2d(g,k2);r<-(abs(r1)+abs(r2))/2;v<-r[mask&is.finite(r)];data.frame(filter=nm,mean_abs=mean(v),energy=mean(v^2),sd=stats::sd(v))})
  tibble::as_tibble(do.call(rbind,out))
}

#' Frequency-domain texture descriptors
#'
#' Summarizes the two-dimensional Fourier power spectrum with normalized radial
#' frequency, spectral entropy, centroid, dispersion, and low/high-frequency
#' power fractions. It complements spatially localized wavelet descriptors.
#'
#' @param x Numeric gray matrix or RGB input.
#' @param low_cut Normalized radial-frequency cutoff for low-frequency power.
#' @param high_cut Cutoff above which power is treated as high frequency.
#' @return A one-row tibble.
#' @export
#' @examples
#' pheno_fft_texture(pheno_data("leaf_gray"))
#' pheno_fft_texture(pheno_data("leaf_gray"), low_cut=.15, high_cut=.45)
#' z <- outer(1:64,1:64,function(i,j) sin(2*pi*j/8)); pheno_fft_texture(z)
pheno_fft_texture <- function(x,low_cut=.2,high_cut=.5) {
  g<-.pheno_gray(x); g[!is.finite(g)]<-mean(g,na.rm=TRUE);g<-g-mean(g)
  F<-stats::fft(g);P<-Mod(F)^2;nr<-nrow(g);nc<-ncol(g)
  fr<-pmin(0:(nr-1),nr-(0:(nr-1)))/nr;fc<-pmin(0:(nc-1),nc-(0:(nc-1)))/nc
  rad<-sqrt(outer(fr^2,fc^2,"+")); rad<-rad/max(rad); P[1,1]<-0;tot<-sum(P)
  p<-if(tot>0) as.numeric(P/tot) else as.numeric(P);r<-as.numeric(rad)
  centroid<-sum(r*p);spread<-sqrt(sum((r-centroid)^2*p));dom<-r[which.max(as.numeric(P))]
  tibble::tibble(spectral_entropy=.pheno_entropy(p),spectral_centroid=centroid,spectral_spread=spread,
                 low_frequency_fraction=sum(p[r<=low_cut]),mid_frequency_fraction=sum(p[r>low_cut&r<high_cut]),
                 high_frequency_fraction=sum(p[r>=high_cut]),dominant_frequency=dom)
}
