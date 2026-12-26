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

.pheno_haar_extend <- function(M, boundary) {
  # Extend (reflect) or shrink (crop) a matrix to even dimensions.
  # Reflect uses whole-sample symmetry: the last row/column is mirrored
  # without repeating the edge sample, so an odd dimension nr becomes
  # nr + 1 with the added row equal to row nr - 1 (likewise for columns).
  nr <- nrow(M); nc <- ncol(M)
  if (boundary == "crop") {
    return(M[seq_len(floor(nr / 2) * 2), seq_len(floor(nc / 2) * 2),
             drop = FALSE])
  }
  if (nr %% 2L == 1L) M <- rbind(M, M[nr - 1L, , drop = FALSE])
  if (nc %% 2L == 1L) M <- cbind(M, M[, nc - 1L, drop = FALSE])
  M
}

.pheno_haar_extend_mask <- function(M, boundary) {
  # Logical companion of .pheno_haar_extend(): reflected positions are not
  # real support, so they are padded with FALSE rather than mirrored.
  nr <- nrow(M); nc <- ncol(M)
  if (boundary == "crop") {
    return(M[seq_len(floor(nr / 2) * 2), seq_len(floor(nc / 2) * 2),
             drop = FALSE])
  }
  if (nr %% 2L == 1L) M <- rbind(M, FALSE)
  if (nc %% 2L == 1L) M <- cbind(M, FALSE)
  M
}

.pheno_block_sums <- function(M) {
  # Sum each non-overlapping 2 x 2 block; M must have even dimensions.
  r1 <- seq(1L, nrow(M), by = 2L); c1 <- seq(1L, ncol(M), by = 2L)
  M[r1, c1, drop = FALSE] + M[r1, c1 + 1L, drop = FALSE] +
    M[r1 + 1L, c1, drop = FALSE] + M[r1 + 1L, c1 + 1L, drop = FALSE]
}

.pheno_haar_level <- function(A) {
  # One orthonormal Haar level. A must already have even dimensions;
  # boundary handling lives in pheno_dwt()/.pheno_haar_extend() so that no
  # row or column is ever dropped silently here.
  nr <- nrow(A); nc <- ncol(A)
  lo_r <- (A[, seq(1L, nc, 2L), drop = FALSE] +
             A[, seq(2L, nc, 2L), drop = FALSE]) / sqrt(2)
  hi_r <- (A[, seq(1L, nc, 2L), drop = FALSE] -
             A[, seq(2L, nc, 2L), drop = FALSE]) / sqrt(2)
  LL <- (lo_r[seq(1L, nr, 2L), , drop = FALSE] +
           lo_r[seq(2L, nr, 2L), , drop = FALSE]) / sqrt(2)
  LH <- (lo_r[seq(1L, nr, 2L), , drop = FALSE] -
           lo_r[seq(2L, nr, 2L), , drop = FALSE]) / sqrt(2)
  HL <- (hi_r[seq(1L, nr, 2L), , drop = FALSE] +
           hi_r[seq(2L, nr, 2L), , drop = FALSE]) / sqrt(2)
  HH <- (hi_r[seq(1L, nr, 2L), , drop = FALSE] -
           hi_r[seq(2L, nr, 2L), , drop = FALSE]) / sqrt(2)
  list(LL = LL, LH = LH, HL = HL, HH = HH)
}

#' Two-dimensional Haar discrete-wavelet texture descriptors
#'
#' Decomposes an image into approximation and horizontal, vertical, and diagonal
#' detail sub-bands. Energy and absolute-coefficient summaries are returned for
#' each level and orientation.
#'
#' @details
#' Band convention: the first letter is the filter applied across columns
#' (adjacent column pairs) and the second letter is the filter applied across
#' rows (adjacent row pairs), with `L` = low-pass (pair mean) and `H` =
#' high-pass (first minus second of the pair), both scaled by `1/sqrt(2)`.
#' Hence `LH` is low-pass across columns and high-pass across rows and responds
#' to horizontal edges (intensity changing down the rows), `HL` is high-pass
#' across columns and low-pass across rows and responds to vertical edges
#' (intensity changing across the columns), and `HH` responds to diagonal
#' detail. This is the filter-direction convention; some software names bands
#' by edge orientation instead, which swaps the `LH`/`HL` labels.
#'
#' Odd dimensions are never cropped silently. With the default
#' `boundary = "reflect"`, an odd row/column count is extended by one
#' whole-sample symmetric reflection (the last row/column mirrored without
#' repeating the edge sample) at each level, so edge signal is retained and
#' each sub-band has `ceiling(n/2)` rows/columns. `boundary = "crop"` drops
#' the last row/column of an odd dimension at each level and warns whenever
#' it does so; `boundary = "error"` stops instead. Because the transform is
#' orthonormal, Parseval's identity holds for the boundary-extended signal:
#' the sum of squared detail coefficients over all levels plus the squared
#' final `LL` approximation equals the sum of squared (extended) input
#' values, and exactly the input sum of squares when no extension was needed.
#'
#' `energy` is the raw mean squared coefficient, so multiplying the image by
#' 10 multiplies `energy` by 100. The added `energy_fraction` column is the
#' scale-invariant normalization: each band's `total_energy` (sum of squared
#' summarized coefficients) divided by the total summarized terminal energy,
#' i.e. all detail bands at all levels plus the final `LL` approximation
#' (also returned as `ll_total_energy`/`ll_energy_fraction`, so detail
#' fractions plus `ll_energy_fraction` sum to 1 whenever the total is
#' positive; fractions are `NA` for an all-zero summarized signal).
#'
#' For odd dimensions under `boundary = "reflect"`, the raw `energy` and
#' `total_energy` are energies of the **reflected (boundary-extended)
#' signal**, not of the original image alone: the mirrored row/column
#' contributes its own squared values, and each band averages over
#' `ceiling(n/2)` coefficients instead of `n/2`. Raw energies are
#' therefore **not comparable between even- and odd-sized images** (nor
#' between different odd sizes) of the same scene; compare
#' `energy_fraction`/`ll_energy_fraction` instead, which normalize out the
#' extension's contribution to the total. The same caution applies level
#' by level whenever a coarser `LL` grid is odd.
#'
#' The decimated Haar transform is **not shift-invariant**: coefficients
#' are computed on fixed non-overlapping 2 x 2 blocks, so shifting the
#' image (or a feature in it) by a single pixel re-pairs every pixel and
#' can move energy between bands and levels -- an edge aligned with a
#' block boundary produces no level-1 detail, while the same edge shifted
#' by one pixel straddles a block and produces strong detail. Compare
#' descriptors only for images registered to the same pixel grid and
#' parity (same origin, same dimensions), or average descriptors over
#' one-pixel shifts when registration cannot be guaranteed.
#'
#' With `mask`, coefficients are still computed from the full image, but the
#' summary (and the `LL` energy in the denominator) only includes a
#' coefficient when at least one pixel of its 2 x 2 support lies inside the
#' mask; the mask is propagated to coarser levels by the same any-overlap
#' rule on the `LL` grid. Included boundary coefficients therefore still
#' contain some outside-mask signal; `support_mask_fraction` reports, per
#' band, the mean fraction of the immediate support (pixels at level 1,
#' `LL` coefficients thereafter) inside the propagated mask, so the leakage
#' is visible rather than hidden.
#'
#' @param x Numeric gray matrix or RGB input. Must be finite (no `NA`,
#'   `NaN`, or infinite values) and at least 2 x 2 after conversion to gray.
#' @param levels Number of decomposition levels: a single positive integer.
#'   If more levels are requested than the image size supports, a warning is
#'   issued and fewer levels are returned (`levels_used`).
#' @param mask Optional region-of-interest mask with the same dimensions as
#'   the gray image; nonzero/`TRUE` pixels are inside the region. Must not
#'   contain `NA` and must select at least one pixel.
#' @param boundary How to handle odd dimensions at each level: `"reflect"`
#'   (default), `"crop"` (with a warning), or `"error"`.
#' @return A list containing a summary tibble (one row per level and detail
#'   band, with the original `level`, `band`, `energy`, `mean_abs`, `sd`, and
#'   `max_abs` columns plus `n_coefficients`, `total_energy`,
#'   `energy_fraction`, and `support_mask_fraction`), coefficient lists per
#'   level (`LL`, `LH`, `HL`, `HH`), the final `approximation`, and
#'   bookkeeping fields `wavelet`, `boundary`, `levels_requested`,
#'   `levels_used`, `input_dim`, `mask_fraction`, `total_energy`,
#'   `ll_total_energy`, and `ll_energy_fraction`.
#' @references
#' Mallat SG (1989). A theory for multiresolution signal decomposition: the
#' wavelet representation. *IEEE Transactions on Pattern Analysis and Machine
#' Intelligence*, 11(7), 674-693. \doi{10.1109/34.192463}.
#' @export
#' @examples
#' pheno_dwt(pheno_data("leaf_gray"), levels=2)$summary
#' pheno_dwt(pheno_data("leaf_gray"), levels=2,
#'           mask=pheno_data("leaf_mask"))$summary
#' z <- matrix(0, 33, 33); z[33, 33] <- 1
#' pheno_dwt(z, levels=1)$summary
#' z <- outer(1:32,1:32,function(i,j) sin(i/3)+cos(j/4)); pheno_dwt(z,2)$summary
pheno_dwt <- function(x, levels = 2L, mask = NULL,
                      boundary = c("reflect", "crop", "error")) {
  boundary <- match.arg(boundary)
  if (!is.numeric(levels) || length(levels) != 1L || !is.finite(levels) ||
      levels < 1 || levels != floor(levels)) {
    stop("`levels` must be a single positive integer.", call. = FALSE)
  }
  levels <- as.integer(levels)
  A <- .pheno_gray(x)
  if (!is.matrix(A) || !is.numeric(A) || nrow(A) < 2L || ncol(A) < 2L) {
    stop("`x` must convert to a numeric gray matrix of at least 2 x 2.",
         call. = FALSE)
  }
  if (any(!is.finite(A))) {
    stop("`x` contains ", sum(!is.finite(A)),
         " non-finite value(s) (NA/NaN/Inf); clean or impute them before ",
         "the wavelet decomposition.", call. = FALSE)
  }
  storage.mode(A) <- "double"
  input_dim <- dim(A)
  if (is.null(mask)) {
    mask_cur <- matrix(TRUE, nrow(A), ncol(A))
    mask_fraction <- 1
  } else {
    if (!(is.logical(mask) || is.numeric(mask)) || !is.matrix(mask) ||
        !identical(dim(mask), input_dim)) {
      stop("`mask` must be a logical/numeric matrix with the same ",
           "dimensions as the gray image (", input_dim[1], " x ",
           input_dim[2], ").", call. = FALSE)
    }
    if (anyNA(mask)) {
      stop("`mask` must not contain NA values.", call. = FALSE)
    }
    mask_cur <- matrix(as.vector(mask) != 0, nrow = input_dim[1],
                       ncol = input_dim[2])
    if (!any(mask_cur)) {
      stop("`mask` selects no pixels.", call. = FALSE)
    }
    mask_fraction <- mean(mask_cur)
  }
  coeff <- list(); rows <- list(); lv <- 0L
  while (lv < levels && nrow(A) >= 2L && ncol(A) >= 2L) {
    lv <- lv + 1L
    odd_row <- nrow(A) %% 2L == 1L; odd_col <- ncol(A) %% 2L == 1L
    if (odd_row || odd_col) {
      if (boundary == "error") {
        stop("Level ", lv, " input is ", nrow(A), " x ", ncol(A),
             " (odd dimension) and boundary = \"error\".", call. = FALSE)
      }
      if (boundary == "crop") {
        warning("Level ", lv, ": boundary = \"crop\" drops the last ",
                paste(c(if (odd_row) "row", if (odd_col) "column"),
                      collapse = " and "),
                " of the ", nrow(A), " x ", ncol(A),
                " input; that signal is excluded from the decomposition.",
                call. = FALSE)
      }
    }
    real_cur <- matrix(TRUE, nrow(A), ncol(A))
    A_ext <- .pheno_haar_extend(A, boundary)
    mask_ext <- .pheno_haar_extend_mask(mask_cur, boundary)
    real_ext <- .pheno_haar_extend_mask(real_cur, boundary)
    w <- .pheno_haar_level(A_ext)
    coeff[[lv]] <- w
    masked_n <- .pheno_block_sums(mask_ext * 1)
    real_n <- .pheno_block_sums(real_ext * 1)
    include <- masked_n > 0
    support <- masked_n / real_n
    for (b in c("LH", "HL", "HH")) {
      v <- as.numeric(w[[b]][include])
      rows[[length(rows) + 1L]] <- data.frame(
        level = lv, band = b,
        energy = if (length(v)) mean(v^2) else NA_real_,
        mean_abs = if (length(v)) mean(abs(v)) else NA_real_,
        sd = if (length(v) > 1L) stats::sd(v) else NA_real_,
        max_abs = if (length(v)) max(abs(v)) else NA_real_,
        n_coefficients = length(v),
        total_energy = sum(v^2),
        support_mask_fraction = if (any(include)) {
          mean(support[include])
        } else {
          NA_real_
        },
        stringsAsFactors = FALSE)
    }
    A <- w$LL
    mask_cur <- include
  }
  if (lv < levels) {
    warning("Requested ", levels, " level(s) but the ", input_dim[1], " x ",
            input_dim[2], " image supports only ", lv,
            "; returning ", lv, " level(s).", call. = FALSE)
  }
  summary <- do.call(rbind, rows)
  ll_total_energy <- sum(as.numeric(A[mask_cur])^2)
  total_energy <- ll_total_energy + sum(summary$total_energy)
  summary$energy_fraction <- if (total_energy > 0) {
    summary$total_energy / total_energy
  } else {
    NA_real_
  }
  summary <- summary[, c("level", "band", "energy", "mean_abs", "sd",
                         "max_abs", "n_coefficients", "total_energy",
                         "energy_fraction", "support_mask_fraction"),
                     drop = FALSE]
  list(summary = tibble::as_tibble(summary), coefficients = coeff,
       approximation = A, wavelet = "haar", boundary = boundary,
       levels_requested = levels, levels_used = lv,
       input_dim = input_dim, mask_fraction = mask_fraction,
       total_energy = total_energy, ll_total_energy = ll_total_energy,
       ll_energy_fraction = if (total_energy > 0) {
         ll_total_energy / total_energy
       } else {
         NA_real_
       })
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
