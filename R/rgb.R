#' Catalog of RGB and visible-band indices
#'
#' Returns the formula registry used by `pheno_rgb_indices()`. The catalog
#' distinguishes canonical names from aliases and records whether a formula is
#' scale invariant, uses unit-scaled RGB, or uses byte-scaled RGB. This is
#' important because some names are used inconsistently across software.
#'
#' @param family Optional regular expression used to filter index families.
#' @return A tibble with index metadata and formula text.
#' @references
#' Woebbecke DM, Meyer GE, Von Bargen K, Mortensen DA (1995).
#' Color indices for weed identification under various soil, residue, and
#' lighting conditions. *Transactions of the ASAE* 38(1):259-269.
#' \doi{10.13031/2013.27838}.
#'
#' Gitelson AA, Kaufman YJ, Stark R, Rundquist D (2002). Novel algorithms for
#' remote estimation of vegetation fraction. *Remote Sensing of Environment*
#' 80(1):76-87. \doi{10.1016/S0034-4257(01)00289-9}.
#'
#' Hunt ER Jr et al. (2013). A visible band index for remote sensing leaf
#' chlorophyll content at the canopy scale. *International Journal of Applied
#' Earth Observation and Geoinformation* 21:103-112.
#' \doi{10.1016/j.jag.2012.07.020}.
#' @export
#' @examples
#' pheno_rgb_catalog()
#' subset(pheno_rgb_catalog(), family == "vegetation")
#' subset(pheno_rgb_catalog("difference|ratio"), canonical)
pheno_rgb_catalog <- function(family = NULL) {
  x <- .pheno_rgb_catalog_data()
  if (!is.null(family)) x <- x[grepl(family, x$family, ignore.case = TRUE), , drop = FALSE]
  tibble::as_tibble(x)
}

.pheno_rgb_catalog_data <- function() {
  data.frame(
    index = c(
      "R","G","B","r","g","b","INT","LUMA","Grey","BI","HUE","SAT_HSV","VALUE_HSV",
      "GRD","BGD","RGD","RBD","GBD","BRD",
      "GRRI","GBRI","RBRI","RGRI","BGRI","BRRI",
      "ExG","ExR","ExB","ExGR","MxEG","NGRDI","GRVI","NGRDI3","NRGDI3","NRBDI3","NGBDI3","NBGDI3","NBRDI3",
      "NDTI","GBI","IKAW","GLI","VARI","NDI","RGBVI","MGRVI","TGI","CIVE","VEG","IPCA","GLAI",
      "HI","RI","SI","CI","OHI","TCVI","COM1","COM2"
    ),
    family = c(
      rep("basic",13), rep("difference",6), rep("ratio",6),
      rep("vegetation",26), rep("color-composite",8)
    ),
    formula = c(
      "R","G","B","R/(R+G+B)","G/(R+G+B)","B/(R+G+B)","(R+G+B)/3",
      "0.2126R+0.7152G+0.0722B","0.2898r+0.5870g+0.1140b","sqrt((R^2+G^2+B^2)/3)",
      "HSV hue","HSV saturation","HSV value",
      "G-R","B-G","R-G","R-B","G-B","B-R",
      "G/R","G/B","R/B","R/G","B/G","B/R",
      "2g-r-b","1.4r-g","1.4b-g","3g-2.4r-b","1.262G-0.884R-0.311B",
      "(G-R)/(G+R)","(G-R)/(G+R)","(G-R)/(R+G+B)","(R-G)/(R+G+B)","(R-B)/(R+G+B)","(G-B)/(R+G+B)","(B-G)/(R+G+B)","(B-R)/(R+G+B)",
      "(R-G)/(R+G)","(G-B)/(G+B)","(R-B)/(R+B)","(2G-R-B)/(2G+R+B)","(G-R)/(G+R-B)","(g-r)/(g+r)",
      "(G^2-RB)/(G^2+RB)","(G^2-R^2)/(G^2+R^2)","-0.5[190(R-G)-120(R-B)]","0.441R-0.811G+0.385B+18.78745",
      "G/(R^0.667 B^0.333)","0.994(R-B)+0.961(G-B)+0.914(G-R)","25VARI+1.25",
      "(2R-G-B)/(G-B)","R^2/(B G^3)","2(R-G-B)/(G-B)","(R-B)/R","atan(2(R-G-B)/(30.5(G-B)))",
      "1.4(2R-2B)/(2R-G-2B+255*0.4)",
      "ExG+CIVE/255+ExGR+VEG[Ru,Bu floored at 1/255]",
      "0.36ExG+0.47(CIVE/255)+0.17VEG[Ru,Bu floored at 1/255]"
    ),
    scaling = c(
      "native","native","native","invariant","invariant","invariant","native","unit","invariant","native","unit","unit","unit",
      rep("native",6), rep("invariant",6),
      "invariant","invariant","invariant","invariant","byte","invariant","invariant","invariant","invariant","invariant","invariant","invariant","invariant",
      "invariant","invariant","invariant","invariant","invariant","invariant","invariant","invariant","unit","byte","invariant","byte","invariant",
      "byte","byte","byte","invariant","byte","byte","unit","unit"
    ),
    canonical = c(rep(TRUE,31), FALSE, rep(TRUE,27)),
    alias_of = c(rep(NA_character_,31), "NGRDI", rep(NA_character_,27)),
    reference_key = rep(NA_character_, 59),

    stringsAsFactors = FALSE
  )
}

#' Compute an expanded set of RGB vegetation and color indices
#'
#' Computes indices through a common interface for RGB arrays, pixel tables,
#' named RGB lists, or `terra::SpatRaster` objects. The engine uses canonical
#' internal unit and byte scales so formulas with additive constants are not
#' silently changed when input data are stored as 0--1 versus 0--255.
#'
#' @param x RGB input. Supported forms are an H x W x 3 numeric array, a data
#'   frame/matrix with RGB columns, a named list with `R`, `G`, and `B`, or a
#'   `SpatRaster` with at least three layers.
#' @param indices Character vector of index names, or `"all"`.
#' @param scale Input scale: `"auto"`, `"unit"` (0--1), `"byte"` (0--255), or
#'   `"native"`. `"auto"` recognizes common 0--1 and 0--255 representations.
#' @param channels Column names used for table/list inputs.
#' @param eps Denominator tolerance.
#' @param strict If `TRUE`, unknown index names are an error.
#' @return The same broad spatial/tabular representation as `x`, with one layer
#'   or column per requested index.
#' @details
#' `NGRDI` is defined canonically here as `(G-R)/(G+R)`. Some software uses the
#' same label for a three-channel denominator. OmniPhenoR exposes that alternative
#' explicitly as `NGRDI3` rather than silently changing definitions. `GRVI` is
#' retained as an alias of canonical `NGRDI`.
#'
#' The registry deliberately includes several historical color indices whose
#' numerical magnitude depends on image scaling. Use the catalog's `scaling`
#' field when comparing studies.
#'
#' `CIVE` itself keeps its historical byte-scale definition
#' (`0.441R - 0.811G + 0.385B + 18.78745` on 0--255 channels, magnitude of
#' order 100). The composite indices `COM1` and `COM2`, however, combine
#' `CIVE` with the unit-scale indices `ExG`, `ExGR`, and `VEG`; adding the
#' byte-scale `CIVE` directly would let it swamp the other terms by two
#' orders of magnitude. `COM1`/`COM2` therefore use the unit-scale
#' normalisation `CIVE/255 = 0.441r - 0.811g + 0.385b + 18.78745/255`
#' (with `r`, `g`, `b` the 0--1 channels), so every term is of order 1 and
#' the composites are representation-consistent between unit and byte
#' inputs. Values of `COM1`/`COM2` are not comparable with software that
#' sums the unnormalised byte-scale `CIVE`.
#'
#' The `VEG` term inside `COM1`/`COM2` is likewise guarded against its
#' singularity: standalone `VEG = G/(R^0.667 B^0.333)` diverges as `R` or
#' `B` approaches zero (a pixel with `B = 0` gives `VEG` of order
#' 1e4--1e9 depending on `eps`), which would swamp every other composite
#' term. Only inside the composites, the normalised (0--1) denominator
#' channels are floored at one quantisation step of an 8-bit image,
#' `VEG_q = Gu/(max(Ru, 1/255)^0.667 * max(Bu, 1/255)^0.333)`, so the term
#' is bounded (`VEG_q <= 255` for `Gu <= 1`, attained only at
#' `Ru = Bu = 0`) and representation-consistent between unit and byte
#' inputs. Standalone `VEG` keeps its original unfloored definition; only
#' the composite term is floored, and `COM1`/`COM2` are therefore not
#' comparable with software that inserts the raw singular `VEG`.
#' @export
#' @examples
#' img <- pheno_data("leaf_rgb")
#' x1 <- pheno_rgb_indices(img, c("ExG","NGRDI","GLI","VARI","TGI")); dim(x1)
#' x2 <- pheno_rgb_indices(
#'   data.frame(R = c(40, 90), G = c(120, 100), B = c(30, 60)),
#'   c("ExG", "CIVE", "RGBVI"),
#'   scale = "byte"
#' )
#' x2
#' x3 <- pheno_rgb_indices(list(R=c(.2,.4),G=c(.6,.5),B=c(.1,.2)), c("r","g","b","GRRI")); x3
pheno_rgb_indices <- function(x, indices = "all", scale = c("auto","unit","byte","native"),
                              channels = c("R","G","B"), eps = 1e-12, strict = TRUE) {
  scale <- match.arg(scale)
  u <- .pheno_rgb_unpack(x, channels = channels)
  R0 <- u$R; G0 <- u$G; B0 <- u$B
  finite <- c(R0,G0,B0); finite <- finite[is.finite(finite)]
  if (!length(finite)) stop("RGB input has no finite values.", call.=FALSE)
  detected <- scale
  if (scale == "auto") {
    rr <- range(finite)
    if (rr[1] >= -eps && rr[2] <= 1 + 1e-6) detected <- "unit"
    else if (rr[1] >= -eps && rr[2] <= 255 + 1e-6) detected <- "byte"
    else detected <- "native"
  }
  if (detected == "unit") {
    Ru <- R0; Gu <- G0; Bu <- B0; Rb <- 255*R0; Gb <- 255*G0; Bb <- 255*B0
  } else if (detected == "byte") {
    Ru <- R0/255; Gu <- G0/255; Bu <- B0/255; Rb <- R0; Gb <- G0; Bb <- B0
  } else {
    sc <- max(abs(finite), na.rm=TRUE)
    if (!is.finite(sc) || sc == 0) sc <- 1
    Ru <- R0/sc; Gu <- G0/sc; Bu <- B0/sc; Rb <- 255*Ru; Gb <- 255*Gu; Bb <- 255*Bu
  }
  den <- R0 + G0 + B0
  r <- .pheno_safe_div(R0, den, eps); g <- .pheno_safe_div(G0, den, eps); b <- .pheno_safe_div(B0, den, eps)
  mx <- pmax(Ru,Gu,Bu, na.rm=TRUE); mn <- pmin(Ru,Gu,Bu, na.rm=TRUE); delta <- mx-mn
  hue <- rep(0,length(mx))
  ok <- is.finite(delta) & delta > eps
  i <- ok & mx == Ru; hue[i] <- ((Gu[i]-Bu[i])/delta[i]) %% 6
  i <- ok & mx == Gu; hue[i] <- (Bu[i]-Ru[i])/delta[i] + 2
  i <- ok & mx == Bu; hue[i] <- (Ru[i]-Gu[i])/delta[i] + 4
  hue <- hue/6
  sat_hsv <- ifelse(mx <= eps, 0, delta/mx)
  value_hsv <- mx
  vals <- list(
    R=R0,G=G0,B=B0,r=r,g=g,b=b,INT=(R0+G0+B0)/3,
    LUMA=0.2126*Ru+0.7152*Gu+0.0722*Bu,
    Grey=0.2898*r+0.5870*g+0.1140*b,
    BI=sqrt((R0^2+G0^2+B0^2)/3),HUE=hue,SAT_HSV=sat_hsv,VALUE_HSV=value_hsv,
    GRD=G0-R0,BGD=B0-G0,RGD=R0-G0,RBD=R0-B0,GBD=G0-B0,BRD=B0-R0,
    GRRI=.pheno_safe_div(G0,R0,eps),GBRI=.pheno_safe_div(G0,B0,eps),RBRI=.pheno_safe_div(R0,B0,eps),
    RGRI=.pheno_safe_div(R0,G0,eps),BGRI=.pheno_safe_div(B0,G0,eps),BRRI=.pheno_safe_div(B0,R0,eps),
    ExG=2*g-r-b,ExR=1.4*r-g,ExB=1.4*b-g,ExGR=3*g-2.4*r-b,
    MxEG=1.262*Gb-0.884*Rb-0.311*Bb,
    NGRDI=.pheno_safe_div(G0-R0,G0+R0,eps),GRVI=.pheno_safe_div(G0-R0,G0+R0,eps),
    NGRDI3=.pheno_safe_div(G0-R0,den,eps),NRGDI3=.pheno_safe_div(R0-G0,den,eps),
    NRBDI3=.pheno_safe_div(R0-B0,den,eps),NGBDI3=.pheno_safe_div(G0-B0,den,eps),
    NBGDI3=.pheno_safe_div(B0-G0,den,eps),NBRDI3=.pheno_safe_div(B0-R0,den,eps),
    NDTI=.pheno_safe_div(R0-G0,R0+G0,eps),GBI=.pheno_safe_div(G0-B0,G0+B0,eps),
    IKAW=.pheno_safe_div(R0-B0,R0+B0,eps),
    GLI=.pheno_safe_div(2*G0-R0-B0,2*G0+R0+B0,eps),
    VARI=.pheno_safe_div(G0-R0,G0+R0-B0,eps),NDI=.pheno_safe_div(g-r,g+r,eps),
    RGBVI=.pheno_safe_div(G0^2-R0*B0,G0^2+R0*B0,eps),
    MGRVI=.pheno_safe_div(G0^2-R0^2,G0^2+R0^2,eps),
    TGI=-0.5*(190*(Ru-Gu)-120*(Ru-Bu)),
    CIVE=0.441*Rb-0.811*Gb+0.385*Bb+18.78745,
    VEG=.pheno_safe_div(G0, (abs(R0)+eps)^0.667 * (abs(B0)+eps)^0.333, eps),
    IPCA=0.994*(Rb-Bb)+0.961*(Gb-Bb)+0.914*(Gb-Rb)
  )
  vals$GLAI <- 25*vals$VARI+1.25
  vals$HI <- .pheno_safe_div(2*Rb-Gb-Bb,Gb-Bb,eps)
  vals$RI <- .pheno_safe_div(Rb^2,Bb*(Gb^3),eps)
  vals$SI <- .pheno_safe_div(2*(Rb-Gb-Bb),Gb-Bb,eps)
  vals$CI <- .pheno_safe_div(Rb-Bb,Rb,eps)
  vals$OHI <- atan(.pheno_safe_div(2*(Rb-Gb-Bb),30.5*(Gb-Bb),eps))
  vals$TCVI <- .pheno_safe_div(1.4*(2*Rb-2*Bb),2*Rb-Gb-2*Bb+255*0.4,eps)
  # COM1/COM2 combine CIVE with unit-scale indices (ExG, ExGR, VEG), so CIVE
  # must enter on the unit scale (CIVE/255); the byte-scale CIVE (order 100)
  # would otherwise dominate the composite. CIVE itself stays byte-scale.
  # The VEG term is floored the same way: raw VEG diverges when R or B is 0
  # (order 1e4-1e9 at eps = 1e-12), so inside the composites only, the
  # normalised denominator channels are floored at the 8-bit quantisation
  # step 1/255. VEG_q is then bounded by 255 * Gu (<= 255 for Gu <= 1).
  # Standalone VEG above keeps its original unfloored definition.
  cive_unit <- vals$CIVE/255
  veg_q <- Gu / (pmax(Ru, 1/255)^0.667 * pmax(Bu, 1/255)^0.333)
  vals$COM1 <- vals$ExG+cive_unit+vals$ExGR+veg_q
  vals$COM2 <- 0.36*vals$ExG+0.47*cive_unit+0.17*veg_q
  catalog_names <- .pheno_rgb_catalog_data()$index
  if (length(indices)==1L && identical(indices,"all")) indices <- catalog_names
  unknown <- setdiff(indices,names(vals))
  if (length(unknown) && strict) stop("Unknown RGB index: ", paste(unknown,collapse=", "), call.=FALSE)
  indices <- intersect(indices,names(vals))
  out <- lapply(vals[indices], function(v) { v[!is.finite(v)] <- NA_real_; v })
  ans <- .pheno_repack(out,u$template,indices)
  attr(ans,"input_scale") <- detected
  attr(ans,"index_catalog_version") <- "0.2.0"
  ans
}

