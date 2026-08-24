# Internal utilities -------------------------------------------------------

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x

.pheno_eps <- 1e-12

.pheno_pkg_available <- function(pkg) {
  nzchar(system.file(package = pkg))
}

.pheno_safe_div <- function(num, den, eps = .pheno_eps) {
  out <- num / ifelse(abs(den) < eps, NA_real_, den)
  out[!is.finite(out)] <- NA_real_
  out
}

.pheno_entropy <- function(p, base = exp(1)) {
  p <- as.numeric(p)
  p <- p[is.finite(p) & p > 0]
  if (!length(p)) return(0)
  -sum(p * log(p, base = base))
}

.pheno_skewness <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3L) return(NA_real_)
  s <- stats::sd(x)
  if (!is.finite(s) || s == 0) return(0)
  mean((x - mean(x))^3) / s^3
}

.pheno_kurtosis <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 4L) return(NA_real_)
  s <- stats::sd(x)
  if (!is.finite(s) || s == 0) return(0)
  mean((x - mean(x))^4) / s^4 - 3
}

.pheno_otsu <- function(x, nbins = 256L) {
  v <- as.numeric(x)
  v <- v[is.finite(v)]
  if (!length(v)) return(NA_real_)
  if (diff(range(v)) == 0) return(v[1])
  br <- seq(min(v), max(v), length.out = nbins + 1L)
  h <- graphics::hist(v, breaks = br, plot = FALSE)
  p <- h$counts / sum(h$counts)
  omega <- cumsum(p)
  mu <- cumsum(p * h$mids)
  mu_t <- mu[length(mu)]
  denom <- omega * (1 - omega)
  sigma_b <- (mu_t * omega - mu)^2 / denom
  sigma_b[!is.finite(sigma_b)] <- -Inf
  h$mids[which.max(sigma_b)]
}

.pheno_gray <- function(x) {
  if (is.matrix(x) && is.numeric(x)) return(x)
  if (is.array(x) && length(dim(x)) == 3L && dim(x)[3] >= 3L) {
    r <- x[, , 1]; g <- x[, , 2]; b <- x[, , 3]
    return(0.2126 * r + 0.7152 * g + 0.0722 * b)
  }
  if (is.list(x) && all(c("R", "G", "B") %in% names(x))) {
    return(0.2126 * x$R + 0.7152 * x$G + 0.0722 * x$B)
  }
  stop("Expected a numeric gray matrix or an RGB array/list.", call. = FALSE)
}

.pheno_rgb_unpack <- function(x, channels = c("R", "G", "B")) {
  if (inherits(x, "SpatRaster")) {
    if (!.pheno_pkg_available("terra")) stop("terra is required for SpatRaster inputs.", call. = FALSE)
    if (terra::nlyr(x) < 3L) stop("SpatRaster input must have at least three layers.", call. = FALSE)
    vals <- terra::values(x[[1:3]], mat = TRUE)
    return(list(R = vals[, 1], G = vals[, 2], B = vals[, 3],
                template = list(kind = "spatraster", x = x[[1]], n = nrow(vals))))
  }
  if (is.array(x) && length(dim(x)) == 3L && dim(x)[3] >= 3L) {
    dm <- dim(x)
    return(list(R = as.vector(x[, , 1]), G = as.vector(x[, , 2]), B = as.vector(x[, , 3]),
                template = list(kind = "array", dim = dm[1:2], n = dm[1] * dm[2])))
  }
  if (is.list(x) && all(channels %in% names(x))) {
    R <- x[[channels[1]]]; G <- x[[channels[2]]]; B <- x[[channels[3]]]
    if (is.matrix(R) && is.matrix(G) && is.matrix(B)) {
      if (!identical(dim(R), dim(G)) || !identical(dim(R), dim(B))) stop("RGB matrices must have identical dimensions.", call. = FALSE)
      return(list(R = as.vector(R), G = as.vector(G), B = as.vector(B),
                  template = list(kind = "array", dim = dim(R), n = length(R))))
    }
    if (!(length(R) == length(G) && length(R) == length(B))) stop("RGB vectors must have equal lengths.", call. = FALSE)
    return(list(R = as.numeric(R), G = as.numeric(G), B = as.numeric(B),
                template = list(kind = "table", n = length(R))))
  }
  if (is.data.frame(x) || (is.matrix(x) && ncol(x) >= 3L)) {
    nm <- colnames(x)
    if (!is.null(nm) && all(channels %in% nm)) {
      R <- x[, channels[1]]; G <- x[, channels[2]]; B <- x[, channels[3]]
    } else {
      R <- x[, 1]; G <- x[, 2]; B <- x[, 3]
    }
    return(list(R = as.numeric(R), G = as.numeric(G), B = as.numeric(B),
                template = list(kind = "table", n = length(R))))
  }
  stop("Unsupported RGB input. Use an H x W x 3 array, data frame/matrix, named RGB list, or terra SpatRaster.", call. = FALSE)
}

.pheno_repack <- function(values, template, layer_names = names(values)) {
  m <- do.call(cbind, values)
  colnames(m) <- layer_names
  if (template$kind == "table") return(tibble::as_tibble(m))
  if (template$kind == "array") {
    out <- array(NA_real_, dim = c(template$dim, ncol(m)),
                 dimnames = list(NULL, NULL, layer_names))
    for (k in seq_len(ncol(m))) out[, , k] <- matrix(m[, k], nrow = template$dim[1], ncol = template$dim[2])
    return(out)
  }
  if (template$kind == "spatraster") {
    out <- rep(template$x, ncol(m))
    names(out) <- layer_names
    terra::values(out) <- m
    return(out)
  }
  m
}

.pheno_index_matrix <- function(x, index) {
  z <- pheno_rgb_indices(x, indices = index)
  if (inherits(z, "SpatRaster")) return(as.matrix(z[[1]], wide = TRUE))
  if (is.array(z) && length(dim(z)) == 3L) return(z[, , 1])
  if (is.data.frame(z) && ncol(z) == 1L) return(matrix(z[[1]], ncol = 1L))
  if (is.matrix(z)) return(z)
  stop("Could not coerce index output to a matrix.", call. = FALSE)
}

.pheno_connected_components <- function(mask, connectivity = 8L) {
  mask <- as.matrix(mask)
  mask[is.na(mask)] <- FALSE
  mask <- mask != 0
  nr <- nrow(mask); nc <- ncol(mask)
  lab <- matrix(0L, nr, nc)
  if (connectivity == 8L) {
    neigh <- rbind(c(-1,-1),c(-1,0),c(-1,1),c(0,-1),c(0,1),c(1,-1),c(1,0),c(1,1))
  } else {
    neigh <- rbind(c(-1,0),c(0,-1),c(0,1),c(1,0))
  }
  id <- 0L
  for (i in seq_len(nr)) for (j in seq_len(nc)) {
    if (!mask[i,j] || lab[i,j] != 0L) next
    id <- id + 1L
    qi <- integer(nr*nc); qj <- integer(nr*nc); head <- 1L; tail <- 1L
    qi[1] <- i; qj[1] <- j; lab[i,j] <- id
    while (head <= tail) {
      ci <- qi[head]; cj <- qj[head]; head <- head + 1L
      for (k in seq_len(nrow(neigh))) {
        ni <- ci + neigh[k,1]; nj <- cj + neigh[k,2]
        if (ni >= 1L && ni <= nr && nj >= 1L && nj <= nc && mask[ni,nj] && lab[ni,nj] == 0L) {
          tail <- tail + 1L; qi[tail] <- ni; qj[tail] <- nj; lab[ni,nj] <- id
        }
      }
    }
  }
  lab
}

.pheno_quantize <- function(x, levels = 32L, range = NULL) {
  x <- as.matrix(x)
  if (is.null(range)) range <- range(x, na.rm = TRUE)
  if (!all(is.finite(range)) || diff(range) == 0) return(matrix(0L, nrow(x), ncol(x)))
  z <- floor((x - range[1]) / diff(range) * levels)
  z[z < 0] <- 0L; z[z >= levels] <- levels - 1L
  storage.mode(z) <- "integer"
  z
}

.pheno_convolve2d <- function(x, kernel) {
  x <- as.matrix(x); kernel <- as.matrix(kernel)
  kr <- nrow(kernel); kc <- ncol(kernel)
  pr <- floor(kr/2); pc <- floor(kc/2)
  pad <- matrix(0, nrow(x)+2*pr, ncol(x)+2*pc)
  pad[(pr+1):(pr+nrow(x)), (pc+1):(pc+ncol(x))] <- x
  out <- matrix(0, nrow(x), ncol(x))
  kk <- kernel[kr:1, kc:1, drop=FALSE]
  for (i in seq_len(nrow(x))) for (j in seq_len(ncol(x))) {
    out[i,j] <- sum(pad[i:(i+kr-1), j:(j+kc-1)] * kk)
  }
  out
}


