# Torch models and device helpers -----------------------------------------

#' Resolve the compute device
#'
#' @param device `"auto"`, `"cpu"`, or `"cuda"`.
#' @return A character device label.
#' @export
#' @examples
#' pheno_device("auto")
#' pheno_device("cpu")
#' if (OmniPhenoR:::.pheno_torch_runtime_ok()) pheno_device("auto")
pheno_device <- function(device = c("auto", "cpu", "cuda")) {
  device <- match.arg(device)
  if (device == "cpu") return("cpu")
  if (device == "cuda") {
    if (!.pheno_pkg_available("torch")) stop("torch is required for CUDA execution.", call. = FALSE)
    if (!isTRUE(torch::cuda_is_available())) stop("CUDA is not available to torch on this machine.", call. = FALSE)
    return("cuda")
  }
  if (.pheno_torch_runtime_ok() && isTRUE(tryCatch(torch::cuda_is_available(), error = function(e) FALSE))) "cuda" else "cpu"
}

#' Deep-learning capability summary
#'
#' @return A tibble describing torch, torchvision, CUDA, and reference model
#' availability.
#' @export
#' @examples
#' pheno_model_capabilities()
#' subset(pheno_model_capabilities(), available)
#' pheno_model_capabilities()[, c("capability", "status")]
pheno_model_capabilities <- function() {
  has_torch <- .pheno_torch_runtime_ok()
  has_tv <- .pheno_pkg_available("torchvision")
  cuda <- has_torch && isTRUE(tryCatch(torch::cuda_is_available(), error = function(e) FALSE))
  tibble::tibble(
    capability = c("torch", "torchvision", "cuda", "unet_small", "cnn_small", "function_model"),
    engine = c("torch", "torchvision", "torch", "torch", "torch", "native"),
    available = c(has_torch, has_tv, cuda, has_torch, has_torch, TRUE),
    status = ifelse(c(has_torch, has_tv, cuda, has_torch, has_torch, TRUE), "available", "not available")
  )
}

# TRUE only when the torch *runtime* (Lantern) actually works, not merely
# when the R package namespace loads: on machines where torch is installed
# without Lantern (or with a broken DLL), requireNamespace() passes and the
# first tensor/model call aborts. Probing never installs anything.
.pheno_torch_runtime_ok <- function() {
  if (!.pheno_pkg_available("torch")) return(FALSE)
  isTRUE(tryCatch({
    if ("torch_is_installed" %in% getNamespaceExports("torch") &&
        !isTRUE(torch::torch_is_installed())) return(FALSE)
    probe <- torch::torch_tensor(1)
    isTRUE(all.equal(as.numeric(as.array(probe)), 1))
  }, error = function(e) FALSE))
}

.pheno_torch_required <- function() {
  if (!.pheno_pkg_available("torch"))
    stop("This operation requires the optional R package 'torch'.",
         call. = FALSE)
  if (!.pheno_torch_runtime_ok())
    stop(paste0("The R package 'torch' is installed but its runtime ",
                "(Lantern) is not functional on this machine; ",
                "OmniPhenoR will not install it automatically. ",
                "Install the torch runtime (torch::install_torch()) ",
                "or use a function model."), call. = FALSE)
  invisible(TRUE)
}

.pheno_to_chw_tensor <- function(x, device = "cpu") {
  .pheno_torch_required()
  if (is.matrix(x)) {
    a <- array(as.numeric(x), dim = c(nrow(x), ncol(x), 1L))
  } else if (is.array(x) && length(dim(x)) == 3L) {
    a <- x
  } else stop("Expected a numeric matrix or H x W x C array.", call. = FALSE)
  a <- as.numeric(a)
  dim(a) <- if (is.matrix(x)) c(nrow(x), ncol(x), 1L) else dim(x)
  # torch_tensor keeps R's column-major ordering; aperm makes C,H,W explicit.
  chw <- aperm(a, c(3, 1, 2))
  ten <- torch::torch_tensor(chw, dtype = torch::torch_float())$unsqueeze(1)
  if (device == "cuda") ten <- ten$cuda()
  ten
}

.pheno_tensor_to_array <- function(x) {
  if (inherits(x, "torch_tensor")) x <- x$cpu()
  as.array(x)
}

#' Construct a compact U-Net reference model
#'
#' Builds a small U-Net-like semantic-segmentation network using the R `torch`
#' package. It is intentionally compact for teaching, testing, and small
#' phenotyping datasets; it is not claimed to be a universally optimal
#' architecture.
#'
#' @param in_channels Number of input channels.
#' @param out_channels Number of output classes.
#' @param base_channels Width of the first encoder stage.
#' @param dropout Dropout probability after the bottleneck.
#' @return A torch module.
#' @export
#' @references
#' Ronneberger O, Fischer P, Brox T (2015). U-Net: Convolutional Networks for
#' Biomedical Image Segmentation. *Lecture Notes in Computer Science* 9351:
#' 234-241. \doi{10.1007/978-3-319-24574-4_28}.
#' @examples
#' if (OmniPhenoR:::.pheno_torch_runtime_ok()) {
#'   m1 <- pheno_unet(in_channels = 3, out_channels = 2, base_channels = 4)
#'   m2 <- pheno_unet(in_channels = 1, out_channels = 3, base_channels = 4, dropout = 0.1)
#'   class(m1)
#' }
pheno_unet <- function(in_channels = 3L, out_channels = 2L, base_channels = 16L, dropout = 0) {
  .pheno_torch_required()
  module <- torch::nn_module(
    classname = "OmniPhenoR_UNetSmall",
    initialize = function(in_channels, out_channels, base_channels, dropout) {
      conv_block <- function(cin, cout) torch::nn_sequential(
        torch::nn_conv2d(cin, cout, kernel_size = 3, padding = 1),
        torch::nn_relu(),
        torch::nn_conv2d(cout, cout, kernel_size = 3, padding = 1),
        torch::nn_relu()
      )
      self$enc1 <- conv_block(in_channels, base_channels)
      self$enc2 <- conv_block(base_channels, base_channels * 2L)
      self$bottleneck <- conv_block(base_channels * 2L, base_channels * 4L)
      self$drop <- torch::nn_dropout2d(p = dropout)
      self$up2 <- torch::nn_conv_transpose2d(base_channels * 4L, base_channels * 2L, kernel_size = 2, stride = 2)
      self$dec2 <- conv_block(base_channels * 4L, base_channels * 2L)
      self$up1 <- torch::nn_conv_transpose2d(base_channels * 2L, base_channels, kernel_size = 2, stride = 2)
      self$dec1 <- conv_block(base_channels * 2L, base_channels)
      self$out <- torch::nn_conv2d(base_channels, out_channels, kernel_size = 1)
    },
    forward = function(x) {
      e1 <- self$enc1(x)
      e2 <- self$enc2(torch::nnf_max_pool2d(e1, kernel_size = 2))
      b <- self$bottleneck(torch::nnf_max_pool2d(e2, kernel_size = 2))
      b <- self$drop(b)
      d2 <- self$up2(b)
      d2 <- self$dec2(torch::torch_cat(list(d2, e2), dim = 2))
      d1 <- self$up1(d2)
      d1 <- self$dec1(torch::torch_cat(list(d1, e1), dim = 2))
      self$out(d1)
    }
  )
  module(as.integer(in_channels), as.integer(out_channels), as.integer(base_channels), dropout)
}

#' Construct a compact CNN classification model
#'
#' @param in_channels Number of input channels.
#' @param classes Number of output classes.
#' @param base_channels Width of the first convolution stage.
#' @param dropout Dropout probability before the output layer.
#' @return A torch module.
#' @export
#' @examples
#' if (OmniPhenoR:::.pheno_torch_runtime_ok()) {
#'   c1 <- pheno_cnn(in_channels = 3, classes = 2, base_channels = 4)
#'   c2 <- pheno_cnn(in_channels = 1, classes = 3, base_channels = 4, dropout = .2)
#'   class(c1)
#' }
pheno_cnn <- function(in_channels = 3L, classes = 2L, base_channels = 16L, dropout = 0.2) {
  .pheno_torch_required()
  module <- torch::nn_module(
    classname = "OmniPhenoR_CNNSmall",
    initialize = function(in_channels, classes, base_channels, dropout) {
      self$features <- torch::nn_sequential(
        torch::nn_conv2d(in_channels, base_channels, kernel_size = 3, padding = 1),
        torch::nn_relu(),
        torch::nn_max_pool2d(2),
        torch::nn_conv2d(base_channels, base_channels * 2L, kernel_size = 3, padding = 1),
        torch::nn_relu(),
        torch::nn_adaptive_avg_pool2d(c(1, 1))
      )
      self$drop <- torch::nn_dropout(p = dropout)
      self$classifier <- torch::nn_linear(base_channels * 2L, classes)
    },
    forward = function(x) {
      z <- self$features(x)
      z <- z$flatten(start_dim = 2)
      self$classifier(self$drop(z))
    }
  )
  module(as.integer(in_channels), as.integer(classes), as.integer(base_channels), dropout)
}
