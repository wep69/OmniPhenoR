args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) normalizePath(args[1], winslash = "/", mustWork = TRUE) else normalizePath(".", winslash = "/", mustWork = TRUE)
old <- setwd(root); on.exit(setwd(old), add = TRUE)

if (!requireNamespace("digest", quietly = TRUE)) stop("digest is required")
ledger_file <- file.path("inst", "metadata", "vignette_artifacts.csv")
stopifnot(file.exists(ledger_file))
ledger <- read.csv(ledger_file, stringsAsFactors = FALSE, check.names = FALSE)

rmd <- sort(list.files("vignettes", pattern = "[.]Rmd$", full.names = FALSE))
html <- sort(setdiff(list.files(file.path("inst", "doc"), pattern = "[.]html$", full.names = FALSE), "index.html"))

stopifnot(nrow(ledger) == length(rmd))
stopifnot(length(html) == length(rmd))
stopifnot(!anyDuplicated(ledger$artifact_id))
stopifnot(all(ledger$precompiled))

errors <- character()
source_col <- if ("source_file" %in% names(ledger)) "source_file" else if ("vignette" %in% names(ledger)) "vignette" else stop("Ledger lacks source_file/vignette column")

for (i in seq_len(nrow(ledger))) {
  src <- file.path("vignettes", ledger[[source_col]][i])
  out <- ledger$output_file[i]
  if (!file.exists(src)) errors <- c(errors, paste("missing source", src))
  if (!file.exists(out)) errors <- c(errors, paste("missing output", out))
  if (file.exists(src) && nzchar(ledger$source_hash[i])) {
    got <- digest::digest(src, file = TRUE, algo = "sha256")
    if (!identical(tolower(got), tolower(ledger$source_hash[i]))) errors <- c(errors, paste("stale source hash", ledger$artifact_id[i]))
  }
  if (file.exists(out) && nzchar(ledger$output_hash[i])) {
    got <- digest::digest(out, file = TRUE, algo = "sha256")
    if (!identical(tolower(got), tolower(ledger$output_hash[i]))) errors <- c(errors, paste("stale output hash", ledger$artifact_id[i]))
  }
}

if (length(errors)) stop(paste(errors, collapse = "\n"))
cat(sprintf("PRECOMPILED_VIGNETTES_OK: %d sources, %d HTML outputs\n", length(rmd), length(html)))
