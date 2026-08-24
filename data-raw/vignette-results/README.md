# OmniPhenoR 0.3.0 vignette-result regeneration

The installed package uses compact frozen outputs in `inst/extdata/vignette-results/`. These files keep GitHub installation and vignette access independent of Python, GPU hardware, external model downloads, and long benchmarks.

Regenerate an artifact only when the corresponding scientific workflow changes. After regeneration: update provenance/hashes, rerender affected vignettes, visually inspect HTML, run tests, build the exact source tarball, and execute `R CMD check --as-cran`.

Heavy third-party models are never bundled. Real backend scripts should record environment versions and model hashes.
