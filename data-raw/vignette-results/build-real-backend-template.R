# Developer template only. Never run this during package install/check.
# 1. Validate backend/environment explicitly.
# 2. Run the external model on a frozen validation subset.
# 3. Store only compact outputs in inst/extdata/vignette-results/.
# 4. Record R/Python/backend/model versions, input hash, model hash, seed, and output hash.
# 5. Rerender affected vignettes and run the complete release-validation cycle.
