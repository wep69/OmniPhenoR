knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

pheno_leafmachine_status()

pheno_leafmachine_status("D:/tools/LeafMachine2")

pheno_leafmachine_run(
  path = tempdir(),
  python = "python",
  execute = FALSE
)

run <- pheno_leafmachine_run(
  path = "D:/tools/LeafMachine2",
  python = "D:/tools/LeafMachine2/.venv_LM2/Scripts/python.exe",
  execute = TRUE
)

f <- tempfile(fileext = ".csv")
utils::write.csv(
  data.frame(
    class="leaf",
    confidence=.94,
    xmin=10, ymin=20, xmax=100, ymax=160
  ),
  f,
  row.names=FALSE
)

out <- pheno_leafmachine_import(f)
out
unlink(f)
