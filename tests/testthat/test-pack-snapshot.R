test_that("portable bundle opens without rebuilding analysis", {
  e <- pheno_experiment("demo","Demo",tables=list(traits=data.frame(x=1:3)))
  p <- tempfile("pack_")
  pheno_pack(e,p,"analysis")
  expect_true(file.exists(file.path(p,"README.md")))
  expect_true(file.exists(file.path(p,"tables","traits.rds")))
  z <- pheno_pack_open(p)
  expect_s3_class(z,"pheno_experiment")
  expect_equal(z$study,"demo")
})

test_that("snapshot diff detects stable and changed states", {
  e <- pheno_experiment("d")
  a <- pheno_snapshot(e,"a"); b <- pheno_snapshot(e,"b")
  expect_equal(pheno_diff(a,b)$summary$added,0)
  expect_equal(pheno_diff(a,b)$summary$removed,0)
  expect_equal(pheno_diff(a,b)$summary$changed,0)
})

test_that("snapshot diff detects file tampering", {
  # WHY: a diff that always reports zero changes would silently accept
  # modified registered files; tampering must surface as changed > 0.
  dir <- tempfile("snapfix_"); dir.create(dir)
  f <- file.path(dir,"leaf.csv")
  write.csv(data.frame(day=1:3,value=c(10,20,30)),f,row.names=FALSE)
  e <- pheno_file_register(pheno_experiment("t1",root=dir),f,type="raw")
  a <- pheno_snapshot(e,"a")
  write.csv(data.frame(day=1:3,value=c(10,99,30)),f,row.names=FALSE)
  b <- pheno_snapshot(e,"b")
  expect_equal(pheno_diff(a,b)$summary$changed,1)
})
