test_that("rds and csv storage round-trip", {
  d <- data.frame(id=c("a","b"), value=c(1.2,3.4))
  r <- tempfile(fileext=".rds"); pheno_table_write(d,r,"rds")
  expect_equal(pheno_table_read(r,"rds"), d)
  c <- tempfile(fileext=".csv"); pheno_table_write(d,c,"csv")
  expect_equal(nrow(pheno_table_read(c,"csv")), 2)
  expect_s3_class(pheno_storage("memory"), "pheno_storage")
})

test_that("schema validation and migration are explicit", {
  s <- pheno_schema(c(id="character",value="numeric"))
  d <- data.frame(id="a",value=1)
  q <- pheno_schema_validate(d,s$fields,s$required)
  expect_true(all(q$valid))
  bad <- pheno_schema_validate(data.frame(id=1),s$fields,s$required)
  expect_true(any(!bad$valid))
  e <- pheno_migrate(pheno_experiment("d"),"0.6")
  expect_equal(e$schema_version,"0.6")
})
