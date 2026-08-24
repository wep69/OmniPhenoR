test_that("query works for data frames and experiment tables", {
  d <- data.frame(trt=c("A","A","B"),value=1:3)
  expect_equal(nrow(pheno_query(d,trt="A")),2)
  e <- pheno_experiment("d",tables=list(traits=d))
  expect_equal(pheno_query(e,"traits",trt="B")$value,3)
  expect_equal(nrow(pheno_query(d)),3)
})

test_that("JSON round trip is optional and JSON-LD is discovery metadata", {
  skip_if_not_installed("jsonlite")
  e <- pheno_experiment("d","Dataset")
  j <- pheno_to_json(e)
  expect_true(grepl("experiment_id",j))
  z <- pheno_from_json(j)
  expect_s3_class(z,"pheno_experiment")
  ld <- pheno_to_jsonld(e)
  expect_true(grepl("Dataset",ld))
})
