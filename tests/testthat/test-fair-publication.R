test_that("FAIR audit is evidence based rather than a certification", {
  e <- pheno_experiment("d")
  a <- pheno_fair_audit(e)
  expect_true(all(c("principle","evidence","status","recommendation")%in%names(a)))
  expect_true(any(a$status=="incomplete"))
  e$metadata$doi <- "10.1234/demo"
  expect_equal(pheno_fair_audit(e)$status[pheno_fair_audit(e)$principle=="F1"],"pass")
})

test_that("privacy audit flags local paths and contact strings", {
  e <- pheno_experiment("d",root="C:/Users/name/project",metadata=list(contact="name@example.org"))
  q <- pheno_privacy_audit(e)
  expect_true(q$detected[q$check=="email"])
  expect_true(q$detected[q$check=="absolute_windows_path"])
  expect_true(is.list(pheno_publish_check(e)))
})
