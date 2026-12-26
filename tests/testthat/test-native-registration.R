test_that("registered native symbols work and string lookup is disabled", {
  present <- matrix(c(TRUE, FALSE, TRUE, TRUE), ncol = 2L)
  routine <- getDLLRegisteredRoutines("fastphylosig")$.Call[[
    "_fastphylosig_group_na_masks_cpp"]]
  expect_s3_class(routine, "NativeSymbolInfo")
  expected <- fastphylosig:::group_na_masks_cpp(present)
  expect_identical(.Call(routine, present), expected)
  expect_error(.Call("_fastphylosig_group_na_masks_cpp", present,
                     PACKAGE = "fastphylosig"))
})
