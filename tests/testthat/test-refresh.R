test_that("zero-weight endpoints do not determine combined significance", {
  expect_equal(OmniP(c(0, 0.4, 1), c(0, 1, 0)), 0.4)
  expect_error(OmniP(0.4, 0), "weights")
  expect_error(OmniP(c(0.2, 0.4), c(-1, 1)), "weights")
})
