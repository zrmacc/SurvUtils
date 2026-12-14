test_that("events at zero are counted once", {
  d <- data.frame(time = c(0, 1, 1), status = c(1, 1, 0))
  tab <- TabulateKM(d)
  expect_equal(tab$time, c(0, 1))
  expect_equal(tab$surv, c(2/3, 1/3))
  d$status[3] <- 2
  expect_error(TabulateKM(d), "binary")
})
