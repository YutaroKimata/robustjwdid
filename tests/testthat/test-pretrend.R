test_that("draws reproduce the covariance of the working model", {
  fit <- fit_panel(simulate_panel(20, 8, seed = 3))
  v <- cr2_vcov(fit)
  p <- attr(v, "parts")
  event <- estat(fit, "event")
  C <- attr(event, "gradient")[event$event < -1, ]
  set.seed(1)
  draws <- wald_draws(v, C, 4000)
  target <- diag(C %*% p$bread %*% crossprod(p$Xs, p$phi * p$Xs) %*% p$bread %*% t(C))
  expect_lt(max(abs(diag(cov(t(draws$z))) / target - 1)), 0.12)
  expect_lt(max(abs(diag(apply(draws$V, 1:2, mean)) / target - 1)), 0.12)
})

test_that("the joint test finds a trend and agrees with the t test for one lead", {
  rob <- robust_vcov(fit_panel(simulate_panel(20, 8, seed = 3)))
  event <- robust_estat(rob, "event")
  expect_lt(abs(robust_pretrend(rob, from = -2)$p.value - event$p.value[event$event == -2]), 0.05)
  trend <- robust_vcov(fit_panel(simulate_panel(20, 8, scale = 5, pre_slope = 0.2, seed = 3)))
  expect_lt(robust_pretrend(trend, from = -5)$p.value, 0.01)
})

test_that("the joint test agrees across functions and needs leads", {
  rob <- robust_vcov(fit_panel(simulate_panel(15, 8, seed = 1)))
  test <- robust_pretrend(rob)
  expect_identical(summary(rob)$pretrend, test)
  expect_identical(attr(robust_estat(rob, "event", pretrend = TRUE), "pretrend"), test)
  expect_error(robust_pretrend(rob, from = 0), "leads")
  expect_null(summary(rob, from = 0)$pretrend)
})
