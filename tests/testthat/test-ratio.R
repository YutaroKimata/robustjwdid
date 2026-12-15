test_that("cr2_ratio() matches simulated CR2 when a pair is alone in its cohort", {
  d <- simulate_panel(12, 8, 0.4, dgp = "lognormal", seed = 3)
  last <- d$first_year == 8
  d$first_year[last & paste(d$exporter, d$importer) != paste(d$exporter, d$importer)[last][1]] <- 7
  fit <- fit_panel(d)
  v <- cr2_vcov(fit)
  event <- estat(fit, "event")
  C <- attr(event, "gradient")[event$event != -1, ]
  ratio <- cr2_ratio(v, C)
  expect_lt(min(ratio), 0.5)
  set.seed(1)
  draws <- wald_draws(v, C, 4000)
  expect_lt(max(abs(rowMeans(apply(draws$V, 3, diag)) / rowSums((C %*% attr(v, "parts")$G) * C) - ratio)), 0.1)
})
