test_that("CR2 matches a dense calculation with weights and covariates", {
  d <- simulate_panel(10, 6, 0.4, dgp = "lognormal", seed = 3)
  set.seed(4)
  d$z <- rnorm(nrow(d))
  d$w <- runif(nrow(d), 0.5, 3)
  d$zp <- ave(d$z, d$exporter, d$importer)
  for (a in list(list(NULL, ~w), list(~ z + zp, NULL), list(~ z + zp, ~w))) {
    fit <- fit_panel(d, cvar = a[[1]], weights = a[[2]])
    v <- vcov_wz(fit, "cr2", kappa = 1.6)
    expect_lt(max(abs(v - dense_cr2(fit, 1.6))) / max(abs(v)), 1e-6)
    expect_true(is.finite(robust_estat(robust_vcov(fit), "simple")$p.value))
  }
})

test_that("multiway CR2 is the signed sum over cluster intersections", {
  d <- simulate_panel(10, 6, 0.4, dgp = "lognormal", seed = 3)
  fit <- fit_panel(d, cluster = ~ exporter + importer)
  v <- vcov_multi(fit, "cr2", kappa = 1.6)
  dense <- Reduce(`+`, lapply(cluster_partitions(fit$data), function(p) p$sign * dense_cr2(fit, 1.6, p$cl)))
  expect_lt(max(abs(v - dense)) / max(abs(v)), 1e-6)
  expect_length(suppressWarnings(summary(robust_vcov(fit)))$clusters, 2)
})

test_that("results match the validation simulations", {
  fit <- fit_panel(simulate_panel(30, 12, dgp = "poislognormal", scale = 0, seed = 26001))
  result <- summary(robust_vcov(fit))
  expect_equal(result$kappa, 1.364060673, tolerance = 0.03)
  expect_equal(result$att$std.error, 0.132456698, tolerance = 0.01)
})

test_that("the fit and the random number stream are left alone", {
  fit <- fit_panel(simulate_panel(15, 8, seed = 1))
  before <- vcov(fit)
  set.seed(5)
  expected <- runif(1)
  set.seed(5)
  rob <- robust_vcov(fit)
  robust_pretrend(rob)
  expect_identical(runif(1), expected)
  expect_identical(vcov(fit), before)
  expect_identical(coef(rob), coef(fit))
})

test_that("inputs outside the scope are refused", {
  d <- simulate_panel(15, 8, seed = 1)
  expect_error(robust_vcov(1), "jwdid fit")
  expect_error(robust_vcov(fit_panel(d, cluster = ~year)), "nested")
  expect_error(robust_estat(fit_panel(d)), "robust_vcov")
})

test_that("other fixed effects, controls and clusters are supported", {
  d <- simulate_panel(15, 8, seed = 1)
  expect_null(summary(robust_vcov(fit_panel(d, never = FALSE)))$pretrend)
  for (fe in list(NULL, ~ exporter^year)) {
    expect_true(is.finite(robust_estat(robust_vcov(fit_panel(d, fevar = fe)), "simple")$p.value))
  }
  d$pair <- pmin(d$exporter, d$importer) * 100 + pmax(d$exporter, d$importer)
  expect_equal(robust_vcov(fit_panel(d, cluster = ~pair))$robust$clusters, 105)
})

test_that("pairs observed once do not change the results", {
  d <- simulate_panel(15, 8, seed = 1)
  id <- paste(d$exporter, d$importer)
  single <- unique(id[d$first_year == 0])[1:3]
  set.seed(2)
  unbalanced <- d[sample(nrow(d), 0.8 * nrow(d)), ]
  unbalanced <- unbalanced[!paste(unbalanced$exporter, unbalanced$importer) %in% single, ]
  once <- d[id %in% single & d$trade > 0, ]
  once <- once[!duplicated(paste(once$exporter, once$importer)), ]
  a <- robust_vcov(fit_panel(unbalanced))
  b <- robust_vcov(fit_panel(rbind(unbalanced, once)))
  expect_equal(b$robust$clusters, a$robust$clusters + 3)
  expect_equal(robust_estat(b, "simple")$std.error, robust_estat(a, "simple")$std.error, tolerance = 0.01)
})

test_that("constant weights do not change the results", {
  d <- simulate_panel(10, 6, 0.4, dgp = "lognormal", seed = 3)
  d$w <- 2.5
  a <- summary(robust_vcov(fit_panel(d)))
  b <- summary(robust_vcov(fit_panel(d, weights = ~w)))
  expect_equal(b$kappa, a$kappa, tolerance = 1e-6)
  expect_equal(b$att$std.error, a$att$std.error, tolerance = 1e-6)
  expect_equal(b$pretrend$p.value, a$pretrend$p.value, tolerance = 1e-3)
})

test_that("refits only rescale the covariance", {
  d <- simulate_panel(10, 6, 0.4, dgp = "lognormal", seed = 3)
  fit <- jwdid(trade, ivar = exporter^importer, tvar = year, gvar = first_year,
    fevar = ~ exporter^year + importer^year, never = TRUE, data = d)
  a <- summary(robust_vcov(fit))
  b <- summary(robust_vcov(fit, refit = 5, cores = 1))
  ratio <- c(b$refit_ratio)
  expect_lte(ratio, 1)
  expect_equal(attr(b$refit_ratio, "refits"), 5)
  expect_equal(b$event$std.error, a$event$std.error / ratio)
  expect_equal(b$event$df, a$event$df)
  expect_equal(b$pretrend$Q, a$pretrend$Q * ratio^2)
})
