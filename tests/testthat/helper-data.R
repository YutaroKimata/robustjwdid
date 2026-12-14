# Three-way gravity panel with staggered treatment and no treatment effect.
# pre_slope adds a linear trend for treated pairs, zero in the year before treatment.
simulate_panel <- function(N, T, share_treated = 0.3, dgp = c("poisson", "lognormal", "poislognormal"),
                           scale = 2, seed = NULL, pre_slope = 0) {
  dgp <- match.arg(dgp)
  if (!is.null(seed)) set.seed(seed)
  d <- expand.grid(year = seq_len(T), importer = seq_len(N), exporter = seq_len(N))[3:1]
  d <- d[d$exporter != d$importer, ]
  exporter_year <- matrix(rnorm(N * T, sd = 0.5), N, T)
  importer_year <- matrix(rnorm(N * T, sd = 0.5), N, T)
  pair <- matrix(rnorm(N * N), N, N)
  pair[lower.tri(pair)] <- t(pair)[lower.tri(pair)]
  adopt <- matrix(0L, N, N)
  pairs <- N * (N - 1) / 2
  adopt[lower.tri(adopt)] <- ifelse(runif(pairs) < share_treated, sample(3:T, pairs, replace = TRUE), 0L)
  adopt <- adopt + t(adopt)
  d$first_year <- adopt[cbind(d$exporter, d$importer)]
  mu <- exp(scale + exporter_year[cbind(d$exporter, d$year)] + importer_year[cbind(d$importer, d$year)] +
    pair[cbind(d$exporter, d$importer)] + ifelse(d$first_year > 0, pre_slope * (d$year - d$first_year + 1), 0))
  noise <- if (dgp == "poisson") 1 else exp(rnorm(nrow(d), -0.5, 1))
  d$trade <- if (dgp == "lognormal") mu * noise else rpois(nrow(d), mu * noise)
  d
}

fit_panel <- function(data, ..., fevar = ~ exporter^year + importer^year, never = TRUE) {
  suppressMessages(jwdid(trade, ivar = exporter^importer, tvar = year, gvar = first_year,
    fevar = fevar, never = never, data = data, ...))
}
