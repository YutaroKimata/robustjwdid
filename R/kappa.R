# kappa_hat: estimate kappa in Var(y) ∝ mu^kappa from the PPML residuals.
# Solves sum_i (u*_i^2 - phi d_i(kappa)) log(mu_i) = 0,
# with u* = (y - mu)/sqrt(mu), phi profiled out and d_i(kappa) = [(I-H) Phi (I-H)']_ii,
# the expected squared residual under the working model. Without this, residuals shrunk
# by leverage pull kappa toward 1. d_i is estimated with R Gaussian
# draws: (I-H) Phi^(1/2) z is a weighted FE demean plus a projection on the cells.
kappa_hat <- function(m, R = 50L, interval = c(0.2, 3.5)) {
  mu <- as.numeric(stats::fitted(m$fixest)); y <- m$data$.jw_y; om <- m$data$.jw_w
  d <- m$data; w <- sqrt(om * mu); u2 <- om * (y - mu)^2 / mu; z0 <- log(mu) - mean(log(mu))
  ff <- d[c(".jw_id", ".jw_t", grep("^\\.jw_fe[0-9]+$", names(d), value = TRUE))]
  dm <- function(M) fixest::demean(M, f = ff, weights = om * mu, tol = 1e-8, iter = 1e5, notes = FALSE, im_confident = TRUE)
  X <- jwdid:::jw_design_matrix(d, names(m$coefficients), m$design)
  Xdd <- demean_cols(X, ff, om * mu, 1e-8); rm(X)
  Xw <- Xdd * (om * mu); XtX <- crossprod(Xdd, Xw)
  ok <- abs(diag(XtX)) > 0; if (!all(ok)) { Xdd <- Xdd[, ok, drop = FALSE]; Xw <- Xw[, ok, drop = FALSE] }
  XtXi <- MASS::ginv(XtX[ok, ok, drop = FALSE])
  Z <- matrix(stats::rnorm(length(mu) * R), ncol = R)
  f <- function(k) {
    phi <- om * mu^(k - 1); phi <- phi / exp(mean(log(phi)))
    V <- dm(sqrt(phi) * Z / w)
    P <- w * (V - Xdd %*% (XtXi %*% crossprod(Xw, V)))
    dd <- rowMeans(P^2); rm(V, P); invisible(gc(FALSE, full = FALSE))  # n x R temporaries per evaluation
    sum((u2 - sum(u2) / sum(dd) * dd) * z0)
  }
  lo <- f(interval[1]); hi <- f(interval[2])
  if (sign(lo) == sign(hi)) return(if (abs(lo) < abs(hi)) interval[1] else interval[2])
  stats::uniroot(f, interval, f.lower = lo, f.upper = hi, tol = 0.005)$root
}
