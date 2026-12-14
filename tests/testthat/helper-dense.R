# CR2 covariance from the full weighted hat matrix, without shortcuts.
dense_cr2 <- function(fit, kappa, cluster = fit$data$.jw_cl1) {
  d <- fit$data
  n <- nrow(d)
  mu <- as.numeric(fitted(fit))
  w <- d$.jw_w * mu
  x <- as.matrix(jwdid:::jw_design_matrix(d, names(coef(fit)), fit$design))
  fe <- do.call(cbind, lapply(c(".jw_id", ".jw_t", ".jw_fe1", ".jw_fe2"), function(f) {
    model.matrix(~ factor(d[[f]]) - 1)
  }))
  full <- sqrt(w) * cbind(x, fe)
  s <- svd(full / rep(sqrt(colSums(full^2)), each = n))
  u <- s$u[, s$d > 1e-9 * max(s$d), drop = FALSE]
  m <- diag(n) - tcrossprod(u)

  fe <- sqrt(w) * fe
  x <- sqrt(w) * x
  x <- x - fe %*% MASS::ginv(crossprod(fe)) %*% crossprod(fe, x)
  phi <- d$.jw_w * mu^(kappa - 1)
  omega <- m %*% (phi * t(m))
  residual <- d$.jw_w * (d$.jw_y - mu) / sqrt(w)
  scores <- t(vapply(split(seq_len(n), cluster), function(i) {
    root <- sqrt(phi[i])
    e <- eigen(root * omega[i, i] * rep(root, each = length(i)), symmetric = TRUE)
    keep <- e$values > 1e-10 * max(e$values, phi[i]^2)
    b <- e$vectors[, keep] %*% (t(e$vectors[, keep]) / sqrt(e$values[keep]))
    drop(crossprod(x[i, , drop = FALSE], (root * b * rep(root, each = length(i))) %*% residual[i]))
  }, numeric(ncol(x))))
  bread <- solve(crossprod(x))
  bread %*% crossprod(scores) %*% bread
}
