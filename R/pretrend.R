#' Joint pretrend test
#'
#' Tests jointly that the effects before the baseline are zero, with a Wald
#' statistic that uses the CR2 covariance.
#'
#' @param object A [robust_vcov()] fit estimated with `never = TRUE`.
#' @param from First event time to test.
#' @param R Number of simulation draws.
#' @param ... Further arguments to [jwdid::estat()], such as `subset`.
#'
#' @details
#' The p-value compares the statistic with draws of the same statistic under
#' the working model. The draws use a fixed seed, so repeated calls agree, and
#' leave the random number stream of the session unchanged.
#'
#' @return A data frame with the first and last event time tested, their number
#'   `leads`, the statistic `Q` and `p.value`.
#'
#' @seealso [robust_vcov()], [robust_estat()]
#' @examples
#' fit <- jwdid(trade, ivar = exporter^importer, tvar = year, gvar = first_year,
#'   fevar = ~ exporter^year + importer^year, never = TRUE, data = gravity)
#' rob <- robust_vcov(fit, cores = 1)
#' robust_pretrend(rob)
#' robust_pretrend(rob, from = -5)
#' @export
robust_pretrend <- function(object, from = -Inf, R = 1999L, ...) {
  if (!inherits(object, "robust_jwdid")) stop("object must come from robust_vcov().")
  if (!object$never) stop("The pretrend test needs a jwdid fit with never = TRUE.")
  out <- joint_pretrend(object, object$vcov, from, R, ...)
  if (is.null(out)) stop("No estimable leads from `from` on.")
  out
}

# Reference distribution of the pretrend Wald statistic.
# In the linearized PPML model, scaled errors e ~ N(0, Phi) give contrasts z = C bread Xs' e and cluster
# scores s_c = C bread Xs_c' A_c [(I - H) e]_c, so each draw of Q = z' (sum_c s_c s_c')^-1 z is linear
# algebra: nothing is re-estimated. Returns a list of z (q x R) and V (q x q x R).
wald_draws <- function(v, C, R = 1999L) {
  p <- attr(v, "parts"); q <- nrow(C); G <- length(p$blocks)
  n <- max(50, 2e9 / (8 * G * q))  # draws per batch: keeps the stored scores below 2 GB
  b <- lapply(split(seq_len(R), ceiling(seq_len(R) / n)), function(r) wald_batch(p, C, length(r)))
  list(z = do.call(cbind, lapply(b, `[[`, "z")), V = array(unlist(lapply(b, `[[`, "V")), c(q, q, R)))
}
wald_batch <- function(p, C, R, e0 = NULL) {  # e0: given scaled errors (n x R), for multiway
  XB <- tcrossprod(C %*% p$bread, p$Xs); q <- nrow(C)  # q x n, once
  z <- matrix(0, q, R); Ze <- matrix(0, nrow(p$Ai), R); s <- Fz <- vector("list", length(p$blocks))
  for (i in seq_along(p$blocks)) {
    k <- p$blocks[[i]]; r <- k$r
    if (is.null(e0)) {
      e <- matrix(stats::rnorm(length(r) * R), length(r))
      e <- sqrt(k$ph) * e
    } else e <- e0[r, , drop = FALSE]
    X <- XB[, r, drop = FALSE]; Fc <- X %*% k$A
    z <- z + X %*% e; Ze[k$cols, ] <- Ze[k$cols, ] + crossprod(k$Z, e)
    s[[i]] <- Fc %*% e - (Fc %*% k$E) %*% crossprod(k$E, e); Fz[[i]] <- Fc %*% k$Z
    if (i %% 250L == 0L) invisible(gc(FALSE, full = FALSE))  # free this block's temporaries
  }
  U <- p$Ai %*% Ze; rm(Ze)
  V <- matrix(0, q * q, R); i1 <- rep(seq_len(q), q); i2 <- rep(seq_len(q), each = q)
  for (i in seq_along(p$blocks)) {
    si <- s[[i]] - Fz[[i]] %*% U[p$blocks[[i]]$cols, , drop = FALSE]
    V <- V + si[i1, , drop = FALSE] * si[i2, , drop = FALSE]
    if (i %% 250L == 0L) invisible(gc(FALSE, full = FALSE))  # q^2 x R temporaries per cluster
  }
  list(z = z, V = V)
}
wald_q <- function(d, shift = 0, j = seq_len(nrow(d$z))) vapply(seq_len(ncol(d$z)), function(r) {
  z <- d$z[j, r] + shift; sum(z * solve(d$V[j, j, r], z)) }, numeric(1))

# Joint test that all leads from `from` on are zero, given the CR2 covariance v. NULL if there are none.
# ... goes to estat(), e.g. subset for a balanced panel of cohorts.
joint_pretrend <- function(m, v, from = -Inf, R = 1999L, ...) {
  es <- estat(m, "event", ...); C <- attr(es, "gradient")
  k <- es$event < -m$gap * m$anticipation & es$event >= from & rowSums(abs(C)) > 0  # all-zero rows: cells dropped as collinear
  if (!any(k)) return(NULL)
  C <- C[k, , drop = FALSE]; b <- es$estimate[k]
  old <- get0(".Random.seed", globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
  set.seed(1L)
  Q <- sum(b * solve(C %*% v %*% t(C), b))
  if (!is.null(attr(v, "multi")) && min(eigen(C %*% v %*% t(C), TRUE, only.values = TRUE)$values) <= 0)
    warning("Multiway CR2 covariance of the leads is not positive definite; the simulated p-value uses the same statistic.")
  data.frame(from = min(es$event[k]), to = max(es$event[k]), leads = length(b), Q = Q,
    p.value = (1 + sum(wald_q(if (is.null(attr(v, "multi"))) wald_draws(v, C, R) else wald_draws_multi(m, v, C, R)) >= Q)) / (R + 1))
}
