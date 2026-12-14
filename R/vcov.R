#' @import jwdid
#' @import Matrix
NULL

# Checks that m is in scope, then CR2 at the estimated kappa.
cr2_vcov <- function(m) {
  if (!inherits(m, "jwdid")) stop("object must be a jwdid fit.")
  d <- m$data
  cls <- grep("^\\.jw_cl[0-9]+$", names(d), value = TRUE)
  for (k in cls) if (anyDuplicated(unique(d[c(".jw_id", k)])$.jw_id)) stop("Units must be nested in clusters.")

  # guard against changes inside jwdid: the uncorrected sandwich must reproduce fixest's. 1% because fixest's SEs
  # use the last IRLS weights: at its default glm.tol a thin cell was off by 0.13% (vanishes at glm.tol = 1e-12)
  G <- min(vapply(cls, function(k) length(unique(d[[k]])), 1L))  # fixest's G.df = "min" for multiway
  # (variances, since a multiway diagonal can be negative; 2% on variances is 1% on SEs). Multiway errors are measured
  # against the sum of the terms' absolute variances: the signed sum can cancel to near zero
  ref <- diag(stats::vcov(m$fixest))
  v0 <- if (length(cls) > 1L) vcov_multi(m, "none") else vcov_wz(m, "none")
  own <- diag(v0) * G / (G - 1)
  sc <- if (length(cls) > 1L) Reduce(`+`, lapply(attr(v0, "multi")$v, function(x) abs(diag(x)))) * G / (G - 1) else abs(own)
  if (!isTRUE(all(abs(own - ref) < 2e-2 * sc))) stop("Cannot reproduce jwdid's standard errors; check the jwdid version.")

  # kappa_hat() draws random numbers: fix the seed, then give the user's stream back
  old <- get0(".Random.seed", globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
  set.seed(1L)
  kappa <- kappa_hat(m)
  if (kappa %in% c(0.2, 3.5)) warning("kappa_hat is at the edge of its search interval.")

  v <- if (length(cls) > 1L) vcov_multi(m, "cr2", kappa) else vcov_wz(m, "cr2", kappa = kappa)
  attr(v, "kappa") <- kappa
  v
}

#' Small-sample covariance for a jwdid fit
#'
#' Replaces the clustered covariance of a [jwdid::jwdid()] fit with the
#' bias-reduced (CR2) estimator. The coefficients do not change.
#'
#' @param object A [jwdid::jwdid()] fit. Each unit must belong to one cluster.
#' @param refit Number of parametric-bootstrap refits used to correct the
#'   standard errors for estimating the mean. Zero skips this correction.
#' @param cores Number of forked processes for the degrees of freedom and the
#'   refits. Windows uses one.
#' @param ... Arguments to [jwdid::estat()] that choose the event times used in
#'   the refit correction, such as `window`.
#'
#' @details
#' The CR2 estimator is applied to the working residuals of the Poisson fit,
#' with the fixed effects included in the leverage. The working variance is
#' proportional to `mu^kappa`, and `kappa` is estimated from the residuals.
#' Multiway clustering sums the CR2 covariances of the cluster intersections
#' with alternating signs.
#'
#' Each refit draws outcomes from the fitted means and the working variance and
#' calls [jwdid::jwdid()] again. Standard errors are divided by the ratio of
#' average standard errors to the spread of the refitted effects, when that
#' ratio is below one. Use about 100 refits when many outcomes are zero.
#'
#' @return The fit with its covariance replaced and class `robust_jwdid` added.
#'   `summary()` reports the overall effect, the event times and the joint
#'   pretrend test. [jwdid::estat()] accepts the object but uses the normal
#'   distribution; [robust_estat()] uses Satterthwaite degrees of freedom.
#'
#' @references
#' Pustejovsky, J. E. and Tipton, E. (2018). Small-sample methods for
#' cluster-robust variance estimation and hypothesis testing in fixed effects
#' models. *Journal of Business & Economic Statistics*, 36(4), 672-683.
#' \doi{10.1080/07350015.2016.1247004}
#'
#' Weidner, M. and Zylkin, T. (2021). Bias and consistency in three-way gravity
#' models. *Journal of International Economics*, 132, 103513.
#' \doi{10.1016/j.jinteco.2021.103513}
#'
#' @seealso [robust_estat()], [robust_pretrend()]
#' @examples
#' fit <- jwdid(trade, ivar = exporter^importer, tvar = year, gvar = first_year,
#'   fevar = ~ exporter^year + importer^year, never = TRUE, data = gravity)
#' rob <- robust_vcov(fit, cores = 1)
#' rob
#' summary(rob)
#' @export
robust_vcov <- function(object, refit = 0L, cores = fixest::getFixest_nthreads(), ...) {
  m <- object; v <- cr2_vcov(m); kappa <- attr(v, "kappa"); d <- m$data
  r <- if (refit > 0L) refit_ratio(m, kappa, refit, cores, parent.frame(), ...) else NULL
  if (!is.null(r)) v <- v / c(r)^2  # attributes (parts, multi) stay: df and reference draws do not depend on r
  G <- vapply(grep("^\\.jw_cl[0-9]+$", names(d), value = TRUE), function(k) length(unique(d[[k]])), 1L)
  m$vcov <- v
  m$robust <- list(kappa = kappa, clusters = unname(G), refit_ratio = r, cores = cores)
  class(m) <- c("robust_jwdid", class(m))
  m
}

# Leverage-corrected cluster-robust covariance for a jwdid (PPML ETWFE) fit.
#
# PPML at convergence is weighted least squares with weights mu. Following
# Kauermann & Carroll (2001) as adapted by Weidner & Zylkin (2021, Sec. 3.3-3.4),
# each cluster's working residuals u* = (y - mu) / sqrt(mu) are inflated by
# (I - H_cc)^(-1/2), where H_cc is the cluster's leverage block on all
# parameters: treatment cells, exporter-year and importer-year fixed effects,
# and the pair fixed effects (handled exactly by within-pair projection, with a
# Moore-Penrose inverse because u* is orthogonal to sqrt(mu) within each pair).
#
# vcov_wz(m) returns the cell covariance; put it in m$vcov and call estat().
# method = "none" reproduces the uncorrected sandwich (no G/(G-1) factor).
#
# kappa sets the working variance Var(y) ∝ mu^kappa (Pustejovsky & Tipton 2018,
# eqs. 7-8). In the sqrt(mu)-scaled space this is Phi = diag(mu^(kappa - 1)):
# kappa = 1 is Poisson (Phi = I), kappa = 2 a constant coefficient of variation.
# kappa_hat(m) estimates it from (y - mu)^2 ~ mu^kappa.
#
# Probability weights omega (jwdid's weights =): the IRLS weight is omega * mu, so every mu above becomes
# omega * mu, u* = sqrt(omega) (y - mu) / sqrt(mu), and Phi = diag(omega * mu^(kappa - 1)), since the weights
# do not change Var(y). omega = 1 gives the unweighted formulas.

# Weighted FE demeaning of the columns of a sparse X, `by` columns at a time into one dense matrix, then times
# `scale` (a vector over rows): no full dense copy of X and no second n x K copy for the scaled result (each
# column is demeaned on its own, so the values are those of one demean() call on as.matrix(X)).
demean_cols <- function(X, ff, wts, tol, scale = NULL, by = 32L) {
  out <- matrix(0, nrow(X), ncol(X), dimnames = list(NULL, colnames(X)))
  for (b in split(seq_len(ncol(X)), ceiling(seq_len(ncol(X)) / by))) {
    x <- fixest::demean(as.matrix(X[, b, drop = FALSE]), f = ff, weights = wts, tol = tol, iter = 1e5, notes = FALSE, im_confident = TRUE)
    out[, b] <- if (is.null(scale)) x else x * scale
    rm(x); invisible(gc(FALSE, full = FALSE))  # each block leaves n x by temporaries: collect them now
  }
  out
}

vcov_wz <- function(m, method = c("cr2", "none"), kappa = 1, tol = 1e-8, cl = m$data$.jw_cl1) {  # cl: one partition
  method <- match.arg(method)
  d <- m$data
  b <- m$coefficients
  mu <- as.numeric(stats::fitted(m$fixest)); om <- d$.jw_w; wm <- om * mu
  w <- sqrt(wm)
  ustar <- om * (d$.jw_y - mu) / w
  pair <- d$.jw_id
  fes <- grep("^\\.jw_fe[0-9]+$", names(d), value = TRUE)

  X <- jwdid:::jw_design_matrix(d, names(b), m$design)  # n x K, sparse: cells, and with cvar all covariate terms
  # cells partialled out of all fixed effects (weighted): the FWL regressors for b
  ff <- d[c(".jw_id", ".jw_t", fes)]
  Xs <- demean_cols(X, ff, wm, 1e-10, w)
  bread <- solve(crossprod(Xs))

  if (method == "cr2") {
    # Z = [cells, exporter-year, importer-year], demeaned within pair (weighted), times sqrt(mu)
    D <- do.call(cbind, lapply(c(".jw_t", fes), function(f) Matrix::fac2sparse(factor(d[[f]]), drop.unused.levels = TRUE) |> Matrix::t()))
    Z <- cbind(X, D)
    sw <- rowsum(wm, pair)
    zbar <- Matrix::Diagonal(x = 1 / as.vector(sw)) %*% (Matrix::fac2sparse(factor(pair)) %*% (wm * Z))
    Zs <- w * (Z - zbar[as.integer(factor(pair)), , drop = FALSE])
    zz <- Matrix::colSums(wm * Z^2); rm(Z, zbar, D); invisible(gc(FALSE, full = FALSE))  # P x P steps follow: free what we can
    A <- as.matrix(Matrix::crossprod(Zs))
    # unit-length columns first: H does not change, and the rank cutoff no longer depends on country size
    sc <- diag(A); sc <- ifelse(sc > 1e-12 * zz, 1 / sqrt(sc), 0)
    # Factor R with R R' a generalized inverse of A, from a pivoted Cholesky: H = Zs G Zs' is the same for every
    # generalized inverse G. eigen() was much slower here: A is rank deficient, and LAPACK's eigenvectors are slow
    # for the cluster of eigenvalues near zero (207 countries did not finish in 1.5 h).
    ch <- suppressWarnings(chol(sc * A * rep(sc, each = length(sc)), pivot = TRUE, tol = tol)); rm(A)
    k <- seq_len(attr(ch, "rank")); piv <- attr(ch, "pivot")
    R <- matrix(0, length(sc), length(k)); R[piv[k], ] <- backsolve(ch[k, k, drop = FALSE], diag(length(k)))
    rm(ch); invisible(gc(FALSE, full = FALSE))
    R <- sc * R
    phi <- if (length(kappa) == length(mu)) kappa else om * mu^(kappa - 1)  # a vector kappa is Phi itself
    phi <- phi / exp(mean(log(phi)))  # scale is irrelevant
    rows <- split(seq_len(nrow(d)), cl)
    # With Z the rows of Zs, H_cd = Z_c Ai Z_d' and H Phi H = Z W Z' outside the pair fixed effects. Z_c has few
    # nonzero columns, so a cluster needs only those rows and columns of Ai and W: no n x rank matrix is formed.
    Ai <- tcrossprod(R)
    W <- Ai %*% as.matrix(Matrix::crossprod(Zs, phi * Zs)) %*% Ai; invisible(gc(FALSE, full = FALSE))
    # Z' with the observations sorted by cluster, so a cluster is a run of columns read straight from the slots:
    # Zt[, r] per cluster costs O(n) each, quadratic in the clusters (9 of the 11 minutes at 207 countries)
    nr <- lengths(rows); last <- cumsum(nr)
    Zt <- Matrix::t(Zs)[, unlist(rows, use.names = FALSE), drop = FALSE]; zp <- Zt@p
    rm(Zs)
    blocks <- lapply(seq_along(rows), function(i) {
      r <- rows[[i]]; a <- last[i] - nr[i]; j <- seq.int(zp[a + 1L] + 1L, length.out = zp[last[i] + 1L] - zp[a + 1L])
      zi <- Zt@i[j] + 1L; cols <- sort(unique(zi))
      Zc <- matrix(0, nr[i], length(cols)); Zc[cbind(rep(seq_len(nr[i]), diff(zp[(a + 1L):(last[i] + 1L)])), match(zi, cols))] <- Zt@x[j]
      Ac <- Ai[cols, cols, drop = FALSE]
      n <- length(r); ph <- phi[r]; pr <- pair[r]
      # pair fixed effects: orthonormal column sqrt(mu)/||sqrt(mu)|| per pair (pairs nest in clusters)
      E <- vapply(unique(pr), function(p) ifelse(pr == p, w[r], 0) / sqrt(sum(wm[r][pr == p])), numeric(n))
      E <- matrix(E, n)
      mz <- crossprod(Zc, ph * E)  # Z' Phi E for this cluster's pairs (E is zero elsewhere)
      H <- Zc %*% tcrossprod(Ac, Zc) + tcrossprod(E); QmE <- Zc %*% Ac %*% tcrossprod(mz, E)
      UMU <- Zc %*% tcrossprod(W[cols, cols, drop = FALSE], Zc) + QmE + t(QmE) + E %*% (colSums(ph * E^2) * t(E))
      Mc <- diag(ph, n) - H * rep(ph, each = n) - ph * H + UMU  # [(I-H) Phi (I-H)']_cc
      sp <- sqrt(ph)
      ev <- eigen(sp * Mc * rep(sp, each = n), symmetric = TRUE)
      ok <- ev$values > 1e-10 * max(ev$values, ph^2)  # drops a cluster fitted exactly (Mc = 0 up to rounding)
      Bh <- ev$vectors[, ok, drop = FALSE] %*% (t(ev$vectors[, ok, drop = FALSE]) / sqrt(ev$values[ok]))
      list(r = r, Z = Zc, cols = cols, A = sp * Bh * rep(sp, each = n), E = E, mz = mz, ph = ph, Mc = Mc)
    }); names(blocks) <- names(rows)
    ustar <- unlist(lapply(blocks, function(k) drop(k$A %*% ustar[k$r])), use.names = FALSE)[
      order(unlist(rows, use.names = FALSE))]
  }

  s <- rowsum(Xs * ustar, cl)
  v <- bread %*% crossprod(s) %*% bread
  dimnames(v) <- list(names(b), names(b))
  if (method == "cr2") attr(v, "parts") <- list(Xs = Xs, bread = bread, blocks = blocks,
    Ai = Ai, W = W, R = R, G = bread %*% crossprod(Xs, phi * Xs) %*% bread, phi = phi, kappa = kappa)
  v
}
