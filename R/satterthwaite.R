# E[V_CR2] / V of each row of C under the working model: below 1 where a cluster is partly fitted exactly.
cr2_ratio <- function(v, C) {
  mu <- attr(v, "multi")
  if (!is.null(mu)) return(Reduce(`+`, Map(function(v, s) s * cr2_ratio(v, C), mu$v, mu$sign)))
  p <- attr(v, "parts"); XB <- tcrossprod(C %*% p$bread, p$Xs); ev <- numeric(nrow(C))
  for (k in p$blocks) { Fc <- XB[, k$r, drop = FALSE] %*% k$A; ev <- ev + rowSums((Fc %*% k$Mc) * Fc) }
  ifelse(rowSums(C != 0) > 0, ev / rowSums((C %*% p$G) * C), 1)
}

# Satterthwaite degrees of freedom of each row of C (Pustejovsky & Tipton 2018) under the working model
# Phi = diag(mu^(kappa - 1)), with one pass over the clusters for all rows. NA for all-zero rows.
# With F_c = g C bread Xs_c' A_c and K_cd = F_c [(I-H) Phi (I-H)']_cd F_d', eta = 1 / sum_cd K_cd^2.
# K_cc uses the stored block Mc. For c != d, with a_c = F_c Z_c, b_c = F_c E_c (Z' Phi E)_c' - F_c Phi_c Z_c,
#   K_cd = a_c W a_d' + a_c Ai b_d' + b_c Ai a_d'   (Ai, W: see vcov_wz()).
satt_df <- function(v, C, chunk = 1000L, cores = 1L) {  # cores: rows of C in parallel (forked; same numbers)
  p <- attr(v, "parts"); G <- length(p$blocks); ok <- rowSums(C != 0) > 0
  out <- rep(NA_real_, nrow(C)); if (!any(ok)) return(out)
  C <- C[ok, , drop = FALSE]; J <- nrow(C)
  g <- 1 / sqrt(rowSums((C %*% p$G) * C))
  XD <- tcrossprod(g * (C %*% p$bread), p$Xs)  # J x n
  nc <- vapply(p$blocks, function(k) length(k$cols), 1L); end <- cumsum(nc)
  AV <- BV <- matrix(0, J, sum(nc)); denom <- numeric(J)
  for (i in seq_len(G)) {
    k <- p$blocks[[i]]; Fc <- XD[, k$r, drop = FALSE] %*% k$A
    denom <- denom + 2 * rowSums((Fc %*% k$Mc) * Fc)^2
    j <- (end[i] - nc[i] + 1L):end[i]
    AV[, j] <- Fc %*% k$Z; BV[, j] <- tcrossprod(Fc %*% k$E, k$mz) - Fc %*% (k$ph * k$Z)
  }
  ii <- rep(seq_len(G), nc); jj <- unlist(lapply(p$blocks, `[[`, "cols"), use.names = FALSE)
  off <- function(h) {  # adds the cross-cluster terms to row h's denominator, in the same order as before
    La <- Matrix::sparseMatrix(i = ii, j = jj, x = AV[h, ], dims = c(G, nrow(p$Ai)))
    Lb <- Matrix::sparseMatrix(i = ii, j = jj, x = BV[h, ], dims = c(G, nrow(p$Ai)))
    tLa <- Matrix::t(La); tLb <- Matrix::t(Lb); s <- denom[h]
    for (a in split(seq_len(G), ceiling(seq_len(G) / chunk))) {
      ca <- La[a, , drop = FALSE]
      K <- as.matrix((ca %*% p$W + Lb[a, , drop = FALSE] %*% p$Ai) %*% tLa + (ca %*% p$Ai) %*% tLb)
      K[cbind(seq_along(a), a)] <- 0
      s <- s + 2 * sum(K^2)
      invisible(gc(FALSE, full = FALSE))
    }
    s
  }
  r <- if (cores > 1L && .Platform$OS.type != "windows") parallel::mclapply(seq_len(J), off, mc.cores = cores) else lapply(seq_len(J), off)
  if (!all(vapply(r, is.numeric, TRUE))) stop("Degrees of freedom failed in a parallel worker: ", Filter(Negate(is.numeric), r)[[1]])
  out[ok] <- 2 / unlist(r)
  out
}
