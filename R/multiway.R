# Multiway clustering (jwdid's cluster = ~ a + b): CR2 on every partition of the Cameron-Gelbach-Miller
# inclusion-exclusion, V = sum_S s_S V_S with s_S = (-1)^(|S|+1).
# Units must nest in every partition. With one clustering dimension nothing here is used.

# Partitions: one cluster id vector per nonempty subset S of the dimensions (the intersection of S's clusters).
cluster_partitions <- function(d) {
  k <- grep("^\\.jw_cl[0-9]+$", names(d), value = TRUE)
  S <- unlist(lapply(seq_along(k), function(j) utils::combn(k, j, simplify = FALSE)), recursive = FALSE)
  lapply(S, function(s) list(cl = as.integer(interaction(d[s], drop = TRUE)), sign = (-1)^(length(s) + 1L)))
}

# Combined covariance; attr "multi" keeps each partition's vcov_wz() (with its parts) and sign.
vcov_multi <- function(m, method = c("cr2", "none"), kappa = 1) {
  P <- cluster_partitions(m$data)
  vs <- lapply(P, function(p) vcov_wz(m, method, kappa, cl = p$cl)); sg <- vapply(P, `[[`, 1, "sign")
  v <- Reduce(`+`, Map(`*`, sg, lapply(vs, function(x) { attributes(x) <- attributes(x)["dim"]; x })))
  dimnames(v) <- dimnames(vs[[1]])
  attr(v, "multi") <- list(v = vs, sign = sg)
  v
}

# Sigma = (I - H) Phi (I - H)' applied to the columns of V (scaled space): weighted fixed-effect demeaning, then
# the projection on the cells and covariates, twice.
sigma_apply <- function(m, p, V) {
  d <- m$data; mu <- as.numeric(stats::fitted(m$fixest)); wm <- d$.jw_w * mu; w <- sqrt(wm)
  ff <- d[c(".jw_id", ".jw_t", grep("^\\.jw_fe[0-9]+$", names(d), value = TRUE))]
  M <- function(V) { A <- w * fixest::demean(as.matrix(V) / w, f = ff, weights = wm, tol = 1e-10, iter = 1e5,
    notes = FALSE, im_confident = TRUE); A - p$Xs %*% (p$bread %*% crossprod(p$Xs, A)) }
  M(p$phi * M(V))
}

# Satterthwaite df of each row of C for the combined covariance: eta = (sum_S s_S)^2 / sum_ST s_S s_T sum_cd K_cd^2.
# Within a partition the sum comes from satt_df(); across partitions from Gamma_T' Sigma Gamma_S, with Sigma applied to
# the partition with fewer clusters.
satt_df_multi <- function(m, v, C, cores = 1L) {
  mu <- attr(v, "multi"); vs <- mu$v; sg <- mu$sign; ok <- rowSums(C != 0) > 0
  out <- rep(NA_real_, nrow(C)); if (!any(ok)) return(out)
  C <- C[ok, , drop = FALSE]; J <- nrow(C); n <- nrow(m$data)
  p1 <- attr(vs[[1]], "parts"); g <- 1 / sqrt(rowSums((C %*% p1$G) * C)); XD <- tcrossprod(g * (C %*% p1$bread), p1$Xs)
  denom <- Reduce(`+`, Map(function(v, s) s^2 / satt_df(v, C, cores = cores), vs, sg))  # within partitions: 1 / eta_S = sum K^2
  # Gamma_S: n x G_S per row of C, column c = F_c' on cluster c's rows
  gam <- lapply(vs, function(v) { b <- attr(v, "parts")$blocks
    Fc <- lapply(b, function(k) XD[, k$r, drop = FALSE] %*% k$A)
    lapply(seq_len(J), function(h) Matrix::sparseMatrix(i = unlist(lapply(b, `[[`, "r")),
      j = rep(seq_along(b), vapply(b, function(k) length(k$r), 1L)), x = unlist(lapply(Fc, function(f) f[h, ])), dims = c(n, length(b)))) })
  G <- vapply(gam, function(x) ncol(x[[1]]), 1L); o <- order(G)
  for (a in seq_along(o)[-length(o)]) { S <- o[a]
    SG <- sigma_apply(m, p1, do.call(cbind, gam[[S]]))  # all rows of C at once: n x (J G_S)
    for (T in o[-(1:a)]) denom <- denom + 2 * sg[S] * sg[T] * vapply(seq_len(J), function(h)
      sum(as.matrix(Matrix::crossprod(gam[[T]][[h]], SG[, (h - 1L) * G[S] + seq_len(G[S]), drop = FALSE]))^2), 1)
  }
  out[ok] <- sum(sg)^2 / denom
  out
}

# Reference draws for the joint test: the same Gaussian errors e ~ N(0, Phi) for every partition.
wald_draws_multi <- function(m, v, C, R = 1999L) {
  mu <- attr(v, "multi"); n <- nrow(m$data); q <- nrow(C)
  ph <- attr(mu$v[[1]], "parts")$phi; B <- max(50, floor(5e8 / (8 * n)))
  b <- lapply(split(seq_len(R), ceiling(seq_len(R) / B)), function(r) {
    e <- sqrt(ph) * matrix(stats::rnorm(n * length(r)), n)
    w <- Map(function(v, s) { x <- wald_batch(attr(v, "parts"), C, length(r), e); x$V <- s * x$V; x }, mu$v, mu$sign)
    list(z = w[[1]]$z, V = Reduce(`+`, lapply(w, `[[`, "V")))
  })
  list(z = do.call(cbind, lapply(b, `[[`, "z")), V = array(unlist(lapply(b, `[[`, "V")), c(q, q, R)))
}
