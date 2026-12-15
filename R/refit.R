# Correction for estimating mu: with mu_hat plugged in, the CR2 SE falls short of the
# spread of the re-estimated PPML coefficients, by about 9% with many zeros and overdispersion. A parametric bootstrap
# with refits measures the shortfall: draw y* with mean mu_hat and variance s2 mu_hat^kappa, refit jwdid, re-estimate
# kappa, and take r = the median over the ATT and event-time contrasts of mean(SE*) / SD(estimate*) (the median:
# with few refits one thin contrast can move the mean). robust_vcov() then
# divides the CR2 covariance by r^2 (SEs by r, the Wald statistic times r^2); df and reference draws are unchanged.
# r is capped at 1: the correction only widens. Draws: y* ~ Poisson(mu_hat g), g ~ Gamma(mean 1, variance theta), with
# theta = (s2 mu_hat^kappa - mu_hat) / mu_hat^2; where s2 mu_hat^kappa < mu_hat, y* ~ Gamma(mean mu_hat, var s2 mu_hat^kappa).
# s2 = sum((y - mu_hat)^2 / mu_hat^kappa) / (n - parameters). env: where m's call is evaluated again (as update() does),
# so objects named in the call, other than the data, must exist there.
refit_ratio <- function(m, kappa, B = 100L, cores = 1L, env = parent.frame(), ...) {
  old <- get0(".Random.seed", globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
  set.seed(2L); seeds <- sample.int(.Machine$integer.max, B)
  d <- as.data.frame(m$data); dat <- d[!startsWith(names(d), ".jw_")]; yv <- all.vars(m$call$yvar)
  mu <- as.numeric(stats::fitted(m$fixest)); n <- length(mu)
  s2 <- sum((d$.jw_y - mu)^2 / mu^kappa) / (n - m$fixest$nparams); tv <- s2 * mu^kappa; th <- (tv - mu) / mu^2
  con <- function(f) { a <- estat(f, "simple"); e <- estat(f, "event", ...)
    list(C = rbind(attr(a, "gradient"), attr(e, "gradient")), est = c(a$estimate, e$estimate), lab = c("ATT", e$event)) }
  c0 <- con(m); multi <- length(grep("^\\.jw_cl[0-9]+$", names(d))) > 1L
  one <- function(b) tryCatch({
    set.seed(seeds[b])
    ys <- ifelse(th > 0, stats::rpois(n, mu * stats::rgamma(n, shape = 1 / pmax(th, 1e-12), rate = 1 / pmax(th, 1e-12))),
      stats::rgamma(n, shape = mu^2 / tv, rate = mu / tv))
    cl <- m$call; x <- dat; x[[yv]] <- ys; cl$data <- x
    f <- suppressMessages(suppressWarnings(eval(cl, env)))
    k <- kappa_hat(f); v <- if (multi) vcov_multi(f, "cr2", k) else vcov_wz(f, "cr2", kappa = k)
    cf <- con(f); j <- match(c0$lab, cf$lab)
    se <- suppressWarnings(sqrt(rowSums((cf$C %*% v) * cf$C) / cr2_ratio(v, cf$C)))
    data.frame(lab = c0$lab, z = unname(cf$est[j] - c0$est), se = unname(se[j]))  # NA where a refit lost a contrast
  }, error = function(e) conditionMessage(e))
  r <- parallel::mclapply(seq_len(B), one, mc.cores = if (.Platform$OS.type == "windows") 1L else cores); ok <- vapply(r, is.data.frame, TRUE)
  if (!any(ok)) stop("All refits failed: ", r[[1]])
  r <- do.call(rbind, r[ok])
  rj <- vapply(split(r, r$lab), function(x) mean(x$se, na.rm = TRUE) / stats::sd(x$z, na.rm = TRUE), 1)
  structure(min(1, stats::median(rj[is.finite(rj) & rj > 0])), refits = nrow(r) / length(c0$lab))
}
