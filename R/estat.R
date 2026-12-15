#' Aggregate treatment effects with small-sample inference
#'
#' Averages effects as [jwdid::estat()] does, with CR2 standard errors and t
#' distributions with Satterthwaite degrees of freedom.
#'
#' @param object A [robust_vcov()] fit.
#' @param type Aggregation type of [jwdid::estat()].
#' @param ... Further arguments to [jwdid::estat()], such as `subset` and
#'   `window`.
#' @param level Confidence level.
#' @param pretrend For event aggregation with `never = TRUE`, run
#'   [robust_pretrend()].
#' @param from First event time of the joint pretrend test.
#'
#' @return A data frame of class `jwdid_estat`, as from [jwdid::estat()], with
#'   the degrees of freedom in the column `df`. The attribute `pretrend` holds
#'   the joint test, if requested.
#'
#' @seealso [robust_vcov()], [jwdid::plot.jwdid_estat()]
#' @examples
#' fit <- jwdid(trade, ivar = exporter^importer, tvar = year, gvar = first_year,
#'   fevar = ~ exporter^year + importer^year, never = TRUE, data = gravity)
#' rob <- robust_vcov(fit, cores = 1)
#' robust_estat(rob, "simple")
#' es <- robust_estat(rob, "event", pretrend = TRUE)
#' attr(es, "pretrend")
#' plot(es)
#' @export
robust_estat <- function(object, type = "event", ..., level = 0.95, pretrend = FALSE, from = -Inf) {
  if (!inherits(object, "robust_jwdid")) stop("object must come from robust_vcov().")
  out <- cr2_ci(object, object$vcov, type, level, ..., cores = object$robust$cores)
  if (pretrend) attr(out, "pretrend") <- robust_pretrend(object, from, ...)
  out
}

# CR2 standard errors with Satterthwaite-t p-values and 95% intervals, for estat() types
# such as "event" and "simple". v comes from vcov_wz(m, "cr2", kappa = kappa_hat(m)).
# ... goes to estat(), e.g. window and subset.
cr2_ci <- function(m, v, type = "event", level = 0.95, ..., cores = 1L) {
  m$vcov <- v
  es <- estat(m, type, ...); C <- attr(es, "gradient")
  df <- if (is.null(attr(v, "multi"))) satt_df(v, C, cores = cores) else satt_df_multi(m, v, C, cores)
  out <- as.data.frame(unclass(es)[names(es)[1:3]])
  rho <- cr2_ratio(v, C); out$std.error <- out$std.error / sqrt(pmax(rho, 0)); df <- df * rho^2
  out$df <- df
  if (!is.null(attr(v, "multi"))) {  # the multiway sum need not be positive: no inference where a variance is <= 0
    neg <- (rowSums((C %*% v) * C) <= 0 | rho <= 0) & rowSums(C != 0) > 0
    if (any(neg)) warning("Multiway CR2 variance is not positive for ", sum(neg), " estimate(s); their results are NA.")
    out$std.error[neg] <- NA; df[neg] <- NA; out$df <- df
  }
  cr <- stats::qt(1 - (1 - level) / 2, df)
  out$p.value <- 2 * stats::pt(-abs(out$estimate / out$std.error), df)
  out$conf.low <- out$estimate - cr * out$std.error; out$conf.high <- out$estimate + cr * out$std.error
  ref <- which(out$std.error == 0)  # reference period: a point, as in jwdid
  out$conf.low[ref] <- out$conf.high[ref] <- out$estimate[ref]
  class(out) <- class(es)  # jwdid_estat: plot(r$event) uses jwdid's plot method
  out
}
