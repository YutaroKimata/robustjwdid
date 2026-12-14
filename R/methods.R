#' @exportS3Method base::print
print.robust_jwdid <- function(x, ...) {
  r <- x$robust
  cat("jwdid fit with CR2 vcov:", paste(r$clusters, collapse = " x "), "clusters, estimated kappa =", format(r$kappa, digits = 3),
    if (!is.null(r$refit_ratio)) paste0(", SEs divided by ", format(c(r$refit_ratio), digits = 3), " (", attr(r$refit_ratio, "refits"), " refits)"),
    "\nAggregate with robust_estat(); summary() reports ATT, event times and the pretrend test.\n")
  invisible(x)
}

# ATT, event times and (never = TRUE) the joint pretrend test in one report. ... goes to the event times and the test.
#' @exportS3Method base::summary
summary.robust_jwdid <- function(object, from = NULL, level = 0.95, ...) {
  out <- c(list(att = robust_estat(object, "simple", level = level), event = robust_estat(object, "event", ..., level = level)),
    object$robust[c("kappa", "clusters", "refit_ratio")])
  if (object$never) out$pretrend <- joint_pretrend(object, object$vcov, if (is.null(from)) -Inf else from, ...)
  structure(out, class = "summary.robust_jwdid")
}

#' @exportS3Method base::print
print.summary.robust_jwdid <- function(x, ...) {
  cat("CR2 + Satterthwaite inference,", paste(x$clusters, collapse = " x "), "clusters, estimated kappa =", format(x$kappa, digits = 3),
    if (!is.null(x$refit_ratio)) paste0("\nSEs divided by ", format(c(x$refit_ratio), digits = 3), " (", attr(x$refit_ratio, "refits"), " refits)"), "\n\nATT\n")
  print.data.frame(x$att, digits = 3, row.names = FALSE)
  cat("\nEvent time\n"); print.data.frame(x$event, digits = 3, row.names = FALSE)
  if (!is.null(x$pretrend)) { cat("\nJoint pretrend test\n"); print(x$pretrend, digits = 3, row.names = FALSE) }
  invisible(x)
}
