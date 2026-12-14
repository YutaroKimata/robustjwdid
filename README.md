# robustjwdid

Small-sample inference for [jwdid](https://github.com/YutaroKimata/jwdid.R)
fits: bias-reduced (CR2) clustered standard errors, Satterthwaite degrees of
freedom and a joint pretrend test. The point estimates do not change.

## Install

```r
# install.packages("remotes")
remotes::install_github("YutaroKimata/robustjwdid")
```

## Example

```r
library(robustjwdid)  # also loads jwdid

fit <- jwdid(
  yvar = trade,
  ivar = exporter^importer,
  tvar = year,
  gvar = first_year,
  fevar = ~ exporter^year + importer^year,
  never = TRUE,
  data = gravity
)

rob <- robust_vcov(fit)
robust_estat(rob, "simple")

es <- robust_estat(rob, "event", pretrend = TRUE)
attr(es, "pretrend")
plot(es)
```

See `?robust_vcov`, `?robust_estat` and `?robust_pretrend` for options.

## Reference

Pustejovsky, J. E. and Tipton, E. (2018). Small-sample methods for
cluster-robust variance estimation and hypothesis testing in fixed effects
models. *Journal of Business & Economic Statistics*, 36(4), 672–683.
<https://doi.org/10.1080/07350015.2016.1247004>

[MIT license](LICENSE.md).
