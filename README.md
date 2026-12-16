# robustjwdid

`robustjwdid` corrects the standard errors and pretrend tests of [jwdid](https://github.com/YutaroKimata/jwdid.R), an R package that estimates staggered difference-in-differences by PPML, for example the effects of trade agreements in gravity models. When the estimate rests on a few treated pairs, jwdid's clustered standard errors are too small, so pretrend tests reject too often and effects look more precise than they are. `robustjwdid` replaces the covariance with a small-sample (CR2) estimator and gives Satterthwaite t tests and a simulated joint pretrend test.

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
