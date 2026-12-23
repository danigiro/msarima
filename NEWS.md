# msarima (development version)

* For models with differencing, `residuals()` and `fitted()` now cover the whole
  series: the first `d + sum(D * S)` values, previously `NA`, are obtained by
  backcasting. Use `backcast = FALSE` to get the `NA`s back. Estimates and
  forecasts are unchanged.

* `sacf()`, `spacf()`, `ggsacf()`, `ggspacf()` and `msportmanteau()` leave the
  backcast residuals out, so their results are unchanged.

* `forecast::checkresiduals()` and `forecast::accuracy()` do include them, so
  their results change for models with differencing. Use
  `checkresiduals(residuals(fit, backcast = FALSE))` to leave them out.

# msarima 0.1.0

* Initial CRAN submission.
