#' ARMA residual recursion, optionally continued h steps ahead
#'
#' Computes e_t = x_t - mu - sum_i a_i x_{t-i} - sum_j m_j e_{t-j} over x. The
#' pre-sample residuals are zero. With h > 0 the recursion goes on for h steps
#' after the end of x with zero residuals, which gives the forecasts of x.
#'
#' @param x Numeric vector (the differenced series).
#' @param para_ar,para_ma AR and MA coefficients at lags 1, 2, ... of the expanded
#'   polynomials (a single 0 if there is no AR or MA part).
#' @param mu Intercept.
#' @param start Pre-sample values of x, oldest first, as many as the longest lag.
#'   If NULL, the mean of the first min(20, n / 5) observations.
#' @param h Number of forecasts.
#' @return List with residuals (length of x) and forecasts (length h).
#' @noRd
arma_filter <- function(x, para_ar, para_ma, mu = 0, start = NULL, h = 0) {
  k_ar <- length(para_ar)
  k_ma <- length(para_ma)
  kk <- max(k_ar, k_ma)
  nx <- length(x)
  if (is.null(start)) {
    start <- rep(mean(x[1:min(20, nx / 5)]), kk)
  }
  xxl <- c(start, x, rep(NA_real_, h))
  epsl <- numeric(length(xxl))

  # sample: x is known, the residual is x minus its prediction
  for (j in kk + seq_len(nx)) {
    epsl[j] <- xxl[j] -
      mu -
      (sum(para_ar * xxl[(j - 1):(j - k_ar)]) +
        sum(para_ma * epsl[(j - 1):(j - k_ma)]))
  }
  # future: the residual is zero, x is its prediction
  for (j in kk + nx + seq_len(h)) {
    xxl[j] <- mu +
      sum(para_ar * xxl[(j - 1):(j - k_ar)]) +
      sum(para_ma * epsl[(j - 1):(j - k_ma)])
  }

  list(
    residuals = epsl[kk + seq_len(nx)],
    forecasts = xxl[kk + nx + seq_len(h)]
  )
}

#' Residuals of the observations lost to differencing, by backcasting
#'
#' A stationary ARMA process has the same autocovariances in both time
#' directions, so the forecasts of the reversed series are the backcasts of the
#' values before its start (Box and Jenkins, 1970). The recursion is then run
#' forward over the backcasts, and its last n_back residuals are returned.
#'
#' @param xx Differenced series.
#' @param para_ar,para_ma,mu As in arma_filter().
#' @param n_back Number of observations lost to differencing.
#' @return Numeric vector of length n_back.
#' @noRd
backcast_residuals <- function(xx, para_ar, para_ma, mu = 0, n_back) {
  if (n_back == 0) {
    return(numeric(0))
  }
  kk <- max(length(para_ar), length(para_ma))
  # The forward pass starts n_pre steps before t = 1, where the backcasts have
  # decayed to the mean and zero residuals are a sound starting value
  n_pre <- length(xx)

  back <- arma_filter(rev(xx), para_ar, para_ma, mu, h = n_back + n_pre + kk)
  # oldest first: kk starting values, n_pre of run-in, n_back needed
  w_back <- rev(back$forecasts)
  e <- arma_filter(
    w_back[-seq_len(kk)],
    para_ar,
    para_ma,
    mu,
    start = w_back[seq_len(kk)]
  )$residuals
  e[n_pre + seq_len(n_back)]
}
