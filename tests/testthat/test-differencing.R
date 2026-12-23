test_that("d = 1 is equivalent to fitting the ARMA on diff(y)", {
  y <- sim_int()

  fit_d <- msarima(
    y,
    order = c(1, 1, 1),
    seasonal = list(c(0, 0, 1)),
    seasonal.period = 4
  )
  fit_w <- msarima(
    diff(y),
    order = c(1, 0, 1),
    seasonal = list(c(0, 0, 1)),
    seasonal.period = 4
  )

  expect_equal(unname(coef(fit_d)), unname(coef(fit_w)))
  expect_equal(fit_d$sigma2, fit_w$sigma2)
  expect_equal(fit_d$loglik, fit_w$loglik)
  expect_equal(
    as.numeric(residuals(fit_d))[-1],
    as.numeric(residuals(fit_w))
  )
})

test_that("seasonal differencing is equivalent to fitting on diff(y, S)", {
  y <- sim_sint()

  fit_D <- msarima(
    y,
    order = c(1, 0, 1),
    seasonal = list(c(0, 1, 1)),
    seasonal.period = 4
  )
  fit_w <- msarima(
    diff(y, lag = 4),
    order = c(1, 0, 1),
    seasonal = list(c(0, 0, 1)),
    seasonal.period = 4
  )

  expect_equal(unname(coef(fit_D)), unname(coef(fit_w)))
  expect_equal(fit_D$sigma2, fit_w$sigma2)
  expect_equal(
    as.numeric(residuals(fit_D))[-(1:4)],
    as.numeric(residuals(fit_w))
  )
})

test_that("non-seasonal and seasonal differencing combine correctly", {
  y <- cumsum(sim_sint())

  fit_dD <- msarima(
    y,
    order = c(1, 1, 1),
    seasonal = list(c(0, 1, 1)),
    seasonal.period = 4
  )
  fit_w <- msarima(
    diff(diff(y), lag = 4),
    order = c(1, 0, 1),
    seasonal = list(c(0, 0, 1)),
    seasonal.period = 4
  )

  expect_equal(unname(coef(fit_dD)), unname(coef(fit_w)))
  expect_equal(
    as.numeric(residuals(fit_dD))[-(1:5)],
    as.numeric(residuals(fit_w))
  )
})

test_that("residuals and fitted cover the whole series", {
  y <- sim_int()
  fit <- msarima(
    y,
    order = c(1, 1, 1),
    seasonal = list(c(0, 1, 1)),
    seasonal.period = 4
  )
  n_diff <- 1 + 4 # d + sum(D * S)

  expect_equal(fit$nobs, length(y))
  expect_equal(fit$n.used, length(y) - n_diff)
  expect_equal(as.numeric(fitted(fit)) + as.numeric(residuals(fit)), y)

  # backcast = FALSE: NA for the observations lost to differencing
  lost <- seq_along(y) <= n_diff
  expect_equal(as.vector(is.na(residuals(fit, backcast = FALSE))), lost)
  expect_equal(as.vector(is.na(fitted(fit, backcast = FALSE))), lost)
})

test_that("backcast residuals are the expected innovations given the sample", {
  # E[e_1 | w_2, ..., w_n] from the MA(infinity) form of w_t = y_t - y_{t-1}
  y <- sim_int()
  phi <- 0.5
  theta <- 0.3
  fit <- msarima(y, order = c(1, 1, 1), fixed = c(phi, theta, NA))
  w <- diff(y)
  n <- length(w)
  psi <- ARMAtoMA(phi, theta, n)
  gamma <- ARMAacf(phi, theta, n - 1) * (1 + (phi + theta)^2 / (1 - phi^2))
  e1 <- sum(psi * solve(toeplitz(unname(gamma)), w))

  expect_equal(as.numeric(residuals(fit))[1], e1, tolerance = 1e-6)
})

test_that("no differencing leaves residuals unpadded", {
  y <- sim_arma()
  fit <- msarima(
    y,
    order = c(1, 0, 1),
    seasonal = list(c(0, 0, 1)),
    seasonal.period = 4
  )

  expect_equal(sum(is.na(residuals(fit))), 0)
  expect_equal(fit$n.used, fit$nobs)
  expect_equal(
    as.numeric(fitted(fit)) + as.numeric(residuals(fit)),
    y
  )
})

test_that("the start-up transient does not dominate the residuals", {
  y <- sim_sint(n = 300, s = 4)
  fit <- msarima(
    y,
    order = c(1, 0, 1),
    seasonal = list(c(0, 1, 1)),
    seasonal.period = 4
  )
  r <- as.numeric(residuals(fit, backcast = FALSE))
  r <- r[!is.na(r)]

  expect_lt(sd(r[1:20]) / sd(r), 2)
})

test_that("a series too short after differencing is rejected", {
  expect_error(
    msarima(
      sim_arma(n = 20),
      order = c(0, 0, 0),
      seasonal = list(c(0, 2, 0)),
      seasonal.period = 10
    ),
    "at least 10 are needed"
  )
})
