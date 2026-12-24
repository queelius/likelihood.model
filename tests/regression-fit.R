library(testthat)
library(likelihood.model)

# Models that give only a log-likelihood, so fit() uses optim and numerical
# derivatives.
density_model <- function(density) {
  structure(list(density = density), class = c("density_model", "likelihood_model"))
}
loglik.density_model <- function(model, ...) {
  function(df, par, ...) sum(suppressWarnings(model$density(df$x, par)))
}
registerS3method("loglik", "density_model", loglik.density_model,
                 envir = asNamespace("likelihood.model"))

exponential <- density_model(function(x, par) dexp(x, par[1], log = TRUE))
logistic <- density_model(function(x, par) dlogis(x, par[1], par[2], log = TRUE))
weibull <- density_model(function(x, par) dweibull(x, par[1], par[2], log = TRUE))

test_that("estimates and standard errors do not depend on the units of the data", {
  x <- qexp(ppoints(50))
  shape_se <- numeric()
  for (unit in c(1e-6, 1, 1e6, 1e9)) {
    rate <- 1 / mean(unit * x)
    mle <- fit(exponential)(data.frame(x = unit * x), par = 2 * rate)
    expect_true(mle$converged)
    expect_equal(coef(mle) / rate, 1, tolerance = 1e-3)
    expect_equal(se(mle) / rate, 1 / sqrt(50), tolerance = 1e-3)

    mle <- fit(weibull)(data.frame(x = unit * x), par = c(1.5, 2 * unit))
    shape_se <- c(shape_se, se(mle)[1])
  }
  expect_equal(shape_se, rep(shape_se[2], 4), tolerance = 0.01)
})

test_that("shifting the data shifts a location estimate and not its standard error", {
  # Symmetric data: the location estimate is the shift, and the information
  # about it is sum(2 * f(z)) / scale^2 with f the logistic density
  x <- qlogis(ppoints(40))
  for (shift in c(0, 1e5, 1.7e9)) {
    mle <- fit(logistic)(data.frame(x = x + shift), par = c(shift + 0.3, 1.2))
    location_se <- coef(mle)[2] / sqrt(2 * sum(dlogis(x / coef(mle)[2])))
    expect_equal(coef(mle)[1] - shift, 0, tolerance = 1e-3)
    expect_equal(se(mle)[1], location_se, tolerance = 1e-3)
  }
})

test_that("numDeriv options keep the score accurate for small parameters", {
  x <- 1e6 * qexp(ppoints(50))
  rate <- 1.3 / mean(x)
  exact <- 50 / rate - sum(x)
  for (control in list(list(method = "simple"), list(side = 1),
                       list(method.args = list(r = 6)))) {
    numerical <- score(exponential, control = control)(data.frame(x = x), rate)
    expect_equal(numerical / exact, 1, tolerance = 0.01)
  }
})

test_that("a fit whose derivatives cannot be evaluated has not converged", {
  # A model that supplies derivatives which fail, as fixed steps do for a
  # parameter near 1e-6
  normal_mean <- function(score, hessian) {
    model <- structure(list(score = score, hessian = hessian),
                       class = c("supplied_model", "density_model", "likelihood_model"))
    model$density <- function(x, par) dnorm(x, par[1], log = TRUE)
    model
  }
  registerS3method("score", "supplied_model", function(model, ...) model$score,
                   envir = asNamespace("likelihood.model"))
  registerS3method("hess_loglik", "supplied_model",
                   function(model, ...) model$hessian,
                   envir = asNamespace("likelihood.model"))
  slope <- function(df, par, ...) sum(df$x - par)
  curvature <- function(df, par, ...) matrix(-nrow(df))
  df <- data.frame(x = qnorm(ppoints(30)))

  expect_true(fit(normal_mean(slope, curvature))(df, par = 2)$converged)
  no_score <- fit(normal_mean(function(df, par, ...) NaN, curvature))
  expect_false(no_score(df, par = 2)$converged)
  no_hessian <- fit(normal_mean(slope, function(df, par, ...) matrix(NaN)))
  expect_false(suppressWarnings(no_hessian(df, par = 2))$converged)
  expect_false(suppressWarnings(no_hessian(df, par = 2, method = "SANN"))$converged)
})

test_that("rounding error does not become a standard error at the edge of the support", {
  # Shifted exponential: the likelihood rises up to the smallest observation and
  # is zero beyond it, so it has no curvature in the threshold
  shifted <- density_model(function(x, par) dexp(x - par[1], par[2], log = TRUE))
  for (smallest in c(0.3, 5, 4000)) {
    df <- data.frame(x = smallest + qexp(ppoints(50)))
    mle <- suppressWarnings(fit(shifted)(df, par = c(min(df$x) - 0.1, 1)))
    expect_equal(coef(mle)[1], min(df$x), tolerance = 1e-4)
    expect_false(is.finite(se(mle)[1]))
  }
})

test_that("fit() keeps to its bounds", {
  df <- data.frame(x = qexp(ppoints(50), rate = 2))
  expect_gt(1 / mean(df$x), 1.5)
  mle <- fit(exponential)(df, par = 1, method = "L-BFGS-B", lower = 0.1, upper = 1.5)
  expect_equal(coef(mle), 1.5)
  expect_true(mle$converged)
  mle <- fit(exponential)(df, par = 1, method = "Brent", lower = 0.1, upper = 10)
  expect_equal(coef(mle), 1 / mean(df$x), tolerance = 1e-6)
})

test_that("bootstrap refits use the arguments of the original fit", {
  # Exponential times cut off at tau, which only the caller knows
  cutoff <- structure(list(), class = c("cutoff_model", "likelihood_model"))
  registerS3method("loglik", "cutoff_model", function(model, ...) {
    function(df, par, tau = Inf, ...) {
      if (par[1] <= 0) return(-Inf)
      sum(df$x < tau) * log(par[1]) - par[1] * sum(df$x)
    }
  }, envir = asNamespace("likelihood.model"))
  df <- data.frame(x = pmin(qexp(ppoints(60), rate = 0.5), 3))
  rate <- sum(df$x < 3) / sum(df$x)
  set.seed(1)
  boot <- sampler(cutoff, df, par = 1, tau = 3)(50)
  expect_equal(coef(boot), rate, tolerance = 1e-3)
  expect_lt(abs(mean(boot$replicates) - rate), 2 * se(boot))
})

test_that("resamples that cannot be fitted are left out of the bootstrap", {
  model <- exponential_lifetime("t", censor_col = "status")
  df <- data.frame(t = 1:6, status = rep(c("exact", "right"), c(1, 5)))
  set.seed(1)
  # A resample has no exact time with probability (5/6)^6, about 1/3
  expect_warning(boot <- sampler(model, df, par = 1)(100))
  expect_lt(nrow(boot$replicates), 100)
  expect_true(is.finite(se(boot)))
  expect_true(all(is.finite(confint(boot))))
})
