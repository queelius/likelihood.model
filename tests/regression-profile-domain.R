library(testthat)
library(likelihood.model)

# The nuisance optimum crosses zero although both fitted coordinates are positive.
loglik.correlated_domain <- function(model, ...) {
  function(df, par, ...) -0.5 * ((par[1] - 1)^2 + (par[2] - par[1])^2)
}
registerS3method("loglik", "correlated_domain", loglik.correlated_domain, envir = asNamespace("likelihood.model"))
model <- structure(list(), class = c("correlated_domain", "likelihood_model"))
fitted <- fisher_mle(c(a = 1, b = 1), vcov = matrix(c(1, 1, 1, 2), 2), loglik_val = 0)
test_that("positive nuisance estimates do not imply positive parameter domains", {
  interval <- likelihood_interval(fitted, data.frame(x = 0), model, param = "a")
  expected <- 1 + c(-1, 1) * sqrt(2 * log(8))
  expect_equal(as.numeric(interval), expected, tolerance = 1e-5)
  profile <- profile_loglik(fitted, data.frame(x = 0), model, param = "a", grid = expected)
  expect_equal(profile$support, rep(-log(8), 2), tolerance = 1e-5)
})

loglik.normal_domain <- function(model, ...) {
  function(df, par, ...) {
    if (par["sigma"] <= 0) return(-Inf)
    sum(dnorm(df$x, mean = par["mu"], sd = par["sigma"], log = TRUE))
  }
}
registerS3method("loglik", "normal_domain", loglik.normal_domain,
                 envir = asNamespace("likelihood.model"))

test_that("profile inference respects small parameter scales without sign constraints", {
  normal_model <- structure(list(), class = c("normal_domain", "likelihood_model"))
  for (scale in c(1, 1e-3, 1e-6)) {
    df <- data.frame(x = scale * c(-2, -1, 0, 1, 2))
    sigma2 <- mean(df$x^2)
    fitted <- fisher_mle(c(mu = 0, sigma = sqrt(sigma2)),
      vcov = diag(c(sigma2 / nrow(df), sigma2 / (2 * nrow(df)))),
      loglik_val = loglik(normal_model)(df, c(mu = 0, sigma = sqrt(sigma2))))
    # Analytic normal profile: -n/2 * log(1 + mu^2 / sigma_hat^2).
    expected <- c(-1, 1) * sqrt(sigma2 * (8^(2 / nrow(df)) - 1))
    interval <- likelihood_interval(fitted, df, normal_model, param = "mu")
    expect_equal(as.numeric(interval) / scale, expected / scale, tolerance = 1e-5)
    profile <- profile_loglik(fitted, df, normal_model, param = "mu", grid = expected)
    expect_equal(profile$support, rep(-log(8), 2), tolerance = 1e-5)
    fitted$vcov[2, 2] <- NA_real_
    profile_without_se <- profile_loglik(fitted, df, normal_model,
                                         param = "mu", grid = expected)
    expect_equal(profile_without_se$support, rep(-log(8), 2), tolerance = 1e-5)
  }
})

loglik.boundary_domain <- function(model, ...) {
  function(df, par, ...) {
    if (par["b"] <= 0) return(-Inf)
    -0.5 * (par["a"]^2 + (par["b"] - 1e-4)^2)
  }
}
registerS3method("loglik", "boundary_domain", loglik.boundary_domain,
                 envir = asNamespace("likelihood.model"))

test_that("profile inference falls back when finite differences cross a domain", {
  boundary_model <- structure(list(), class = c("boundary_domain", "likelihood_model"))
  fitted <- fisher_mle(c(a = 0, b = 1e-4), vcov = diag(2), loglik_val = 0)
  expected <- c(-1, 1) * sqrt(2 * log(8))
  interval <- likelihood_interval(fitted, data.frame(x = 0), boundary_model,
                                  param = "a")
  expect_equal(as.numeric(interval), expected, tolerance = 1e-5)
  profile <- profile_loglik(fitted, data.frame(x = 0), boundary_model,
                            param = "a", grid = expected)
  expect_equal(profile$support, rep(-log(8), 2), tolerance = 1e-5)
})

loglik.coupled_domain <- function(model, ...) {
  function(df, par, ...) {
    if (par["a"] + par["b"] <= 0) return(-Inf)
    -0.5 * (par["a"]^2 + (par["b"] - 1)^2)
  }
}
registerS3method("loglik", "coupled_domain", loglik.coupled_domain,
                 envir = asNamespace("likelihood.model"))

test_that("profiles report unavailable optimization rather than a finite penalty", {
  coupled_model <- structure(list(), class = c("coupled_domain", "likelihood_model"))
  fitted <- fisher_mle(c(a = 0, b = 1), vcov = diag(2), loglik_val = 0)
  # At a=-2 the original nuisance value b=1 is infeasible. Without an
  # explicit domain or feasible start, local optimization cannot certify a fit.
  expect_warning(
    profile <- profile_loglik(fitted, data.frame(x = 0), coupled_model,
                              param = "a", grid = -2),
    "Profile optimization failed")
  expect_true(is.na(profile$loglik))
  expect_true(is.na(profile$support))
})

loglik.correlated_boundary <- function(model, ...) {
  function(df, par, ...) {
    if (par["b"] <= 0) return(-Inf)
    model$offset - 0.5 * (par["a"]^2 + (par["b"] - 1e-4 - par["a"])^2)
  }
}
registerS3method("loglik", "correlated_boundary", loglik.correlated_boundary,
                 envir = asNamespace("likelihood.model"))

test_that("domain fallback optimizes moving nuisance values independently of offsets", {
  # For a>0, the nuisance optimum moves to b=a+1e-4. For a< -1e-4,
  # the profile supremum is approached as b tends to zero from above.
  expected <- c((-1e-4 - sqrt(4 * log(8) - 1e-8)) / 2,
                 sqrt(2 * log(8)))
  for (offset in c(0, -1e8, 1e8)) {
    boundary_model <- structure(list(offset = offset),
      class = c("correlated_boundary", "likelihood_model"))
    fitted <- fisher_mle(c(a = 0, b = 1e-4),
      vcov = matrix(c(1, 1, 1, 2), 2), loglik_val = offset)
    interval <- likelihood_interval(fitted, data.frame(x = 0), boundary_model,
                                    param = "a")
    expect_equal(as.numeric(interval), expected, tolerance = 1e-5)
    profile <- profile_loglik(fitted, data.frame(x = 0), boundary_model,
                              param = "a", grid = expected)
    expect_equal(profile$support, rep(-log(8), 2), tolerance = 1e-5)
  }
})

loglik.named_parameter <- function(model, ...) {
  function(df, par, ...) {
    # Named parameters are matched by name, unnamed ones by position
    args <- if (is.null(names(par))) list(meanlog = par[1]) else as.list(par)
    sum(do.call(dlnorm, c(list(df$x, log = TRUE), args)))
  }
}
registerS3method("loglik", "named_parameter", loglik.named_parameter,
                 envir = asNamespace("likelihood.model"))

test_that("the interval of a single parameter is for that parameter", {
  model <- structure(list(), class = c("named_parameter", "likelihood_model"))
  df <- data.frame(x = qlnorm(ppoints(20)))
  s2 <- mean(log(df$x)^2)
  fitted <- fisher_mle(c(sdlog = sqrt(s2)), vcov = matrix(s2 / 40),
                       loglik_val = loglik(model)(df, c(sdlog = sqrt(s2))))
  bounds <- likelihood_interval(fitted, df, model)["sdlog", ]
  # The support has the closed form n * (1 + log(r) - r) / 2, r = s2 / sdlog^2
  r <- s2 / bounds^2
  expect_equal(unname(20 * (1 + log(r) - r) / 2), rep(-log(8), 2), tolerance = 1e-5)
  expect_lt(bounds[["lower"]], sqrt(s2))
  expect_gt(bounds[["upper"]], sqrt(s2))
})

loglik.weibull_domain <- function(model, ...) {
  function(df, par, ...) {
    if (any(par <= 0)) return(-Inf)
    sum(dweibull(df$x, par["shape"], par["scale"], log = TRUE))
  }
}
registerS3method("loglik", "weibull_domain", loglik.weibull_domain,
                 envir = asNamespace("likelihood.model"))

test_that("small samples have profile bounds although a wide search leaves the domain", {
  model <- structure(list(), class = c("weibull_domain", "likelihood_model"))
  df <- data.frame(x = c(0.35, 0.8, 1.2, 1.9, 2.1, 2.6, 2.9, 3.3, 4.0, 5.2))
  # The scale profiles out in closed form
  profile <- function(shape) {
    sum(dweibull(df$x, shape, mean(df$x^shape)^(1 / shape), log = TRUE))
  }
  peak <- optimize(profile, c(0.1, 10), maximum = TRUE, tol = 1e-10)
  excess <- function(shape) profile(shape) - peak$objective + log(8)
  expected <- c(uniroot(excess, c(0.05, peak$maximum), tol = 1e-9)$root,
                uniroot(excess, c(peak$maximum, 20), tol = 1e-9)$root)
  fitted <- fit(model)(df, par = c(shape = 1, scale = 2))
  interval <- likelihood_interval(fitted, df, model, param = "shape")
  expect_equal(as.numeric(interval), expected, tolerance = 1e-4)
})
