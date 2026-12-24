#' Fit a model
#'
#' Re-exported from \pkg{generics}. See [generics::fit()] for details.
#'
#' @importFrom generics fit
#' @export fit
#' @name fit
NULL

#' Default MLE solver for subclasses of `likelihood_model`.
#'
#' Note that `likelihood_model` is not a class, but a concept,
#' that other likelihood models implement. They should add
#' `likelihood_model` to their class definition, and then
#' they can use this function to compute the MLE.
#'
#' This function uses the `optim` function to find the MLE of the
#' parameters of a likelihood model. It uses the `loglik` and `score`
#' methods to compute the log-likelihood and score function, respectively.
#'
#' There are a few interesting options for the `control` argument:
#'
#' * `method`: The optimization method to use. The default is `Nelder-Mead`,
#' which is a derivative-free method. Other options like include `BFGS`
#' are gradient-based methods, which may be preferable if you provide
#' a `score` function (rather than using the default finite-difference). There
#' is also the `SANN` method, which is a simulated annealing method. This
#' method is useful for multimodal likelihood functions, where the MLE
#' may be sensitive to the initial guess. The `SANN` method is a more global
#' method, but it is slower and may require some tweaking. Regardless,
#' if you do use `SANN`, you should follow it up with a local search
#' method like `Nelder-Mead` to refine the solution.
#'
#' `optim` works in the units of the parameters and can stop far from the
#' maximum, while reporting convergence, when a parameter is very large or very
#' small. The solver therefore checks the length of the Newton step from the
#' solution, in standard errors. If it is more than 0.01, the search continues
#' from there with each parameter measured in standard errors. If the result is
#' still more than 0.1 standard errors from the maximum, `converged` is `FALSE`.
#' For `SANN` the distance is not checked, so follow it with a local search.
#'
#' If the score or the Hessian at the solution is not finite, the distance cannot
#' be judged and `converged` is `FALSE`. The solution may then be no better than
#' the starting value. This also happens when the estimate is right but lies at
#' the edge of the support, as for the threshold of a shifted exponential
#' distribution, or at a bound very close to the edge of the parameter's domain,
#' such as `lower = 1e-8` for a proportion.
#'
#' If the Hessian is finite but the information matrix is not positive definite,
#' `converged` is what `optim` reported. `TRUE` then only means that `optim`
#' stopped improving the log-likelihood. It does not show that the solution is a
#' maximum: it can be a saddle point, or one of many equally good solutions, as
#' when the data determine only the sum of two rates. Do not use the standard
#' errors in that case. Look at `eigen(observed_fim(mle))` and try other starting
#' values.
#'
#' @param object The `likelihood_model` object
#' @param ... Additional arguments to pass into the likelihood model's
#' `loglik`, `score`, and `hess_loglik` constructors.
#' @return An MLE solver (function) that returns an MLE object and accepts as
#' arguments:
#' - `df`: The data frame
#' - `par`: The initial guess for the parameters
#' - `method`: The `optim` method, see above
#' - `lower`, `upper`: Bounds on the parameters, for the `L-BFGS-B` and `Brent`
#'          methods. `Brent` requires finite bounds.
#' - `control`: Control parameters for the optimization algorithm
#' - `...`: Additional arguments to pass into the likelihood model's
#'          constructed functions from `loglik`, `score`, and `hess_loglik`.
#' @importFrom stats optim
#' @importFrom utils modifyList
#' @export
fit.likelihood_model <- function(object, ...) {
  ll <- loglik(object, ...)
  s <- score(object, ...)
  H <- hess_loglik(object, ...)

  function(df, par,
           method = c("Nelder-Mead", "BFGS", "SANN", "CG", "L-BFGS-B", "Brent"),
           ..., lower = -Inf, upper = Inf, control = list()) {
    stopifnot(!is.null(par))
    defaults <- list(fnscale = -1)
    control <- modifyList(defaults, control)
    method <- match.arg(method)

    if (length(par) == 1 && method == "Nelder-Mead") {
      method <- "BFGS"
    }

    # Maximize ll - ll0 over z, where par = origin + unit * z.
    maximize <- function(z, origin, unit, ll0, control) {
      to_par <- function(z) pmin(pmax(origin + unit * z, lower), upper)
      sol <- optim(
        par = z,
        fn = function(z) ll(df, to_par(z), ...) - ll0,
        gr = if (method == "SANN") {
          NULL
        } else {
          function(z) s(df, to_par(z), ...) * unit
        },
        hessian = FALSE,
        method = method,
        lower = (lower - origin) / unit,
        upper = (upper - origin) / unit,
        control = control
      )
      sol$par <- to_par(sol$par)
      sol$value <- sol$value + ll0
      list(optim = sol, hessian = H(df, sol$par, ...),
           score = s(df, sol$par, ...))
    }

    best <- maximize(par, 0, 1, 0, control)
    converged <- best$optim$convergence == 0
    check <- .check_maximum(best, lower, upper)
    if (converged && method != "SANN") {
      control$parscale <- NULL
      for (restart in 1:5) {
        if (!isTRUE(check$distance > 0.01)) break
        # Subtracting ll0 with |ll - ll0| near 1 keeps the relative tolerance of
        # optim meaningful when the log-likelihood itself is large.
        candidate <- tryCatch(
          maximize(0 * best$optim$par, best$optim$par, check$unit,
                   best$optim$value + 1, control),
          error = function(e) NULL
        )
        if (is.null(candidate) ||
            !isTRUE(candidate$optim$value > best$optim$value)) break
        best <- candidate
        check <- .check_maximum(best, lower, upper)
      }
      if (check$regular) {
        converged <- check$distance <= 0.1
      } else {
        converged <- best$optim$convergence == 0
      }
    }
    converged <- converged && is.finite(check$distance)

    fisher_mle(
      par = best$optim$par,
      loglik_val = best$optim$value,
      hessian = best$hessian,
      score_val = best$score,
      nobs = nrow(df),
      converged = converged,
      optim_result = best$optim
    )
  }
}

# How far a solution is from the maximum: the length of the Newton step in
# standard errors, leaving out parameters held at a bound. It is NA if the score
# or Hessian is not finite. `unit` is about one standard error of each parameter.
# `regular` is FALSE where the information matrix is not positive definite.
.check_maximum <- function(solution, lower, upper) {
  par <- solution$optim$par
  info <- -as.matrix(solution$hessian)
  unit <- .profile_parameter_scale(par, 1 / sqrt(abs(diag(info))))
  slope <- solution$score * unit
  scaled_info <- info * outer(unit, unit)
  if (any(!is.finite(scaled_info), !is.finite(slope))) {
    return(list(distance = NA_real_, unit = unit, regular = FALSE))
  }
  held <- (par <= lower & slope < 0) | (par >= upper & slope > 0)
  if (all(held)) return(list(distance = 0, unit = unit, regular = TRUE))
  curvature <- eigen(scaled_info[!held, !held, drop = FALSE], symmetric = TRUE)
  step <- crossprod(curvature$vectors, slope[!held])^2 /
    pmax(abs(curvature$values), 1e-6)
  list(distance = sqrt(sum(step)), unit = unit,
       regular = all(curvature$values > 1e-6))
}


#' Estimate the sampling distribution of the MLE for a likelihood model.
#'
#' We use the bootstrap method. In other words, we treat the data as an
#' empirical distribution and sample from it to get a new dataset, then
#' we fit the model to that dataset and return the MLE. We do this R
#' times and return the R MLEs.
#'
#' This is the default method, but if you want to use a different method,
#' you should define your own method for your likelihood model.
#'
#' Resamples that cannot be fitted, such as one in which every observation is
#' censored, are left out with a warning that gives their number. The bootstrap
#' distribution is then conditional on resamples that can be fitted.
#'
#' @param x The likelihood model
#' @param df Data frame to bootstrap from
#' @param par Initial parameter values
#' @param ... Additional arguments to pass into the likelihood model and its
#'   solver, for the original fit and for every resample
#' @param nthreads The number of threads to use for parallelization
#' @return A function that returns a bootstrapped sampling distribution of an
#' MLE (fisher_boot object).
#' @importFrom boot boot
#' @export
sampler.likelihood_model <- function(x, df, par, ..., nthreads = 1L) {
  solver <- fit(x, ...)
  sol <- solver(df, par, ...)
  init_par <- coef(sol)
  function(n) {
    boot_result <- boot(
      data = df,
      statistic = function(df, ind) {
        tryCatch(coef(solver(df[ind, , drop = FALSE], init_par, ...)),
                 error = function(e) NA * init_par)
      },
      R = n,
      parallel = "multicore",
      ncpus = nthreads
    )
    failed <- sum(rowSums(is.na(boot_result$t)) > 0)
    if (failed == n) stop("No bootstrap resample could be fitted")
    if (failed > 0) {
      warning(sprintf("%d of %d bootstrap resamples could not be fitted",
                      failed, n))
    }
    fisher_boot(boot_result, sol)
  }
}
