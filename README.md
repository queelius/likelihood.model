
<!-- README.md is generated from README.Rmd. Edit that file, then run rmarkdown::render("README.Rmd"). -->

# likelihood.model

Likelihood-based statistical inference in the Fisherian tradition for R.

You write a log-likelihood. The package supplies the rest: maximum
likelihood estimates, standard errors, bootstrap, likelihood ratio
tests, and inference from the likelihood itself (support, relative
likelihood, likelihood intervals and profile likelihoods).

For the usual distributions, and for data that mix exact, left-, right-
and interval-censored observations, use the companion package
[likelihood.contr](https://github.com/queelius/likelihood.contr), which
builds models for this one.

## Installation

``` r
# From CRAN
install.packages("likelihood.model")

# Development version from GitHub
devtools::install_github("queelius/likelihood.model")
```

## Quick start

`exponential_lifetime()` is the model that comes with the package. It is
an exponential distribution with optional right-censoring.

``` r
library(likelihood.model)

set.seed(1)
lifetime <- rexp(100, rate = 0.5)
df <- data.frame(
  t      = pmin(lifetime, 3),
  status = ifelse(lifetime > 3, "right", "exact")
)

model <- exponential_lifetime("t", censor_col = "status")
mle <- fit(model)(df)

coef(mle)
#> lambda 
#> 0.4926
se(mle)
#>  lambda 
#> 0.05474
confint(mle)
#>          2.5%  97.5%
#> lambda 0.3854 0.5999
```

A likelihood interval holds the parameter values that the data support
well. It needs no repeated-sampling argument.

``` r
# Values whose likelihood is at least 1/8 of the maximum
likelihood_interval(mle, df, model, k = 8)
#> 1/8 Likelihood Interval (R >= 0.125)
#> -----------------------------------
#>         lower  upper
#> lambda 0.3893 0.6129
#> attr(,"k")
#> [1] 8
#> attr(,"relative_likelihood_cutoff")
#> [1] 0.125

# Log-likelihood ratio of 0.5 against 1
evidence(model, df, c(lambda = 0.5), c(lambda = 1))
#> lambda 
#>  26.07
```

## Your own model

A model is an object of class `likelihood_model` with a `loglik()`
method. That method returns a function of the data and the parameters.

``` r
loglik.my_weibull <- function(model, ...) {
  function(df, par, ...) {
    if (any(par <= 0)) return(-Inf)
    sum(dweibull(df$t, par["shape"], par["scale"], log = TRUE))
  }
}
my_weibull <- structure(list(), class = c("my_weibull", "likelihood_model"))

set.seed(2)
df <- data.frame(t = rweibull(80, shape = 2, scale = 5))
mle <- fit(my_weibull)(df, par = c(shape = 1, scale = 1))
summary(mle)
#> Maximum Likelihood Estimate (Fisherian)
#> ----------------------------------------
#> 
#> Coefficients:
#>       Estimate Std. Error   2.5% 97.5%
#> shape   1.9101     0.1692 1.5785 2.242
#> scale   4.9734     0.3064 4.3730 5.574
#> 
#> Log-likelihood: -178.9 
#> AIC: 361.8 
#> Number of observations: 80

likelihood_interval(mle, df, my_weibull)
#> 1/8 Likelihood Interval (R >= 0.125)
#> -----------------------------------
#>       lower upper
#> shape 1.581 2.271
#> scale 4.369 5.638
#> attr(,"k")
#> [1] 8
#> attr(,"relative_likelihood_cutoff")
#> [1] 0.125
```

The score and Hessian are computed numerically unless you supply
`score()` and `hess_loglik()` methods. A model with a closed-form
estimate can supply its own `fit()` method, as `exponential_lifetime()`
does.

## Functions

| Purpose              | Functions                                                                                       |
|----------------------|-------------------------------------------------------------------------------------------------|
| Model                | `loglik()`, `score()`, `hess_loglik()`, `fim()`, `rdata()`, `assumptions()`                     |
| Fit                  | `fit()`, `coef()`, `vcov()`, `se()`, `confint()`, `summary()`                                   |
| Likelihood inference | `support()`, `relative_likelihood()`, `likelihood_interval()`, `profile_loglik()`, `evidence()` |
| Bootstrap            | `sampler(model, df, par)(n)`, then `se()`, `bias()`, `confint()`                                |
| Model comparison     | `lrt()`, `AIC()`, `BIC()`, `deviance()`                                                         |

Fitted models work with
[algebraic.mle](https://github.com/queelius/algebraic.mle), for example
`rmap()` for a function of the parameters, with standard errors from the
delta method, and `marginal()` for a subset of the parameters.

## Learn more

- `vignette("getting-started", package = "likelihood.model")`
- `vignette("exponential-lifetime", package = "likelihood.model")`
- `vignette("algebraic-mle-integration", package = "likelihood.model")`
