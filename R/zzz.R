## Package load hook: populate the bivariate-copula and link-function
## registries with the built-in entries.

.onLoad <- function(libname, pkgname) {
  ## Register built-in link functions used by the copula-parameter
  ## regression alpha = h(W' gamma).
  .vinesurvic_env$link_registry <- list(
    "identity" = list(
      h.fun      = function(x) x,
      dot.h.fun  = function(x) rep(1, length(x)),
      ddot.h.fun = function(x) rep(0, length(x)),
      hinv.fun   = function(x) x
    ),
    "log" = list(
      h.fun      = function(x) exp(x),
      dot.h.fun  = function(x) exp(x),
      ddot.h.fun = function(x) exp(x),
      hinv.fun   = function(x) log(x)
    ),
    "log-1" = list(
      h.fun      = function(x) exp(x) + 1,
      dot.h.fun  = function(x) exp(x),
      ddot.h.fun = function(x) exp(x),
      hinv.fun   = function(x) log(x - 1)
    ),
    ## "neglog" maps the unconstrained linear predictor into (-Inf, 0)
    ## for fClayton; "neglog-1" maps into (-Inf, -1) for fGumbel.
    "neglog" = list(
      h.fun      = function(x) -exp(x),
      dot.h.fun  = function(x) -exp(x),
      ddot.h.fun = function(x) -exp(x),
      hinv.fun   = function(x) log(-x)
    ),
    "neglog-1" = list(
      h.fun      = function(x) -exp(x) - 1,
      dot.h.fun  = function(x) -exp(x),
      ddot.h.fun = function(x) -exp(x),
      hinv.fun   = function(x) log(-x - 1)
    ),
    ## "tanh" is mathematically identical to "fisher_z" -- exposed under
    ## the more common name as a convenience for users who think of the
    ## Gaussian copula in terms of tanh rather than Fisher's z.
    "tanh" = list(
      h.fun      = function(x) tanh(x),
      dot.h.fun  = function(x) 1 - tanh(x)^2,
      ddot.h.fun = function(x) -2 * tanh(x) * (1 - tanh(x)^2),
      hinv.fun   = function(x) atanh(x)
    ),
    "fisher_z" = list(
      h.fun      = function(x) (exp(2 * x) - 1) / (exp(2 * x) + 1),
      dot.h.fun  = function(x) 4 * exp(2 * x) / (exp(2 * x) + 1)^2,
      ddot.h.fun = function(x) {
        e <- exp(2 * x)
        8 * e * (1 - e) / (e + 1)^3
      },
      hinv.fun   = function(x) 0.5 * log((1 + x) / (1 - x))
    )
  )

  ## Register built-in bivariate copula families.
  for (rec in list(clayton_record(), gumbel_record(),
                   frank_record(), gaussian_record(),
                   fclayton_record(), fgumbel_record())) {
    .vinesurvic_env$bicop_registry[[rec$name]] <- rec
  }
  invisible(NULL)
}
