## Built-in elliptical (non-Archimedean) family: Gaussian.
##
## VineCopula family code 1. Parameter is Pearson's rho in (-1, 1).
##   tau(rho) = (2 / pi) * asin(rho)
##   d tau / d rho = 2 / (pi * sqrt(1 - rho^2))

gaussian_record <- function() {
  list(
    name         = "Gaussian",
    family_code  = 1L,
    lwr          = -0.999,
    upr          =  0.999,
    tau_alpha    = function(rho) (2 / pi) * asin(rho),
    Dtau_alpha   = function(rho) 2 / (pi * sqrt(1 - rho^2)),
    ## With link h(x) = (e^{2x} - 1) / (e^{2x} + 1) the unconstrained
    ## linear predictor maps to (-1, 1). This matches the manuscript's
    ## Section 2.3 Eq. (6) for the Gaussian copula.
    default_link = "fisher_z"
  )
}
