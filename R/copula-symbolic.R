## Symbolic-derivative bivariate copula machinery.
##
## Internal helper that returns the bivariate copula CDF and a panel of
## its analytic derivatives with respect to (u1, u2, para). Used by the
## bvic / trivic density code migrated from simulation_new/. The
## derivatives are obtained by R's stats::D() applied to a closed-form
## expression for each family's CDF.
##
## Implemented for the three Archimedean built-ins (Clayton, Gumbel,
## Frank) via stats::D(), and for the Gaussian copula (family code 1)
## via closed-form analytic derivatives derived from Plackett's
## identity (Plackett 1954, Biometrika; see also Schepsmeier and
## Stoeber 2014, Statistical Papers).
##
## The bvic and trivic likelihood code references only the panel
## entries dC.para, dC.para2, dC.u1u1u2u2 (plus C.fun) for any family,
## so the Gaussian branch supplies exactly those four entries. Calling
## any other slot for the Gaussian family will return NULL, which is
## intentional: it surfaces an immediate, traceable error rather than
## silently returning numerically-invalid values.

#' Symbolic-derivative copula panel (backward-compatible alias)
#'
#' Returns the bivariate copula CDF and a panel of analytic partial
#' derivatives used by the bvic/trivic density code.  Accepts a
#' VineCopula family code (integer) or a registered family name string.
#'
#' @param copula.index VineCopula family code (e.g. 3 = Clayton,
#'   4 = Gumbel, 5 = Frank, 1 = Gaussian).
#' @return A named list with slots \code{C.fun}, \code{dC.para},
#'   \code{dC.para2}, \code{dC.u1u1u2u2}, and related derivatives.
#' @export
MyCopula <- function(copula.index) {
  ## Gaussian copula (VineCopula family code 1) takes the Plackett /
  ## VineCopula path; see MyCopula_gaussian() below.
  if (as.integer(copula.index) == 1L) return(MyCopula_gaussian())

  C.exp <- switch(
    as.character(copula.index),
    "3"  = expression((u1^(-para) + u2^(-para) - 1)^(-1 / para)),
    "4"  = expression(exp(-((-log(u1))^(para) + (-log(u2))^(para))^(1 / para))),
    "5"  = expression(
      (-1 / para) *
        log(1 + ((exp(-para * u1) - 1) * (exp(-para * u2) - 1)) /
              (exp(-para) - 1))),
    ## 180-degree-rotated Clayton ("fClayton"). C_fClayton(u1, u2; para)
    ## = u1 + u2 - 1 + C_Clayton(1 - u1, 1 - u2; -para). The form below
    ## absorbs the rotation algebraically so stats::D() acts directly.
    "23" = expression(u2 - ((1 - u1)^(para) + u2^(para) - 1)^(1 / para)),
    ## 180-degree-rotated Gumbel ("fGumbel").
    "24" = expression(
      u2 - exp(-((-log(1 - u1))^(-para) + (-log(u2))^(-para))^(-1 / para))),
    stop(sprintf(
      "MyCopula(): symbolic CDF not implemented for family code %s.",
      copula.index), call. = FALSE)
  )

  make_fun <- function(expr) {
    f <- function(u1, u2, para) {}
    body(f) <- expr
    f
  }

  list(
    C.fun         = make_fun(C.exp),
    dC.para       = make_fun(stats::D(C.exp, "para")),
    dC.para2      = make_fun(stats::D(stats::D(C.exp, "para"), "para")),
    dC.u1         = make_fun(stats::D(C.exp, "u1")),
    dC.u1u1       = make_fun(stats::D(stats::D(C.exp, "u1"), "u1")),
    dC.u1para     = make_fun(stats::D(stats::D(C.exp, "u1"), "para")),
    dC.u1u1para   = make_fun(stats::D(stats::D(stats::D(C.exp, "u1"), "u1"),
                                      "para")),
    dC.u1para2    = make_fun(stats::D(stats::D(stats::D(C.exp, "u1"),
                                               "para"), "para")),
    dC.u2         = make_fun(stats::D(C.exp, "u2")),
    dC.u2u2       = make_fun(stats::D(stats::D(C.exp, "u2"), "u2")),
    dC.u2para     = make_fun(stats::D(stats::D(C.exp, "u2"), "para")),
    dC.u2u2para   = make_fun(stats::D(stats::D(stats::D(C.exp, "u2"), "u2"),
                                      "para")),
    dC.u2para2    = make_fun(stats::D(stats::D(stats::D(C.exp, "u2"),
                                               "para"), "para")),
    dC.u1u2       = make_fun(stats::D(stats::D(C.exp, "u1"), "u2")),
    dC.u1u2para   = make_fun(stats::D(stats::D(stats::D(C.exp, "u1"), "u2"),
                                      "para")),
    dC.u1u1u1     = make_fun(stats::D(stats::D(stats::D(C.exp, "u1"), "u1"),
                                      "u1")),
    dC.u2u2u2     = make_fun(stats::D(stats::D(stats::D(C.exp, "u2"), "u2"),
                                      "u2")),
    dC.u1u1u2     = make_fun(stats::D(stats::D(stats::D(C.exp, "u1"), "u1"),
                                      "u2")),
    dC.u1u2u2     = make_fun(stats::D(stats::D(stats::D(C.exp, "u1"), "u2"),
                                      "u2")),
    dC.u1u1u1u2   = make_fun(stats::D(stats::D(stats::D(stats::D(
      C.exp, "u1"), "u1"), "u1"), "u2")),
    dC.u1u2u2u2   = make_fun(stats::D(stats::D(stats::D(stats::D(
      C.exp, "u1"), "u2"), "u2"), "u2")),
    dC.u1u1u2u2   = make_fun(stats::D(stats::D(stats::D(stats::D(
      C.exp, "u1"), "u1"), "u2"), "u2")),
    dC.u1u1u2para = make_fun(stats::D(stats::D(stats::D(stats::D(
      C.exp, "u1"), "u1"), "u2"), "para")),
    dC.u1u2u2para = make_fun(stats::D(stats::D(stats::D(stats::D(
      C.exp, "u1"), "u2"), "u2"), "para")),
    dC.u1u2para2  = make_fun(stats::D(stats::D(stats::D(stats::D(
      C.exp, "u1"), "u2"), "para"), "para"))
  )
}

## Closed-form analytic panel for the Gaussian copula (VineCopula
## family code 1).
##
## Notation in the formulas below: x_i = qnorm(u_i), rho = para,
## S = 1 - rho^2, Q = x1^2 - 2 rho x1 x2 + x2^2.
##
## phi_2(x1, x2; rho) is the bivariate standard-normal density:
##
##   phi_2 = (2 pi sqrt(S))^{-1} exp( -Q / (2 S) )
##
## Plackett's identity (Plackett 1954) gives the first ρ-derivative of
## the bivariate normal CDF as the bivariate normal density at the
## same point and correlation. Because the Gaussian copula is
## C(u1, u2; rho) = Phi_2(qnorm(u1), qnorm(u2); rho) and qnorm(u_i)
## does not depend on rho, the chain rule yields:
##
##   dC/d rho = phi_2(x1, x2; rho).                                   (*)
##
## Differentiating (*) once more in rho (treating x1, x2 as ρ-free):
##
##   d2C/d rho2 = phi_2 * [ rho/S + x1 x2 / S - rho Q / S^2 ].        (**)
##
## The fourth-order mixed derivative dC.u1u1u2u2 = d^4 C / d u1^2 d u2^2
## equals the second derivative of the copula density in (u1, u2),
## which VineCopula::BiCopDeriv2(deriv = "u1u2") computes analytically
## in C; we delegate to it.
MyCopula_gaussian <- function() {
  C.fun <- function(u1, u2, para) {
    VineCopula::BiCopCDF(u1 = u1, u2 = u2, family = 1, par = para)
  }
  dC.para <- function(u1, u2, para) {
    x1 <- stats::qnorm(u1); x2 <- stats::qnorm(u2)
    S  <- 1 - para^2
    Q  <- x1 ^ 2 - 2 * para * x1 * x2 + x2 ^ 2
    (1 / (2 * pi * sqrt(S))) * exp(-Q / (2 * S))
  }
  dC.para2 <- function(u1, u2, para) {
    x1 <- stats::qnorm(u1); x2 <- stats::qnorm(u2)
    S  <- 1 - para^2
    Q  <- x1 ^ 2 - 2 * para * x1 * x2 + x2 ^ 2
    phi2 <- (1 / (2 * pi * sqrt(S))) * exp(-Q / (2 * S))
    phi2 * (para / S + x1 * x2 / S - para * Q / (S^2))
  }
  ## VineCopula::BiCopDeriv2(deriv = "u1u2") is NOT implemented for the
  ## Gaussian family (unlike the Archimedean families). We derive the
  ## fourth-order CDF derivative dC.u1u1u2u2 = d^2 c / (du1 du2) in
  ## closed form via the chain rule with x_i = Phi^{-1}(u_i):
  ##
  ##   d^2 c / (du1 du2) = c / (phi(x1) phi(x2)) *
  ##                       [ (dg/dx1)(dg/dx2) + d^2 g / (dx1 dx2) ]
  ##
  ## with g(x1, x2; rho) = -(rho^2 (x1^2 + x2^2) - 2 rho x1 x2) / (2S)
  ## and S = 1 - rho^2. Concretely:
  ##   dg/dx1 = (rho x2 - rho^2 x1) / S
  ##   dg/dx2 = (rho x1 - rho^2 x2) / S
  ##   d^2 g / (dx1 dx2) = rho / S
  dC.u1u1u2u2 <- function(u1, u2, para) {
    x1 <- stats::qnorm(u1); x2 <- stats::qnorm(u2)
    S  <- 1 - para^2
    ## Gaussian copula density c(u1, u2; rho).
    log_c <- -0.5 * log(S) -
      (para^2 * (x1^2 + x2^2) - 2 * para * x1 * x2) / (2 * S)
    cc <- exp(log_c)
    ## Chain-rule pieces.
    dg.dx1 <- (para * x2 - para^2 * x1) / S
    dg.dx2 <- (para * x1 - para^2 * x2) / S
    d2g    <- para / S
    phi.x1 <- stats::dnorm(x1)
    phi.x2 <- stats::dnorm(x2)
    cc / (phi.x1 * phi.x2) * (dg.dx1 * dg.dx2 + d2g)
  }
  list(
    C.fun       = C.fun,
    dC.para     = dC.para,
    dC.para2    = dC.para2,
    dC.u1u1u2u2 = dC.u1u1u2u2
  )
}
