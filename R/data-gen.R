## Reproducible data generators used in the vignette and the simulation
## studies. Migrated from simulation_new/DataGenFuns.R; the duplicated
## `foreach` block in the original was removed (kept only the version
## that returns a data.frame, the second of the two identical loops).

#' Simulate a J = 2 METIC dataset (semi-competing risks)
#'
#' Generates one nonterminal event time `T_1`, a terminal event time
#' `T_2`, and an independent administrative censoring time `A`. The
#' joint distribution of `(T_1, T_2)` is induced by a single bivariate
#' copula; marginals are Cox-style Weibull. Useful for the package's
#' examples, vignette, and unit tests.
#'
#' @param n Sample size.
#' @param copula_family Character. Registered family name. Default
#'   `"Clayton"`.
#' @param tau Numeric. Target Kendall's tau used to invert to the copula
#'   parameter. Default `0.5`.
#' @param betas Numeric vector of length 2 — regression coefficients on
#'   `(z1, z2)` shared across margins.
#' @param c.lwr,c.upr Numeric. Bounds of the Uniform administrative
#'   censoring distribution.
#' @param seed Optional integer seed; pass `NULL` to leave the RNG state
#'   alone (the caller should set the seed themselves).
#'
#' @return A data frame with columns `time1, delta1, time2, delta2,
#'   z1, z2`.
#' @export
#' @examples
#' set.seed(42)
#' head(gen_metic_data_j2(n = 10))
gen_metic_data_j2 <- function(n = 500,
                              copula_family = "Clayton",
                              tau = 0.5,
                              betas = c(2, 2),
                              z1_range = c(-0.5, 0.5),
                              c.lwr = 1, c.upr = 6,
                              seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  rec <- bicop_get(copula_family)
  alpha <- VineCopula::BiCopTau2Par(family = rec$family_code, tau = tau)

  stopifnot(is.numeric(z1_range), length(z1_range) == 2L,
            z1_range[1] < z1_range[2])
  z1 <- stats::runif(n, z1_range[1], z1_range[2])
  z2 <- stats::rbinom(n, size = 1, prob = 1/3)
  aa <- stats::runif(n, c.lwr, c.upr)
  uu <- VineCopula::BiCopSim(N = n, family = rec$family_code, par = alpha)

  ## marginal Weibull-PH form: S(t | z) = exp(-e^{z'b} t)
  ## (i.e., baseline cumulative hazard Lambda_0(t) = t)
  tt2 <- exp(-(z1 * betas[1] + z2 * betas[2]) + log(-log(uu[, 2])))
  tt1 <- exp(-(z1 * betas[1] + z2 * betas[2]) + log(-log(uu[, 1])))

  data.frame(
    time1  = round(pmin(tt1, pmin(tt2, aa)), 7),
    delta1 = 1 * (tt1 <= pmin(tt2, aa)),
    time2  = round(pmin(tt2, aa), 7),
    delta2 = 1 * (tt2 <= aa),
    z1 = z1,
    z2 = z2
  )
}

#' Simulate a J = 3 METIC dataset
#'
#' Generates two nonterminal event times `T_1, T_2` and a terminal event
#' time `T_3` whose joint distribution follows the vine copula
#' specification of Simulation Study I in Chen, Li, and Zhou (2026):
#' a star-vine first tree with `(1, 3)` Gumbel and `(2, 3)` Clayton, and
#' a Gaussian `(1, 2 | 3)` second-tree edge. The copula parameters are
#' covariate-dependent.
#'
#' @param n Sample size.
#' @param betas List of three numeric vectors of length 2:
#'   `list(t1 = ..., t2 = ..., tD = ...)`. Default `c(2, 2)` for each.
#' @param vine_spec A vine specification list (see \code{\link{default_vine_j3}}).
#' @param copula_pars List of three numeric vectors of length 3 giving
#'   the (intercept, slope-on-z1, slope-on-z2) of the copula-parameter
#'   regression for each edge: `list("(1,3)" = ..., "(2,3)" = ...,
#'   "(1,2)" = ...)`.
#' @param gammas List with components `t1, t2, tD` giving the Cox PH
#'   marginal *intercepts* for the three event-time linear predictors.
#'   Default `list(t1 = 0.1, t2 = 0.4, tD = -0.2)`, the values
#'   calibrated via `find.gammaD()` / `find.gammaT()` (simulation_new)
#'   so the censoring rates land at Simulation Study I's targets: 30\%
#'   for `T_1`, 25\% for `T_2`, 10\% for `T_3` (`T_D`).
#' @param z1_range Length-2 numeric. Bounds of the Uniform distribution
#'   used for the continuous covariate Z1. Default `c(-0.5, 0.5)`
#'   matches `simulation_new/DataGenFuns.R::data.gen.fun`.
#' @param c.lwr,c.upr Numeric. Bounds of the Uniform administrative
#'   censoring distribution.
#' @param seed Optional integer seed.
#'
#' @return A data frame with columns `time1, delta1, time2, delta2,
#'   timeD, deltaD, z1, z2`.
#' @export
#' @examples
#' set.seed(1)
#' head(gen_metic_data_j3(n = 10))
gen_metic_data_j3 <- function(
    n = 500,
    betas = list(t1 = c(2, 2), t2 = c(2, 2), tD = c(2, 2)),
    vine_spec = default_vine_j3(),
    copula_pars = list("(1,3)" = c(0.85, 1.0, 0.1),
                       "(2,3)" = c(0.29, 0.1, 1.0),
                       "(1,2)" = c(-0.2447, 0.4894, 0.4894)),
    gammas = list(t1 = 0.1, t2 = 0.4, tD = -0.2),
    z1_range = c(-0.5, 0.5),
    c.lwr = 1, c.upr = 6,
    seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  rec1D <- bicop_get(vine_spec$j1J$family)
  rec2D <- bicop_get(vine_spec$j2J$family)
  rec12 <- bicop_get(vine_spec$j12J$family)
  link1D <- link_funs(vine_spec$j1J$link  %||% rec1D$default_link)$h.fun
  link2D <- link_funs(vine_spec$j2J$link  %||% rec2D$default_link)$h.fun
  link12 <- link_funs(vine_spec$j12J$link %||% rec12$default_link)$h.fun

  a1D <- copula_pars[["(1,3)"]]
  a2D <- copula_pars[["(2,3)"]]
  a12 <- copula_pars[["(1,2)"]]
  stopifnot(is.numeric(z1_range), length(z1_range) == 2L,
            z1_range[1] < z1_range[2])
  z1  <- stats::runif(n, z1_range[1], z1_range[2])
  z2  <- stats::rbinom(n, size = 1, prob = 1/3)
  alpha1D <- link1D(a1D[1] + a1D[2] * z1 + a1D[3] * z2)
  alpha2D <- link2D(a2D[1] + a2D[2] * z1 + a2D[3] * z2)
  alpha12 <- link12(a12[1] + a12[2] * z1 + a12[3] * z2)

  ## Mirror simulation_new/DataGenFuns.R::data.gen.fun: the marginal
  ## linear predictor includes a per-event intercept gammas$t* that
  ## controls the baseline hazard scale.
  aa  <- stats::runif(n, c.lwr, c.upr)
  ttD <- exp(-(gammas$tD + betas$tD[1] * z1 + betas$tD[2] * z2) +
               log(-log(1 - stats::runif(n))))
  uuD <- exp(-ttD * exp(gammas$tD + betas$tD[1] * z1 + betas$tD[2] * z2))
  uu12 <- VineCopula::BiCopSim(N = n, family = rec12$family_code,
                               par = alpha12)

  solve_u <- function(u1, uD, alpha, fam_code) {
    fun0 <- function(uu) VineCopula::BiCopHfunc2(
      u1 = uu, u2 = rep(uD, length(uu)),
      family = fam_code, par = alpha) - u1
    stats::uniroot(fun0, lower = 1e-8, upper = 1 - 1e-8)$root
  }

  uu <- vapply(seq_len(n), function(i) {
    u1 <- solve_u(uu12[i, 1], uuD[i], alpha1D[i], rec1D$family_code)
    u2 <- solve_u(uu12[i, 2], uuD[i], alpha2D[i], rec2D$family_code)
    c(u1, u2)
  }, numeric(2))
  uu1 <- uu[1, ]; uu2 <- uu[2, ]
  tt1 <- exp(-(gammas$t1 + betas$t1[1] * z1 + betas$t1[2] * z2) +
               log(-log(uu1)))
  tt2 <- exp(-(gammas$t2 + betas$t2[1] * z1 + betas$t2[2] * z2) +
               log(-log(uu2)))

  data.frame(
    time1 = round(pmin(tt1, pmin(ttD, aa)), 7),
    delta1 = 1 * (tt1 <= pmin(ttD, aa)),
    time2 = round(pmin(tt2, pmin(ttD, aa)), 7),
    delta2 = 1 * (tt2 <= pmin(ttD, aa)),
    timeD = round(pmin(ttD, aa), 7),
    deltaD = 1 * (ttD <= aa),
    z1 = z1,
    z2 = z2
  )
}
