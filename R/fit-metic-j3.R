## Stage-wise PMLE for J = 3 (two nonterminal events + one terminal
## event). Algorithm follows Section 3.1 of Chen, Li, and Zhou (2026):
##
##   Stage 1 step 1: estimate the terminal margin theta_3 from data on
##                   T_3 alone (independent censoring).
##   Stage 1 step 2: for each j in {1, 2}, jointly estimate
##                   (theta_j, gamma_{j,3}) by maximizing the bvic
##                   pseudo log-likelihood with U_{3,Z} hat plug-in.
##   Stage 2:        estimate gamma_{1,2|3} by maximizing the trivic
##                   pseudo log-likelihood with all stage-1 estimates
##                   plug-in.
##
## Sandwich variance estimators are computed for each stage following
## Section S4.3 of the manuscript supplementary material.

#' Fit the vine-copula METIC model with two nonterminal events (J = 3)
#'
#' Implements the stage-wise pseudo MLE for the J = 3 setting (two
#' nonterminal event times plus a terminal event) of Chen, Li, and Zhou
#' (2026). The first tree is a star with the terminal as the root, so
#' the vine has three edges: (1, 3), (2, 3) on the first tree, and
#' (1, 2 | 3) on the second.
#'
#' For PH marginals (the manuscript's setting), \code{\link{fit_ph_j3}} is
#' the recommended fast path.
#'
#' @param data A data frame.
#' @param times Length-3 character vector of event-time column names,
#'   ordered as `c(nonterm1, nonterm2, terminal)`.
#' @param statuses Length-3 character vector of censoring-status columns
#'   matching `times`.
#' @param Z_formulas List of length 3 of one-sided formulas for the
#'   marginal models, in the same order as `times`.
#' @param vine_spec A list with three named elements `"j1J"`, `"j2J"`,
#'   `"j12J"`, each itself a list with components `family` (string,
#'   registered family name), `link` (string or `NULL` for the family's
#'   default), and `W_formula` (one-sided formula). See
#'   \code{\link{default_vine_j3}} for a convenient builder.
#' @param Gfuns Length-3 character vector of marginal links, each
#'   `"PH"` or `"PO"`. Default `c("PH", "PH", "PH")`.
#' @param pc.method Character. Parallelization strategy used inside
#'   the trivic pseudo log-likelihood for the per-subject integrals at
#'   Stage 2. One of:
#'   \itemize{
#'     \item `"none"` (default): sequential, no parallelism. Recommended for
#'       simulations or moderate-sized data, where IPC overhead
#'       dominates the per-subject integral cost.
#'     \item `"foreach"`: parallel via `foreach \%dopar\%`.
#'       Requires the caller to register a backend (e.g.,
#'       `doSNOW::registerDoSNOW()` or `doParallel::registerDoParallel()`).
#'       Recommended for real-data analyses with `n` in the thousands.
#'     \item `"mclapply"`: fork-based parallelism via
#'       \code{\link[parallel]{mclapply}}. macOS/Linux only -- on Windows it
#'       silently runs sequentially. Convenient for interactive runs
#'       without registering a foreach backend.
#'   }
#' @param ncores Integer. Retained for backward compatibility; not
#'   used by the package directly. Worker count is determined by the
#'   relevant strategy:
#'   \itemize{
#'     \item `"foreach"`: by the registered foreach backend (e.g., the
#'       cluster size passed to \code{\link[doSNOW]{registerDoSNOW}}).
#'     \item `"none"`: sequential, no workers.
#'     \item `"mclapply"`: by the global option `mc.cores` (set via
#'       `options(mc.cores = K)`); defaults to `2L` if unset. See
#'       \code{\link[parallel]{mclapply}}.
#'   }
#' @param verbose Logical. Print stage-by-stage progress?
#'
#' @return An object of class `"fit_metic"`. Components include
#'   `summary` (per-event marginal coefficients and copula-parameter
#'   tables), `Psi` (influence-function expansions), the underlying
#'   stage results, and a `call` record carrying all arguments.
#'
#' @references Chen X., Li Y., Zhou Q. M. (2026). Analysis of
#'   multivariate event times under informative censoring via vine
#'   copula. *Lifetime Data Analysis*, submitted.
#'
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' dat <- gen_metic_data_j3(n = 300)   # defaults reproduce Simulation Study I
#'
#' vine_spec <- list(
#'   j1J  = list(family = "Gumbel",   link = "log-1",   W_formula = ~ z1 + z2),
#'   j2J  = list(family = "Clayton",  link = "log",      W_formula = ~ z1 + z2),
#'   j12J = list(family = "Gaussian", link = "fisher_z", W_formula = ~ z1 + z2)
#' )
#'
#' fit <- fit_metic_j3(
#'   data       = dat,
#'   times      = c("time1", "time2", "timeD"),
#'   statuses   = c("delta1", "delta2", "deltaD"),
#'   Z_formulas = list(~ z1 + z2, ~ z1 + z2, ~ z1 + z2),
#'   vine_spec  = vine_spec
#' )
#' summary(fit)
#' }
fit_metic_j3 <- function(data, times, statuses, Z_formulas,
                         vine_spec,
                         Gfuns = c("PH", "PH", "PH"),
                         pc.method = c("none", "foreach", "mclapply"),
                         ncores = 1,
                         verbose = FALSE) {
  ## --- argument validation ---
  pc.method <- match.arg(pc.method)
  stopifnot(
    is.data.frame(data),
    length(times) == 3L, length(statuses) == 3L,
    length(Z_formulas) == 3L, length(Gfuns) == 3L,
    is.list(vine_spec),
    all(c("j1J", "j2J", "j12J") %in% names(vine_spec))
  )
  Gfuns <- vapply(Gfuns, function(g) match.arg(g, c("PH", "PO")),
                  character(1))

  ## Build the 3x3 family / link / formula matrices the existing trivic
  ## machinery expects (only entries [1,3], [2,3], [1,2] are used).
  copula.fams  <- matrix(NA_character_, 3, 3)
  copula.links <- matrix(NA_character_, 3, 3)
  copula.fmlas <- matrix(NA_character_, 3, 3)
  copula.fams [1, 3] <- vine_spec$j1J$family
  copula.fams [2, 3] <- vine_spec$j2J$family
  copula.fams [1, 2] <- vine_spec$j12J$family
  copula.links[1, 3] <- vine_spec$j1J$link  %||% bicop_get(vine_spec$j1J$family)$default_link
  copula.links[2, 3] <- vine_spec$j2J$link  %||% bicop_get(vine_spec$j2J$family)$default_link
  copula.links[1, 2] <- vine_spec$j12J$link %||% bicop_get(vine_spec$j12J$family)$default_link
  copula.fmlas[1, 3] <- deparse_one(vine_spec$j1J$W_formula  %||% (~ 1))
  copula.fmlas[2, 3] <- deparse_one(vine_spec$j2J$W_formula  %||% (~ 1))
  copula.fmlas[1, 2] <- deparse_one(vine_spec$j12J$W_formula %||% (~ 1))

  res <- metic_trivic_core(
    data         = data,
    times        = times,
    deltas       = statuses,
    fmlas        = Z_formulas,
    Gfuns        = Gfuns,
    copula.fams  = copula.fams,
    copula.links = copula.links,
    copula.fmlas = copula.fmlas,
    ncores       = ncores,
    pc.method    = pc.method,
    verbose      = verbose
  )

  out <- structure(list(
    call = list(times = times, statuses = statuses,
                Z_formulas = Z_formulas, Gfuns = Gfuns,
                vine_spec = vine_spec, pc.method = pc.method,
                ncores = ncores, J = 3L,
                N = nrow(data)),
    summary     = res$summary,
    Psi         = res$Psi,
    ## metic_trivic_core errors out on hard non-convergence, so reaching
    ## here means all stages succeeded. Flag is provided for downstream
    ## code that wants a uniform `fit$convergence` interface across
    ## J = 2 and J = 3.
    convergence = TRUE
  ), class = c("fit_metic", "list"))
  out
}

#' Fit the J = 3 METIC model assuming PH marginals (fast path)
#'
#' Specialized PH-only entry point per the manuscript. Forwards to
#' \code{\link{fit_metic_j3}} with `Gfuns = c("PH", "PH", "PH")`.
#'
#' @inheritParams fit_metic_j3
#' @export
fit_ph_j3 <- function(data, times, statuses, Z_formulas, vine_spec,
                      pc.method = c("none", "foreach", "mclapply"),
                      ncores = 1, verbose = FALSE) {
  pc.method <- match.arg(pc.method)
  fit_metic_j3(data = data, times = times, statuses = statuses,
               Z_formulas = Z_formulas,
               vine_spec = vine_spec,
               Gfuns = c("PH", "PH", "PH"),
               pc.method = pc.method, ncores = ncores,
               verbose = verbose)
}

#' Default vine specification for J = 3
#'
#' Builds a `vine_spec` list suitable for \code{\link{fit_metic_j3}}. The default
#' matches Simulation Study I of the manuscript: Gumbel for `(1, 3)`
#' with log-1 link, Clayton for `(2, 3)` with log link, and Gaussian for
#' `(1, 2 | 3)` with fisher_z link, all with intercept-only `W_formula`.
#'
#' @param families Length-3 character vector
#'   `c(family_{1J}, family_{2J}, family_{12|J})`.
#' @param links Length-3 character vector of link names. Use `NA` to fall
#'   back to the family default link.
#' @param W_formulas List of length 3 of one-sided formulas for the
#'   covariate-dependent dependence parameters; default `~ 1`.
#'
#' @return A `vine_spec` list.
#' @export
default_vine_j3 <- function(families = c("Gumbel", "Clayton", "Gaussian"),
                            links    = c("log-1", "log", "fisher_z"),
                            W_formulas = list(~ 1, ~ 1, ~ 1)) {
  stopifnot(length(families) == 3L, length(links) == 3L,
            length(W_formulas) == 3L)
  list(
    j1J  = list(family = families[1], link = links[1],
                W_formula = W_formulas[[1]]),
    j2J  = list(family = families[2], link = links[2],
                W_formula = W_formulas[[2]]),
    j12J = list(family = families[3], link = links[3],
                W_formula = W_formulas[[3]])
  )
}

## ---------------------------------------------------------------------------
## Constrained vine for J = 3: shared (j, J) copula parameter (vine_same)
## ---------------------------------------------------------------------------

#' Default vine specification for the vine_same J = 3 model
#'
#' Builds a `vine_spec` list for \code{\link{fit_trivic_same_j3}}. The two
#' nonterminal-to-terminal edges, C(T1, D) and C(T2, D), share the same
#' copula family and the same scalar parameter gamma0. The conditional
#' edge C(T1, T2 | D) uses a (possibly different) copula family.
#'
#' @param family_jJ   Character. Shared copula family for C(T1,D) and C(T2,D).
#' @param link_jJ     Character or `NA`. Link function for gamma0. `NA` uses
#'   the family default.
#' @param family_j12J Character. Copula family for C(T1,T2|D).
#' @param link_j12J   Character or `NA`. Link for gamma12. `NA` uses the
#'   family default.
#'
#' @return A named list with elements `jJ` and `j12J`, each with components
#'   `family`, `link`, and `W_formula`. Pass this to
#'   \code{\link{fit_trivic_same_j3}}.
#' @export
default_vine_same_j3 <- function(
    family_jJ   = "Clayton",
    link_jJ     = "identity",
    family_j12J = "Clayton",
    link_j12J   = "identity") {
  list(
    jJ   = list(family    = family_jJ,
                link      = if (is.na(link_jJ))   NULL else link_jJ,
                W_formula = ~ 1),
    j12J = list(family    = family_j12J,
                link      = if (is.na(link_j12J)) NULL else link_j12J,
                W_formula = ~ 1)
  )
}

#' Fit J = 3 METIC model with a shared (j, J) copula parameter (vine_same)
#'
#' Constrained variant of \code{\link{fit_metic_j3}} where C(T1, D) and C(T2, D)
#' share the same copula family and the same parameter gamma0. The joint
#' Stage 1 optimises over (gamma0, dLambda1, dLambda2) simultaneously; Stage
#' 2 estimates gamma_{1,2|3} with both conditioning copula parameters fixed at
#' the constrained gamma0 estimate.
#'
#' The function handles the no-covariate case transparently: when every formula
#' in `Z_formulas` is `~ 1` the design matrices have zero columns and no
#' regression coefficients are estimated.
#'
#' @inheritParams fit_metic_j3
#' @param vine_spec A list with two named elements `"jJ"` and `"j12J"`, each
#'   a list with components `family` (character), `link` (character or `NULL`
#'   for the family default), and `W_formula` (one-sided formula, default
#'   `~ 1`). Build one with \code{\link{default_vine_same_j3}}.
#'
#' @return A list of class `"fit_metic_same"` with components:
#' \describe{
#'   \item{`call`}{Named list capturing all arguments and data dimensions.}
#'   \item{`summary`}{Named list with `gamma0` (shared copula coef table),
#'     `gamma12` (second-tree coef table), `Lambda1` (cumulative hazard of
#'     T1), and `Lambda2` (cumulative hazard of T2).}
#'   \item{`gamma.est`}{Estimated gamma0 coefficient(s) (link scale).}
#'   \item{`gamma12.est`}{Estimated gamma12 coefficient(s) (link scale).}
#'   \item{`alpha0`}{Per-subject shared copula parameter (alpha scale),
#'     length N.}
#'   \item{`dLambda1.est`, `dLambda2.est`}{Baseline hazard increments.}
#'   \item{`beta1.est`, `beta2.est`}{Regression coefficients, `NULL` when no
#'     covariates.}
#'   \item{`tk1`, `tk2`}{Event-time grids for T1 and T2.}
#'   \item{`copula.index`}{Integer copula family code for the (j, J) pairs.}
#'   \item{`index12`}{Integer family code for C(T1, T2 | D).}
#'   \item{`convergence`}{`TRUE` if the Stage-1 trust-region optimiser
#'     reported convergence.}
#' }
#'
#' @references Chen X., Li Y., Zhou Q. M. (2026). Analysis of multivariate
#'   event times under informative censoring via vine copula. *Lifetime Data
#'   Analysis*, submitted.
#'
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' dat <- gen_metic_data_j3(n = 300)
#' fit <- fit_trivic_same_j3(
#'   data       = dat,
#'   times      = c("time1", "time2", "timeD"),
#'   statuses   = c("delta1", "delta2", "deltaD"),
#'   Z_formulas = list(~ 1, ~ 1, ~ 1),
#'   vine_spec  = default_vine_same_j3()
#' )
#' fit$summary$gamma0
#' fit$summary$gamma12
#' }
fit_trivic_same_j3 <- function(data, times, statuses, Z_formulas,
                                vine_spec,
                                Gfuns     = c("PH", "PH", "PH"),
                                pc.method = c("none", "foreach", "mclapply"),
                                ncores    = 1L,
                                verbose   = FALSE) {

  ## ---- argument checks ----
  pc.method <- match.arg(pc.method)
  stopifnot(
    is.data.frame(data),
    length(times)      == 3L, length(statuses)   == 3L,
    length(Z_formulas) == 3L, length(Gfuns)      == 3L,
    is.list(vine_spec),
    all(c("jJ", "j12J") %in% names(vine_spec))
  )
  Gfuns <- vapply(Gfuns, function(g) match.arg(g, c("PH", "PO")),
                  character(1))
  N <- nrow(data); J <- 3L

  ## ---- shared (j, J) copula spec ----
  rec_jJ        <- bicop_get(vine_spec$jJ$family)
  link_name_jJ  <- vine_spec$jJ$link %||% rec_jJ$default_link
  copula.link   <- MylinkFun(link_name_jJ)
  copula.index  <- rec_jJ$family_code
  control_jJ    <- MyCop(copula.index)
  W_fmla_jJ    <- vine_spec$jJ$W_formula %||% (~ 1)
  Wmat_jJ      <- stats::model.matrix(W_fmla_jJ, data)   # N x n.gamma
  n.gamma       <- ncol(Wmat_jJ)

  ## ---- (1, 2 | J) copula spec ----
  rec_j12J       <- bicop_get(vine_spec$j12J$family)
  link_name_j12J <- vine_spec$j12J$link %||% rec_j12J$default_link
  link12         <- MylinkFun(link_name_j12J)
  index12        <- rec_j12J$family_code
  control12      <- MyCop(index12)
  W_fmla_j12J   <- vine_spec$j12J$W_formula %||% (~ 1)
  Wmat12         <- stats::model.matrix(W_fmla_j12J, data)
  n.gamma12      <- ncol(Wmat12)

  ## ---- Stage 1 step 1: terminal margin (T_J) ----
  if (verbose) message("Stage 1.1: terminal margin")
  timeD  <- times[J]; statusD <- statuses[J]
  deltaD <- data[[statusD]]
  myfit  <- if (Gfuns[J] == "PH") {
    fit_ph(data, time = timeD, status = statusD, formula = Z_formulas[[J]])
  } else {
    fit_spt(data, time = timeD, status = statusD,
            formula = Z_formulas[[J]], Gfun = Gfuns[J])
  }
  ui_res <- predict_uX(myfit, data,
                       time = timeD, status = statusD,
                       formula = Z_formulas[[J]])
  uD     <- ui_res$surv$fit

  ## ---- Per-event setup (warm-start from Cox PH) ----
  setup_event <- function(j) {
    timej  <- times[j]; statusj <- statuses[j]
    fmlaj  <- Z_formulas[[j]]
    Xi     <- data[[timej]]; deltaT <- data[[statusj]]
    ZmatT  <- stats::model.matrix(fmlaj, data)[, -1, drop = FALSE]
    n.bT   <- ncol(ZmatT)
    tk     <- sort(unique(Xi[deltaT == 1L])); n.tk <- length(tk)

    ph.fmla <- stats::as.formula(
      paste0("survival::Surv(", timej, ",", statusj, ")",
             deparse_one(fmlaj)))
    ph.fit  <- survival::coxph(ph.fmla, data = data, ties = "breslow")
    b.ini   <- if (n.bT == 0L) NULL else unname(ph.fit$coefficients)
    bh      <- survival::basehaz(ph.fit, centered = FALSE)
    dL.ph   <- c(bh$hazard[1L], diff(bh$hazard))
    dL.ini  <- dL.ph[dL.ph != 0]
    if (length(dL.ini) != n.tk)
      dL.ini <- rep(mean(bh$hazard) / max(1L, length(bh$hazard)), n.tk)

    list(timej = timej, statusj = statusj, fmlaj = fmlaj,
         Xi = Xi, deltaT = deltaT, ZmatT = ZmatT,
         n.bT = n.bT, tk = tk, n.tk = n.tk,
         b.ini = b.ini, dLambda.ini = dL.ini)
  }
  s1 <- setup_event(1L); s2 <- setup_event(2L)

  ## ---- Stage 1 step 2: constrained joint optimisation ----
  ## theta = c(gamma0[n.gamma],
  ##           beta1[n.bT1], dLambda1[n.tk1],
  ##           beta2[n.bT2], dLambda2[n.tk2])
  ## When n.bT1 = n.bT2 = 0 (no covariates), theta reduces to
  ##   c(gamma0, dLambda1, dLambda2).
  if (verbose) message("Stage 1.2: constrained joint optimisation")

  gamma.ini <- copula.link$hinv.fun(
    VineCopula::BiCopTau2Par(copula.index, tau = 0.5))
  if (n.gamma > 1L) gamma.ini <- c(gamma.ini, rep(0, n.gamma - 1L))

  theta.ini <- c(gamma.ini, s1$b.ini, s1$dLambda.ini,
                 s2$b.ini, s2$dLambda.ini)

  ## Offsets into theta for each block
  p1   <- n.gamma + s1$n.bT + s1$n.tk   # length(gamma + beta1 + dLambda1)
  p2   <- s2$n.bT + s2$n.tk             # length(beta2 + dLambda2)

  ## Helper: extract per-pair theta = c(gamma0, beta_j, dLambda_j) from joint x
  theta_j <- function(x, j) {
    if (j == 1L) x[seq_len(p1)] else c(x[seq_len(n.gamma)], x[(p1 + 1L):(p1 + p2)])
  }

  objfun.S1 <- function(x) {
    t1 <- theta_j(x, 1L); t2 <- theta_j(x, 2L)

    dat1 <- tryCatch(
      prepare_bvic(theta = t1, thetaT = FALSE,
                   Xi = s1$Xi, deltaT = s1$deltaT, ZmatT = s1$ZmatT,
                   copula.link = copula.link, Wmat = Wmat_jJ,
                   GfunT = Gfuns[1L], control = control_jJ),
      error = function(e) list(yes.constraint = TRUE))
    dat2 <- tryCatch(
      prepare_bvic(theta = t2, thetaT = FALSE,
                   Xi = s2$Xi, deltaT = s2$deltaT, ZmatT = s2$ZmatT,
                   copula.link = copula.link, Wmat = Wmat_jJ,
                   GfunT = Gfuns[2L], control = control_jJ),
      error = function(e) list(yes.constraint = TRUE))

    if (isTRUE(dat1$yes.constraint) || isTRUE(dat2$yes.constraint))
      return(list(value = -Inf, gradient = NA, hessian = NA))

    out1 <- llfuns.bvic(
      u1 = dat1$ui, u2 = uD, d1 = s1$deltaT, d2 = deltaD,
      copula.index = copula.index, alphai = dat1$alphai,
      yes.constraint = dat1$yes.constraint,
      only.ll = FALSE, theta1 = FALSE, dat_bvic = dat1,
      copula.link = copula.link, Wmat = Wmat_jJ)
    out2 <- llfuns.bvic(
      u1 = dat2$ui, u2 = uD, d1 = s2$deltaT, d2 = deltaD,
      copula.index = copula.index, alphai = dat2$alphai,
      yes.constraint = dat2$yes.constraint,
      only.ll = FALSE, theta1 = FALSE, dat_bvic = dat2,
      copula.link = copula.link, Wmat = Wmat_jJ)

    if (!is.finite(out1$lln) || !is.finite(out2$lln))
      return(list(value = -Inf, gradient = NA, hessian = NA))

    ## Combined total (not per-subject) log-likelihood
    f <- (out1$lln + out2$lln) * N

    ## Per-column sums of the score matrix
    dll1 <- apply(out1$dll, 2, sum, na.rm = TRUE)
    dll2 <- apply(out2$dll, 2, sum, na.rm = TRUE)
    if (any(is.na(dll1)) || any(is.na(dll2)))
      return(list(value = f, gradient = NA, hessian = NA))

    ## Combined gradient: gamma0 scores add; beta/dLambda are independent
    idx_g <- seq_len(n.gamma)
    g <- c(dll1[idx_g] + dll2[idx_g],   # shared gamma0
           dll1[-idx_g],                  # beta1, dLambda1
           dll2[-idx_g])                  # beta2, dLambda2

    ## Combined Hessian (block structure; cross-pair terms are zero)
    H1 <- out1$ddlln * N; H2 <- out2$ddlln * N
    if (any(is.na(H1)) || any(is.na(H2)) ||
        !is.matrix(H1)  || !is.matrix(H2))
      return(list(value = f, gradient = g, hessian = NA))

    nrest1 <- p1 - n.gamma; nrest2 <- p2
    zeros  <- matrix(0, nrow = nrest1, ncol = nrest2)
    B <- rbind(
      cbind(H1[idx_g, idx_g] + H2[idx_g, idx_g],      # d²/dgamma0²
            H1[idx_g, -idx_g, drop = FALSE],            # d²/dgamma0.drest1
            H2[idx_g, -idx_g, drop = FALSE]),            # d²/dgamma0.drest2
      cbind(t(H1[idx_g, -idx_g, drop = FALSE]),
            H1[-idx_g, -idx_g, drop = FALSE],           # d²/drest1²
            zeros),
      cbind(t(H2[idx_g, -idx_g, drop = FALSE]),
            t(zeros),
            H2[-idx_g, -idx_g, drop = FALSE])           # d²/drest2²
    )
    list(value = f, gradient = g, hessian = B)
  }

  est.S1 <- trust::trust(objfun.S1, theta.ini, rinit = 5, rmax = 100,
                          iterlim = 300, minimize = FALSE, blather = TRUE)
  theta.est  <- est.S1$argument

  ## Unpack joint theta into blocks
  gamma.est    <- theta.est[seq_len(n.gamma)]
  rest1        <- theta.est[(n.gamma + 1L):p1]
  rest2        <- theta.est[(p1 + 1L):(p1 + p2)]

  if (s1$n.bT == 0L) {
    beta1.est    <- NULL
    dLambda1.est <- rest1
    bz1          <- rep(0, N)
  } else {
    beta1.est    <- rest1[seq_len(s1$n.bT)]
    dLambda1.est <- rest1[-seq_len(s1$n.bT)]
    bz1          <- as.vector(s1$ZmatT %*% beta1.est)
  }
  if (s2$n.bT == 0L) {
    beta2.est    <- NULL
    dLambda2.est <- rest2
    bz2          <- rep(0, N)
  } else {
    beta2.est    <- rest2[seq_len(s2$n.bT)]
    dLambda2.est <- rest2[-seq_len(s2$n.bT)]
    bz2          <- as.vector(s2$ZmatT %*% beta2.est)
  }

  ## Shared copula parameter on the alpha scale
  etai.gamma <- as.vector(Wmat_jJ %*% matrix(gamma.est, ncol = 1))
  alpha0     <- copula.link$h.fun(etai.gamma)   # length N; constant for ~ 1

  ## Pseudo-observations for Stage 2
  G1 <- G.funs(Gfuns[1L]); G2 <- G.funs(Gfuns[2L])
  Lambda1.Xi <- sum_I(s1$Xi, ">=", s1$tk, dLambda1.est)
  uu1 <- exp(-G1$g.fun(Lambda1.Xi * exp(bz1)))
  Lambda2.Xi <- sum_I(s2$Xi, ">=", s2$tk, dLambda2.est)
  uu2 <- exp(-G2$g.fun(Lambda2.Xi * exp(bz2)))

  ## ---- Stage 2: gamma_{1, 2 | 3} ----
  if (verbose) message("Stage 2: gamma_{1,2|3}")

  gamma12.ini <- link12$hinv.fun(VineCopula::BiCopTau2Par(index12, tau = 0.5))
  if (n.gamma12 > 1L) gamma12.ini <- c(gamma12.ini, rep(0, n.gamma12 - 1L))

  objfun.S2 <- function(x) {
    val <- tryCatch({
      dat.trivic <- prepare_trivic(theta = x, index12 = index12,
                                   link12 = link12, Wmat12 = Wmat12,
                                   control12 = control12, N = N,
                                   thetaT = TRUE, datT = NULL)
      -lln.trivic.PMLE(
        uu1 = uu1, uu2 = uu2, uu3 = uD,
        dd1 = s1$deltaT, dd2 = s2$deltaT, dd3 = deltaD,
        par12 = dat.trivic$alphai,
        par1  = alpha0, par2 = alpha0,        # both constrained to gamma0
        index12 = index12,
        index1  = copula.index, index2 = copula.index,
        link12  = link12, Wmat12 = Wmat12,
        yes.constraint = dat.trivic$yes.constraint,
        only.ll = TRUE, pc.method = pc.method)$lln
    }, error = function(e) Inf)
    if (!is.finite(val)) .Machine$double.xmax else val
  }
  gamma12.est <- stats::nlm(f = objfun.S2, p = gamma12.ini)$estimate

  ## ---- Assemble result ----
  summary.gamma0  <- data.frame(est = gamma.est,
                                row.names = colnames(Wmat_jJ))
  summary.gamma12 <- data.frame(est = gamma12.est,
                                row.names = colnames(Wmat12))
  summary.Lambda1 <- data.frame(time = s1$tk,
                                est  = cumsum(dLambda1.est))
  summary.Lambda2 <- data.frame(time = s2$tk,
                                est  = cumsum(dLambda2.est))

  structure(list(
    call = list(times = times, statuses = statuses,
                Z_formulas = Z_formulas, Gfuns = Gfuns,
                vine_spec = vine_spec, pc.method = pc.method,
                ncores = ncores, J = J, N = N),
    summary = list(
      gamma0  = summary.gamma0,
      gamma12 = summary.gamma12,
      Lambda1 = summary.Lambda1,
      Lambda2 = summary.Lambda2
    ),
    gamma.est    = gamma.est,
    gamma12.est  = gamma12.est,
    alpha0       = alpha0,
    dLambda1.est = dLambda1.est,
    dLambda2.est = dLambda2.est,
    beta1.est    = beta1.est,
    beta2.est    = beta2.est,
    tk1          = s1$tk,
    tk2          = s2$tk,
    copula.index = copula.index,
    index12      = index12,
    convergence  = isTRUE(est.S1$converged)
  ), class = c("fit_metic_same", "list"))
}
