## Stage-1 estimator for J = 2 (one nonterminal event + one terminal
## event, i.e. the semi-competing risks setting). At J = 2 the vine
## reduces to the single edge (1, 2) of the first tree, so estimation
## consists of:
##
##  1. Fit the terminal-margin model for T_2 from the terminal data
##     alone (independent censoring; Zeng & Lin 2006), giving theta_2.
##  2. Jointly fit (theta_1, gamma_{1,2}) by maximizing the bvic pseudo
##     log-likelihood, treating U_2,Z (from theta_2 hat) as plug-in.

#' Fit the vine-copula METIC model with one nonterminal event (J = 2)
#'
#' Implements the stage-wise pseudo MLE of Section 3.1 of Chen, Li, and
#' Zhou (2026) for the special case of one nonterminal event plus a
#' terminal event (the semi-competing risks setting). Marginals follow
#' the semiparametric transformation model in Eq. (5); the bivariate
#' copula `C_{1,2}` is selected from the registry (see \code{\link{bicop_list}})
#' and its parameter may depend on covariates via a link.
#'
#' For PH marginals, \code{\link{fit_ph_j2}} is the recommended entry point —
#' it is functionally equivalent but routes through \code{\link{fit_ph}} for
#' the terminal margin, which is much faster.
#'
#' @param data A data frame.
#' @param times Length-2 character vector: `c(time_nonterm, time_term)`.
#' @param statuses Length-2 character vector matching `times`.
#' @param Z_formulas List of length 2 of one-sided formulas for the
#'   marginal models, in the same order as `times`.
#' @param copula_family Character. Name of a registered bivariate copula
#'   family. See \code{\link{bicop_list}}.
#' @param copula_link Character or `NULL`. Link function for
#'   `alpha = h(W' gamma)`. If `NULL`, uses the family's default link.
#' @param W_formula One-sided formula for the copula-parameter
#'   covariates. Default `~ 1` (intercept only, i.e. constant copula
#'   parameter).
#' @param Gfuns Length-2 character vector of marginal links, each one of
#'   `"PH"` or `"PO"`. Default `c("PH", "PH")`.
#' @param init Optional list of initial values; if `NULL`, sensible
#'   defaults are used.
#' @param verbose Logical. If `TRUE`, print stage-by-stage progress.
#'
#' @return An object of class `"fit_metic"`. See \code{\link{fit_metic_j3}} for
#'   field documentation; the J=2 object omits the second-tree fields.
#'
#' @references Chen X., Li Y., Zhou Q. M. (2026). Analysis of
#'   multivariate event times under informative censoring via vine
#'   copula. *Lifetime Data Analysis*, submitted.
#'
#' @export
#' @examples
#' \donttest{
#' set.seed(1)
#' dat <- gen_metic_data_j2(n = 300)
#' fit <- fit_metic_j2(
#'   data          = dat,
#'   times         = c("time1", "time2"),
#'   statuses      = c("delta1", "delta2"),
#'   Z_formulas    = list(~ z1 + z2, ~ z1 + z2),
#'   copula_family = "Clayton",
#'   W_formula     = ~ 1
#' )
#' summary(fit)
#' }
fit_metic_j2 <- function(data,
                         times, statuses,
                         Z_formulas,
                         copula_family,
                         copula_link = NULL,
                         W_formula = ~ 1,
                         Gfuns = c("PH", "PH"),
                         init = NULL,
                         verbose = FALSE) {
  ## --- argument validation ---
  stopifnot(
    is.data.frame(data),
    length(times) == 2L, length(statuses) == 2L,
    length(Z_formulas) == 2L, length(Gfuns) == 2L
  )
  Gfuns <- vapply(Gfuns, function(g) match.arg(g, c("PH", "PO")),
                  character(1))
  rec  <- bicop_get(copula_family)
  link.name <- copula_link %||% rec$default_link
  link <- link_funs(link.name)
  Wmat <- stats::model.matrix(W_formula, data)
  copula.index <- rec$family_code

  ## --- Stage 1, step 1: terminal margin theta_2 ---
  if (verbose) message("Stage 1.1: fitting terminal margin (T_2)")
  fit2 <- if (Gfuns[2] == "PH") {
    fit_ph(data, time = times[2], status = statuses[2],
           formula = Z_formulas[[2]])
  } else {
    fit_spt(data, time = times[2], status = statuses[2],
            formula = Z_formulas[[2]], Gfun = Gfuns[2])
  }
  u2  <- predict_uX(fit2, data, time = times[2], status = statuses[2],
                    formula = Z_formulas[[2]])
  uD  <- u2$surv$fit
  Psi.uD     <- u2$Psi.surv
  Psi.theta2 <- cbind(fit2$Psi.theta$beta, fit2$Psi.theta$dLambda)

  ## --- Stage 1, step 2: joint (theta_1, gamma_{1,2}) via bvic PMLE ---
  if (verbose) message("Stage 1.2: fitting (theta_1, gamma_{1,2})")
  Xi      <- data[[times[1]]]
  deltaT  <- data[[statuses[1]]]
  ZmatT   <- stats::model.matrix(Z_formulas[[1]], data)[, -1, drop = FALSE]
  n.bT    <- ncol(ZmatT)
  n.gamma <- ncol(Wmat)
  tk <- sort(unique(Xi[deltaT == 1])); n.tk <- length(tk)

  ## Initial values matching the user's execute.R: warm-start the
  ## marginal beta and dLambda from a Cox PH fit (independent-censoring
  ## working model), and use tau = 0.5 for the copula intercept. This
  ## puts trust-region in the basin near the marginal MLE, important
  ## for highly-censored events where the bvic likelihood is multimodal
  ## under cold start.
  if (is.null(init)) {
    ph.fmla <- stats::as.formula(
      paste0("survival::Surv(", times[1], ",", statuses[1], ")",
             deparse_one(Z_formulas[[1]])))
    ph.fit  <- survival::coxph(ph.fmla, data = data, ties = "breslow")
    if (n.bT == 0L) {
      b.ini <- NULL
    } else {
      b.ini <- unname(ph.fit$coefficients)
    }
    bh <- survival::basehaz(ph.fit, centered = FALSE)
    dLambda.ph <- c(bh$hazard[1], diff(bh$hazard))
    dLambda.ini <- dLambda.ph[dLambda.ph != 0]
    if (length(dLambda.ini) != n.tk) {
      dLambda.ini <- rep(mean(bh$hazard) / max(1, length(bh$hazard)),
                         n.tk)
    }
    gamma.ini <- link$hinv.fun(
      VineCopula::BiCopTau2Par(copula.index, tau = 0.5))
    if (n.gamma > 1) gamma.ini <- c(gamma.ini, rep(0, n.gamma - 1))
    theta.ini <- c(gamma.ini, b.ini, dLambda.ini)
  } else {
    theta.ini <- init
  }

  control <- list(lwr = rec$lwr, upr = rec$upr,
                  tau.alpha = rec$tau_alpha,
                  Dtau.alpha = rec$Dtau_alpha,
                  link.default = rec$default_link)

  objfun <- function(x) {
    dat_bvic <- prepare_bvic(
      theta = x, thetaT = FALSE, Xi = Xi, deltaT = deltaT, ZmatT = ZmatT,
      copula.link = link, Wmat = Wmat, GfunT = Gfuns[1], control = control)
    out <- llfuns.bvic(
      u1 = dat_bvic$ui, u2 = uD, d1 = deltaT, d2 = data[[statuses[2]]],
      copula.index = copula.index, alphai = dat_bvic$alphai,
      yes.constraint = dat_bvic$yes.constraint,
      only.ll = FALSE, theta1 = FALSE, dat_bvic = dat_bvic,
      copula.link = link, Wmat = Wmat)
    ## Mirror execute.R's guard: any non-finite element in dll or
    ## ddlln signals an infeasible point. Set value = -Inf so trust
    ## shrinks the region (per ?trust, gradient/hessian are not used
    ## when value is non-finite).
    f <- out$lln
    g <- NA
    B <- NA
    if (all(is.na(out$dll))) {
      f <- -Inf
    } else if (!is.null(dim(out$dll))) {
      g <- apply(out$dll, 2, mean, na.rm = TRUE)
    }
    if (any(is.na(out$ddlln))   ||
        !is.numeric(out$ddlln) ||
        !all(is.finite(out$ddlln))) {
      f <- -Inf
      B <- NA
    } else {
      B <- out$ddlln
    }
    list(value = f, gradient = g, hessian = B)
  }
  res <- trust::trust(objfun, theta.ini, 5, 100, iterlim = 300,
                      minimize = FALSE, blather = TRUE)

  ## --- post-optimization: sandwich variance + summary tables ---
  N <- nrow(data)
  theta.est <- res$argument
  dat_bvic_est <- prepare_bvic(
    theta = theta.est, thetaT = FALSE, Xi = Xi, deltaT = deltaT,
    ZmatT = ZmatT, copula.link = link, Wmat = Wmat,
    GfunT = Gfuns[1], control = control)
  lls <- llfuns.bvic(
    u1 = dat_bvic_est$ui, u2 = uD, d1 = deltaT, d2 = data[[statuses[2]]],
    copula.index = copula.index, alphai = dat_bvic_est$alphai,
    yes.constraint = dat_bvic_est$yes.constraint,
    only.ll = FALSE, theta1 = FALSE, dat_bvic = dat_bvic_est,
    copula.link = link, Wmat = Wmat, yes.dllDu2 = TRUE)
  Imat   <- -lls$ddlln
  dll.k  <- lls$dll.u2; dll.k[is.na(dll.k)]  <- 0
  Psi    <- lls$dll;    Psi[is.na(Psi)]      <- 0
  Psi.theta.work <- Psi + Psi.uD %*% dll.k / N
  Vmat   <- crossprod(Psi.theta.work, Psi.theta.work) / N
  theta.cov <- tryCatch(
    solve(Imat) %*% Vmat %*% solve(Imat) / N,
    error = function(e) matrix(NA_real_, length(theta.est), length(theta.est))
  )
  theta.se  <- sqrt(pmax(diag(theta.cov), 0))

  ## Slice into blocks: gamma (copula coefs), beta_T1 (marginal coefs),
  ## dLambda_T1 (baseline-hazard jumps).
  gamma.est   <- theta.est[seq_len(n.gamma)]
  gamma.se    <- theta.se[seq_len(n.gamma)]
  if (n.bT > 0L) {
    beta.est <- theta.est[n.gamma + seq_len(n.bT)]
    beta.se  <- theta.se[n.gamma + seq_len(n.bT)]
  } else {
    beta.est <- NULL; beta.se <- NULL
  }
  off <- n.gamma + n.bT
  dLambda.est <- theta.est[-(seq_len(off))]
  dLambda.cov <- theta.cov[-(seq_len(off)), -(seq_len(off))]

  ## Build per-block summary data frames.
  z_and_p <- function(est, se) {
    z    <- est / se
    pval <- 2 * stats::pnorm(abs(z), lower.tail = FALSE)
    data.frame(est = est, se = se, z = z, p.value = pval)
  }
  summary_gamma <- z_and_p(gamma.est, gamma.se)
  rownames(summary_gamma) <- colnames(Wmat)

  summary_beta <- if (n.bT > 0L) {
    df <- z_and_p(beta.est, beta.se)
    rownames(df) <- colnames(ZmatT)
    df
  } else NULL

  ## Cumulative-hazard SEs from the dLambda block of theta.cov.
  n.tk <- length(tk)
  Lcum <- cumsum(dLambda.est)
  Lcum.var <- vapply(seq_len(n.tk), function(k) {
    a <- matrix(0, nrow = 1, ncol = n.tk); a[1, seq_len(k)] <- 1
    as.numeric(a %*% dLambda.cov %*% t(a))
  }, numeric(1))
  summary_Lambda_T1 <- data.frame(
    time = tk, est = Lcum, se = sqrt(pmax(Lcum.var, 0))
  )

  ## --- assemble result ---
  out <- structure(list(
    call = list(times = times, statuses = statuses,
                Z_formulas = Z_formulas, Gfuns = Gfuns,
                copula_family = copula_family,
                copula_link = link.name,
                W_formula = W_formula, J = 2L,
                N = N),
    fit_terminal = fit2,
    bvic = list(
      estimate    = theta.est,
      varcov      = theta.cov,
      Psi.theta   = Psi.theta.work %*% solve(Imat),
      converged   = res$converged,
      niter       = res$iterations,
      optim       = res
    ),
    summary = list(
      gamma_T12   = summary_gamma,
      beta_T1     = summary_beta,
      Lambda_T1   = summary_Lambda_T1
    ),
    convergence = isTRUE(res$converged)
  ), class = c("fit_metic", "list"))
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a

## Internal predict-equivalent for fit_spt: builds U_{j,Z,i} = S_j(X | Z)
## and the corresponding influence-function expansion. Consolidates
## the manuscript's Eq. (predict.fitSPT in fitSPT.R) so callers don't
## need to know how to extract internal pieces.
predict_uX <- function(obj, newdata, time, status, formula) {
  Gfun   <- obj$call$Gfun
  g.fun  <- obj$call$G.all$g.fun
  dg.fun <- obj$call$G.all$dg.fun
  tt <- as.vector(obj$dLambda$time)
  dLambda <- as.vector(obj$dLambda$est)
  xk <- newdata[[time]]
  if (is.null(obj$beta)) {
    bzk <- rep(0, nrow(newdata))
    zk  <- NULL
  } else {
    b  <- as.vector(obj$beta$est)
    zk <- stats::model.matrix(formula, newdata)[, -1, drop = FALSE]
    bzk <- as.vector(zk %*% b)
  }
  Lambda.xk <- sum_I(xk, ">=", tt, dLambda)
  uk <- exp(-g.fun(Lambda.xk * exp(bzk)))

  ## If the upstream fit was se.fit = FALSE there's nothing to plug into
  ## the influence-function expansion -- just return point survivals.
  if (is.null(obj$Psi.theta) || is.null(obj$varcov)) {
    return(list(
      surv = data.frame(fit = uk,
                        model.se = NA_real_,
                        se       = NA_real_),
      Psi.surv = NULL
    ))
  }

  xk.g.tt <- 1 * (xk >= matrix(tt, byrow = TRUE,
                               nrow = length(xk), ncol = length(tt)))
  Psi.theta <- cbind(obj$Psi.theta$beta, obj$Psi.theta$dLambda)
  A <- xk.g.tt * exp(bzk)
  if (!is.null(zk)) A <- cbind(zk * Lambda.xk * exp(bzk), A)
  ## Fast PH path: dg.fun ≡ 1, so skip the multiplication.
  A <- if (identical(Gfun, "PH")) {
    A * uk
  } else {
    A * uk * dg.fun(Lambda.xk * exp(bzk))
  }
  se.uk <- sqrt(diag(A %*% obj$varcov$model %*% t(A)))
  Psi.uk <- -Psi.theta %*% t(A)
  robust.se.uk <- sqrt(apply(Psi.uk^2, 2, sum)) / nrow(Psi.uk)
  list(
    surv = data.frame(fit = uk, model.se = se.uk, se = robust.se.uk),
    Psi.surv = Psi.uk
  )
}

#' Fit the J = 2 METIC model assuming PH marginals (fast path)
#'
#' Specialized PH-only entry point per the manuscript, where Cox PH is
#' the marginal of choice. Forwards to \code{\link{fit_metic_j2}} with
#' `Gfuns = c("PH", "PH")` so the terminal margin is computed via
#' \code{\link[survival]{coxph}} rather than the trust-based SPT optimizer.
#'
#' @inheritParams fit_metic_j2
#' @export
fit_ph_j2 <- function(data,
                      times, statuses,
                      Z_formulas,
                      copula_family,
                      copula_link = NULL,
                      W_formula = ~ 1,
                      init = NULL,
                      verbose = FALSE) {
  fit_metic_j2(data = data, times = times, statuses = statuses,
               Z_formulas = Z_formulas,
               copula_family = copula_family,
               copula_link = copula_link,
               W_formula = W_formula,
               Gfuns = c("PH", "PH"),
               init = init, verbose = verbose)
}
