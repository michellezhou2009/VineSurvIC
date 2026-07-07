## Single-marginal estimators for the semiparametric transformation
## model
##
##   S(t | Z) = exp{ -G( int_0^t e^{beta' L} dLambda(s) ) }
##
## as given in Eq. (5) of the manuscript. Two paths are exposed:
##
## * fit_spt(): general SPT, supports Gfun = "PH" or "PO". Uses
##   trust::trust() for joint optimization over (beta, dLambda).
## * fit_ph(): PH-only fast path, delegates to survival::coxph(). This
##   matches the PH branch of the existing fitSPT.R but routes through
##   the Cox profile likelihood so it is much faster than the SPT
##   trust-region optimizer when Gfun == "PH". Per user instruction:
##   the manuscript only uses PH marginals, so fit_ph() is the
##   recommended entry point.
##
## Both functions return an object of class "fit_spt" with the same
## components, so downstream functions in the package can consume either
## interchangeably.

#' Fit a semiparametric transformation regression marginal
#'
#' Computes the nonparametric maximum likelihood estimate (NPMLE) for
#' the marginal model in Eq. (5) of Chen, Li, and Zhou (2026).
#' Currently supports two link choices: `Gfun = "PH"` (Cox proportional
#' hazards, equivalent to `G(x) = x`) and `Gfun = "PO"` (proportional
#' odds, `G(x) = log(1 + x)`).
#'
#' For `Gfun = "PH"`, \code{\link{fit_ph}} is recommended: it is functionally
#' equivalent but much faster because it leverages
#' \code{\link[survival]{coxph}}.
#'
#' @param data A data frame.
#' @param time Character. Name of the event-time column in `data`.
#' @param status Character. Name of the censoring-status column
#'   (`1` = observed event, `0` = censored).
#' @param formula A one-sided formula giving the linear predictor
#'   covariates `L`, e.g. `~ z1 + z2`. Use `~ 1` for an intercept-only
#'   (no covariates) baseline-only model.
#' @param Gfun Character. One of `"PH"` (default) or `"PO"`.
#'
#' @return An object of class `"fit_spt"`: a list with components
#'   `beta` (regression coefficient summary), `dLambda` and `Lambda`
#'   (jump-size and cumulative baseline summaries), `varcov` (model and
#'   sandwich variance-covariance matrices for `(beta, dLambda)`),
#'   `Psi.theta` (the influence-function expansion used by downstream
#'   pseudo-likelihood stages), `convergence`, and a `call` record.
#'
#' @references Chen X., Li Y., Zhou Q. M. (2026). Analysis of
#'   multivariate event times under informative censoring via vine
#'   copula. *Lifetime Data Analysis*, submitted.
#'
#' @export
#' @examples
#' \dontrun{
#' data(BMT, package = "SemiCompRisks")
#' fit_spt(BMT, time = "T1", status = "delta1", formula = ~ g, Gfun = "PH")
#' }
fit_spt <- function(data, time = "time", status = "status",
                    formula = ~ 1, Gfun = c("PH", "PO")) {
  Gfun <- match.arg(Gfun)
  if (!rlang::is_formula(formula))
    stop("`formula` must be a one-sided formula.", call. = FALSE)
  validate_columns(data, c(time, status, all.vars(formula)))

  if (Gfun == "PH") {
    return(fit_ph(data, time = time, status = status, formula = formula))
  }

  ## --- General SPT path (PO and any future Gfun) ---
  N  <- nrow(data)
  xi <- data[[time]]
  di <- data[[status]]
  zi <- stats::model.matrix(formula, data)[, -1, drop = FALSE]
  n.b <- ncol(zi)
  tt  <- sort(unique(xi[di == 1])); n.tt <- length(tt)
  G.all <- G_funs(Gfun)

  lln_fun <- spt_loglik_factory(G.all)
  dll_fun <- spt_score_factory(G.all)
  ddll_fun <- spt_hess_factory(G.all)

  if (n.b > 0) b.ini <- rep(0, n.b) else b.ini <- NULL
  dLambda.ini <- rep(0.1, n.tt)
  theta.ini   <- c(b.ini, dLambda.ini)

  objfun <- function(x) {
    f <- lln_fun(theta = x, xi, di, zi)
    g <- dll_fun(theta = x, xi, di, zi)
    if (any(!is.na(g))) g <- apply(g, 2, sum)
    B <- ddll_fun(theta = x, xi, di, zi)
    list(value = f, gradient = g, hessian = B)
  }
  res <- trust::trust(objfun, theta.ini, 5, 100,
                      iterlim = 300, minimize = FALSE, blather = TRUE)
  if (!isTRUE(res$converged)) {
    warning("SPT MLE did not converge; results are returned anyway.",
            call. = FALSE)
  }
  theta.est <- res$argument
  if (n.b > 0) {
    b.est       <- theta.est[seq_len(n.b)]
    dLambda.est <- theta.est[-seq_len(n.b)]
  } else {
    b.est       <- NULL
    dLambda.est <- theta.est
  }

  out <- spt_finalize(b.est, dLambda.est, tt, xi, di, zi,
                      ddll_fun, dll_fun, N, n.b,
                      G.all = G.all, Gfun = Gfun,
                      formula = formula, time = time, status = status,
                      converged = res$converged)
  out
}

#' Fit a Cox proportional-hazards marginal (fast path)
#'
#' PH-only specialized fitter. Exists because the manuscript uses only
#' PH marginals, and the general \code{\link{fit_spt}} path is needlessly
#' slow for that case. Delegates the regression coefficients and the
#' Breslow-type baseline cumulative hazard to \code{\link[survival]{coxph}},
#' then optionally computes the NPMLE-style sandwich variance and the
#' influence expansion that downstream stages need.
#'
#' Returns an object of class `"fit_spt"` so it is interchangeable with
#' the general path in the rest of the package.
#'
#' @inheritParams fit_spt
#' @param se.fit Logical. If `TRUE` (default), compute the sandwich
#'   variance-covariance matrix and the influence-function expansion
#'   `Psi.theta` used by downstream stages. Set to `FALSE` for a fast
#'   point-estimate-only fit (typical inside simulation harnesses where
#'   only `beta` and `Lambda` are needed per replication). When
#'   `se.fit = FALSE`, the result's `varcov` and `Psi.theta` slots are
#'   `NULL` and `predict()` will refuse to compute SEs.
#' @return An object of class `"fit_spt"` (see \code{\link{fit_spt}} for fields).
#' @export
#' @examples
#' \dontrun{
#' data(BMT, package = "SemiCompRisks")
#' fit_ph(BMT, time = "T1", status = "delta1", formula = ~ g)
#' }
fit_ph <- function(data, time = "time", status = "status",
                   formula = ~ 1, se.fit = TRUE) {
  validate_columns(data, c(time, status, all.vars(formula)))

  N  <- nrow(data)
  xi <- data[[time]]
  di <- data[[status]]
  zi <- stats::model.matrix(formula, data)[, -1, drop = FALSE]
  n.b <- ncol(zi)

  ph.fmla <- stats::as.formula(
    paste0("survival::Surv(", time, ",", status, ")",
           deparse_one(formula)))
  myfit <- survival::coxph(ph.fmla, data = data,
                           ties = "breslow", robust = TRUE)
  if (n.b == 0L) {
    b.est <- NULL; bzi <- rep(0, N)
  } else {
    b.est <- myfit$coef
    bzi   <- as.vector(zi %*% matrix(b.est, ncol = 1))
  }
  Lambda.fit <- survival::basehaz(myfit, centered = FALSE)
  Lambda     <- Lambda.fit$hazard
  dLambda    <- c(Lambda[1], diff(Lambda, lag = 1))
  tt         <- Lambda.fit$time[dLambda != 0]
  dLambda    <- dLambda[dLambda != 0]
  n.tt       <- length(tt)

  G.all <- G_funs("PH")

  ## Fast path: skip the sandwich-variance and influence-function
  ## machinery. Useful for simulation harnesses that only need the
  ## point estimate per replication.
  if (!isTRUE(se.fit)) {
    if (n.b > 0L) {
      beta.summary <- data.frame(
        est       = b.est,
        se        = rep(NA_real_, n.b),
        model.se  = rep(NA_real_, n.b)
      )
      rownames(beta.summary) <- colnames(zi)
    } else {
      beta.summary <- NULL
    }
    out <- list(
      call        = list(time = time, status = status,
                         G.all = G.all, Gfun = "PH",
                         formula = formula, se.fit = FALSE),
      beta        = beta.summary,
      dLambda     = data.frame(time = tt, est = dLambda,
                               se = NA_real_, model.se = NA_real_),
      Lambda      = data.frame(time = tt, est = cumsum(dLambda),
                               se = NA_real_, model.se = NA_real_),
      varcov      = NULL,
      Psi.theta   = NULL,
      convergence = TRUE
    )
    class(out) <- c("fit_spt", "list")
    return(out)
  }

  dll_fun  <- spt_score_factory(G.all)
  ddll_fun <- spt_hess_factory(G.all)

  spt_finalize(b.est, dLambda, tt, xi, di, zi,
               ddll_fun, dll_fun, N, n.b,
               G.all = G.all, Gfun = "PH",
               formula = formula, time = time, status = status,
               converged = TRUE)
}

## ---- internal helpers ----

validate_columns <- function(data, vars) {
  miss <- setdiff(vars, c(colnames(data), "1"))
  miss <- miss[miss != ""]
  if (length(miss) > 0L) {
    stop("Variables not found in `data`: ",
         paste(miss, collapse = ", "), call. = FALSE)
  }
}

## Closures over G.all that produce the SPT log-likelihood, score, and
## Hessian-summed-over-i functions used by trust::trust and by
## spt_finalize() to build the influence expansion.
spt_loglik_factory <- function(G.all) {
  function(theta, xi, di, zi) {
    g.fun <- G.all$g.fun; dg.fun <- G.all$dg.fun
    n.b   <- ncol(zi)
    tt    <- sort(unique(xi[di == 1])); n.tt <- length(tt)
    if (n.b == 0L) {
      dLambda <- theta
    } else {
      b       <- theta[seq_len(n.b)]
      dLambda <- theta[-seq_len(n.b)]
    }
    if (any(dLambda <= 0)) return(-Inf)
    if (n.b == 0L) bzi <- rep(0, length(xi)) else bzi <- as.vector(zi %*% b)
    log.dLambda <- rep(0, length(xi))
    log.dLambda[di == 1] <- log(dLambda[match(xi[di == 1], tt)])
    Lambda.xi <- sum_I(xi, ">=", tt, dLambda)
    sum(di * bzi + log.dLambda +
          di * log(dg.fun(Lambda.xi * exp(bzi))) -
          g.fun(Lambda.xi * exp(bzi)))
  }
}

spt_score_factory <- function(G.all) {
  function(theta, xi, di, zi) {
    dg.fun <- G.all$dg.fun; ddg.fun <- G.all$ddg.fun
    n.b <- ncol(zi)
    tt <- sort(unique(xi[di == 1])); n.tt <- length(tt)
    if (n.b == 0L) {
      dLambda <- theta
    } else {
      b <- theta[seq_len(n.b)]; dLambda <- theta[-seq_len(n.b)]
    }
    if (any(dLambda <= 0)) return(NA)
    if (n.b == 0L) bzi <- rep(0, length(xi)) else bzi <- as.vector(zi %*% b)
    Lambda.xi <- sum_I(xi, ">=", tt, dLambda)
    xi.g.tt <- (xi >= matrix(tt, byrow = TRUE,
                             nrow = length(xi), ncol = n.tt))
    dN.tt <- (xi == matrix(tt, byrow = TRUE,
                           nrow = length(xi), ncol = n.tt)) * di
    out <- (
      di * exp(bzi) * ddg.fun(Lambda.xi * exp(bzi)) /
        dg.fun(Lambda.xi * exp(bzi)) -
        dg.fun(Lambda.xi * exp(bzi)) * exp(bzi)
    ) * xi.g.tt +
      dN.tt / matrix(dLambda, byrow = TRUE,
                     nrow = length(xi), ncol = n.tt)
    if (n.b > 0L) {
      dll.b <- zi * (
        di + di * Lambda.xi * exp(bzi) * ddg.fun(Lambda.xi * exp(bzi)) /
          dg.fun(Lambda.xi * exp(bzi)) -
          dg.fun(Lambda.xi * exp(bzi)) * Lambda.xi * exp(bzi)
      )
      out <- cbind(dll.b, out)
    }
    out
  }
}

spt_hess_factory <- function(G.all) {
  function(theta, xi, di, zi) {
    dg.fun <- G.all$dg.fun; ddg.fun <- G.all$ddg.fun
    dddg.fun <- G.all$dddg.fun
    n.b <- ncol(zi)
    tt <- sort(unique(xi[di == 1])); n.tt <- length(tt)
    if (n.b == 0L) {
      dLambda <- theta
    } else {
      b <- theta[seq_len(n.b)]; dLambda <- theta[-seq_len(n.b)]
    }
    if (any(dLambda <= 0))
      return(matrix(-Inf, length(theta), length(theta)))
    if (n.b == 0L) bzi <- rep(0, length(xi)) else bzi <- as.vector(zi %*% b)
    Lambda.xi <- sum_I(xi, ">=", tt, dLambda)
    xi.g.tt <- (xi >= matrix(tt, byrow = TRUE,
                             nrow = length(xi), ncol = n.tt))
    dN.tt <- (xi == matrix(tt, byrow = TRUE,
                           nrow = length(xi), ncol = n.tt)) * di
    out <- crossprod(
      (di * exp(bzi)^2 *
         (dddg.fun(Lambda.xi * exp(bzi)) / dg.fun(Lambda.xi * exp(bzi)) -
            (ddg.fun(Lambda.xi * exp(bzi)) /
               dg.fun(Lambda.xi * exp(bzi)))^2) -
         ddg.fun(Lambda.xi * exp(bzi)) * exp(bzi)^2
      ) * xi.g.tt, xi.g.tt) -
      diag(apply(dN.tt, 2, sum) / dLambda^2)
    if (n.b > 0L) {
      dll.bb <- crossprod(
        (di * Lambda.xi * exp(bzi) * ddg.fun(Lambda.xi * exp(bzi)) /
           dg.fun(Lambda.xi * exp(bzi)) +
           di * Lambda.xi^2 * exp(bzi)^2 *
           (dddg.fun(Lambda.xi * exp(bzi)) / dg.fun(Lambda.xi * exp(bzi)) -
              (ddg.fun(Lambda.xi * exp(bzi)) /
                 dg.fun(Lambda.xi * exp(bzi)))^2) -
           ddg.fun(Lambda.xi * exp(bzi)) * Lambda.xi^2 * exp(bzi)^2 -
           dg.fun(Lambda.xi * exp(bzi)) * Lambda.xi * exp(bzi)) * zi, zi)
      dll.dLambdab <- crossprod(
        (di * exp(bzi) *
           ddg.fun(Lambda.xi * exp(bzi)) / dg.fun(Lambda.xi * exp(bzi)) +
           di * exp(bzi)^2 * Lambda.xi *
           (dddg.fun(Lambda.xi * exp(bzi)) / dg.fun(Lambda.xi * exp(bzi)) -
              (ddg.fun(Lambda.xi * exp(bzi)) /
                 dg.fun(Lambda.xi * exp(bzi)))^2) -
           exp(bzi) * dg.fun(Lambda.xi * exp(bzi)) -
           exp(bzi)^2 * Lambda.xi * ddg.fun(Lambda.xi * exp(bzi))) * xi.g.tt,
        zi)
      out <- rbind(
        cbind(dll.bb, t(dll.dLambdab)),
        cbind(dll.dLambdab, out)
      )
    }
    out
  }
}

## Common post-processing: build summary tables, sandwich variances,
## and the influence-function expansion shared by fit_spt() and fit_ph().
spt_finalize <- function(b.est, dLambda.est, tt, xi, di, zi,
                         ddll_fun, dll_fun, N, n.b,
                         G.all, Gfun, formula, time, status,
                         converged) {
  theta.est <- c(b.est, dLambda.est)
  Imat  <- -ddll_fun(theta.est, xi, di, zi) / N
  dll   <- dll_fun(theta.est, xi, di, zi)
  Psi.theta <- dll %*% solve(Imat)
  theta.cov.model  <- solve(Imat) / N
  theta.cov.robust <- crossprod(Psi.theta, Psi.theta) / (N^2)

  n.tt <- length(tt)
  if (n.b > 0L) {
    beta.summary <- data.frame(
      est       = b.est,
      se        = sqrt(diag(theta.cov.robust)[seq_len(n.b)]),
      model.se  = sqrt(diag(theta.cov.model)[seq_len(n.b)])
    )
    rownames(beta.summary) <- colnames(zi)
    Psi.beta           <- Psi.theta[, seq_len(n.b), drop = FALSE]
    dLambda.cov.model  <- theta.cov.model[-seq_len(n.b), -seq_len(n.b)]
    dLambda.cov.robust <- theta.cov.robust[-seq_len(n.b), -seq_len(n.b)]
    Psi.dLambda        <- Psi.theta[, -seq_len(n.b), drop = FALSE]
  } else {
    beta.summary       <- NULL
    Psi.beta           <- NULL
    dLambda.cov.model  <- theta.cov.model
    dLambda.cov.robust <- theta.cov.robust
    Psi.dLambda        <- Psi.theta
  }
  dLambda.summary <- data.frame(
    time     = tt,
    est      = dLambda.est,
    se       = sqrt(diag(dLambda.cov.robust)),
    model.se = sqrt(diag(dLambda.cov.model))
  )
  Psi.Lambda <- t(apply(Psi.dLambda, 1, cumsum))
  tmp <- matrix(1, nrow = n.tt, ncol = n.tt)
  tmp[upper.tri(tmp, diag = FALSE)] <- 0
  Lambda.summary <- data.frame(
    time     = tt,
    est      = cumsum(dLambda.est),
    se       = sqrt(apply(Psi.Lambda^2, 2, sum)) / N,
    model.se = sqrt(diag(tmp %*% dLambda.cov.model %*% t(tmp)))
  )
  out <- list(
    call        = list(time = time, status = status,
                       G.all = G.all, Gfun = Gfun,
                       formula = formula),
    beta        = beta.summary,
    dLambda     = dLambda.summary,
    Lambda      = Lambda.summary,
    varcov      = list(model = theta.cov.model,
                       robust = theta.cov.robust),
    Psi.theta   = list(beta = Psi.beta,
                       dLambda = Psi.dLambda,
                       Lambda  = Psi.Lambda),
    convergence = converged
  )
  class(out) <- c("fit_spt", "list")
  out
}
