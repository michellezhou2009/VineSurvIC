## S3 methods for the package's two main result classes:
##   "fit_spt"  -- single-marginal SPT/PH fit
##   "fit_metic" -- joint METIC fit (J = 2 or J = 3)

#' @export
print.fit_spt <- function(x, ...) {
  cat("Semiparametric transformation marginal fit\n")
  cat("  link (Gfun): ", x$call$Gfun, "\n", sep = "")
  cat("  formula:     ", deparse_one(x$call$formula), "\n", sep = "")
  cat("  converged:   ", isTRUE(x$convergence), "\n", sep = "")
  if (!is.null(x$beta)) {
    cat("\nRegression coefficients:\n")
    print(round(x$beta, 4))
  } else {
    cat("\n(intercept-only model; no regression coefficients)\n")
  }
  cat("\nBaseline cumulative hazard estimated at ",
      nrow(x$Lambda), " unique event times.\n", sep = "")
  invisible(x)
}

#' @export
summary.fit_spt <- function(object, ...) {
  out <- list(
    Gfun       = object$call$Gfun,
    formula    = object$call$formula,
    converged  = isTRUE(object$convergence),
    coefficients = object$beta,
    cumhaz       = object$Lambda
  )
  class(out) <- "summary.fit_spt"
  out
}

#' @export
predict.fit_spt <- function(object, newdata, ...) {
  predict_uX(object, newdata,
             time = object$call$time, status = object$call$status,
             formula = object$call$formula)
}

#' @export
print.fit_metic <- function(x, ...) {
  cat("VineSurvIC METIC fit (J = ", x$call$J, ")\n", sep = "")
  cat("  marginal links (Gfuns): ",
      paste(x$call$Gfuns, collapse = ", "), "\n", sep = "")
  if (x$call$J == 2L) {
    cat("  copula family (1, 2): ", x$call$copula_family, "\n", sep = "")
    cat("  copula link:          ", x$call$copula_link, "\n", sep = "")
    cat("  converged:            ", isTRUE(x$convergence), "\n", sep = "")
  } else {
    cat("  copula families: ",
        x$call$vine_spec$j1J$family,  " (1,3); ",
        x$call$vine_spec$j2J$family,  " (2,3); ",
        x$call$vine_spec$j12J$family, " (1,2|3)\n", sep = "")
  }
  invisible(x)
}

#' @export
summary.fit_metic <- function(object, ...) {
  J <- object$call$J
  if (J == 2L) {
    out <- summary_fit_metic_j2(object)
  } else {
    out <- summary_fit_metic_j3(object)
  }
  class(out) <- "summary.fit_metic"
  out
}

## ---- internal helpers used by summary.fit_metic ----

## Augment a coefficient table with implied alpha and tau when the
## copula-parameter linear predictor is intercept-only. Caller passes
## the link h.fun and the family's tau_alpha map.
implied_alpha_tau <- function(gamma_table, link_h, tau_alpha) {
  if (nrow(gamma_table) != 1L) return(NULL)
  alpha <- as.numeric(link_h(gamma_table$est))
  list(
    alpha = alpha,
    tau   = as.numeric(tau_alpha(alpha))
  )
}

summary_fit_metic_j2 <- function(object) {
  fam   <- object$call$copula_family
  rec   <- bicop_get(fam)
  link  <- link_funs(object$call$copula_link)
  gamma_tab <- object$summary$gamma_T12
  implied   <- implied_alpha_tau(gamma_tab, link$h.fun, rec$tau_alpha)

  ## Terminal-margin coefficient table from the fit_spt object. fit_ph
  ## with se.fit=FALSE returns NA SEs, which is fine to surface.
  term_beta <- object$fit_terminal$beta

  list(
    J             = 2L,
    N             = object$call$N,
    converged     = object$convergence,
    Gfuns         = object$call$Gfuns,
    copula_family = fam,
    copula_link   = object$call$copula_link,
    W_formula     = object$call$W_formula,
    gamma_T12     = gamma_tab,
    implied       = implied,
    beta_T1       = object$summary$beta_T1,
    beta_T2       = term_beta,
    Lambda_T1     = object$summary$Lambda_T1,
    Lambda_T2     = object$fit_terminal$Lambda
  )
}

summary_fit_metic_j3 <- function(object) {
  s    <- object$summary
  vine <- object$call$vine_spec

  ## For each edge, compute implied (alpha, tau) at the intercept-only
  ## W if applicable. NULL otherwise -- print() then suppresses the row.
  implied_for_edge <- function(spec, gamma_table) {
    rec <- bicop_get(spec$family)
    link.name <- spec$link %||% rec$default_link
    h.fun <- link_funs(link.name)$h.fun
    implied_alpha_tau(gamma_table, h.fun, rec$tau_alpha)
  }

  list(
    J            = 3L,
    N            = object$call$N,
    converged    = isTRUE(object$convergence),
    Gfuns        = object$call$Gfuns,
    vine         = vine,
    beta_T1      = s$T1$beta,
    beta_T2      = s$T2$beta,
    beta_T3      = s$TD$beta,
    Lambda_T1    = s$T1$cumhaz,
    Lambda_T2    = s$T2$cumhaz,
    Lambda_T3    = s$TD$cumhaz,
    gamma_13     = s[["Cop(1,3)"]],
    gamma_23     = s[["Cop(2,3)"]],
    gamma_12_3   = s[["Cop(1,2)"]],
    implied_13   = implied_for_edge(vine$j1J,  s[["Cop(1,3)"]]),
    implied_23   = implied_for_edge(vine$j2J,  s[["Cop(2,3)"]]),
    implied_12_3 = implied_for_edge(vine$j12J, s[["Cop(1,2)"]])
  )
}

#' Print a summary.fit_metic
#'
#' @param x A `summary.fit_metic` object.
#' @param digits Number of digits used by `format()` in the printed
#'   tables. Default 4.
#' @param ... unused.
#' @export
print.summary.fit_metic <- function(x, digits = 4, ...) {
  fmt <- function(df) {
    if (is.null(df) || nrow(df) == 0L) return(invisible(NULL))
    print(format(df, digits = digits, scientific = FALSE), quote = FALSE)
  }
  cat("\n=== VineSurvIC METIC fit (J = ", x$J, ") ===\n", sep = "")
  if (x$J == 2L) {
    cat("n = ", x$N, "  |  converged: ", x$converged, "\n", sep = "")
    cat("Marginals: Gfuns = (", paste(x$Gfuns, collapse = ", "), ")\n",
        sep = "")
    cat("Copula (T1, T2): ", x$copula_family,
        "  |  link: ", x$copula_link,
        "  |  W: ", deparse_one(x$W_formula), "\n", sep = "")

    if (!is.null(x$implied)) {
      cat("\nImplied at intercept-only W:\n")
      cat("  alpha = ", round(x$implied$alpha, digits),
          "    tau = ",   round(x$implied$tau,   digits), "\n", sep = "")
    }

    cat("\nCopula coefficient(s) gamma (linear-predictor scale):\n")
    fmt(x$gamma_T12)

    if (!is.null(x$beta_T1)) {
      cat("\nMarginal coefficients for T1 (nonterminal):\n")
      fmt(x$beta_T1)
    }
    if (!is.null(x$beta_T2)) {
      cat("\nMarginal coefficients for T2 (terminal):\n")
      fmt(x$beta_T2)
    }
    cat("\nBaseline cumulative hazard estimated at ",
        nrow(x$Lambda_T1), " (T1) and ",
        nrow(x$Lambda_T2), " (T2) unique event times.\n", sep = "")
  } else if (x$J == 3L) {
    edge_line <- function(label, spec) {
      cat("  ", label, ": ", spec$family,
          "  |  link: ", spec$link %||% "default",
          "  |  W: ",    deparse_one(spec$W_formula %||% (~ 1)),
          "\n", sep = "")
    }
    cat("n = ", x$N, "  |  converged: ", x$converged, "\n", sep = "")
    cat("Marginals: Gfuns = (", paste(x$Gfuns, collapse = ", "), ")\n",
        sep = "")
    cat("Vine specification:\n")
    edge_line("(1, 3)",     x$vine$j1J)
    edge_line("(2, 3)",     x$vine$j2J)
    edge_line("(1, 2 | 3)", x$vine$j12J)

    edge_block <- function(label, gamma_table, implied) {
      cat("\nCopula coefficients ", label, ":\n", sep = "")
      fmt(gamma_table)
      if (!is.null(implied)) {
        cat("  -- implied at intercept-only W: alpha = ",
            round(implied$alpha, digits),
            ",  tau = ", round(implied$tau, digits), "\n", sep = "")
      }
    }
    edge_block("(1, 3)",     x$gamma_13,   x$implied_13)
    edge_block("(2, 3)",     x$gamma_23,   x$implied_23)
    edge_block("(1, 2 | 3)", x$gamma_12_3, x$implied_12_3)

    cat("\nMarginal coefficients for T1 (nonterminal 1):\n"); fmt(x$beta_T1)
    cat("\nMarginal coefficients for T2 (nonterminal 2):\n"); fmt(x$beta_T2)
    cat("\nMarginal coefficients for T3 (terminal):\n");      fmt(x$beta_T3)

    cat("\nBaseline cumulative hazards estimated at ",
        nrow(x$Lambda_T1), " (T1), ",
        nrow(x$Lambda_T2), " (T2), and ",
        nrow(x$Lambda_T3), " (T3) unique event times.\n",
        sep = "")
  }
  invisible(x)
}

#' @export
predict.fit_metic <- function(object, newdata, ...) {
  stop("predict() is not yet implemented for class fit_metic. ",
       "It will be added in a future release; until then, ",
       "extract the marginal SPT fits from the result object and use ",
       "predict() on those.", call. = FALSE)
}
