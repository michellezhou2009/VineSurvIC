## Internal utilities used throughout VineSurvIC.

## sum_I: cumulative-sum-by-comparison helper used in NPMLE / risk-set
## bookkeeping. For each y in `yy`, returns either the count of Yi
## satisfying the comparison FUN (when Vi is NULL), or the cumulative sum
## of Vi over the corresponding subset.
## Adapted from Cai et al.'s gnpst code; preserved verbatim from the
## existing simulation_new/helpers.R for numerical reproducibility.
sum_I <- function(yy, FUN, Yi, Vi = NULL) {
  if (FUN == "<" || FUN == ">=") { yy <- -yy; Yi <- -Yi }
  pos <- rank(c(yy, Yi), ties.method = "f")[seq_along(yy)] -
    rank(yy, ties.method = "f")
  if (substring(FUN, 2, 2) == "=") pos <- length(Yi) - pos
  if (!is.null(Vi)) {
    if (substring(FUN, 2, 2) == "=") {
      tmpind <- order(-Yi)
    } else {
      tmpind <- order(Yi)
    }
    Vi <- apply(as.matrix(Vi)[tmpind, , drop = FALSE], 2, cumsum)
    rbind(0, Vi)[pos + 1, ]
  } else {
    pos
  }
}

## G.funs: link-function family for the semiparametric transformation
## marginal model exp{ -G(int e^{beta'L} dLambda(s)) }. Two pre-specified
## members:
##   PH: G(x) = x                 -> Cox proportional hazards
##   PO: G(x) = log(1 + x)        -> proportional odds
## g.fun, dg.fun, ddg.fun, dddg.fun are G and its 1st-3rd derivatives.
G_funs <- function(Gfun) {
  switch(
    Gfun,
    "PH" = list(
      g.fun    = function(x) x,
      dg.fun   = function(x) rep(1, length(x)),
      ddg.fun  = function(x) rep(0, length(x)),
      dddg.fun = function(x) rep(0, length(x))
    ),
    "PO" = list(
      g.fun    = function(x) log(1 + x),
      dg.fun   = function(x) 1 / (1 + x),
      ddg.fun  = function(x) -1 / (1 + x)^2,
      dddg.fun = function(x) 2 / (1 + x)^3
    ),
    stop("`Gfun` must be one of \"PH\" or \"PO\".", call. = FALSE)
  )
}

## Link function machinery for the copula-parameter regression
## alpha = h(W'gamma). Returns h, h', h'', and h^{-1}. Three built-ins:
##   identity: h(x) = x
##   log:      h(x) = exp(x)
##   log-1:    h(x) = exp(x) + 1   (used for Gumbel where alpha >= 1)
## A new link can be registered via `register_link()` if needed.
link_funs <- function(link.fun) {
  reg <- .vinesurvic_env$link_registry
  if (is.null(reg) || is.null(reg[[link.fun]])) {
    stop(sprintf("Unknown link function \"%s\". ", link.fun),
         "Available links: ",
         paste(names(reg), collapse = ", "), call. = FALSE)
  }
  reg[[link.fun]]
}

## Internal: apply h^{-1} for a target alpha and link.
to_gamma <- function(alpha, link.name) link_funs(link.name)$hinv.fun(alpha)
to_alpha <- function(gamma, link.name) link_funs(link.name)$h.fun(gamma)

## Backward-compatible dot-name alias for G_funs(). Kept because the
## migrated bvic / trivic helpers still call G.funs(); roxygen does not
## flag this one as a spurious S3 method (G is not a known generic).
## sum.I has been removed -- callers were rewritten to use sum_I().
G.funs <- function(Gfun) G_funs(Gfun)

## Deparse a formula (or other R expression) into a single-string
## representation. Wraps base::deparse1 with a sane default width so
## long formulas don't wrap onto multiple lines, which would break
## as.formula(paste0(...)) call sites and corrupt printed summaries.
deparse_one <- function(x) {
  paste(deparse(x, width.cutoff = 500L), collapse = " ")
}
