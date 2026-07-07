## Bivariate-copula family registry.
##
## VineSurvIC's user-facing functions accept a copula family by NAME
## (e.g. "Clayton"). Internally, every family is described by a
## structured record that contains: VineCopula's integer family code
## (used for h-functions / CDF / tau<->par conversions), the parameter
## valid range, the default link function, and the analytic derivative
## machinery used by the bvic / trivic likelihood code.
##
## A new family can be added at run time via `bicop_register()`. The
## built-in families (Clayton, Frank, Gumbel, Gaussian) are registered
## when the package is loaded; see R/zzz.R.

## Internal package environment for state that survives between calls
## but is private to the package namespace.
.vinesurvic_env <- new.env(parent = emptyenv())
.vinesurvic_env$bicop_registry <- list()
.vinesurvic_env$link_registry  <- list()

#' List registered bivariate copula families
#'
#' Returns a data frame with one row per registered bivariate copula
#' family. The registry is populated by \code{\link{bicop_register}}; the built-in
#' families (Clayton, Frank, Gumbel, Gaussian) are registered when the
#' package is loaded.
#'
#' @return A data frame with columns `name`, `family_code` (the VineCopula
#'   family integer), `lwr`, `upr` (parameter valid range), and
#'   `default_link`.
#' @export
#' @examples
#' bicop_list()
bicop_list <- function() {
  reg <- .vinesurvic_env$bicop_registry
  if (length(reg) == 0L) {
    return(data.frame(name = character(), family_code = integer(),
                      lwr = numeric(), upr = numeric(),
                      default_link = character(),
                      stringsAsFactors = FALSE))
  }
  do.call(rbind, lapply(reg, function(x) {
    data.frame(
      name         = x$name,
      family_code  = x$family_code,
      lwr          = x$lwr,
      upr          = x$upr,
      default_link = x$default_link,
      stringsAsFactors = FALSE
    )
  }))
}

#' Register a bivariate copula family for use with VineSurvIC
#'
#' Registers a bivariate copula family so it can be referenced by name
#' in \code{\link{fit_metic_j2}} / \code{\link{fit_metic_j3}} and the data
#' generators. The
#' built-in families (Clayton, Frank, Gumbel, Gaussian) are registered
#' automatically; this function is intended for advanced users who want
#' to add a new family.
#'
#' @param name Character. The family name (case-sensitive) used in
#'   user-facing arguments (e.g. `"Joe"`).
#' @param family_code Integer. The VineCopula family code (see
#'   \code{\link[VineCopula]{BiCop}} for the list). Used internally for
#'   h-functions, the CDF, and Kendall's tau conversions.
#' @param lwr,upr Numeric. Lower and upper bounds of the (single) copula
#'   parameter. Used to constrain the optimization in
#'   \code{\link{fit_metic_j2}} / \code{\link{fit_metic_j3}}.
#' @param tau_alpha Function `function(alpha)` returning Kendall's tau
#'   for the given copula parameter.
#' @param Dtau_alpha Function `function(alpha)` returning the derivative
#'   of `tau_alpha` with respect to `alpha`.
#' @param default_link Character. The default link to use when modelling
#'   `alpha = h(W' gamma)`. One of `"identity"`, `"log"`, `"log-1"`, or a
#'   link previously registered via `register_link()`.
#' @param overwrite Logical. If `TRUE`, replaces an existing family with
#'   the same name. Default `FALSE`.
#'
#' @return Invisibly, the registry record (a list) just installed.
#' @export
#' @examples
#' \dontrun{
#' # Add the Joe copula (VineCopula family code 6)
#' bicop_register(
#'   name         = "Joe",
#'   family_code  = 6,
#'   lwr          = 1, upr = 30,
#'   tau_alpha    = function(a) VineCopula::BiCopPar2Tau(family = 6, par = a),
#'   Dtau_alpha   = function(a) numDeriv::grad(
#'     function(x) VineCopula::BiCopPar2Tau(6, x), a),
#'   default_link = "log-1"
#' )
#' }
bicop_register <- function(name, family_code, lwr, upr,
                           tau_alpha, Dtau_alpha,
                           default_link = "identity",
                           overwrite = FALSE) {
  stopifnot(
    is.character(name), length(name) == 1L, nzchar(name),
    is.numeric(family_code), length(family_code) == 1L,
    is.numeric(lwr), length(lwr) == 1L,
    is.numeric(upr), length(upr) == 1L, upr > lwr,
    is.function(tau_alpha), is.function(Dtau_alpha),
    is.character(default_link), length(default_link) == 1L
  )

  reg <- .vinesurvic_env$bicop_registry
  if (!overwrite && !is.null(reg[[name]])) {
    stop(sprintf(
      "Bivariate copula family \"%s\" is already registered. ", name),
      "Pass `overwrite = TRUE` to replace.", call. = FALSE)
  }

  rec <- list(
    name         = name,
    family_code  = as.integer(family_code),
    lwr          = lwr,
    upr          = upr,
    tau_alpha    = tau_alpha,
    Dtau_alpha   = Dtau_alpha,
    default_link = default_link
  )
  .vinesurvic_env$bicop_registry[[name]] <- rec
  invisible(rec)
}

## Internal: lookup a registered bivariate copula record by name.
bicop_get <- function(name) {
  rec <- .vinesurvic_env$bicop_registry[[name]]
  if (is.null(rec)) {
    avail <- names(.vinesurvic_env$bicop_registry)
    stop(sprintf("Unknown bivariate copula family \"%s\". ", name),
         "Available: ", paste(avail, collapse = ", "), call. = FALSE)
  }
  rec
}

## Internal: VineCopula family code from name (used by data generation
## and density helpers that delegate to VineCopula's BiCop* routines).
bicop_family_code <- function(name) bicop_get(name)$family_code

## Backward-compatible internal aliases used by the bvic/trivic density
## helpers migrated from simulation_new/. The underlying machinery is the
## registry, but these mirror the original symbol names so the migrated
## code keeps reading the way the manuscript describes it.

#' Backward-compatible copula record accessor
#'
#' Returns a list mirroring the original \code{MyCop()} interface from
#' \code{simulation_new/}: slots \code{lwr}, \code{upr},
#' \code{tau.alpha}, \code{Dtau.alpha}, \code{link.default}.
#'
#' @param family_name_or_code Family name string (e.g. \code{"Clayton"})
#'   or VineCopula integer family code.
#' @return Named list with copula bounds and link information.
#' @export
MyCop <- function(family_name_or_code) {
  if (is.numeric(family_name_or_code)) {
    rec <- code_to_record(family_name_or_code)
  } else {
    rec <- bicop_get(family_name_or_code)
  }
  list(
    lwr          = rec$lwr,
    upr          = rec$upr,
    tau.alpha    = rec$tau_alpha,
    Dtau.alpha   = rec$Dtau_alpha,
    link.default = rec$default_link
  )
}

#' Backward-compatible copula family code lookup
#'
#' Returns the VineCopula integer family code for a registered copula
#' family name.
#'
#' @param copula.fam Family name string, e.g. \code{"Clayton"}.
#' @return Integer VineCopula family code.
#' @export
MyCopIndex <- function(copula.fam) bicop_family_code(copula.fam)

#' Backward-compatible link function accessor
#'
#' Returns a list with slots \code{h.fun}, \code{dot.h.fun},
#' \code{ddot.h.fun}, \code{hinv.fun} for the named link.
#'
#' @param link.fun Link name string, e.g. \code{"log"}, \code{"log-1"},
#'   \code{"fisher_z"}, \code{"identity"}.
#' @return Named list of link function components.
#' @export
MylinkFun <- function(link.fun) {
  l <- link_funs(link.fun)
  list(h.fun = l$h.fun, dot.h.fun = l$dot.h.fun,
       ddot.h.fun = l$ddot.h.fun, hinv.fun = l$hinv.fun)
}

code_to_record <- function(code) {
  reg <- .vinesurvic_env$bicop_registry
  matches <- vapply(reg, function(r) r$family_code == as.integer(code),
                    logical(1))
  if (!any(matches)) {
    stop(sprintf("No registered family with VineCopula code %d.", code),
         call. = FALSE)
  }
  reg[[which(matches)[1L]]]
}
