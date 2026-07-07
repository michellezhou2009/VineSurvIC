#' VineSurvIC: Vine Copula Models for Multivariate Survival Data under Informative Censoring
#'
#' Likelihood-based regression for multivariate event-time data subject to
#' informative censoring by a terminal event (METIC), implementing the
#' vine-copula approach of Chen, Li, and Zhou (2026).
#'
#' The package implements the stage-wise pseudo maximum likelihood
#' estimation procedure described in the manuscript. The first tree of the
#' vine has a star structure with the terminal event at the root; for J = 3,
#' the second tree contains a single edge for the between-nonterminal
#' dependence given the terminal event time.
#'
#' @section Main entry points:
#' \describe{
#'   \item{\code{\link{fit_metic_j2}}, \code{\link{fit_metic_j3}}}{General
#'         semiparametric-transformation marginal estimators (Cox PH or
#'         proportional odds).}
#'   \item{\code{\link{fit_ph_j2}}, \code{\link{fit_ph_j3}}}{PH-only
#'         specialized estimators \(faster than the general path\).}
#'   \item{\code{\link{fit_spt}}}{Single-marginal NPMLE for a
#'         semiparametric transformation regression model.}
#'   \item{\code{\link{gen_metic_data_j2}}, \code{\link{gen_metic_data_j3}}}{
#'         Reproducible data generators used in the vignette and
#'         simulation studies.}
#'   \item{\code{\link{bicop_register}}, \code{\link{bicop_list}}}{
#'         Extensible bivariate-copula registry for adding new families.}
#' }
#'
#' @references
#' Chen X., Li Y., and Zhou Q. M. (2026). Analysis of multivariate event
#' times under informative censoring via vine copula. *Lifetime Data
#' Analysis*, submitted.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom magrittr %>%
#' @importFrom foreach foreach %dopar%
## usethis namespace: end
NULL

## Quiet R CMD check on data-generator column names that are referenced
## by name in the data.frame() returns (and via subset() / [[...]]).
## `.` is magrittr's pipe placeholder used by `do.call(rbind, .)`.
## `i` is the foreach loop index used inside %dopar% blocks.
utils::globalVariables(c(
  "time1", "time2", "timeD",
  "delta1", "delta2", "deltaD",
  "z1", "z2",
  ".", "i"
))
