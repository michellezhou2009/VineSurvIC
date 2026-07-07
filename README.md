
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# VineSurvIC

`VineSurvIC` provides likelihood-based regression for multivariate
event-time data subject to **informative censoring** by a terminal event
(METIC), implementing the vine-copula approach of Chen, Li, and Zhou
(2026).

The package supports:

- Semi-competing risks (one nonterminal + terminal, J = 2)
- Three-event vine models (two nonterminal + terminal, J = 3)
- Cox proportional hazards or general semiparametric transformation
  marginals — with a faster PH-only entry point
- Archimedean (Clayton, Frank, Gumbel) and Gaussian bivariate copulas
- Covariate-dependent dependence parameters via user-specified link
  functions

## Installation

``` r
# install.packages("remotes")
remotes::install_github("michellezhou2009/VineSurvIC")
```

## Quick start

### Example 1: semi-competing risks (J = 2) — BMT data

``` r
library(VineSurvIC)
library(SemiCompRisks)

data(BMT, package = "SemiCompRisks")
BMT$g <- factor(BMT$g, levels = c(2, 3, 1),
                labels = c("AML-low", "AML-high", "ALL"))

fit <- fit_ph_j2(
  data          = BMT,
  times         = c("T1", "T2"),
  statuses      = c("delta1", "delta2"),
  Z_formulas    = list(~ g, ~ g),
  copula_family = "Clayton",
  W_formula     = ~ g
)
summary(fit)
```

### Example 2: two nonterminal events + terminal event (J = 3) — Simulation Study I

``` r
set.seed(1)
dat <- gen_metic_data_j3(n = 500)   # defaults reproduce Simulation Study I

vine_spec <- list(
  j1J  = list(family = "Gumbel",   link = "log-1",    W_formula = ~ z1 + z2),
  j2J  = list(family = "Clayton",  link = "log",       W_formula = ~ z1 + z2),
  j12J = list(family = "Gaussian", link = "fisher_z",  W_formula = ~ z1 + z2)
)

fit <- fit_ph_j3(
  data       = dat,
  times      = c("time1", "time2", "timeD"),
  statuses   = c("delta1", "delta2", "deltaD"),
  Z_formulas = list(~ z1 + z2, ~ z1 + z2, ~ z1 + z2),
  vine_spec  = vine_spec
)
summary(fit)
```

## Citation

If you use `VineSurvIC` in published work, please cite:

> Chen X., Li Y., and Zhou Q. M. (2026). Analysis of multivariate event
> times under informative censoring via vine copula. *Lifetime Data
> Analysis*, submitted.
