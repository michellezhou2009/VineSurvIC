# VineSurvIC 0.1.0

Initial release.

## Features

* `fit_metic_j2()` and `fit_metic_j3()` — stage-wise pseudo-likelihood
  estimation for vine-copula METIC models (one or two nonterminal events
  plus a terminal event). PH-specialized fast paths via `fit_ph_j2()` and
  `fit_ph_j3()`.
* `fit_spt()` and `fit_ph()` — semi-parametric transformation marginal
  estimators (PH or proportional odds) with sandwich variances.
* Built-in bivariate copula registry covering Clayton, Frank, Gumbel,
  their 180-degree rotations (fClayton, fGumbel), and Gaussian.
  Closed-form Gaussian derivatives via Plackett's identity.
* User-extensible registry via `bicop_register()`; new link functions
  via `link_funs()` extension points.
* Reproducible data generators `gen_metic_data_j2()` and
  `gen_metic_data_j3()` mirroring the manuscript's Simulation Study I
  setting.
* "Getting started" vignette and a `inst/scripts/check-bmt.R` walk-through
  on the BMT semi-competing-risks dataset.

## Implementation notes

* Three latent bugs from the original simulation code were fixed during
  migration: the `links`/`families` global-scope reference in
  `metic.trivic`, the never-firing `predict.fitSPT` S3 dispatch, and an
  undefined `n.gamma12` in `prepare_trivic`.
* `prepare_bvic` includes boundary fixes ported from the data-application
  code (strict-inequality constraint check, Clayton/Gumbel/Gaussian
  zero/one nudging).
* The package implements a closed-form `d^2 c / (du1 du2)` for the
  Gaussian copula because `VineCopula::BiCopDeriv2(deriv = "u1u2",
  family = 1)` is not implemented upstream.
