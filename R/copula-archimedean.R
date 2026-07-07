## Built-in Archimedean families: Clayton, Frank, Gumbel, plus the
## 180-degree rotations of Clayton and Gumbel ("survival" copulas in
## VineCopula's terminology).
##
## Family codes match VineCopula::BiCop():
##   3  = Clayton, 4  = Gumbel, 5  = Frank,
##   23 = fClayton (Clayton 180), 24 = fGumbel (Gumbel 180).
## The rotations have negative parameter ranges and use the matching
## "neglog" / "neglog-1" links so the unconstrained linear predictor
## maps into the family's parameter space.

clayton_record <- function() {
  list(
    name         = "Clayton",
    family_code  = 3L,
    lwr          = 0,
    upr          = 28,
    tau_alpha    = function(alpha) alpha / (alpha + 2),
    Dtau_alpha   = function(alpha) 2 / (alpha + 2)^2,
    default_link = "log"
  )
}

gumbel_record <- function() {
  list(
    name         = "Gumbel",
    family_code  = 4L,
    lwr          = 1,
    upr          = 17,
    tau_alpha    = function(alpha) 1 - 1 / alpha,
    Dtau_alpha   = function(alpha) 1 / (alpha^2),
    default_link = "log-1"
  )
}

frank_record <- function() {
  ## Closed-form-free debye-style integral; preserve numerical behaviour
  ## of simulation_new/helpers.R::MyCop("5"). Vectorized in alpha.
  tau_alpha <- function(alpha) {
    f <- function(t) t / (exp(t) - 1)
    vapply(alpha, function(a) {
      if (abs(a) < .Machine$double.eps^0.5) return(0)
      1 - 4 / a + (4 / a^2) * stats::integrate(f, lower = 0, upper = a)$value
    }, numeric(1))
  }
  Dtau_alpha <- function(alpha) {
    f <- function(t) t / (exp(t) - 1)
    vapply(alpha, function(a) {
      if (abs(a) < .Machine$double.eps^0.5) return(1 / 9) ## limit
      4 / a^2 + 4 / (a * (exp(a) - 1)) -
        (8 / a^3) * stats::integrate(f, lower = 0, upper = a)$value
    }, numeric(1))
  }
  list(
    name         = "Frank",
    family_code  = 5L,
    lwr          = -35,
    upr          = 35,
    tau_alpha    = tau_alpha,
    Dtau_alpha   = Dtau_alpha,
    default_link = "identity"
  )
}

## Rotated families. Their tau/Dtau formulas are the originals applied
## to |alpha|; we keep the sign of tau matching the rotated dependence
## (negative for fClayton/fGumbel since the rotation flips concordance).
fclayton_record <- function() {
  list(
    name         = "fClayton",
    family_code  = 23L,
    lwr          = -28,
    upr          = 0,
    tau_alpha    = function(alpha) -abs(alpha) / (abs(alpha) + 2),
    Dtau_alpha   = function(alpha)  2 / (abs(alpha) + 2)^2 * sign(alpha),
    default_link = "neglog"
  )
}

fgumbel_record <- function() {
  list(
    name         = "fGumbel",
    family_code  = 24L,
    lwr          = -17,
    upr          = -1,
    tau_alpha    = function(alpha) -(1 - 1 / abs(alpha)),
    Dtau_alpha   = function(alpha) -1 / (alpha^2),
    default_link = "neglog-1"
  )
}
