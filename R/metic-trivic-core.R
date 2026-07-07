## Internal: stage-wise PMLE for J = 3, the engine behind fit_metic_j3().
##
## This is a cleaned port of simulation_new/metic_trivic.R::metic.trivic.
## Two latent bugs in the original were fixed during migration:
##   (a) it referenced `links` and `families` (undefined locals) when
##       it meant the matrix arguments `copula.links` and `copula.fams`;
##       worked only because globals of those names happened to exist
##       in the calling script's environment.
##   (b) the `predict.fitSPT` S3 dispatch never fired because fitSPT
##       didn't set the result class; we now call the predict helper
##       explicitly via `predict_uX()`.
##
## Argument shape is preserved (3x3 upper-triangular matrices for
## copula.fams, copula.links, copula.fmlas) so the existing trivic
## density helpers continue to work unchanged.

metic_trivic_core <- function(data, times, deltas, fmlas, Gfuns,
                              copula.fams, copula.links, copula.fmlas,
                              ncores = 1,
                              pc.method = "foreach",
                              verbose = FALSE) {
  N <- nrow(data); J <- length(times)
  stopifnot(J == 3L)

  ## ---- Stage 1 step 1: terminal margin (T_J) ----
  if (verbose) message("Stage 1.1: terminal margin")
  timeD   <- times[J]; statusD <- deltas[J]
  fmlaD   <- fmlas[[J]]; GfunD <- Gfuns[[J]]
  deltaD  <- data[[statusD]]

  myfit <- if (GfunD == "PH") {
    fit_ph(data, time = timeD, status = statusD, formula = fmlaD)
  } else {
    fit_spt(data, time = timeD, status = statusD,
            formula = fmlaD, Gfun = GfunD)
  }
  summary.Lambda <- myfit$Lambda[, c("time", "est", "se")]
  summary.beta   <- if (is.null(myfit$beta)) NULL else
    myfit$beta[, c("est", "se")]
  ui  <- predict_uX(myfit, data, time = timeD, status = statusD,
                    formula = fmlaD)
  uD  <- ui$surv$fit
  Psi.uD <- ui$Psi.surv
  tmp <- myfit$Psi.theta
  Psi.theta <- cbind(tmp$beta, tmp$dLambda)
  resD <- list(summary.beta = summary.beta,
               summary.Lambda = summary.Lambda,
               ui = uD, Psi.ui = Psi.uD, Psi.theta = Psi.theta)

  ## ---- Stage 1 step 2: each (j, J) pair ----
  if (verbose) message("Stage 1.2: (j, J) pairs")
  res <- lapply(seq_len(J - 1), function(j) {
    timej <- times[j]; statusj <- deltas[j]
    fmlaj <- fmlas[[j]]; Gfunj <- Gfuns[j]
    Xi <- data[[timej]]; deltaT <- data[[statusj]]
    copula.link  <- MylinkFun(copula.links[j, J])
    Wmat <- stats::model.matrix(stats::as.formula(copula.fmlas[j, J]), data)
    n.gamma <- ncol(Wmat)
    copula.index <- MyCopIndex(copula.fams[j, J])
    control <- MyCop(copula.index)
    ZmatT <- stats::model.matrix(fmlaj, data)[, -1, drop = FALSE]
    n.bT  <- ncol(ZmatT)
    tk <- sort(unique(Xi[deltaT == 1])); n.tk <- length(tk)

    ## Initial values matching the user's execute.R: warm-start beta_T
    ## and dLambda_T from a marginal Cox PH fit (i.e., assume
    ## independent censoring), and use tau = 0.5 for the copula
    ## intercept. This puts trust-region in the basin near the
    ## marginal MLE, which is critical for highly-censored events
    ## where the bvic likelihood is multimodal under cold start.
    ph.fmla <- stats::as.formula(
      paste0("survival::Surv(", timej, ",", statusj, ")",
             deparse_one(fmlaj)))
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
      ## Fallback: if the Breslow grid doesn't match tk exactly (rare,
      ## tied-time edge cases), fall back to a flat value that is in
      ## the right ballpark.
      dLambda.ini <- rep(mean(bh$hazard) / max(1, length(bh$hazard)),
                         n.tk)
    }
    gamma.ini <- copula.link$hinv.fun(
      VineCopula::BiCopTau2Par(copula.index, tau = 0.5))
    if (n.gamma > 1) gamma.ini <- c(gamma.ini, rep(0, n.gamma - 1))
    theta.ini <- c(gamma.ini, b.ini, dLambda.ini)

    objfun <- function(x) {
      dat_bvic <- prepare_bvic(
        theta = x, thetaT = FALSE, Xi = Xi, deltaT = deltaT, ZmatT = ZmatT,
        copula.link = copula.link, Wmat = Wmat, GfunT = Gfunj,
        control = control)
      out <- llfuns.bvic(
        u1 = dat_bvic$ui, u2 = uD, d1 = deltaT, d2 = deltaD,
        copula.index = copula.index, alphai = dat_bvic$alphai,
        yes.constraint = dat_bvic$yes.constraint,
        only.ll = FALSE, theta1 = FALSE, dat_bvic = dat_bvic,
        copula.link = copula.link, Wmat = Wmat)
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
    est.res <- trust::trust(objfun, theta.ini, 5, 100, iterlim = 300,
                            minimize = FALSE, blather = TRUE)
    theta.est <- est.res$argument
    dat_bvic <- prepare_bvic(
      theta = theta.est, thetaT = FALSE, Xi = Xi, deltaT = deltaT,
      ZmatT = ZmatT, copula.link = copula.link, Wmat = Wmat,
      GfunT = Gfunj, control = control)
    lls <- llfuns.bvic(
      u1 = dat_bvic$ui, u2 = uD, d1 = deltaT, d2 = deltaD,
      copula.index = copula.index, alphai = dat_bvic$alphai,
      yes.constraint = dat_bvic$yes.constraint,
      only.ll = FALSE, theta1 = FALSE, dat_bvic = dat_bvic,
      copula.link = copula.link, Wmat = Wmat, yes.dllDu2 = TRUE)
    Imat <- -lls$ddlln
    dll.k <- lls$dll.u2; dll.k[is.na(dll.k)] <- 0
    Psi <- lls$dll; Psi[is.na(Psi)] <- 0
    Psi.theta <- Psi + Psi.uD %*% dll.k / N
    Vmat <- crossprod(Psi.theta, Psi.theta) / N
    theta.cov <- solve(Imat) %*% Vmat %*% solve(Imat) / N
    theta.se <- sqrt(diag(theta.cov))
    Psi.theta <- Psi.theta %*% solve(Imat)

    gamma.est <- theta.est[seq_len(n.gamma)]
    gamma.se  <- theta.se[seq_len(n.gamma)]
    Psi.gamma <- Psi.theta[, seq_len(n.gamma), drop = FALSE]
    etai.gamma <- as.vector(Wmat %*% matrix(gamma.est, ncol = 1))
    alphai <- copula.link$h.fun(etai.gamma)
    summary.gamma <- data.frame(est = gamma.est, se = gamma.se)
    rownames(summary.gamma) <- colnames(Wmat)

    thetaT.est <- theta.est[-seq_len(n.gamma)]
    thetaT.se  <- theta.se[-seq_len(n.gamma)]
    thetaT.cov <- theta.cov[-seq_len(n.gamma), -seq_len(n.gamma)]
    Psi.thetaT <- Psi.theta[, -seq_len(n.gamma), drop = FALSE]

    if (n.bT == 0L) {
      bT.est <- bT.se <- summary.beta <- NULL
      dLambdaT.est <- thetaT.est
      dLambdaT.cov <- thetaT.cov
      bz <- rep(0, N)
    } else {
      bT.est <- thetaT.est[seq_len(n.bT)]
      bT.se  <- thetaT.se[seq_len(n.bT)]
      summary.beta <- data.frame(est = bT.est, se = bT.se)
      rownames(summary.beta) <- colnames(ZmatT)
      dLambdaT.est <- thetaT.est[-seq_len(n.bT)]
      dLambdaT.cov <- thetaT.cov[-seq_len(n.bT), -seq_len(n.bT)]
      bz <- as.vector(ZmatT %*% bT.est)
    }
    LambdaT.est <- cumsum(dLambdaT.est)
    LambdaT.var <- vapply(seq_len(n.tk), function(k) {
      a <- matrix(0, nrow = 1, ncol = n.tk); a[1, seq_len(k)] <- 1
      as.numeric(a %*% dLambdaT.cov %*% t(a))
    }, numeric(1))
    summary.LambdaT <- data.frame(
      time = tk, est = LambdaT.est, se = sqrt(LambdaT.var)
    )
    ebz <- exp(bz)
    LambdaT.Xi <- sum_I(Xi, ">=", tk, dLambdaT.est)
    dLambdaT.Xi <- rep(0, N)
    dLambdaT.Xi[deltaT == 1] <- dLambdaT.est[match(Xi[deltaT == 1], tk)]
    G.all <- G.funs(Gfunj)
    uiT <- exp(-G.all$g.fun(LambdaT.Xi * ebz))
    Xi.g.tk <- 1 * (Xi >= matrix(tk, byrow = TRUE, nrow = N, ncol = n.tk))
    dN.tk   <- 1 * (Xi == matrix(tk, byrow = TRUE, nrow = N,
                                 ncol = n.tk)) * deltaT
    A <- cbind(ZmatT * LambdaT.Xi * ebz, Xi.g.tk * ebz) *
      uiT * G.all$dg.fun(LambdaT.Xi * ebz)
    Psi.uiT <- -Psi.theta[, -seq_len(n.gamma)] %*% t(A)

    list(
      summary.gamma = summary.gamma,
      summary.beta  = summary.beta,
      summary.Lambda = summary.LambdaT,
      alphai = alphai,
      gamma.est = gamma.est, Psi.gamma = Psi.gamma,
      thetaT.est = thetaT.est, Psi.thetaT = Psi.thetaT,
      ui = uiT, Psi.ui = Psi.uiT,
      delta = deltaT, copula.index = copula.index,
      Wmat = Wmat, copula.link = copula.link,
      G.all = G.all, Lambda.Xi = LambdaT.Xi,
      dLambda.Xi = dLambdaT.Xi, dLambda.tk = dLambdaT.est,
      bz = bz, Xi.g.tk = Xi.g.tk, dN.tk = dN.tk, Zmat = ZmatT
    )
  })
  names(res) <- paste0("(", seq_len(J - 1), ",", J, ")")

  summary.all <- lapply(res, function(o) list(beta = o$summary.beta,
                                              cumhaz = o$summary.Lambda))
  names(summary.all) <- paste0("T", seq_len(J - 1))
  summary.all$TD <- list(beta = resD$summary.beta,
                         cumhaz = resD$summary.Lambda)
  gamma.all <- lapply(res, function(o) o$summary.gamma)
  names(gamma.all) <- paste0("Cop", names(res))
  summary.all <- c(summary.all, gamma.all)

  Psi.all <- lapply(res, function(o) o$Psi.thetaT)
  names(Psi.all) <- paste0("T", seq_len(J - 1))
  Psi.all$TD <- resD$Psi.theta
  Psi.gamma.all <- lapply(res, function(o) o$Psi.gamma)
  names(Psi.gamma.all) <- paste0("Cop", names(res))
  Psi.all <- c(Psi.all, Psi.gamma.all)

  ## ---- Stage 2: gamma_{1, 2 | 3} ----
  if (verbose) message("Stage 2: gamma_{1,2|3}")
  link12 <- MylinkFun(copula.links[1, 2])
  Wmat12 <- stats::model.matrix(stats::as.formula(copula.fmlas[1, 2]), data)
  n.gamma12 <- ncol(Wmat12)
  index12 <- MyCopIndex(copula.fams[1, 2])
  control12 <- MyCop(index12)
  gamma12.ini <- link12$hinv.fun(VineCopula::BiCopTau2Par(index12, tau = 0.5))
  if (n.gamma12 > 1) gamma12.ini <- c(gamma12.ini, rep(0, n.gamma12 - 1))

  trivic_obj <- function(x, only.ll) {
    dat.trivic <- prepare_trivic(theta = x, index12 = index12,
                                 link12 = link12, Wmat12 = Wmat12,
                                 control12 = control12, N = N,
                                 thetaT = TRUE, datT = NULL)
    lln.trivic.PMLE(
      uu1 = res[[1]]$ui, uu2 = res[[2]]$ui, uu3 = uD,
      dd1 = res[[1]]$delta, dd2 = res[[2]]$delta, dd3 = deltaD,
      par12 = dat.trivic$alphai, par1 = res[[1]]$alphai,
      par2 = res[[2]]$alphai,
      index12 = index12, index1 = res[[1]]$copula.index,
      index2 = res[[2]]$copula.index, link12 = link12,
      Wmat12 = Wmat12, yes.constraint = dat.trivic$yes.constraint,
      only.ll = only.ll, pc.method = pc.method)
  }

  if (n.gamma12 == 1L) {
    gamma12.est <- stats::nlm(
      f = function(x) {
        val <- tryCatch(-trivic_obj(x, only.ll = TRUE)$lln,
                       error = function(e) Inf)
        if (!is.finite(val)) .Machine$double.xmax else val
      },
      p = gamma12.ini)$estimate
  } else {
    objfun <- function(x) {
      out <- trivic_obj(x, only.ll = FALSE)
      f <- out$lln
      g <- if (any(is.na(out$dll))) NA else apply(out$dll, 2, mean,
                                                  na.rm = TRUE)
      list(value = f, gradient = g, hessian = out$ddlln)
    }
    est.res <- trust::trust(objfun, gamma12.ini, 5, 100, iterlim = 300,
                            minimize = FALSE, blather = TRUE)
    gamma12.est <- est.res$argument
  }

  dat.trivic <- prepare_trivic(theta = gamma12.est, index12 = index12,
                               link12 = link12, Wmat12 = Wmat12,
                               control12 = control12, N = N,
                               thetaT = TRUE, datT = NULL)
  lls <- lln.trivic.PMLE(
    uu1 = res[[1]]$ui, uu2 = res[[2]]$ui, uu3 = uD,
    dd1 = res[[1]]$delta, dd2 = res[[2]]$delta, dd3 = deltaD,
    par12 = dat.trivic$alphai, par1 = res[[1]]$alphai,
    par2 = res[[2]]$alphai,
    index12 = index12, index1 = res[[1]]$copula.index,
    index2 = res[[2]]$copula.index, link12 = link12,
    Wmat12 = Wmat12, yes.constraint = dat.trivic$yes.constraint,
    only.ll = FALSE, pc.method = pc.method)
  dlls <- dll.trivic.PMLE(
    uu1 = res[[1]]$ui, uu2 = res[[2]]$ui, uu3 = uD,
    dd1 = res[[1]]$delta, dd2 = res[[2]]$delta, dd3 = deltaD,
    par12 = dat.trivic$alphai, par1 = res[[1]]$alphai,
    par2 = res[[2]]$alphai,
    index12 = index12, index1 = res[[1]]$copula.index,
    index2 = res[[2]]$copula.index,
    yes.constraint = dat.trivic$yes.constraint,
    pc.method = pc.method)
  alpha12 <- dat.trivic$alphai
  alpha12.lp <- link12$hinv.fun(alpha12)
  Imat <- -lls$ddlln

  ## Influence-function corrections from each upstream stage.
  apply_corr <- function(Psi.in, dll.in) {
    dll.in[is.na(dll.in)] <- 0
    dll.in <- dll.in * link12$dot.h.fun(alpha12.lp) * Wmat12
    Psi.in %*% dll.in
  }
  Psi.u1 <- apply_corr(res[[1]]$Psi.ui, dlls$ll.Dpar12.Du1)
  Psi.u2 <- apply_corr(res[[2]]$Psi.ui, dlls$ll.Dpar12.Du2)
  Psi.u3 <- apply_corr(Psi.uD,           dlls$ll.Dpar12.Du3)

  par_correction <- function(stage_idx, dll.in) {
    alphai <- res[[stage_idx]]$alphai
    copula.link <- res[[stage_idx]]$copula.link
    Psi.gamma <- res[[stage_idx]]$Psi.gamma
    Wmat <- res[[stage_idx]]$Wmat
    alphai.lp <- copula.link$hinv.fun(alphai)
    dll.in[is.na(dll.in)] <- 0
    dll.in <- dll.in * link12$dot.h.fun(alpha12.lp) * Wmat12
    apply(dll.in, 2, function(x)
      apply(Psi.gamma * copula.link$dot.h.fun(alphai.lp) * Wmat * x,
            1, sum))
  }
  Psi.par1 <- par_correction(1L, dlls$ll.Dpar12.Dpar1)
  Psi.par2 <- par_correction(2L, dlls$ll.Dpar12.Dpar2)

  Psi <- lls$dll; Psi[is.na(Psi)] <- 0
  Psi.gamma <- Psi +
    (Psi.u1 + Psi.u2 + Psi.u3 + Psi.par1 + Psi.par2) / N
  Vmat <- crossprod(Psi.gamma, Psi.gamma) / N
  gamma.cov <- solve(Imat) %*% Vmat %*% solve(Imat) / N
  gamma.se <- sqrt(diag(gamma.cov))
  Psi.gamma <- Psi.gamma %*% solve(Imat)
  summary.gamma12 <- data.frame(est = gamma12.est, se = gamma.se)
  rownames(summary.gamma12) <- colnames(Wmat12)

  summary.all$`Cop(1,2)` <- summary.gamma12
  Psi.all$`Cop(1,2)` <- Psi.gamma

  list(summary = summary.all, Psi = Psi.all)
}
