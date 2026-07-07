## Internal: trivariate vine copula log-likelihood and analytic
## derivatives used by fit_metic_j3() Stage 2.
##
## Migrated from simulation_new/helpers_trivic.R. All functions in this
## file are PACKAGE-INTERNAL: they are not exported. The user-facing
## entry point for J=3 is fit_metic_j3() in R/fit-metic-j3.R.
##
## The density / derivative code is kept verbatim from the existing
## simulation_new/ implementation to preserve numerical reproducibility
## with the manuscript's simulation results.
density_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopCDF(cu1, cu2, family = index12, par = par12)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar12_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    MyCopula(index12)$dC.para(cu1, cu2, par12)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar1_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) 
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1)  *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) +
      VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) + 
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar2_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Du1_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 +
      VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Du2_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 +
      VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar12_Dpar12_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    MyCopula(index12)$dC.para2(cu1, cu2, par12)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv2(cu2, cu1, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv2(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar1_Dpar1_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) ^ 2 +
      VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv2(u1, u3, deriv = "par", family = index1, par = par1) 
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopHfuncDeriv2(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) ^ 2  *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) +
      VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv2(u1, u3, deriv = "par", family = index1, par = par1)  *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) +
      VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1)  *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) +
      # term 2
      VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) +
      VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv2(u1, u3, deriv = "par", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) ^ 2 *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv2(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) ^ 2 *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv2(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par",family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      # term 2
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv2(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar2_Dpar2_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) ^ 2 +
      VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv2(u2, u3, deriv = "par", family = index2, par = par2)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) ^ 2* 
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv2(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1 
    VineCopula::BiCopHfuncDeriv2(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) ^ 2 * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv2(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopDeriv(u2, u3, deriv = "par",family = index2, par = par2) +
      # term2
      VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2",family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2) +
      VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv2(u2, u3, deriv = "par", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) ^ 2 *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) + 
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv2(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2) +
      # term2
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv2(u2, u3, deriv = "par", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Du1_Du1_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 +
      VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopHfuncDeriv2(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 3 +
      VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      2 * VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) +
      # term2
      VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) +
      VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv2(u1, u3, deriv = "u1", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term 1
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 3 *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      2 * VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      # term2
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv2(u1, u3, deriv = "u1", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Du2_Du2_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 +
      VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1 
    VineCopula::BiCopHfuncDeriv2(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 3 +
      VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      2 * VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2) +
      # term2
      VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2) +
      VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv2(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 3 +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      2 * VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2) +
      # term2
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv2(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar12_Dpar1_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) 
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv2(cu2, cu1, deriv = "par1u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1)  *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) +
      VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "par1u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) + 
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar12_Dpar2_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv2(cu1, cu2, deriv = "par1u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "par1u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar12_Du1_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv2(cu2, cu1, deriv = "par1u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 +
      VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "par1u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar12_Du2_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv2(cu1, cu2, deriv = "par1u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 +
      VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "par1u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "par", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar1_Dpar2_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2)  *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) 
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1)  *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    MyCopula(index12)$dC.u1u1u2u2(cu1, cu2, par12) * 
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2) +
      # term2
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar1_Du1_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3,  family = index1, par = par1) * 
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1)  +
      VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) 
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term 1
    VineCopula::BiCopHfuncDeriv2(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1)  *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 +
      VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1)  *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) +
      VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1)  *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) +
      # term2
      VineCopula::BiCopHfuncDeriv(cu2, cu1, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) +
      VineCopula::BiCopHfunc1(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv2(u1, u3, deriv = "par1u1", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      # term2
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)  *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv2(u1, u3, deriv = "par1u1", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar1_Du2_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1)  *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1 
    MyCopula(index12)$dC.u1u1u2u2(cu1, cu2, par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2) +
      # term2
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "par", family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar2_Du1_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    MyCopula(index12)$dC.u1u1u2u2(cu1, cu2, par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      # term2
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Dpar2_Du2_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)  *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) +
      VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)  *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) + 
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopHfuncDeriv2(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2)  ^ 2 + 
      VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) * 
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2) +
      #term2
      VineCopula::BiCopHfuncDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2) +
      VineCopula::BiCopHfunc2(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv2(u2, u3, deriv = "par1u1", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    # term1
    VineCopula::BiCopDeriv2(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) +
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopHfuncDeriv(u2, u3, deriv = "par", family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2) +
      # term2
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "par", family = index2, par = par2) +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) *
      VineCopula::BiCopDeriv2(u2, u3, deriv = "par1u1", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
density_Du1_Du2_trivic = function(index12){
  out = c();
  out[[1]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1)
  } # (0, 0)
  out[[2]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2  +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1)
  } # (1, 0)
  out[[3]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) * 
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 +
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) * 
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (0, 1)
  out[[4]] = function(u1, u2, u3, par12, par1, par2, index12, index1, index2){
    cu1 = VineCopula::BiCopHfunc2(u1, u3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(u2, u3, family = index2, par = par2)
    #term1
    MyCopula(index12)$dC.u1u1u2u2(cu1, cu2, par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 + 
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u1", family = index12, par = par12) *
      VineCopula::BiCopPDF(u1, u3, family = index1, par = par1) ^ 2 *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2) +
      #term2
      VineCopula::BiCopDeriv(cu1, cu2, deriv = "u2", family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) *
      VineCopula::BiCopPDF(u2, u3, family = index2, par = par2) ^ 2 + 
      VineCopula::BiCopPDF(cu1, cu2, family = index12, par = par12) *
      VineCopula::BiCopDeriv(u1, u3, deriv = "u1", family = index1, par = par1) *
      VineCopula::BiCopDeriv(u2, u3, deriv = "u1", family = index2, par = par2)
  } # (1, 1)
  return(out)
}
funsData_trivic <- function(Funs, d1, d2, u1, u2, u3, alpha12, alpha1, alpha2,
                            index12, index1, index2, integrate = TRUE, 
                            pc.method = "foreach"){
  funs = Funs(index12)
  grp = d1 + 2 * d2 + 1
  out = NULL
  for (k in 1 : 4){
    myfun = funs[[k]]
    index = which(grp == k)
    ## Use length() not sum(): see the parallel comment in funsData_bvic.
    if (length(index) > 0L) {
      if (integrate) {
        if (pc.method == "foreach"){
          ll = foreach(i = index, .combine = c, .packages = c("VineCopula")) %dopar% {
            myint = function(uu){
              myfun(
                u1 = rep(u1[i], length(uu)), u2 = rep(u2[i], length(uu)),
                u3 = uu, par12 = alpha12[i], par1 = alpha1[i], par2 = alpha2[i],
                index12 = index12, index1 = index1, index2 = index2)
            }
            pracma::integral(myint, xmin = 0, xmax = u3[i])
          }
        }
        if (pc.method == "none"){
          ## Sequential evaluation, no parallelism. Use this for small
          ## or moderate sample sizes (e.g., simulations), where the
          ## per-subject integral cost is small relative to the IPC
          ## overhead of a parallel backend. For real-data analyses
          ## with n in the thousands, prefer "foreach" with a
          ## registered cluster.
          ll = vapply(index, function(i){
            myint = function(uu){
              myfun(
                u1 = rep(u1[i], length(uu)), u2 = rep(u2[i], length(uu)),
                u3 = uu, par12 = alpha12[i], par1 = alpha1[i], par2 = alpha2[i],
                index12 = index12, index1 = index1, index2 = index2)
            }
            pracma::integral(myint, xmin = 0, xmax = u3[i])
          }, numeric(1))
        }
        if (pc.method == "mclapply"){
          ## Fork-based parallelism via parallel::mclapply. macOS/Linux
          ## only -- on Windows mclapply silently runs sequentially.
          ## Convenient for interactive runs on a Unix box where no
          ## foreach backend is registered.
          ll =  parallel::mclapply(
            index, function(i){
              myint = function(uu){
                myfun(
                  u1 = rep(u1[i], length(uu)), u2 = rep(u2[i], length(uu)),
                  u3 = uu, par12 = alpha12[i], par1 = alpha1[i], par2 = alpha2[i],
                  index12 = index12, index1 = index1, index2 = index2)
              }
              pracma::integral(myint, xmin = 0, xmax = u3[i])
            }
          ) %>% unlist()
        }
      } else {
        ll = myfun(
          u1 = u1[index], u2 = u2[index], u3 = u3[index],
          par12 = alpha12[index], par1 = alpha1[index], par2 = alpha2[index],
          index12 = index12, index1 = index1, index2 = index2)
      }
      out = rbind(out, data.frame(index = index, ll = ll))
    }
  }
  ## Defensive: same NULL-input guard as funsData_bvic.
  if (is.null(out) || nrow(out) == 0L) return(numeric(0))
  out = out[order(out$index), , drop = FALSE]
  return(out$ll)
}
prepare_trivic = function(theta, index12, link12, Wmat12, control12, N, 
                          thetaT = FALSE, datT = NULL){
  theta0 = theta
  n.gamma = ncol(Wmat12); copula.para = theta0[1 : n.gamma]
  alphai = link12$h.fun(
    as.vector(Wmat12 %*% matrix(copula.para, byrow = F, ncol = 1))
  )
  yes.constraint = min(alphai) < control12$lwr | 
    max(alphai) > control12$upr
  if (!thetaT) {
    ## Bug fix: original code referenced an undefined `n.gamma12` here;
    ## the local `n.gamma` (from line above) is the correct quantity.
    theta0 = theta[- c(1 : n.gamma)]
    ## T1 ----
    Xi = datT$X1; deltaT = datT$d1; ZmatT = datT$Zmat1; 
    GfunT = datT$Gfun1; Wmat = datT$Wmat1; copula.link = datT$link1
    control = datT$control1
    n.bT = ncol(ZmatT); n.gamma = ncol(Wmat); 
    tk = sort(unique(Xi[deltaT == 1])); n.tk = length(unique(tk))
    Xi.g.tk = 1 * (Xi >= matrix(tk, byrow = T, nrow = N, ncol = n.tk)) 
    dN.tk = 1*(Xi == matrix(tk, byrow = T, nrow = N, ncol = n.tk)) * deltaT
    copula.para = theta0[1 : n.gamma]
    alphai = copula.link$h.fun(
      as.vector(Wmat %*% matrix(copula.para, byrow = F, ncol = 1))
    )
    yes.constraint =  yes.constraint |  
      min(alphai) < control$lwr | max(alphai) > control$upr
    if (n.bT == 0){
      dLambdaT = theta0[n.gamma + c(1 : n.tk)]; bzT = rep(0, N) 
    } else{
      bT = theta0[n.gamma + c(1 : n.bT)]; 
      dLambdaT = theta0[n.gamma + n.bT + c(1 : n.tk)] 
      bzT = as.vector(ZmatT %*% bT); 
    }
    dLambdaT.Xi = rep(0, N)
    dLambdaT.Xi[deltaT == 1] = dLambdaT[match(Xi[deltaT == 1], tk)]
    LambdaT.Xi = sum_I(Xi, ">=", tk, dLambdaT)
    G.all = G.funs(GfunT)
    uiT = exp(- G.all$g.fun(LambdaT.Xi * exp(bzT)))
    yes.constraint = yes.constraint | any(dLambdaT < 0) 
    dat1 = list(
      alphai = alphai, ui = uiT, G.all = G.all, Lambda.Xi = LambdaT.Xi, 
      dLambda.Xi = dLambdaT.Xi, dLambda.tk = dLambdaT,
      bz = bzT, Xi.g.tk = Xi.g.tk, dN.tk = dN.tk, Zmat = ZmatT)
    ## T2 ----
    theta0 = theta0[-c(1: (n.gamma + n.bT + n.tk))]
    Xi = datT$X2; deltaT = datT$d2; ZmatT = datT$Zmat2; 
    GfunT = datT$Gfun2; Wmat = datT$Wmat2; copula.link = datT$link2
    control = datT$control1
    n.bT = ncol(ZmatT); n.gamma = ncol(Wmat); 
    tk = sort(unique(Xi[deltaT == 1])); n.tk = length(unique(tk))
    Xi.g.tk = 1 * (Xi >= matrix(tk, byrow = T, nrow = N, ncol = n.tk)) 
    dN.tk = 1*(Xi == matrix(tk, byrow = T, nrow = N, ncol = n.tk)) * deltaT
    copula.para = theta0[1 : n.gamma]
    alphai = copula.link$h.fun(
      as.vector(Wmat %*% matrix(copula.para, byrow = F, ncol = 1))
    )
    yes.constraint =  yes.constraint |  
      min(alphai) < control$lwr | max(alphai) > control$upr
    if (n.bT == 0){
      dLambdaT = theta0[n.gamma + c(1 : n.tk)]; bzT = rep(0, N) 
    } else{
      bT = theta0[n.gamma + c(1 : n.bT)]; 
      dLambdaT = theta0[n.gamma + n.bT + c(1 : n.tk)] 
      bzT = as.vector(ZmatT %*% bT); 
    }
    dLambdaT.Xi = rep(0, N)
    dLambdaT.Xi[deltaT == 1] = dLambdaT[match(Xi[deltaT == 1], tk)]
    LambdaT.Xi = sum_I(Xi, ">=", tk, dLambdaT)
    G.all = G.funs(GfunT)
    uiT = exp(- G.all$g.fun(LambdaT.Xi * exp(bzT)))
    yes.constraint = yes.constraint | any(dLambdaT < 0) 
    dat2 = list(
      alphai = alphai, ui = uiT, G.all = G.all, Lambda.Xi = LambdaT.Xi, 
      dLambda.Xi = dLambdaT.Xi, dLambda.tk = dLambdaT,
      bz = bzT, Xi.g.tk = Xi.g.tk, dN.tk = dN.tk, Zmat = ZmatT)
    out = list(alphai = alphai, yes.constraint = yes.constraint,
               dat1 = dat1, dat2 = dat2)
  } else {
    out = list(alphai = alphai, yes.constraint = yes.constraint)
  } 
  return(out)
}
lln.trivic.PMLE = function(uu1, uu2, uu3, dd1, dd2, dd3, par12, par1, par2, 
                           index12, index1, index2, link12, Wmat12, 
                           yes.constraint, only.ll = FALSE, 
                           pc.method = "foreach"){
  ## Constraint-violation early return. The original code returned a
  ## bare -Inf here, which broke callers that index out$lln. Return a
  ## list with all three slots populated and *numerically valid* (zero
  ## gradient, negative-definite Hessian) so trust::trust shrinks its
  ## region cleanly instead of crashing on NA arithmetic in the blather
  ## diagnostic. value = -Inf is the signal to reject the step.
  if (yes.constraint) {
    n.g <- ncol(Wmat12)
    return(list(lln   = -Inf,
                dll   = matrix(0, length(uu1), n.g),
                ddlln = -diag(n.g)))
  }
  ## --- non-violated path ---
  {
    N = length(uu1)
    n0 = sum(dd3 == 0)   # no-terminal-event subjects (may be 0 when
                         # the terminal time is fully observed, as in
                         # the manuscript's crowdfunding application)
    cu1 = VineCopula::BiCopHfunc2(uu1, uu3, family = index1, par = par1)
    cu2 = VineCopula::BiCopHfunc2(uu2, uu3, family = index2, par = par2)
    if (index12 == 4) {
      cu1[cu1 == 1] = exp(- 1 / N)
      cu2[cu2 == 1] = exp(- 1 / N)
    }
    ll1.all = llfuns.bvic(
      u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1], d1 = dd1[dd3 == 1],
      d2 = dd2[dd3 == 1], copula.index = index12, alphai = par12[dd3 == 1],
      yes.constraint = yes.constraint,
      only.ll = only.ll, theta1 = TRUE, dat_bvic =  NULL,
      copula.link = link12, Wmat = Wmat12[dd3 == 1, ,drop = F],
      yes.dllDu2 = FALSE)
    lln1.sum = ll1.all$lln * sum(dd3 == 1)

    if (n0 > 0) {
      dd = funsData_trivic(
        Funs = density_trivic,
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0],
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0],
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0],
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1,
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      ll0 = log(dd)
    } else {
      dd  = numeric(0)
      ll0 = numeric(0)
    }
    lln = (lln1.sum + sum(ll0)) / N
    if (only.ll) out = list(lln = lln) else{
      n.gamma12 = ncol(Wmat12)
      ## ll.Dgamma12 ----
      ll1.Dgamma12 = ll1.all$dll
      ll.Dgamma12 = matrix(NA, nrow = N, ncol = n.gamma12)
      ll.Dgamma12[dd3 == 1, ] = ll1.Dgamma12
      ## ll.Dgamma12.Dgamma12 ----
      ll1.Dgamma12.Dgamma12 = ll1.all$ddlln * sum(dd3 == 1)

      if (n0 > 0) {
        alpha12.lp = link12$hinv.fun(par12[dd3 == 0])
        dd.Dpar12 = funsData_trivic(
          Funs = density_Dpar12_trivic,
          d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0],
          u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0],
          alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0],
          alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1,
          index2 = index2, integrate = TRUE, pc.method = pc.method)
        ll0.Dpar12 = dd.Dpar12 / dd
        ll0.Dgamma12 = ll0.Dpar12 * link12$dot.h.fun(alpha12.lp) *
          Wmat12[dd3 == 0, , drop = F]
        ll.Dgamma12[dd3 == 0, ] = ll0.Dgamma12

        dd.Dpar12.Dpar12 = funsData_trivic(
          Funs = density_Dpar12_Dpar12_trivic,
          d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0],
          u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0],
          alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0],
          alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1,
          index2 = index2, integrate = TRUE, pc.method = pc.method)
        ll0.Dpar12.Dpar12 = dd.Dpar12.Dpar12 / dd - ll0.Dpar12 ^ 2
        ll0.Dgamma12.Dgamma12 = matrix(
          apply((ll0.Dpar12.Dpar12 * (link12$dot.h.fun(alpha12.lp) ^ 2) +
                   ll0.Dpar12 * link12$ddot.h.fun(alpha12.lp)) *
                  Wmat12[dd3 == 0, rep(1 : n.gamma12, n.gamma12), drop = F] *
                  Wmat12[dd3 == 0, rep(1 : n.gamma12, each = n.gamma12), drop = F],
                2, mean, na.rm = T),
          byrow = T, nrow = n.gamma12, ncol = n.gamma12) * n0
      } else {
        ## n0 = 0: the dd3 == 0 contribution to the gradient and
        ## Hessian is exactly zero. Skip the empty-subset arithmetic
        ## that would otherwise propagate NaN through `apply` on a
        ## 0-row matrix.
        ll0.Dgamma12.Dgamma12 = matrix(0, nrow = n.gamma12, ncol = n.gamma12)
      }
      ll.Dgamma12.Dgamma12 = (ll1.Dgamma12.Dgamma12 + ll0.Dgamma12.Dgamma12) /
        N
      out = list(lln = lln, dll = ll.Dgamma12, ddlln = ll.Dgamma12.Dgamma12)
    }
  }
  return(out)
}
dll.trivic.PMLE = function(uu1, uu2, uu3, dd1, dd2, dd3, par12, par1, par2, 
                           index12, index1, index2, yes.constraint, 
                           pc.method = "foreach"){
  if (yes.constraint) 
    stop("Some parameter estimates are not in their domain") else {
      N = length(uu1)
      cu1 = VineCopula::BiCopHfunc2(uu1, uu3, family = index1, par = par1)
      cu2 = VineCopula::BiCopHfunc2(uu2, uu3, family = index2, par = par2)
      if (index12 == 4) {
        cu1[cu1 == 1] = exp(- 1 / N)
        cu2[cu2 == 1] = exp(- 1 / N)
      }
      ## density ----
      out1 = funsData_bvic(
        Funs = density_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1])
      out0 = funsData_trivic(
        Funs = density_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      dd = rep(NA, N); dd[dd3 == 1] = out1; dd[dd3 == 0] = out0
      ## Dpar12 ----
      out1 = funsData_bvic(
        Funs = density_Dpar_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) 
      out0 = funsData_trivic(
        Funs = density_Dpar12_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      dd.Dpar12 = rep(NA, N); dd.Dpar12[dd3 == 1] = out1; 
      dd.Dpar12[dd3 == 0] = out0
      ## Du1 ----
      out1 = funsData_bvic(
        Funs = density_Du1_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopPDF(u1 = uu1[dd3 == 1], u2 = uu3[dd3 == 1], 
                 family = index1, par = par1[dd3 == 1])
      out0= funsData_trivic(
        Funs = density_Du1_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      dd.Du1 = rep(NA, N); dd.Du1[dd3 == 1] = out1; dd.Du1[dd3 == 0] = out0
      ## Du2 ----
      out1 = funsData_bvic(
        Funs = density_Du2_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopPDF(u1 = uu2[dd3 == 1], u2 = uu3[dd3 == 1], 
                 family = index2, par = par2[dd3 == 1])
      out0 = funsData_trivic(
        Funs = density_Du2_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      dd.Du2 = rep(NA, N); dd.Du2[dd3 == 1] = out1; dd.Du2[dd3 == 0] = out0
      ## Dpar1
      out1 = funsData_bvic(
        Funs = density_Du1_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopHfuncDeriv(u1 = uu1[dd3 == 1], u2 = uu3[dd3 == 1], deriv = "par",
                        family = index1, par = par1[dd3 == 1])
      out0= funsData_trivic(
        Funs = density_Dpar1_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      dd.Dpar1 = rep(NA, N); dd.Dpar1[dd3 == 1] = out1; dd.Dpar1[dd3 == 0] = out0
      ## Dpar2 ----
      out1 = funsData_bvic(
        Funs = density_Du2_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopHfuncDeriv(u1 = uu2[dd3 == 1], u2 = uu3[dd3 == 1], deriv = "par",
                        family = index2, par = par2[dd3 == 1])
      out0= funsData_trivic(
        Funs = density_Dpar2_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      dd.Dpar2 = rep(NA, N); dd.Dpar2[dd3 == 1] = out1; dd.Dpar2[dd3 == 0] = out0
      ## Dpar12.Dparu1 ----
      out1 = funsData_bvic(
        Funs = density_Dpar_Du1_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopPDF(u1 = uu1[dd3 == 1], u2 = uu3[dd3 == 1], 
                 family = index1, par = par1[dd3 == 1])
      out0 = funsData_trivic(
        Funs = density_Dpar12_Du1_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      dd.Dpar12.Du1 = rep(NA, N); dd.Dpar12.Du1[dd3 == 1] = out1; 
      dd.Dpar12.Du1[dd3 == 0] = out0
      ## Dpar12.Du2 ----
      out1 = funsData_bvic(
        Funs = density_Dpar_Du2_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopPDF(u1 = uu2[dd3 == 1], u2 = uu3[dd3 == 1], 
                 family = index2, par = par2[dd3 == 1])
      out0 = funsData_trivic(
        Funs = density_Dpar12_Du2_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      dd.Dpar12.Du2 = rep(NA, N); dd.Dpar12.Du2[dd3 == 1] = out1; 
      dd.Dpar12.Du2[dd3 == 0] = out0
      ## Dpar12.Dpar1----
      out1 = funsData_bvic(
        Funs = density_Dpar_Du1_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopHfuncDeriv(u1 = uu1[dd3 == 1], u2 = uu3[dd3 == 1], deriv = "par",
                        family = index1, par = par1[dd3 == 1])
      out0= funsData_trivic(
        Funs = density_Dpar12_Dpar1_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      dd.Dpar12.Dpar1 = rep(NA, N); dd.Dpar12.Dpar1[dd3 == 1] = out1; 
      dd.Dpar12.Dpar1[dd3 == 0] = out0
      ## Dpar12.Dpar2 ----
      out1 = funsData_bvic(
        Funs = density_Dpar_Du2_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopHfuncDeriv(u1 = uu2[dd3 == 1], u2 = uu3[dd3 == 1], deriv = "par",
                        family = index2, par = par2[dd3 == 1])
      out0 = funsData_trivic(
        Funs = density_Dpar12_Dpar2_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = TRUE, pc.method = pc.method)
      dd.Dpar12.Dpar2 = rep(NA, N); dd.Dpar12.Dpar2[dd3 == 1] = out1; 
      dd.Dpar12.Dpar2[dd3 == 0] = out0
      ll.Dpar12.Du1 = dd.Dpar12.Du1 / dd - (dd.Dpar12 / dd) * (dd.Du1 / dd)
      ll.Dpar12.Du2 = dd.Dpar12.Du2 / dd - (dd.Dpar12 / dd) * (dd.Du2 / dd)
      ll.Dpar12.Dpar1 = dd.Dpar12.Dpar1 / dd - (dd.Dpar12 / dd) * (dd.Dpar1 / dd)
      ll.Dpar12.Dpar2 = dd.Dpar12.Dpar2 / dd - (dd.Dpar12 / dd) * (dd.Dpar2 / dd)
      ## Du3 ----
      out1 = funsData_bvic(
        Funs = density_Du1_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopHfuncDeriv(u1 = uu1[dd3 == 1], u2 = uu3[dd3 == 1], deriv = "u2",
                        family = index1, par = par1[dd3 == 1]) +
        funsData_bvic(
          Funs = density_Du2_bvic, 
          d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
          u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
          copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopHfuncDeriv(u1 = uu2[dd3 == 1], u2 = uu3[dd3 == 1], deriv = "u2",
                        family = index2, par = par2[dd3 == 1]) 
      out0 = funsData_trivic(
        Funs = density_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = FALSE, pc.method = pc.method)
      dd.Du3 = rep(NA, N); dd.Du3[dd3 == 1] = out1; dd.Du3[dd3 == 0] = out0
      ## Dpar12.Du3 ----
      out1 = funsData_bvic(
        Funs = density_Dpar_Du1_bvic, 
        d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
        u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
        copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopHfuncDeriv(u1 = uu1[dd3 == 1], u2 = uu3[dd3 == 1], deriv = "u2",
                        family = index1, par = par1[dd3 == 1]) +
        funsData_bvic(
          Funs = density_Dpar_Du2_bvic, 
          d1 = dd1[dd3 == 1], d2 = dd2[dd3 == 1], 
          u1 = cu1[dd3 == 1], u2 = cu2[dd3 == 1],
          copula.index = index12, para = par12[dd3 == 1]) *
        VineCopula::BiCopHfuncDeriv(u1 = uu2[dd3 == 1], u2 = uu3[dd3 == 1], deriv = "u2",
                        family = index2, par = par2[dd3 == 1]) 
      out0 = funsData_trivic(
        Funs = density_Dpar12_trivic, 
        d1 = dd1[dd3 == 0], d2 = dd2[dd3 == 0], 
        u1 = uu1[dd3 == 0], u2 = uu2[dd3 == 0], u3 = uu3[dd3 == 0], 
        alpha12 = par12[dd3 == 0], alpha1 = par1[dd3 == 0], 
        alpha2 = par2[dd3 == 0], index12 = index12, index1 = index1, 
        index2 = index2, integrate = FALSE, pc.method = pc.method)
      dd.Dpar12.Du3 = rep(NA, N); dd.Dpar12.Du3[dd3 == 1] = out1; 
      dd.Dpar12.Du3[dd3 == 0] = out0
      ll.Dpar12.Du3 = dd.Dpar12.Du3 / dd - (dd.Dpar12 / dd) * (dd.Du3 / dd)
      return(list(ll.Dpar12.Du1 = ll.Dpar12.Du1, 
                  ll.Dpar12.Du2 = ll.Dpar12.Du2,
                  ll.Dpar12.Du3 = ll.Dpar12.Du3,
                  ll.Dpar12.Dpar1 = ll.Dpar12.Dpar1, 
                  ll.Dpar12.Dpar2 = ll.Dpar12.Dpar2))
    }
}
llfuns.trivic.MLE = function(uu1, uu2, uu3, dd1, dd2, dd3, par12, par1, par2, 
                             index12, index1, index2, link12, Wmat12, 
                             dat1, dat2, yes.constraint, pc.method = "foreach"){
  if (yes.constraint)
    return(list(lln = -Inf, dll = NA, ddlln = NA)) else {
      N = length(uu1)
      cu1 = VineCopula::BiCopHfunc2(uu1, uu3, family = index1, par = par1)
      cu2 = VineCopula::BiCopHfunc2(uu2, uu3, family = index2, par = par2)
      if (index12 == 4) {
        cu1[cu1 == 1] = exp(- 1 / N)
        cu2[cu2 == 1] = exp(- 1 / N)
      }
    }
}
