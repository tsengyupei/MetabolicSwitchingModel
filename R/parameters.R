## =============================================================================
## Base model parameters (Methods: "Model Parameter Selection and Simulation")
## =============================================================================
## Species labels used throughout the code:
##   N1_g, N1_y = switcher [S], growth-optimised and yield-optimised states
##   N2         = respirer  [R] (gleaner)
##   N3         = fermenter [F] (opportunist)

monod <- function(mu_max, Ks, R) mu_max * R / (Ks + R)

MU_RESPIRER  <- 0.07; KS_RESPIRER  <- 0.1
MU_FERMENTER <- 0.30; KS_FERMENTER <- 14

## Resource grid used to (i) find where the respirer and fermenter Monod curves
## cross, which sets the switching midpoint R_mid, and (ii) screen switcher costs
## (R/param_grids.R).
R_GRID <- seq(0.01, 20, length.out = 500)
mu_respirer_curve  <- monod(MU_RESPIRER,  KS_RESPIRER,  R_GRID)
mu_fermenter_curve <- monod(MU_FERMENTER, KS_FERMENTER, R_GRID)
intersection_index <- which.min(abs(mu_respirer_curve - mu_fermenter_curve))
R_INTERSECT        <- R_GRID[intersection_index]  # ~4.14

parameters <- c(
  mu1_y = MU_RESPIRER,   # switcher, yield-optimised state: max growth rate
  Ks1_y = KS_RESPIRER,   #   ... half-saturation constant
  mu1_g = MU_FERMENTER,  # switcher, growth-optimised state: max growth rate
  Ks1_g = KS_FERMENTER,  #   ... half-saturation constant
  mu2   = MU_RESPIRER,   # respirer
  Ks2   = KS_RESPIRER,
  mu3   = MU_FERMENTER,  # fermenter
  Ks3   = KS_FERMENTER,
  d     = 0,             # dilution rate (chemostat only; 0 = pulsed batch)
  m     = 0.025,         # mortality rate (all consumers)
  Qs1_y = 0.01,          # resource quotas
  Qs1_g = 0.01,
  Qs2   = 0.01,
  Qs3   = 0.01,
  switch_max = 1,        # S_max, maximum switching rate
  switch_gy  = 1.4,      # kappa_gy, slope growth -> yield
  switch_yg  = 1.4,      # kappa_yg, slope yield -> growth
  switch_mid = R_INTERSECT, # R_mid
  R0    = 10             # inflow concentration (chemostat only; ignored when d = 0)
)
## Note: the cost c is applied by scaling mu and Ks of a switcher state by (1 - c);
## the values above are the cost-free (c = 0) values.
