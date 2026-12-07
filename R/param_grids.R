## =============================================================================
## Switcher parameter grids
## =============================================================================

## Screen costs c in COST_SEQ. A cost is kept for a state only if the
## cost-scaled Monod curve stays "between" the two specialists:
##   yield-optimised  (scaled respirer):  always below the respirer, and above the
##                                       fermenter somewhere below R_mid
##   growth-optimised (scaled fermenter): always below the fermenter, and above the
##                                       respirer somewhere above R_mid
switcher_cost_candidates <- function(cost_seq = COST_SEQ) {
  base <- list(yield  = c(mu = MU_RESPIRER,  Ks = KS_RESPIRER),
               growth = c(mu = MU_FERMENTER, Ks = KS_FERMENTER))
  idx <- intersection_index
  n   <- length(R_GRID)
  rows <- list()

  for (h in cost_seq) {
    for (state in names(base)) {
      mu   <- unname((1 - h) * base[[state]]["mu"])
      Ks   <- unname((1 - h) * base[[state]]["Ks"])
      test <- monod(mu, Ks, R_GRID)

      ok <- if (state == "yield") {
        any(test[1:(idx - 1)] > mu_fermenter_curve[1:(idx - 1)]) &&
          all(test < mu_respirer_curve)
      } else {
        all(test < mu_fermenter_curve) &&
          any(test[(idx - 1):n] > mu_respirer_curve[(idx - 1):n])
      }
      if (ok) rows[[length(rows) + 1]] <- data.frame(state = state, cost = h, mu = mu, Ks = Ks)
    }
  }
  do.call(rbind, rows)
}

## One row per simulation, with switcher traits ready to drop into `parameters`.
##   "cost"  : c_g and c_y varied independently (all combinations)   -> Fig 2, S1, S4, S7
##   "slope" : c_g = c_y, crossed with kappa (symmetric slope)       -> Fig 3A, S2, S5, S8
##   "max"   : c_g = c_y, crossed with S_max                         -> Fig 3B, S3, S6, S9
make_param_grid <- function(experiment = c("cost", "slope", "max")) {
  experiment <- match.arg(experiment)
  cand <- switcher_cost_candidates()

  g <- cand[cand$state == "growth", c("cost", "mu", "Ks")]
  names(g) <- c("cost_growth", "mu1_g", "Ks1_g")
  y <- cand[cand$state == "yield", c("cost", "mu", "Ks")]
  names(y) <- c("cost_yield", "mu1_y", "Ks1_y")

  if (experiment == "cost") {
    grid <- merge(g, y, by = NULL)
    grid$cost <- NA_real_
  } else {
    g$key <- round(g$cost_growth, 6)
    y$key <- round(y$cost_yield, 6)
    grid <- merge(g, y, by = "key")
    grid$key  <- NULL
    grid$cost <- grid$cost_growth
  }

  grid$switch_slope <- parameters[["switch_gy"]]
  grid$switch_max   <- parameters[["switch_max"]]
  if (experiment == "slope") {
    grid$switch_slope <- NULL
    grid <- merge(grid, data.frame(switch_slope = SWITCH_SLOPES), by = NULL)
  }
  if (experiment == "max") {
    grid$switch_max <- NULL
    grid <- merge(grid, data.frame(switch_max = SWITCH_MAXS), by = NULL)
  }
  grid
}
