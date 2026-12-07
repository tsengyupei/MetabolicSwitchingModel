## =============================================================================
## Running one simulation
## =============================================================================

## Initial densities per community (Methods). R starts at the pulse size.
INITIAL_STATES <- list(
  SFR = c(N1_g = 1e-6, N1_y = 100, N2 = 100, N3 = 100),  # 3 species
  SR  = c(N1_g = 1e-6, N1_y = 100, N2 = 100, N3 = 0),    # switcher + respirer
  SF  = c(N1_g = 1e-6, N1_y = 100, N2 = 0,   N3 = 100),  # switcher + fermenter
  FR  = c(N1_g = 0,    N1_y = 0,   N2 = 100, N3 = 100)   # fermenter + respirer
)

## Integrate the pulsed system from t_start to t_end and return only the final
## `keep_window` time units at resolution `dt`. Before the window only the pulse
## times are written out, which keeps memory low without changing the
## integration: deSolve stops at every pulse event either way.
##
## Pulses occur at every multiple of pulsefreq. deSolve reports the state just
## *before* a pulse at that time, and applies a pulse that falls on the first
## time point. So continuing from the last row of a previous call (t_start =
## its t_end) gives exactly the same trajectory as one uninterrupted run.
simulate_pulsed <- function(pars, state, pulsefreq, t_end,
                            dt = DT, keep_window = KEEP_WINDOW, t_start = 0) {
  k <- seq(ceiling(t_start / pulsefreq - 1e-9), floor(t_end / pulsefreq + 1e-9))
  pulse_times <- k[k > 0] * pulsefreq
  t_keep      <- max(t_start, t_end - keep_window)
  keep_times  <- round(seq(t_keep, t_end, by = dt), 6)
  times <- sort(unique(c(t_start, pulse_times[pulse_times < t_keep], keep_times)))

  out <- deSolve::ode(
    y      = state,
    times  = times,
    func   = switch_ode,
    parms  = pars,
    events = list(func = respulse, time = pulse_times)
  )
  out <- as.data.frame(out)
  out[out$time >= t_keep, ]
}

## Run one community at one fluctuation regime from t = 0 to t_end. `meta` (a
## one-row data frame or list) is attached to the output as constant columns.
run_community_sim <- function(pars, community, pulsesize, pulsefreq, meta = list(),
                              t_end = T_END) {
  pars["pulsesize"] <- pulsesize
  state <- c(INITIAL_STATES[[community]], R = pulsesize)
  out <- simulate_pulsed(pars, state, pulsefreq, t_end)

  out$community <- community
  out$pulse     <- pulsesize
  out$freq      <- pulsefreq
  out$t_end     <- t_end
  for (nm in names(meta)) out[[nm]] <- meta[[nm]]
  out
}

## Switcher simulation for one row of make_param_grid()
run_switcher_sim <- function(row, community, pulsesize, pulsefreq) {
  pars <- parameters
  pars["mu1_g"]      <- row$mu1_g
  pars["Ks1_g"]      <- row$Ks1_g
  pars["mu1_y"]      <- row$mu1_y
  pars["Ks1_y"]      <- row$Ks1_y
  pars["switch_gy"]  <- row$switch_slope
  pars["switch_yg"]  <- row$switch_slope
  pars["switch_max"] <- row$switch_max
  run_community_sim(pars, community, pulsesize, pulsefreq, meta = as.list(row))
}
