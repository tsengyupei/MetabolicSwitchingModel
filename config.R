## =============================================================================
## config.R — every user-adjustable setting lives here
## =============================================================================
## All paths are relative to the final_script/ directory. Run every script from
## that directory, e.g. open final_script.Rproj in RStudio, or `cd final_script`
## before calling Rscript.

## ---- Output locations --------------------------------------------------------
OUT_DIR     <- "output"
SIM_DIR     <- file.path(OUT_DIR, "simulations")  # raw time series (large)
OUTCOME_DIR <- file.path(OUT_DIR, "outcomes")     # outcome tables you generate (03)
CSV_DIR     <- "csv"                              # published outcome tables (used by 04)
FIG_DIR     <- file.path(OUT_DIR, "figures")      # PDFs for the manuscript

## ---- Resource fluctuation regimes -------------------------------------------
PULSE_SIZES <- 7:20                 # S, resource added at each pulse
PULSE_FREQS <- seq(12, 108, by = 12) # tau, time between pulses

## ---- Switcher trait grids ----------------------------------------------------
COST_SEQ      <- seq(0.14, 0.34, by = 0.02)  # cost c (screened, see R/param_grids.R)
SWITCH_SLOPES <- seq(1, 3, by = 0.2)         # kappa_yg = kappa_gy
SWITCH_MAXS   <- seq(1, 3, by = 0.2)         # S_max

## ---- Numerical integration ---------------------------------------------------
## Every simulation runs to T_END. Runs without a periodic steady state are
## flagged (stable = FALSE) by 03_summarise_outcomes.R and can be rerun with a
## larger T_END (1e9 in the manuscript).
DT          <- 0.2   # output resolution inside the saved window
T_END       <- 1e6   # simulation length
KEEP_WINDOW <- 7200  # only the final KEEP_WINDOW time units are saved

## ---- Outcome classification --------------------------------------------------
N_CYCLES             <- 10    # final pulse cycles used for stability check and means
EXTINCTION_THRESHOLD <- 1e-8  # extinct if mean abundance / max mean abundance < this
