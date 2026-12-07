### ===============================
### SLURM arguments
### ===============================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript 11_traitmax_sim.R <pulsesize> <pulsefreq> <outdir>")
}

pulsesize <- as.numeric(args[1])
pulsefreq <- as.numeric(args[2])
outdir <- args[3]

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
setwd(outdir)

message("Saving outputs to: ", outdir)

### ===============================
### Load required packages
### ===============================
library(deSolve)
library(tidyverse)
library(furrr)
library(future)

# Use SLURM CPUs safely
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", parallel::detectCores()))
plan(multisession, workers = ncores)

## generate umaxk combo df ----
get_value <- function(value = value){
  return(parameters[value] %>% as.vector())
}
#find all the combination that lie between the are a of two curvees

# Parameter search range for candidate Monod curves
mu_par <- c(get_value("mu2"), get_value("mu3"))
Ks_par <- c(get_value("Ks2"), get_value("Ks3"))

# Data frame to collect valid parameter combinations
valid_params <- data.frame(mu_max = numeric(0), Ks = numeric(0), switcher_state = numeric(0))

# Loop through all combinations
for (h in seq(0.14, 0.34, by = 0.02)) {
  for (par in 1:2) {
    mu_test <- (1- h) * mu_par[par] * R / ((1 - h) * Ks_par[par] + R)
    
    # If there is ANY point where the test curve lies between the two
    if(any(mu_test[0:(intersection_index-1)] > mu3[0:(intersection_index-1)]) == T & all(mu_test < mu2) == T){
      valid_params <- rbind(valid_params, data.frame(mu = (1- h) * mu_par[par], Ks = (1 - h) * Ks_par[par], switcher_state = "yield_optimized", cost = h))
    } else if(all(mu_test < mu3) == T & any(mu_test[(intersection_index -1) : length(R)] > mu2[(intersection_index -1) : length(R)]) == T){
      valid_params <- rbind(valid_params, data.frame(mu = (1- h) * mu_par[par], Ks = (1 - h) * Ks_par[par], switcher_state = "growth_optimized", cost = h))
    }
  }
}

#simulation for different parameter combination----
# Split into two groups
growth_df <- subset(valid_params, switcher_state == "growth_optimized") %>% rename_with(~ paste0(.x, "_growth"))
yield_df  <- subset(valid_params, switcher_state == "yield_optimized") %>% rename_with(~ paste0(.x, "_yield")) 

# Get all combinations of one from each group 
combo_df <- bind_cols(growth_df, yield_df)

switch_maxs <- seq(1, 3, 0.1)

param_list <- tidyr::crossing(
  combo_df,
  switch_max = switch_maxs
)


run_one_sim <- function(param_row, pulsesize, pulsefreq) {
  
  # growth-optimized phenotype
  mu1_g <- param_row$mu_growth
  Ks1_g <- param_row$Ks_growth
  
  # yield-optimized phenotype
  mu1_y <- param_row$mu_yield
  Ks1_y <- param_row$Ks_yield
  
  # symmetric switching slope
  max <- param_row$switch_max
  
  # update parameters
  Pars <- parameters
  Pars["mu1_g"] <- mu1_g
  Pars["Ks1_g"] <- Ks1_g
  Pars["mu1_y"] <- mu1_y
  Pars["Ks1_y"] <- Ks1_y
  Pars["switch_max"] <- max
  Pars["pulsesize"] <- pulsesize
  
  
  # time & pulses
  totaltime <- 1000000
  times <- seq(0, totaltime, by = 0.2)
  pulseseq <- round(seq(pulsefreq, totaltime, by = pulsefreq), 1)
  
  
  # initial state
  state <- c(
    N1_g = 1e-6,
    N1_y = 100,
    N2   = 100,
    N3   = 100,
    R    = pulsesize
  )
  
  out <- deSolve::ode(
    y = state,
    times = times,
    func = switch_ode,
    parms = Pars,
    events = list(func = respulse, time = pulseseq)
  )
  
  out <- as.data.frame(out)

out <- out[out$time >= 992800, ]
  
  # attach metadata
  out$pulsesize    <- pulsesize
  out$pulsefreq    <- pulsefreq
  out$switch_max <- max
  out$cost <- param_row$cost_growth
  out$mu1_g <- mu1_g
  out$Ks1_g <- Ks1_g
  out$mu1_y <- mu1_y
  out$Ks1_y <- Ks1_y
  
  out
}


message("Running pulsesize = ", pulsesize,
        ", pulsefreq = ", pulsefreq)

sim_list <- future_map(
  seq_len(nrow(param_list)),
  ~ run_one_sim(
    param_list[.x, ],
    pulsesize = pulsesize,
    pulsefreq = pulsefreq
  ),
  .progress = TRUE
)

outfile <- file.path(
  outdir,
  paste0("traitmax_pulse", pulsesize, "_freq", pulsefreq, ".RData")
)

save(sim_list, file = outfile)

rm(sim_list)
gc()
