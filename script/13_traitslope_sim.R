### ===============================
### SLURM arguments
### ===============================
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript trait_sim.R <pulsesize> <pulsefreq> <outdir>")
}

pulsesize <- as.numeric(args[1])
pulsefreq <- as.numeric(args[2])
outdir <- args[3]  # new argument

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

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



### Prepare parameters ----
# Find the intersection of gleaner and opportunist----
# Define resource range
R <- seq(0.01, 20, length.out = 500)

# Define Gleaner (Species 2)
mu2_max <- 0.07
Ks2 <- 0.1
mu2 <- mu2_max * R / (Ks2 + R)

# Define Opportunist (Species 3)
mu3_max <- 0.3
Ks3 <- 14
mu3 <- mu3_max * R / (Ks3 + R)

# Approximate intersection point
diff <- abs(mu2 - mu3)
intersection_index <- which.min(diff)
R_intersect <- R[intersection_index] #4.14
mu_intersect <- mu2[intersection_index] #0.068


### Parameters ----
parameters <- c(mu1_y = 0.07, # switcher max growth rate of yield-optimized state
                Ks1_y = 0.1, # switcher half saturation constant of yield-optimized state
                mu1_g = 0.3, # switcher max growth rate of growth-optimized state
                Ks1_g = 14, # switcher half saturation constant of growth-optimized state
                mu2 = 0.07, # gleaner max growth rate
                Ks2 = 0.1, # gleaner half saturation constant
                mu3 = 0.3, # opportunist max growth rate
                Ks3 = 14, # opportunist half saturation constant
                d = 0, # dilution (resources and cells) rate (only relevant for chemostat dynamics) 
                m = 0.025, #mortality rate
                Qs1_y = 0.01, # resource quotas
                Qs1_g = 0.01, # resource quotas
                Qs2 = 0.01, # resource quotas
                Qs3 = 0.01, # resource quotas
                switch_max = 1, # max switching rate for the switching function
                switch_gy = 1.4, # switching function slope for growth-optimized state to yield-optimized state
                switch_yg = 1.4, # switching function slope for yield-optimized state to growth-optimized state
                switch_mid = R_intersect, # midpoint for switching functions
                R0 = 10) # resource supply concentration under chemostat dynamics (ignored when `d` = 0)

switch_ode <- function(Time, State, Pars) {
  with(as.list(c(State, Pars)), {
    
    S_gy <- switch_max / (1 + exp(switch_gy * (R - switch_mid)))
    S_yg <- switch_max / (1 + exp(-switch_yg * (R - switch_mid)))
    
    dN1_g <- N1_g * ((mu1_g * R) / (Ks1_g + R) - d - m) +
      (S_yg * N1_y - S_gy * N1_g)
    
    dN1_y <- N1_y * ((mu1_y * R) / (Ks1_y + R) - d - m) +
      (S_gy * N1_g - S_yg * N1_y)
    
    dN2 <- N2 * ((mu2 * R) / (Ks2 + R) - d - m)
    dN3 <- N3 * ((mu3 * R) / (Ks3 + R) - d - m)
    
    dR <- d * (R0 - R) -
      N1_g * (mu1_g * R * Qs1_g) / (Ks1_g + R) -
      N1_y * (mu1_y * R * Qs1_y) / (Ks1_y + R) -
      N2    * (mu2   * R * Qs2)   / (Ks2   + R) -
      N3    * (mu3   * R * Qs3)   / (Ks3   + R)
    
    return(list(c(dN1_g, dN1_y, dN2, dN3, dR)))
  })
}

#Event function
# respulse <- function(Time, State, Pars) {
#   with(as.list(c(State, Pars)), {
#     
#     
#     R <- R + pulsesize
#     N1_g <- N1_g
#     N1_y <- N1_y
#     N2 <- N2
#     N3 <- N3
#     return(c(N1_g, N1_y, N2, N3, R))
#   })
# }

respulse <- function(Time, State, Pars) {
  with(as.list(c(State, Pars)), {
    
    R <- R + pulsesize
    
    return(c(
      N1_g = N1_g,
      N1_y = N1_y,
      N2   = N2,
      N3   = N3,
      R    = R
    ))
  })
}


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

switch_slopes <- seq(1, 3, 0.1)

param_list <- tidyr::crossing(
  combo_df,
  switch_slope = switch_slopes
)

run_one_sim <- function(param_row, pulsesize, pulsefreq) {
  
  # growth-optimized phenotype
  mu1_g <- param_row$mu_growth
  Ks1_g <- param_row$Ks_growth
  
  # yield-optimized phenotype
  mu1_y <- param_row$mu_yield
  Ks1_y <- param_row$Ks_yield
  
  # symmetric switching slope
  slope <- param_row$switch_slope
  
  # update parameters
  Pars <- parameters
  Pars["mu1_g"] <- mu1_g
  Pars["Ks1_g"] <- Ks1_g
  Pars["mu1_y"] <- mu1_y
  Pars["Ks1_y"] <- Ks1_y
  Pars["switch_gy"] <- slope
  Pars["switch_yg"] <- slope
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
  out$switch_slope <- slope
  out$cost <- param_row$cost_growth
  out$mu1_g <- mu1_g
  out$Ks1_g <- Ks1_g
  out$mu1_y <- mu1_y
  out$Ks1_y <- Ks1_y
  
  out
}

sim_list <- future_map(
  seq_len(nrow(param_list)),
  ~ run_one_sim(param_list[.x, ], pulsesize, pulsefreq),
  .progress = TRUE
)

save(
  sim_list,
  file = file.path(outdir,
                   paste0("traitslope_pulse", pulsesize, "_freq", pulsefreq, ".RData"))
)

rm(sim_list)
gc()
