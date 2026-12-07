## =============================================================================
## 01_simulate_switcher.R — simulations that include the switcher
## =============================================================================
## Replaces the original 11-19 *_sim.R scripts. One call runs every switcher
## parameter combination for ONE fluctuation regime (pulse size x interval).
##
## Usage (from final_script/):
##   Rscript 01_simulate_switcher.R <experiment> <community> <pulsesize> <pulsefreq> [outdir]
##
##   experiment : cost  | slope | max
##   community  : SFR (switcher + fermenter + respirer)
##                SR  (switcher + respirer)
##                SF  (switcher + fermenter)
##
##   experiment x community -> original script -> figure
##   cost  SFR  12_trait_sim.R          Fig 2,  S1
##   slope SFR  13_traitslope_sim.R     Fig 3A, S2
##   max   SFR  11_traitmax_sim.R       Fig 3B, S3
##   cost  SR   18_trait_SG_sim.R       S4
##   slope SR   14_traitslope_SG_sim.R  S5
##   max   SR   16_traitmax_SG_sim.R    S6
##   cost  SF   19_trait_SO_sim.R       S7
##   slope SF   15_traitslope_SO_sim.R  S8
##   max   SF   17_traitmax_SO_sim.R    S9
##
## Output: <outdir>/<community>_<experiment>_pulse<S>_freq<tau>.rds, a list of
## data frames (one per parameter combination) holding the final KEEP_WINDOW
## time units. Default outdir: output/simulations/<community>_<experiment>/
## On a SLURM cluster use 01_run_simulations.slurm to run all 126 regimes as an array.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript 01_simulate_switcher.R <cost|slope|max> <SFR|SR|SF> ",
       "<pulsesize> <pulsefreq> [outdir]", call. = FALSE)
}

source("R/00_load.R")
library(future)
library(furrr)

experiment <- match.arg(args[1], c("cost", "slope", "max"))
community  <- match.arg(args[2], c("SFR", "SR", "SF"))
pulsesize  <- as.numeric(args[3])
pulsefreq  <- as.numeric(args[4])
outdir     <- if (length(args) >= 5) args[5] else
  file.path(SIM_DIR, paste0(community, "_", experiment))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## Parallel workers: SLURM allocation if present, otherwise all cores but one
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK",
                                unset = max(1, parallel::detectCores() - 1)))
plan(multisession, workers = ncores)

param_grid <- make_param_grid(experiment)
message(sprintf("%s / %s | pulse size = %g, interval = %g | %d simulations on %d cores",
                experiment, community, pulsesize, pulsefreq, nrow(param_grid), ncores))

sim_list <- future_map(
  seq_len(nrow(param_grid)),
  ~ run_switcher_sim(param_grid[.x, , drop = FALSE], community, pulsesize, pulsefreq),
  .progress = TRUE
)
sim_list <- lapply(sim_list, function(d) { d$experiment <- experiment; d })

outfile <- file.path(outdir, sprintf("%s_%s_pulse%g_freq%g.rds",
                                     community, experiment, pulsesize, pulsefreq))
saveRDS(sim_list, outfile)
message("Saved: ", outfile)
plan(sequential)
