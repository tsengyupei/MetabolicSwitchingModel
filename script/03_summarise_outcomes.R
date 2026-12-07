## =============================================================================
## 03_summarise_outcomes.R — competition outcome for every simulation
## =============================================================================
## Replaces 06, 07, 08 and 10 *_outcome.R. For each simulation it computes the
## mean density over the final N_CYCLES pulse cycles, checks for a periodic
## steady state, and labels the outcome (S, R, F, S + R, ...).
##
## Usage (from final_script/):
##   Rscript 03_summarise_outcomes.R                   # every folder in output/simulations/
##   Rscript 03_summarise_outcomes.R <sim_dir> [set]   # one folder
##
## Output: output/outcomes/<set>_outcome.csv, in the same format as the
## published tables in csv/ (set defaults to the folder name, e.g. SFR_cost):
##   SFR_cost, SFR_slope, SFR_max, SR_cost, SR_slope, SR_max,
##   SF_cost,  SF_slope,  SF_max,  FR
##
## Simulation files saved by the original scripts (.RData, "pulse8_freq36" or
## "ps8_freq36" in the file name) are also read, so existing outputs can be
## re-summarised by passing their folder and the matching set name, e.g.
##   Rscript 03_summarise_outcomes.R /path/to/SGmax_sim_output SR_max

source("R/00_load.R")

summarise_sim_dir <- function(sim_dir, set = basename(sim_dir)) {
  files <- list.files(sim_dir, pattern = "(pulse|ps)[0-9]+_freq[0-9]+\\.(rds|RData)$",
                      full.names = TRUE)
  if (length(files) == 0) {
    warning("No simulation files found in ", sim_dir)
    return(invisible(NULL))
  }

  outcome_all <- bind_rows(lapply(files, function(f) {
    fname <- basename(f)
    pulse <- as.numeric(sub(".*(pulse|ps)([0-9]+)_freq.*", "\\2", fname))
    freq  <- as.numeric(sub(".*_freq([0-9]+)\\..*", "\\1", fname))
    message(sprintf("%s: pulse size = %g, interval = %g", set, pulse, freq))

    sims <- read_sim_file(f)
    res  <- bind_rows(lapply(sims, summarise_simulation, pulsefreq = freq))
    res$pulse <- pulse
    res$freq  <- freq
    rm(sims); gc()
    res
  }))
  outcome_all <- format_outcome(as.data.frame(outcome_all), set)

  outfile <- file.path(OUTCOME_DIR, outcome_file_name(set))
  write.csv(outcome_all, outfile, row.names = FALSE)
  message(sprintf("Saved %s (%d simulations, %d without a periodic steady state)",
                  outfile, nrow(outcome_all), sum(!outcome_all$stable)))
  invisible(outcome_all)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  summarise_sim_dir(args[1], if (length(args) >= 2) args[2] else basename(args[1]))
} else {
  for (d in list.dirs(SIM_DIR, recursive = FALSE)) summarise_sim_dir(d)
}
