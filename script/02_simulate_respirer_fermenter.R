## =============================================================================
## 02_simulate_respirer_fermenter.R — respirer vs fermenter only (Fig S10)
## =============================================================================
## Replaces 09_gleaner_opportunist.R. Runs one simulation per fluctuation regime
## (126 in total); small enough to run on a laptop.
##
## Usage (from final_script/):  Rscript 02_simulate_respirer_fermenter.R
## Output: output/simulations/FR/FR_pulse<S>_freq<tau>.rds

source("R/00_load.R")

outdir <- file.path(SIM_DIR, "FR")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

regimes <- expand.grid(pulse = PULSE_SIZES, freq = PULSE_FREQS)

for (i in seq_len(nrow(regimes))) {
  ps <- regimes$pulse[i]
  pf <- regimes$freq[i]
  message(sprintf("[%d/%d] pulse size = %g, interval = %g", i, nrow(regimes), ps, pf))

  sim <- run_community_sim(parameters, "FR", ps, pf, meta = list(experiment = "FR"))
  saveRDS(list(sim), file.path(outdir, sprintf("FR_pulse%g_freq%g.rds", ps, pf)))
}
