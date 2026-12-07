## Loads packages, the configuration and all helper functions.
## Every top-level script starts with `source("R/00_load.R")`.

if (!file.exists("config.R") || !dir.exists("R")) {
  stop("Run this script from the final_script/ directory ",
       "(open final_script.Rproj, or setwd() to final_script/).", call. = FALSE)
}

suppressPackageStartupMessages({
  library(deSolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(cowplot)
})

source("config.R")
source("R/parameters.R")
source("R/model.R")
source("R/param_grids.R")
source("R/outcome_functions.R")
source("R/simulate.R")

dir.create(SIM_DIR,     recursive = TRUE, showWarnings = FALSE)
dir.create(OUTCOME_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR,     recursive = TRUE, showWarnings = FALSE)
