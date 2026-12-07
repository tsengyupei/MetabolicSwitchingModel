## =============================================================================
## Periodic steady state check and competition outcome (Methods)
## =============================================================================

STATE_COLS <- c("N1_g", "N1_y", "N2", "N3")

## Densities at the same phase of each of the last n_cycles + 1 pulse cycles
cycle_end_values <- function(dat, pulsefreq, n_cycles = N_CYCLES) {
  targets <- max(dat$time) - (n_cycles:0) * pulsefreq
  idx <- vapply(targets, function(t) which.min(abs(dat$time - t)), integer(1))
  dat[idx, STATE_COLS, drop = FALSE]
}

## A population is "not yet periodic" if its cycle-end density changes
## monotonically across the final cycles while still above 1e-8.
column_is_stable <- function(x) {
  if (length(unique(x)) == 1) return(TRUE)
  monotonic <- all(diff(x) >= 0) || all(diff(x) <= 0)
  !(monotonic && max(x) >= 1e-8)
}

is_periodic_steady_state <- function(dat, pulsefreq, n_cycles = N_CYCLES) {
  ends <- cycle_end_values(dat, pulsefreq, n_cycles)
  all(vapply(ends, column_is_stable, logical(1)))
}

## Outcome label from the long-term mean abundances.
## N1 = switcher (S), N2 = respirer (R), N3 = fermenter (F).
classify_outcome <- function(N1, N2, N3, threshold = EXTINCTION_THRESHOLD) {
  ab  <- c(N1 = N1, N2 = N2, N3 = N3)
  top <- max(ab)
  if (!is.finite(top) || top <= 0) return(NA_character_)
  present <- names(ab)[ab / top >= threshold]
  if (length(present) == 3) "coexist" else paste(present, collapse = "_")
}

## Collapse one simulated time series into a one-row summary:
## metadata + mean densities over the final n_cycles + stability + outcome.
summarise_simulation <- function(dat, pulsefreq, n_cycles = N_CYCLES) {
  win   <- dat[dat$time > max(dat$time) - n_cycles * pulsefreq, ]
  means <- colMeans(win[, c(STATE_COLS, "R")])
  N1    <- unname(means["N1_g"] + means["N1_y"])

  meta_cols <- setdiff(names(dat), c("time", STATE_COLS, "R"))
  meta <- dat[1, meta_cols, drop = FALSE]
  rownames(meta) <- NULL

  cbind(
    meta,
    as.data.frame(as.list(means)),
    data.frame(
      N1        = N1,
      stable    = is_periodic_steady_state(dat, pulsefreq, n_cycles),
      neg_value = min(win[, STATE_COLS]) < -1e-10,
      outcome   = classify_outcome(N1, means[["N2"]], means[["N3"]])
    )
  )
}

## ---- Outcome CSV format -------------------------------------------------------
## One file per simulation set, named <community>_<experiment>_outcome.csv
## (FR_outcome.csv for respirer vs fermenter), with exactly the columns of the
## published tables in csv/.
OUTCOME_COLUMNS <- list(
  FR       = c("N1_g", "N1_y", "N2", "N3", "stable", "N1", "outcome", "pulse", "freq"),
  SFR_cost = c("N1_g", "N1_y", "N2", "N3", "cost_growth", "cost_yield",
               "stable", "N1", "outcome", "pulse", "freq"),
  SR_cost  = c("N1_g", "N1_y", "N2", "N3", "pulsesize", "pulsefreq",
               "cost_growth", "cost_yield", "stable", "N1", "outcome", "pulse", "freq"),
  max      = c("N1_g", "N1_y", "N2", "N3", "mu1_g", "Ks1_g", "mu1_y", "Ks1_y",
               "switch_max", "cost", "stable", "N1", "outcome", "pulse", "freq"),
  slope    = c("N1_g", "N1_y", "N2", "N3", "mu1_g", "Ks1_g", "mu1_y", "Ks1_y",
               "switch_slope", "cost", "stable", "neg_value", "N1", "outcome",
               "pulse", "freq")
)
OUTCOME_COLUMNS$SF_cost <- OUTCOME_COLUMNS$SR_cost

outcome_file_name <- function(set) paste0(set, "_outcome.csv")

## set = folder name in output/simulations/, e.g. "SFR_cost", "SR_max", "FR"
format_outcome <- function(d, set) {
  cols <- OUTCOME_COLUMNS[[set]]
  if (is.null(cols)) cols <- OUTCOME_COLUMNS[[sub("^.*_", "", set)]]
  if (is.null(cols)) stop("Unknown simulation set: ", set, call. = FALSE)
  d$pulsesize <- d$pulse
  d$pulsefreq <- d$freq
  d <- d[order(d$pulse, d$freq), , drop = FALSE]
  d[, cols, drop = FALSE]
}

## Read a saved simulation file (.rds from this pipeline, or .RData from the
## original scripts) and always return a list of data frames.
read_sim_file <- function(path) {
  obj <- if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    readRDS(path)
  } else {
    env <- new.env()
    load(path, envir = env)
    env[[ls(env)[1]]]
  }
  if (is.data.frame(obj)) list(obj) else obj
}
