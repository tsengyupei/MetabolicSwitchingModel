## =============================================================================
## 04_figures.R — Fig 2, Fig 3 and Fig S1-S10 from the outcome tables
## =============================================================================
## Replaces 21_Plotting.R / 21_2Plotting.R. Reads the outcome CSV files and saves
## PDFs to output/figures/. A figure whose CSV is missing is skipped with a
## message.
##
## Usage (from final_script/):
##   Rscript 04_figures.R                   # published tables in csv/
##   Rscript 04_figures.R output/outcomes   # tables you regenerated with 03
##   Rscript 04_figures.R ../data ../output/figures   # input dir, figure dir
##
## Input files (<community>_<experiment>_outcome.csv):
##   SFR = switcher + fermenter + respirer, SR = switcher + respirer,
##   SF  = switcher + fermenter,            FR = fermenter + respirer
##
##   Figure  CSV                     x               y
##   Fig 2   SFR_cost_outcome.csv    cost_growth     cost_yield     (pulse 8-9, interval 36 & 72)
##   Fig 3A  SFR_slope_outcome.csv   cost            switch_slope   (pulse 8-9, interval 36 & 72)
##   Fig 3B  SFR_max_outcome.csv     cost            switch_max     (pulse 8-9, interval 36 & 72)
##   S1-S3   SFR_cost / slope / max  (all regimes)
##   S4-S6   SR_cost  / slope / max  (all regimes)
##   S7-S9   SF_cost  / slope / max  (all regimes)
##   S10     FR_outcome.csv          freq            pulse

if (!file.exists("config.R")) {
  stop("Run this script from the final_script/ directory.", call. = FALSE)
}
source("config.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(ggpubr)
})
theme_set(theme_cowplot())

args   <- commandArgs(trailingOnly = TRUE)
IN_DIR <- if (length(args) >= 1) args[1] else CSV_DIR
if (length(args) >= 2) FIG_DIR <- args[2]
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

## Regimes shown in the main-text panels and in Fig S10
SMALL_PULSES <- c(8, 9)
SMALL_FREQS  <- c(36, 72)
FR_PULSES    <- 7:20
FR_FREQS     <- seq(12, 72, by = 12)

## ---- Shared styling ---------------------------------------------------------
OUTCOME_COLOURS <- c(
  N1 = "#5CBF7A", N2 = "#E07A3F", N3 = "#4A90E2",
  N1_N2 = "#D4B25F", N1_N3 = "#6FB7D6", N2_N3 = "#B57CC6",
  coexist = "#E6E6E6"
)
OUTCOME_LABELS <- c(
  N1 = "S", N2 = "R", N3 = "F",
  N1_N2 = "S + R", N1_N3 = "S + F", N2_N3 = "R + F",
  coexist = "S + R + F"
)
AXIS_LABELS <- c(
  cost         = "Cost",
  cost_growth  = "Cost of growth-optimized state",
  cost_yield   = "Cost of yield-optimized state",
  switch_slope = "Slope of switching function",
  switch_max   = "Maximum switching rate",
  freq         = "Pulsing interval",
  pulse        = "Pulsing size"
)

read_outcome <- function(set) {
  f <- file.path(IN_DIR, paste0(set, "_outcome.csv"))
  if (!file.exists(f)) {
    message("Skipping: ", f, " not found")
    return(NULL)
  }
  d <- read.csv(f)
  ## Reruns are appended to the end of a table; keep only the last row for each
  ## parameter combination so a rerun replaces the original run.
  keys <- intersect(c("cost_growth", "cost_yield", "cost", "switch_slope",
                      "switch_max", "pulse", "freq"), names(d))
  dup <- duplicated(d[keys], fromLast = TRUE)
  if (any(dup)) {
    message(set, ": ", sum(dup), " duplicated runs replaced by the later (rerun) row")
    d <- d[!dup, ]
  }
  d$stable <- as.logical(d$stable)
  d
}

## Tile plot of outcomes.
##   size = "big"   supplement: every regime in the table, text size 22
##   size = "small" main text: SMALL_PULSES x SMALL_FREQS, text size 20
##   show_unstable: mark runs without a periodic steady state with a small grey dot
outcome_plot <- function(d, x, y, size = c("big", "small"), axis_text = NULL,
                         facet = TRUE, show_unstable = FALSE) {
  size <- match.arg(size)
  if (size == "small") d <- d[d$pulse %in% SMALL_PULSES & d$freq %in% SMALL_FREQS, ]
  text_size <- if (size == "big") 22 else 20
  if (is.null(axis_text)) axis_text <- if (size == "big") 11 else 15

  p <- ggplot(d, aes(x = .data[[x]], y = .data[[y]], fill = outcome)) +
    geom_tile(colour = "white", linewidth = 0.05)
  unstable <- d[!d$stable, ]
  if (show_unstable && nrow(unstable) > 0) {
    p <- p +
      geom_point(data = unstable, inherit.aes = FALSE,
                 aes(x = .data[[x]], y = .data[[y]]),
                 colour = "grey35", size = 0.5, shape = 16)
  }
  p <- p +
    scale_fill_manual(breaks = names(OUTCOME_COLOURS), values = OUTCOME_COLOURS,
                      labels = OUTCOME_LABELS, guide = guide_legend(order = 1)) +
    labs(x = AXIS_LABELS[[x]], y = AXIS_LABELS[[y]]) +
    theme_cowplot() +
    theme(axis.text    = element_text(size = axis_text),
          axis.title   = element_text(size = text_size),
          strip.text   = element_text(size = text_size, colour = "black"),
          legend.text  = element_text(size = text_size),
          legend.title = element_blank(),
          strip.background = element_rect(fill = NA, colour = "black", linewidth = 1))
  if (facet) p <- p + facet_grid(pulse ~ freq)
  p
}

save_fig <- function(p, file, width, height) {
  if (is.null(p)) return(invisible(NULL))
  out <- file.path(FIG_DIR, file)
  ## Render to a temp file first, then copy: writing straight into a synced
  ## folder (OneDrive) can fail with "dev.off(): write failed".
  tmp <- tempfile(fileext = paste0(".", tools::file_ext(file)))
  ggsave(tmp, plot = p, width = width, height = height, units = "in", dpi = 300)
  if (!file.copy(tmp, out, overwrite = TRUE)) stop("Could not write ", out)
  unlink(tmp)
  message("Saved: ", out)
}

plot_set <- function(set, ...) {
  d <- read_outcome(set)
  if (is.null(d)) NULL else outcome_plot(d, ...)
}

## ---- Main text -----------------------------------------------------------------
## Fig 2: costs of the two switcher states (3 species)
fig2 <- plot_set("SFR_cost", "cost_growth", "cost_yield", size = "small", show_unstable = TRUE)
save_fig(fig2, "Fig2_SFR_cost.pdf", 12, 8)

## Fig 3: (A) switching slope, (B) maximum switching rate (3 species)
horizontal_legend <- theme(legend.direction = "horizontal", legend.box = "horizontal",
                           legend.justification = "center", legend.box.just = "center")
fig3a <- plot_set("SFR_slope", "cost", "switch_slope", size = "small", show_unstable = TRUE)
fig3b <- plot_set("SFR_max",   "cost", "switch_max",   size = "small", show_unstable = TRUE)
if (!is.null(fig3a) && !is.null(fig3b)) {
  fig3 <- ggarrange(fig3a + horizontal_legend, fig3b + horizontal_legend,
                    ncol = 2, nrow = 1,
                    common.legend = TRUE, legend = "bottom")
  save_fig(fig3, "Fig3_SFR_slope_SFR_max.pdf", 18, 8)
}

## ---- Supplement: all fluctuation regimes ------------------------------------------
## All panels mark runs without a periodic steady state with a grey dot.
supp <- list(
  # figure        CSV set      x              y               axis text  unstable
  list("FigS1",     "SFR_cost",  "cost_growth", "cost_yield",   8,  TRUE),
  list("FigS2",     "SFR_slope", "cost",        "switch_slope", 11, TRUE),
  list("FigS3",     "SFR_max",   "cost",        "switch_max",   11, TRUE),
  list("FigS4",     "SR_cost",   "cost_growth", "cost_yield",   8,  TRUE),
  list("FigS5",     "SR_slope",  "cost",        "switch_slope", 11, TRUE),
  list("FigS6",     "SR_max",    "cost",        "switch_max",   11, TRUE),
  list("FigS7",     "SF_cost",   "cost_growth", "cost_yield",   8,  TRUE),
  list("FigS8",     "SF_slope",  "cost",        "switch_slope", 11, TRUE),
  list("FigS9",     "SF_max",    "cost",        "switch_max",   11, TRUE)
)
for (s in supp) {
  p <- plot_set(s[[2]], s[[3]], s[[4]], size = "big", axis_text = s[[5]],
                show_unstable = s[[6]])
  save_fig(p, paste0(s[[1]], "_", s[[2]], ".pdf"), 15, 20)  # e.g. FigS1_SFR_cost.pdf
}

## Fig S10: fermenter vs respirer only
fr <- read_outcome("FR")
if (!is.null(fr)) {
  fr <- fr[fr$freq %in% FR_FREQS & fr$pulse %in% FR_PULSES, ]
  save_fig(outcome_plot(fr, "freq", "pulse", size = "big", facet = FALSE),
           "FigS10_FR.pdf", 10, 10)
}
