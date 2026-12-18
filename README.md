# Code for "Metabolic switching promotes microbial coexistence under fluctuating resources"

Tseng, Engelstädter & Letten. This folder has the code that reproduces every figure in the
main text (Fig 1–3) and the supplement (Fig S1–S10).

## Requirements

- R ≥ 4.4 (the manuscript runs used R 4.4.0)
- Packages: `deSolve` (v1.42 in the manuscript), `dplyr`, `tidyr`, `ggplot2`, `cowplot`,
  `ggpubr`, `future`, `furrr`

```r
install.packages(c("deSolve", "dplyr", "tidyr", "ggplot2", "cowplot",
                   "ggpubr", "future", "furrr"))
```

Run every script from the project root (the folder that contains `config.R`), e.g.
`Rscript script/04_figures.R`. In RStudio, `setwd()` to the project root first.

## Folder layout

```
<project root>/
├── config.R                          all settings: paths, parameter grids, run lengths
├── R/                                helper functions (sourced by every script, never run directly)
│   ├── 00_load.R                     loads packages, config and the files below
│   ├── parameters.R                  base parameters; R_mid from the respirer/fermenter intersection
│   ├── model.R                       ODE system (Eqs 1–5) and resource pulse event (Eq 6)
│   ├── param_grids.R                 switcher cost screening and the cost / slope / max grids
│   ├── simulate.R                    initial densities per community; one simulation run
│   └── outcome_functions.R           periodic steady state check and outcome classification
├── script/
│   ├── 01_simulate_switcher.R            simulations including the switcher (one fluctuation regime per call)
│   ├── 01_run_simulations.slurm          SLURM array job: runs 01 for all 126 regimes
│   ├── 02_simulate_respirer_fermenter.R  respirer vs fermenter only
│   ├── 03_summarise_outcomes.R           simulation time series -> outcome tables (CSV)
│   ├── 04_figures.R                      Fig 2, Fig 3, Fig S1–S10 from the outcome tables
│   ├── 05_figure1.R                      Fig 1 (self-contained)
│   └── 01_parameters.R, 02_ode.R,        original development scripts, kept for reference
│       11_traitmax_sim.R, 12_trait_sim.R,  (standalone; not used by the pipeline above)
│       13_traitslope_sim.R
├── data/                             published outcome tables used for the manuscript figures
│   └── <community>_<experiment>_outcome.csv, FR_outcome.csv
└── output/                           created automatically
    ├── simulations/<community>_<experiment>/*.rds
    ├── outcomes/<community>_<experiment>_outcome.csv   (same format as data/)
    └── figures/*.pdf
```

## Model notation

| Code | Manuscript | Meaning |
|---|---|---|
| `N1_g`, `N1_y` | N_g, N_y | switcher [S], growth- and yield-optimised states |
| `N2` | — | respirer [R] (gleaner) |
| `N3` | — | fermenter [F] (opportunist) |
| `cost_growth`, `cost_yield` | c_g, c_y | cost of each switcher state |
| `switch_slope` | κ_yg = κ_gy | slope of the switching function |
| `switch_max` | S_max | maximum switching rate |
| `pulse`, `freq` | S, τ | pulse size and pulse interval |

Outcome labels: `N1` = S, `N2` = R, `N3` = F, `N1_N2` = S + R, `N1_N3` = S + F,
`N2_N3` = R + F, `coexist` = S + R + F.

## Reproducing the figures

### Step 1: switcher simulations (HPC recommended)

There are three experiments × three communities = 9 simulation sets. Each set covers
126 fluctuation regimes (pulse size 7, 8, …, 20 × interval 12, 24, …, 108).

| `experiment` | What varies | `community` | Figure |
|---|---|---|---|
| `cost` | c_g and c_y independently, 0.14–0.34 by 0.02 (11 × 11) | `SFR` | Fig 2, S1 |
| `slope` | c (= c_g = c_y) × switching slope 1.0–3.0 by 0.2 (11 × 11) | `SFR` | Fig 3 (left), S2 |
| `max` | c (= c_g = c_y) × S_max 1.0–3.0 by 0.2 (11 × 11) | `SFR` | Fig 3 (right), S3 |
| `cost` / `slope` / `max` | as above | `SR` (switcher + respirer) | S4 / S5 / S6 |
| `cost` / `slope` / `max` | as above | `SF` (switcher + fermenter) | S7 / S8 / S9 |

One regime:

```bash
Rscript script/01_simulate_switcher.R cost SFR 8 36
```

All 126 regimes of one set on SLURM (edit the account and module lines first; submit
from the project root):

```bash
mkdir -p logs
sbatch --export=ALL,EXPERIMENT=cost,COMMUNITY=SFR script/01_run_simulations.slurm
```

Repeat for the other 8 experiment × community combinations.

Each simulation runs to t = 10⁶ (`T_END` in `config.R`). Only the last 7,200 time units
are saved, at Δt = 0.2. One simulation takes roughly 5–10 minutes on one core.

Simulations that have not reached a periodic steady state by t = 10⁶ are flagged with
`stable = FALSE` in the outcome tables (Step 3). In the manuscript these were rerun to
t = 10⁹: set `T_END <- 1e9` in `config.R` and rerun the affected regimes. A 10⁹ run
takes on the order of days and several GB of memory, so only rerun the flagged ones.
Rerun rows can be appended to the end of an outcome table: when a parameter combination
appears more than once, `04_figures.R` uses the last row.

### Step 2: respirer vs fermenter (Fig S10; runs on a laptop)

```bash
Rscript script/02_simulate_respirer_fermenter.R
```

### Step 3: competition outcomes

```bash
Rscript script/03_summarise_outcomes.R
```

This summarises every folder in `output/simulations/` into
`output/outcomes/<community>_<experiment>_outcome.csv`, in the same format as the published
tables in `data/`. For each simulation it:

- checks for a periodic steady state, meaning no population's cycle-end density rises or
  falls monotonically over the last 10 pulse cycles (column `stable`)
- averages each population over all time points in the last 10 cycles
- marks a species extinct when its mean is below 10⁻⁸ times the largest mean abundance

### Step 4: figures

```bash
Rscript script/04_figures.R                   # Fig 2, 3, S1–S10 from the published data/ tables
Rscript script/04_figures.R output/outcomes   # ... or from the tables you regenerated in Step 3
Rscript script/05_figure1.R                   # Fig 1 (runs its own single simulation, ~2 min)
```

To redraw the manuscript figures without running any simulations, skip Steps 1–3 and
run `Rscript script/04_figures.R`. An optional second argument sets the figure folder
(default `output/figures/`).

Figures are saved as `<figure>_<CSV set>.pdf` so each file names the table it was drawn
from:

| File | Table(s) |
|---|---|
| `Fig1.pdf` | none (simulated by `05_figure1.R`) |
| `Fig2_SFR_cost.pdf` | SFR_cost (pulse size 8–9, interval 36 and 72) |
| `Fig3_SFR_slope_SFR_max.pdf` | SFR_slope (left), SFR_max (right), same regimes as Fig 2 |
| `FigS1_SFR_cost.pdf` … `FigS9_SF_max.pdf` | the table in the file name, all regimes |
| `FigS10_FR.pdf` | FR (interval 12–72, pulse size 7–20) |

In Fig 2, Fig 3 and Fig S1–S9, a small grey dot marks runs that did not reach a periodic
steady state (`stable = FALSE`); the tile colour is the outcome at the end of that run.
The published tables in `data/` cover pulse intervals 12–72, so the figures show those
84 regimes.

Communities: `SFR` = switcher + fermenter + respirer, `SR` = switcher + respirer,
`SF` = switcher + fermenter, `FR` = fermenter + respirer.

## Changing settings

Edit `config.R`. For example, a quick test on a laptop:

```r
PULSE_SIZES <- c(8, 9); PULSE_FREQS <- c(36, 72)
T_END <- 3000; KEEP_WINDOW <- 1000
```
