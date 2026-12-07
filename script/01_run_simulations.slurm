#!/bin/bash
## =============================================================================
## SLURM array job: one array task per fluctuation regime (14 sizes x 9 intervals = 126)
## =============================================================================
## Submit from the final_script/ directory, once per experiment x community, e.g.
##   mkdir -p logs
##   sbatch --export=ALL,EXPERIMENT=cost,COMMUNITY=SFR  01_run_simulations.slurm
##   sbatch --export=ALL,EXPERIMENT=slope,COMMUNITY=SFR 01_run_simulations.slurm
##   sbatch --export=ALL,EXPERIMENT=max,COMMUNITY=SFR   01_run_simulations.slurm
##   ... and the same with COMMUNITY=SR and COMMUNITY=SF (9 submissions in total)
##
## Edit the account / partition / module lines for your cluster. The manuscript
## runs used UQ Bunya (R 4.4.0).
#SBATCH --job-name=switcher_sim
#SBATCH --account=CHANGE_ME
#SBATCH --partition=general
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --array=0-125
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

module purge
module load r/4.4.0-combo-EPYC3-only   # change to the R module on your cluster

: "${EXPERIMENT:?set EXPERIMENT=cost|slope|max via --export}"
: "${COMMUNITY:?set COMMUNITY=SFR|SR|SF via --export}"

# Must match PULSE_SIZES and PULSE_FREQS in config.R
pulse_sizes=(7 8 9 10 11 12 13 14 15 16 17 18 19 20)
pulse_freqs=(12 24 36 48 60 72 84 96 108)

i=${SLURM_ARRAY_TASK_ID}
ps=${pulse_sizes[$((i / ${#pulse_freqs[@]}))]}
pf=${pulse_freqs[$((i % ${#pulse_freqs[@]}))]}

cd "$SLURM_SUBMIT_DIR"
echo "Started $(date) on $(hostname): ${EXPERIMENT} ${COMMUNITY} pulse=${ps} freq=${pf}"
Rscript 01_simulate_switcher.R "$EXPERIMENT" "$COMMUNITY" "$ps" "$pf"
echo "Finished $(date)"
