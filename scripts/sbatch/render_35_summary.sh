#!/bin/bash
#SBATCH --job-name=35_render
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --time=0:30:00
#SBATCH --output=logs/35_render_%j.out
#SBATCH --error=logs/35_render_%j.err
# Rebuild the downscaled figure copies, then render scripts/35_summary_report.Rmd.
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
cd "$P3_ROOT"
export R_LIBS_USER=/gpfs1/home/j/r/jrboyd/R/x86_64-pc-linux-gnu-library/4.5
/gpfs1/home/j/r/jrboyd/miniforge3/envs/cosmx-img/bin/python $REPO/scripts/35_report_figures.py
/gpfs1/sw/rh9/pkgs/stacks/gcc/13.3.0/R/4.5.1/bin/Rscript --vanilla $REPO/scripts/sbatch/render_35_summary.R
