#!/bin/bash
#SBATCH --job-name=s57
#SBATCH --partition=general
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=logs/57_%j.out
#SBATCH --error=logs/57_%j.err
## Step 57: H-optimus-0 groups in IB1 vs HRS candidates and the round-1 review. Submit from the data folder:
##   cd "$P3_ROOT" && sbatch <repo>/scripts/sbatch/57_submit.sh
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
source ~/.config/repos-env.sh 2>/dev/null || true
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
HERE=${S57_SCRIPTS:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts}
/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python -I $HERE/57_hoptimus_hrs.py output/57_hoptimus_hrs
