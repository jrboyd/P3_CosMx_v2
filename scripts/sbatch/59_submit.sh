#!/bin/bash
# Step 59: H-optimus-0 token clusters in the focused subset of IB1 cells near round-1 PASS candidates (score >= 4),
# one independent job per radius (cellpose env, CPU; uses step 58's tokens on scratch).
#   cd "$P3_ROOT" && bash <repo>/scripts/sbatch/59_submit.sh [smoke] [radii...]
#   default radii 50 75 100; "smoke" = 2 values of k, 200 bootstraps, output/59_hoptimus_niche_smoke
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
S58=/gpfs2/scratch/jrboyd/P3_CosMx_v2/58_tokens
OUT=output/59_hoptimus_niche
MODE=""
if [[ ${1:-} == smoke ]]; then MODE=smoke; shift; fi
RADII=("$@"); [[ ${#RADII[@]} -eq 0 ]] && RADII=(50 75 100)
cd "$DATA"; mkdir -p logs
for R in "${RADII[@]}"; do
  J=$(sbatch --parsable --cpus-per-task=1 --mem=24G --time=${S59_TIME:-3:00:00} --job-name=s59r$R \
    --output=logs/59_r${R}${MODE:+_smoke}_%j.out --error=logs/59_r${R}${MODE:+_smoke}_%j.err \
    --wrap="export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 P3_CODE=$REPO; $CPY -I $REPO/scripts/59_hoptimus_niche.py $OUT $S58 $R $MODE")
  echo "radius $R: job $J"
done
