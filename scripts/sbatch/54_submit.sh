#!/bin/bash
# Step 54: IHC marker levels per sample (54_ihc_sample_levels.py). pieces (CPU) -> tiles (Cellpose, GPU, NSHARD
# jobs) -> summary (CPU). "smoke": 2 slides, 3 tiles per piece, output/54_ihc_sample_levels_smoke.
#
#   cd "$P3_ROOT"
#   bash $P3_CODE/scripts/sbatch/54_submit.sh [smoke]
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
S=$REPO/scripts/54_ihc_sample_levels.py
cd "$DATA"; mkdir -p logs
SMOKE=""; [[ ${1:-} == smoke ]] && SMOKE=smoke
OUT=output/54_ihc_sample_levels; NSHARD=4; T=3:00:00
[[ -n $SMOKE ]] && OUT=output/54_ihc_sample_levels_smoke && NSHARD=1 && T=0:30:00
J0=$(sbatch --parsable --cpus-per-task=1 --mem=16G --time=1:00:00 --job-name=s54pieces \
  --output=logs/54_pieces_%j.out --error=logs/54_pieces_%j.err --wrap="$CPY -I $S $OUT pieces $SMOKE")
JOBS=""
for ((i = 0; i < NSHARD; i++)); do
  J=$(sbatch --parsable --dependency=afterok:$J0 --partition=nvgpu --gres=gpu:1 --constraint=GPU_ANY --cpus-per-task=4 \
    --mem=32G --time=$T --job-name=s54tiles$i --output=logs/54_tiles${i}_%j.out --error=logs/54_tiles${i}_%j.err \
    --wrap="export CELLPOSE_LOCAL_MODELS_PATH=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose_models S54_SHARD=$i/$NSHARD; $CPY -I $S $OUT tiles $SMOKE" 2>/dev/null)
  JOBS="$JOBS:$J"
done
J2=$(sbatch --parsable --dependency=afterok$JOBS --cpus-per-task=1 --mem=16G --time=1:00:00 --job-name=s54sum \
  --output=logs/54_summary_%j.out --error=logs/54_summary_%j.err --wrap="$CPY -I $S $OUT summary $SMOKE")
echo "pieces $J0 -> tiles ${JOBS#:} -> summary $J2   (output: $OUT)"
