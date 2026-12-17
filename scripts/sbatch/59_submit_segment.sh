#!/bin/bash
# Step 59 (H&E-first): map round-1 review seeds onto IB1's CosMx-section H&E and segment H&E nuclei around each
# (Cellpose cpsam, GPU). "smoke": 4 seeds -> output/59_he_nuclei_smoke.
#   cd "$P3_ROOT" && bash <repo>/scripts/sbatch/59_submit_segment.sh [smoke]
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
MODE=${1:-}
# S59_RMAX=150 -> output/59_he_nuclei_r150 (windows 2 x (R + 15) um; default 100 -> output/59_he_nuclei)
RMAX=${S59_RMAX:-100}; OUTD=output/59_he_nuclei; [[ $RMAX != 100 ]] && OUTD=${OUTD}_r$RMAX
cd "$DATA"; mkdir -p logs
J=$(sbatch --parsable --partition=nvgpu --gres=gpu:1 --constraint=GPU_ANY --cpus-per-task=4 --mem=32G \
  --time=${S59_TIME:-1:30:00} --job-name=s59seg$RMAX --output=logs/59_segment${MODE:+_$MODE}_%j.out \
  --error=logs/59_segment${MODE:+_$MODE}_%j.err \
  --wrap="export CELLPOSE_LOCAL_MODELS_PATH=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose_models P3_CODE=$REPO S59_RMAX=$RMAX; \
$CPY -I $REPO/scripts/59_he_segment.py $OUTD $MODE" 2>/dev/null)
echo "segment $J"
