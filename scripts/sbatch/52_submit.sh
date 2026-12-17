#!/bin/bash
# Step 52: H&E -> CosMx stage-2 piece fit, stage-2b displacement field, stage-3 FOV fit and the same-section test (52_he_fine_register.py).
#   pieces + field + fovs (CPU) -> nuclei (Cellpose on the warped H&E, GPU) + match (CPU work, run in the GPU job)
#
#   cd "$P3_ROOT"
#   bash $P3_CODE/scripts/sbatch/52_submit.sh [smoke]
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
[[ -x $CPY ]] || { echo "no Cellpose env" >&2; exit 1; }
cd "$DATA"; mkdir -p logs
SMOKE="${1:-}"; OUT=output/52_he_fine_registration
[[ "$SMOKE" == "smoke" ]] && OUT=output/52_he_fine_registration_smoke
S52="$REPO/scripts/52_he_fine_register.py"
J1=$(sbatch --parsable --cpus-per-task=1 --mem=48G --time=3:00:00 --job-name=s52cpu \
  --output=logs/52_cpu_%j.out --error=logs/52_cpu_%j.err \
  --wrap="$CPY -I $S52 $OUT pieces $SMOKE && $CPY -I $S52 $OUT field $SMOKE && $CPY -I $S52 $OUT fovs $SMOKE")
J2=$(sbatch --parsable --dependency=afterok:$J1 --partition=nvgpu --gres=gpu:1 --constraint=GPU_ANY \
  --cpus-per-task=4 --mem=32G --time=2:00:00 --job-name=s52gpu \
  --output=logs/52_gpu_%j.out --error=logs/52_gpu_%j.err \
  --wrap="export CELLPOSE_LOCAL_MODELS_PATH=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose_models; $CPY -I $S52 $OUT nuclei $SMOKE && $CPY -I $S52 $OUT match $SMOKE" 2>/dev/null)
echo "pieces+field+fovs $J1 -> nuclei+match $J2   (output: $OUT)"
