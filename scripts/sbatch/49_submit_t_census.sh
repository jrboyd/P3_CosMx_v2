#!/bin/bash
# Step 49: label-free T accounting + DNA-only lymphocyte census (49_script_t_census.R header).
#   fovs (R) -> [cells (R, BPCells, all 4.4M cells)] and [split polygons (awk, netfiles) -> Cellpose
#   census (GPU array over all FOVs of both slides)] -> census (R)
#
#   cd "$P3_ROOT"
#   bash $P3_CODE/scripts/sbatch/49_submit_t_census.sh [smoke]
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
[[ -x $CPY ]] || { echo "no Cellpose env" >&2; exit 1; }
cd "$DATA"; mkdir -p logs
SMOKE="${1:-}"; OUT=output/49_t_census; NT=32
[[ "$SMOKE" == "smoke" ]] && { OUT=output/49_t_census_smoke; NT=1; }
mkdir -p "$OUT"; rm -f "$OUT"/overlap_[0-9]*.csv "$OUT"/nuclei_[0-9]*.csv
RR="$REPO/scripts/sbatch/run_rscript.sh"; R49="$REPO/scripts/49_script_t_census.R"
J0=$(sbatch --parsable --mem=16G --time=0:20:00 --job-name=s49fov --output=logs/49_fovs_%j.out --error=logs/49_fovs_%j.err "$RR" "$R49" fovs $SMOKE)
JC=$(sbatch --parsable --dependency=afterok:$J0 --mem=96G --cpus-per-task=2 --time=4:00:00 --job-name=s49cells \
  --output=logs/49_cells_%j.out --error=logs/49_cells_%j.err "$RR" "$R49" cells $SMOKE)
JP=$(sbatch --parsable --dependency=afterok:$J0 --output=logs/49_poly_%j.out --error=logs/49_poly_%j.err "$REPO/scripts/sbatch/49_split_polygons.sh" "$OUT")
JN=$(sbatch --parsable --dependency=afterok:$JP --array=0-$((NT - 1)) --partition=nvgpu --gres=gpu:1 --constraint=GPU_ANY --cpus-per-task=4 \
  --mem=32G --time=6:00:00 --job-name=s49cp --output=logs/49_cp_%A_%a.out --error=logs/49_cp_%A_%a.err \
  --wrap="export CELLPOSE_LOCAL_MODELS_PATH=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose_models; $CPY $REPO/scripts/49_nuclei_census.py $OUT \$SLURM_ARRAY_TASK_ID $NT" 2>/dev/null)
JA=$(sbatch --parsable --dependency=afterok:$JC:$JN --mem=48G --time=2:00:00 --job-name=s49cen \
  --output=logs/49_census_%j.out --error=logs/49_census_%j.err "$RR" "$R49" census $SMOKE)
echo "fovs $J0 -> cells $JC | polygons $JP -> cellpose $JN ($NT GPU tasks) -> census $JA   (output: $OUT)"
