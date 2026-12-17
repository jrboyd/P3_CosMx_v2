#!/bin/bash
# Step 45: seeded HRS resegmentation, tier 1 (polygon merging) and its fit tests.
#   fovs (R) -> Cellpose nuclei (GPU array over FOVs) -> build (R: units with Cellpose nucleus ownership,
#   random-merge nulls, rings) -> analyze (R: BPCells counts, F1-F4, G1, T1) -> QA sheet (Python)
#
#   cd "$P3_ROOT"
#   bash $P3_CODE/scripts/sbatch/45_submit_hrs_units.sh [smoke]
#   ... 45_submit_hrs_units.sh dim [smoke]   dimmer seeds (20-49): build -> analyze only, reusing the
#                                            >= 50 run's Cellpose nuclei (output/45_hrs_units_dim)
# Needs the Cellpose env: scripts/setup_cellpose_env.sh (login node, once).
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
[[ -x $CPY ]] || { echo "no Cellpose env: run $REPO/scripts/setup_cellpose_env.sh on a login node" >&2; exit 1; }
cd "$DATA"; mkdir -p logs
if [[ "${1:-}" == "dim" ]]; then
  SM="${2:-}"; RR="$REPO/scripts/sbatch/run_rscript.sh"; R45="$REPO/scripts/45_script_hrs_units.R"
  ls output/45_hrs_units/overlap_[0-9]*.csv >/dev/null || { echo "run the >= 50 chain first (needs its Cellpose nuclei)" >&2; exit 1; }
  J2=$(sbatch --parsable --mem=32G --time=3:00:00 --job-name=s45dbld --output=logs/45_dim_build_%j.out --error=logs/45_dim_build_%j.err "$RR" "$R45" build dim $SM)
  J3=$(sbatch --parsable --dependency=afterok:$J2 --mem=64G --cpus-per-task=2 --time=3:00:00 --job-name=s45dana \
    --output=logs/45_dim_analyze_%j.out --error=logs/45_dim_analyze_%j.err "$RR" "$R45" analyze dim $SM)
  echo "dim: build $J2 -> analyze $J3"; exit 0
fi
SMOKE="${1:-}"
OUT=output/45_hrs_units; NT=16
[[ "$SMOKE" == "smoke" ]] && { OUT=output/45_hrs_units_smoke; NT=1; }
mkdir -p "$OUT"; rm -f "$OUT"/overlap_[0-9]*.csv "$OUT"/nuclei_[0-9]*.csv
RR="$REPO/scripts/sbatch/run_rscript.sh"; R45="$REPO/scripts/45_script_hrs_units.R"
J0=$(sbatch --parsable --mem=4G --time=0:10:00 --job-name=s45fov --output=logs/45_fovs_%j.out --error=logs/45_fovs_%j.err "$RR" "$R45" fovs $SMOKE)
J1=$(sbatch --parsable --dependency=afterok:$J0 --array=0-$((NT - 1)) --partition=nvgpu --gres=gpu:1 --constraint=GPU_ANY --cpus-per-task=4 \
  --mem=32G --time=4:00:00 --job-name=s45cp --output=logs/45_cp_%A_%a.out --error=logs/45_cp_%A_%a.err \
  --wrap="export CELLPOSE_LOCAL_MODELS_PATH=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose_models; nvidia-smi --query-gpu=name,driver_version --format=csv,noheader; $CPY $REPO/scripts/45_nuclei_cellpose.py $OUT \$SLURM_ARRAY_TASK_ID $NT" 2>/dev/null)
J2=$(sbatch --parsable --dependency=afterok:$J1 --mem=24G --time=2:00:00 --job-name=s45bld --output=logs/45_build_%j.out --error=logs/45_build_%j.err "$RR" "$R45" build $SMOKE)
J3=$(sbatch --parsable --dependency=afterok:$J2 --mem=64G --cpus-per-task=2 --time=3:00:00 --job-name=s45ana \
  --output=logs/45_analyze_%j.out --error=logs/45_analyze_%j.err "$RR" "$R45" analyze $SMOKE)
J4=$(sbatch --parsable --dependency=afterok:$J3 --mem=8G --time=0:20:00 --job-name=s45qa --output=logs/45_qa_%j.out --error=logs/45_qa_%j.err \
  --wrap="$CPY $REPO/scripts/45_qa_nuclei_sheet.py $OUT 27")
echo "fovs $J0 -> cellpose $J1 ($NT GPU tasks) -> build $J2 -> analyze $J3 -> QA sheet $J4   (output: $OUT)"
