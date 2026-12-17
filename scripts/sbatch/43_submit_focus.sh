#!/bin/bash
# Step 43: image focus vs transcript depth and the reader's score (CLAUDE.md, pathology review).
#   select (R) -> measure (Python array over FOVs) + calib (Python) -> analyze (R)
#
#   cd "$P3_ROOT"
#   bash $P3_CODE/scripts/sbatch/43_submit_focus.sh [smoke]
#
# Run with bash on the login node: it only submits. Reads the OME-TIFFs on scratch (not netfiles).
# smoke: the two FOVs per sample holding the most reviewed cells, one array task, small bootstrap.
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
cd "$DATA"; mkdir -p logs
SMOKE="${1:-}"
OUT=output/43_focus; NT=24
[[ "$SMOKE" == "smoke" ]] && { OUT=output/43_focus_smoke; NT=1; }
for s in IB1 RB1; do
  [[ -f /gpfs2/scratch/pi/avolaric/P3_CosMx_assemble_FOVs/$s.ome.tiff ]] || { echo "$s OME-TIFF missing on scratch" >&2; exit 1; }
done
mkdir -p "$OUT"; rm -f "$OUT"/cells_[0-9]*.csv.gz "$OUT"/tiles_[0-9]*.csv.gz
RR="$REPO/scripts/sbatch/run_rscript.sh"; RP="$REPO/scripts/sbatch/run_python.sh"
J1=$(sbatch --parsable --mem=24G --time=0:30:00 --job-name=s43sel \
  --output=logs/43_select_%j.out --error=logs/43_select_%j.err "$RR" "$REPO/scripts/43_script_focus.R" select $SMOKE)
J2=$(sbatch --parsable --dependency=afterok:$J1 --array=0-$((NT - 1)) --mem=12G --time=2:00:00 --job-name=s43fov \
  --output=logs/43_fov_%A_%a.out --error=logs/43_fov_%A_%a.err \
  --wrap="$RP $REPO/scripts/43_focus_measure.py $OUT fovs \$SLURM_ARRAY_TASK_ID $NT")
J3=$(sbatch --parsable --dependency=afterok:$J1 --mem=8G --time=1:00:00 --job-name=s43cal \
  --output=logs/43_calib_%j.out --error=logs/43_calib_%j.err "$RP" "$REPO/scripts/43_focus_measure.py" "$OUT" calib)
J4=$(sbatch --parsable --dependency=afterok:$J2:$J3 --mem=48G --time=1:00:00 --job-name=s43ana \
  --output=logs/43_analyze_%j.out --error=logs/43_analyze_%j.err "$RR" "$REPO/scripts/43_script_focus.R" analyze $SMOKE)
echo "select $J1 -> fov array $J2 ($NT tasks) + calib $J3 -> analyze $J4   (output: $OUT)"
