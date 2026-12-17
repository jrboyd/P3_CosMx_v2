#!/bin/bash
# Step 44: nuclear shape inside each reviewed cell's polygon, as a mediator of depth -> reader's score.
#   select (R: step-35 polygons -> canvas px, checked against step-43 centroids)
#   -> measure (Python: 34_nuclear_in_polygon.py on the reviewed cells, both slides) -> analyze (R)
#
#   cd "$P3_ROOT"
#   bash $P3_CODE/scripts/sbatch/44_submit_nuclear.sh
# ~170 cells: no smoke mode, the whole run is smoke-sized (a few minutes).
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
cd "$DATA"; mkdir -p logs
[[ -f output/43_focus/cells.csv.gz ]] || { echo "run step 43 first (its centroids check the polygons)" >&2; exit 1; }
OUT=output/44_nuclear_mediator
RR="$REPO/scripts/sbatch/run_rscript.sh"; RP="$REPO/scripts/sbatch/run_python.sh"
J1=$(sbatch --parsable --mem=8G --time=0:20:00 --job-name=s44sel --output=logs/44_select_%j.out --error=logs/44_select_%j.err \
  "$RR" "$REPO/scripts/44_script_nuclear_mediator.R" select)
J2=$(sbatch --parsable --dependency=afterok:$J1 --mem=8G --time=0:45:00 --job-name=s44nuc --output=logs/44_measure_%j.out --error=logs/44_measure_%j.err \
  "$RP" "$REPO/scripts/34_nuclear_in_polygon.py" "$OUT" "$OUT/cells.csv")
J3=$(sbatch --parsable --dependency=afterok:$J2 --mem=4G --time=0:15:00 --job-name=s44ana --output=logs/44_analyze_%j.out --error=logs/44_analyze_%j.err \
  "$RR" "$REPO/scripts/44_script_nuclear_mediator.R" analyze)
echo "select $J1 -> measure $J2 -> analyze $J3   (output: $OUT)"
