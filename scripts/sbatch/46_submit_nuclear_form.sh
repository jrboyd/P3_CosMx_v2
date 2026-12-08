#!/bin/bash
# Step 46: nuclear form of the step-45 resegmented units.
#   measure every Cellpose nucleus (Python, CPU array over FOVs) -> R tests (gate L0, A reader,
#   B sources vs controls, C RNA vs form). Needs step 45's >= 50 run; uses the dim run if present.
#
#   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
#   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/46_submit_nuclear_form.sh [smoke] [after=<jobid>]
set -euo pipefail
REPO=/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2; mkdir -p logs
SMOKE=""; DEP=""
for a in "$@"; do case $a in smoke) SMOKE=smoke ;; after=*) DEP=":${a#after=}" ;; esac; done
OUT=output/46_nuclear_form; NT=8; NTOT=8
[[ -n $SMOKE ]] && { OUT=output/46_nuclear_form_smoke; NT=1; NTOT=147; }
mkdir -p "$OUT"; rm -f "$OUT"/form_[0-9]*.csv
J1=$(sbatch --parsable --array=0-$((NT - 1)) --mem=8G --time=1:30:00 --job-name=s46form --output=logs/46_form_%A_%a.out --error=logs/46_form_%A_%a.err \
  --wrap="$CPY $REPO/scripts/46_nuclear_form.py $OUT \$SLURM_ARRAY_TASK_ID $NTOT")
J2=$(sbatch --parsable --dependency=afterok:$J1$DEP --mem=16G --time=1:00:00 --job-name=s46ana --output=logs/46_analyze_%j.out --error=logs/46_analyze_%j.err \
  "$REPO/scripts/sbatch/run_rscript.sh" "$REPO/scripts/46_script_nuclear_form.R" $SMOKE)
echo "form $J1 ($NT tasks) -> analyze $J2   (output: $OUT)"
