#!/bin/bash
# Step 48 (tier 2): pixel-level seeded resegmentation.
#   prep (R) -> extract transcripts from the netfiles tx file (awk, ~15 min) -> segment (Python, CPU
#   array over FOVs) -> analyze (R: lldist fit tests, T1).
#   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
#   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/48_submit_pixel_units.sh [smoke] [noextract]
# smoke: 2 FOVs, reusing the full run's extracted transcripts (output/48_pixel_units/tx), so run the full
# prep + extract first. noextract: skip prep and extraction (tx already extracted).
set -euo pipefail
REPO=/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2; mkdir -p logs
SMOKE=""; EXTRACT=1
for a in "$@"; do case $a in smoke) SMOKE=smoke ;; noextract) EXTRACT=0 ;; esac; done
RR="$REPO/scripts/sbatch/run_rscript.sh"; R48="$REPO/scripts/48_script_pixel_units.R"
OUT=output/48_pixel_units; NT=24
[[ -n $SMOKE ]] && { OUT=output/48_pixel_units_smoke; NT=1; EXTRACT=0; }
DEP=""
J0=$(sbatch --parsable --mem=8G --time=0:30:00 --job-name=s48p --output=logs/48_prep_%j.out --error=logs/48_prep_%j.err "$RR" "$R48" prep $SMOKE)
DEP="afterok:$J0"
if [[ $EXTRACT == 1 ]]; then
  J1=$(sbatch --parsable --dependency=$DEP --output=logs/48_tx_%j.out --error=logs/48_tx_%j.err "$REPO/scripts/sbatch/48_extract_tx.sh" "$OUT")
  DEP="afterok:$J1"
fi
rm -f "$OUT"/counts_[0-9]*.csv.gz "$OUT"/stats_[0-9]*.csv
J2=$(sbatch --parsable --dependency=$DEP --array=0-$((NT - 1)) --mem=12G --time=3:00:00 --job-name=s48seg \
  --output=logs/48_seg_%A_%a.out --error=logs/48_seg_%A_%a.err --wrap="$CPY $REPO/scripts/48_pixel_units.py $OUT \$SLURM_ARRAY_TASK_ID $NT")
J3=$(sbatch --parsable --dependency=afterok:$J2 --mem=48G --cpus-per-task=2 --time=2:00:00 --job-name=s48ana \
  --output=logs/48_analyze_%j.out --error=logs/48_analyze_%j.err "$RR" "$R48" analyze $SMOKE)
echo "prep $J0 -> ${J1:-no extract} -> segment $J2 ($NT tasks) -> analyze $J3   (output: $OUT)"
