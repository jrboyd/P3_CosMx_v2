#!/usr/bin/env bash
# Build a plasma-cell review bundle end to end, as a chain of SLURM jobs.
#
#   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/plasma_review_app/build/submit_build.sh test   # 48 cells + 4 repeats
#   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/plasma_review_app/build/submit_build.sh full   # 160 cells + 16 repeats
#
# Runs from anywhere: code is read from the ~/repos clone (REPO), data is read and tiles/bundles
# are written in the data folder (DATA). The key goes to REPO/plasma_review_app/keys/ (commit it).
# select (R, BPCells + flat-file metadata) -> render (python, scratch OME-TIFFs) -> bundle (stdlib)
# -> headless-Firefox end-to-end test. Result: DATA/plasma_review_app/output/<size>/send/ holds
# exactly what to send the reader (reviewer.html, the zip, READ_ME_FIRST.txt).
set -euo pipefail
SIZE="${1:-test}"
. "$HOME/.config/repos-env.sh"
REPO=/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2
DATA=/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
export P3_REPO="$REPO"
export PC_APP_DIR="$REPO/plasma_review_app"
export PC_APP_OUT="$DATA/plasma_review_app/output"
cd "$DATA"
mkdir -p logs "$PC_APP_OUT"
B="$PC_APP_DIR/build"
RR="$REPO/scripts/sbatch/run_rscript.sh"
RP="$REPO/scripts/sbatch/run_python.sh"

J1=$(sbatch --parsable --job-name=pc_select --mem=32G --time=0:45:00 \
  --output=logs/pc_select_%j.out --error=logs/pc_select_%j.err \
  "$RR" "$B/01_select_cells.R" "$SIZE")
J2=$(sbatch --parsable --dependency=afterok:$J1 --job-name=pc_render --mem=24G --time=2:00:00 \
  --output=logs/pc_render_%j.out --error=logs/pc_render_%j.err \
  "$RP" "$B/02_render_tiles.py" "$SIZE")
J3=$(sbatch --parsable --dependency=afterok:$J2 --job-name=pc_bundle --mem=4G --time=0:20:00 \
  --output=logs/pc_bundle_%j.out --error=logs/pc_bundle_%j.err \
  "$RP" "$B/03_make_bundle.py" "$SIZE")
J4=$(sbatch --parsable --dependency=afterok:$J3 --job-name=pc_apptest --mem=8G --cpus-per-task=2 --time=0:20:00 \
  --output=logs/pc_apptest_%j.out --error=logs/pc_apptest_%j.err \
  "$RP" "$B/test_app_headless.py" "$SIZE")
echo "select $J1 -> render $J2 -> bundle $J3 -> app test $J4   (logs in $DATA/logs/pc_*)"
echo "check: sacct -j $J1,$J2,$J3,$J4 --format=JobID,JobName,State,Elapsed,MaxRSS"
echo "then:  cat $PC_APP_OUT/$SIZE/apptest/results.txt   # must say ALL PASS"
