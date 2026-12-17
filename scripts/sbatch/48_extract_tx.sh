#!/bin/bash
#SBATCH --job-name=48_tx
#SBATCH --mem=4G
#SBATCH --cpus-per-task=2
#SBATCH --time=3:00:00
# Step 48 stage: every IB1 transcript (all genes, unassigned and negative probes included) inside the
# step-48 boxes (<OUT>/boxes.csv: fov,x0,x1,y0,y1 in FOV-local px), one file per FOV:
# <OUT>/tx/fov_<fov>.csv  (cell_ID, x_local_px, y_local_px, target). One pass over the netfiles tx file.
#   sbatch --output=logs/48_tx_%j.out --error=logs/48_tx_%j.err 48_extract_tx.sh <OUT>   (from the data folder)
set -euo pipefail
. "$HOME/.config/repos-env.sh"; cd "$P3_ROOT"   # the data folder: relative paths resolve here
OUT=$1; mkdir -p "$OUT/tx"; rm -f "$OUT"/tx/fov_*.csv
zcat input/CosMx/export1/flatFiles/IB1/IB1_tx_file.csv.gz | awk -F, -v D="$OUT/tx" '
  NR==FNR { n[$1]++; X0[$1, n[$1]] = $2; X1[$1, n[$1]] = $3; Y0[$1, n[$1]] = $4; Y1[$1, n[$1]] = $5; next }
  FNR == 1 { next }
  ($1 in n) { x = $4 + 0; y = $5 + 0; f = $1
    for (i = 1; i <= n[f]; i++) if (x >= X0[f, i] && x <= X1[f, i] && y >= Y0[f, i] && y <= Y1[f, i]) {
      print $2 "," $4 "," $5 "," $9 > (D "/fov_" f ".csv"); break } }' "$OUT/boxes.csv" -
echo "files: $(ls "$OUT"/tx | wc -l); rows: $(cat "$OUT"/tx/*.csv | wc -l)"
