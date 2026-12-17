#!/bin/bash
#SBATCH --job-name=s49poly
#SBATCH --mem=2G
#SBATCH --time=1:00:00
# Step 49: split each slide's vendor polygon file (netfiles) into per-FOV files for the FOVs in
# <OUT>/fovs_<samp>.txt, in step 35's format (fov, cellID, x_local_px, y_local_px; no header).
#   sbatch 49_split_polygons.sh <OUT>          (run from the data folder)
set -euo pipefail
. "$HOME/.config/repos-env.sh"; cd "$P3_ROOT"   # the data folder: relative paths resolve here
OUT=$1; mkdir -p "$OUT/polygons"
for S in IB1 RB1; do
  F=input/CosMx/export1/flatFiles/$S/$S-polygons.csv.gz
  zcat "$F" | awk -F, -v keep="$OUT/fovs_$S.txt" -v dir="$OUT/polygons" -v s="$S" '
    BEGIN { while ((getline l < keep) > 0) k[l] = 1 }
    NR == 1 { for (i = 1; i <= NF; i++) h[$i] = i; next }
    ($1 in k) { f = dir "/" s "_" $1 ".csv"; if (f != cur) { if (cur != "") close(cur); cur = f }
                print $1 "," $h["cellID"] "," $h["x_local_px"] "," $h["y_local_px"] >> f }'
  echo "$S: $(ls "$OUT/polygons" | grep -c "^${S}_") FOV polygon files"
done
