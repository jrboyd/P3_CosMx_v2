#!/bin/bash
#SBATCH --job-name=47_tx
#SBATCH --mem=4G
#SBATCH --cpus-per-task=2
#SBATCH --time=2:00:00
#SBATCH --output=logs/47_tx_%j.out
#SBATCH --error=logs/47_tx_%j.err
# Step 47 stage B input: every transcript (position, z, gene) of the cells step 47 asks about --
# step 45's >= 50 sources, every reviewed IB1 cell, and step 45's paired dim controls -- from the IB1
# per-molecule file on netfiles (one streaming pass, ~30-40 min). Negative / system-control probes dropped.
# Output: output/47_depth_neighbours/tx_cells.csv.gz  (cell, x_local_px, y_local_px, z, target, CellComp)
#
#   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
#   sbatch ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/47_submit_tx_extract.sh
set -euo pipefail
cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2; mkdir -p logs output/47_depth_neighbours
OUT=output/47_depth_neighbours; S45=output/45_hrs_units
{ awk -F, 'NR > 1 {print $2}' $S45/seeds.csv
  awk -F, 'NR > 1 {split($3, a, ":"); print "c_2_" a[1] "_" a[2]}' $S45/controls.csv
  awk -F, 'NR > 1 && $2 == "IB1" {print $1}' output/40_zplane/reviewed_cells_z.csv; } | sort -u > $OUT/tx_keys.txt
echo "$(wc -l < $OUT/tx_keys.txt) cells"
zcat input/CosMx/export1/flatFiles/IB1/IB1_tx_file.csv.gz | awk -F, -v OFS=, 'NR==FNR {k[$1]; next}
  FNR == 1 {print "cell,x_local_px,y_local_px,z,target,CellComp"; next}
  ($3 in k) && $9 !~ /^(Negative|SystemControl)/ {print $3, $4, $5, $8, $9, $10}' $OUT/tx_keys.txt - | gzip > $OUT/tx_cells.csv.gz.tmp
mv $OUT/tx_cells.csv.gz.tmp $OUT/tx_cells.csv.gz
echo "rows: $(zcat $OUT/tx_cells.csv.gz | wc -l)"
