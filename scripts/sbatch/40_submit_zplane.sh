#!/bin/bash
#SBATCH --job-name=40_zplane
#SBATCH --mem=24G
#SBATCH --cpus-per-task=3
#SBATCH --time=2:00:00
#SBATCH --output=logs/40_zplane_%j.out
#SBATCH --error=logs/40_zplane_%j.err
# Step 40: per-cell z-plane distribution of transcripts (grazing-cut test for step 38).
#   select (R) -> one awk pass per sample over the tx file, in parallel -> analyze (R)
#
#   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
#   sbatch ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/40_submit_zplane.sh [smoke]
#
# smoke reads only the first 3M lines of each tx file (FOVs 1-4 or so), so most selected cells
# have no transcripts in it -- it exercises the code, not the numbers.
set -euo pipefail
. "$HOME/.config/repos-env.sh"
REPO=/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2
DATA=/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
cd "$DATA"; mkdir -p logs
export R_LIBS_USER=/gpfs1/home/j/r/jrboyd/R/x86_64-pc-linux-gnu-library/4.5
RS=/gpfs1/sw/rh9/pkgs/stacks/gcc/13.3.0/R/4.5.1/bin/Rscript
SMOKE="${1:-}"
OUT=output/40_zplane; [[ "$SMOKE" == "smoke" ]] && OUT=output/40_zplane_smoke

"$RS" --vanilla "$REPO/scripts/40_script_zplane.R" select $SMOKE

# Per sample: C,<cell>,<z>,<n> for selected cells; F,<fov>,<z>,<n> over every cell-assigned
# transcript. Both exclude CCL17/CCL22 and the negative/system-control probes.
# tx columns: fov,cell_ID,cell,x_local_px,y_local_px,x_global_px,y_global_px,z,target,CellComp
zpass() {
  set +o pipefail          # smoke's head closes the pipe on zcat; awk's own status still counts
  local s=$1 src="zcat input/CosMx/export1/flatFiles/$1/$1_tx_file.csv.gz"
  [[ "$SMOKE" == "smoke" ]] && src="$src | head -3000000"
  eval "$src" | awk -F, -v OFS=, 'NR==FNR {k[$1]; next}
    FNR == 1 {next}
    { t = $9
      if (t == "CCL17" || t == "CCL22" || t ~ /^Negative/ || t ~ /^SystemControl/) next
      if ($2 != 0) f[$1 OFS $8]++
      if ($3 in k) c[$3 OFS $8]++ }
    END { for (x in c) print "C", x, c[x]; for (x in f) print "F", x, f[x] }' "$OUT/keys_$s.txt" - > "$OUT/z_$s.csv"
  echo "$s: $(wc -l < "$OUT/z_$s.csv") rows"
}
zpass IB1 & p1=$!
zpass RB1 & p2=$!
wait $p1; wait $p2

"$RS" --vanilla "$REPO/scripts/40_script_zplane.R" analyze $SMOKE
