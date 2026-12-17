#!/usr/bin/env bash
## Submit scripts/11_script_hodgkin_niche_global.R -- whole-tissue Hodgkin-chemokine
## summary, the counterpart to scripts/07_submit_lightchain_global.sh.
##   scripts/11_submit_hodgkin_niche_global.sh [sample] [bin_um]
## 96G matches the step-07 global job; the whole-slide image fetch is the cost.
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
cd "$P3_ROOT"
[[ -f $REPO/scripts/lib/cosmx_tiff.R ]] || { echo "cannot find the code clone: set P3_CODE" >&2; exit 1; }
[[ -f output/11_hodgkin_niche/niche_bins_all_scales.csv.gz ]] || {
  echo "run $REPO/scripts/11_submit_hodgkin_niche.sh first" >&2; exit 1; }
sbatch --mem=96G --cpus-per-task=2 --time=3:00:00 --job-name=nglob \
  $REPO/scripts/sbatch/run_rscript.sh $REPO/scripts/11_script_hodgkin_niche_global.R "${1:-IB1}" "${2:-100}"
echo; echo "output: output/11_hodgkin_niche_global/"
