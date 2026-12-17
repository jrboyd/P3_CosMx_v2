#!/usr/bin/env bash
## ============================================================================
## Submit scripts/07_script_lightchain_neighborhoods.R.
##
## Stage 1 of step 7: calls the light-chain neighbourhoods from step 1's PRE-QC-
## FILTER object and writes output/07_lightchain/. Run this before
## scripts/07_submit_lightchain_views.sh, which renders image views of the result.
##
##   cd "$P3_ROOT"
##   scripts/07_submit_lightchain_neighborhoods.sh           # IB1
##   scripts/07_submit_lightchain_neighborhoods.sh IB1 RB1   # both samples
##
## Then point the views at this output instead of step 04's:
##   COSMX_LC_DIR=output/07_lightchain scripts/07_submit_lightchain_views.sh
##
## Memory: the pre-filter IB1 object is 2.54M cells (1.9 GB on disk, and the
## BPCells counts are read for two genes only). 200G is comfortable; the earlier
## step-04 version ran on 128G against 400k cells.
## ============================================================================
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"

cd "$P3_ROOT"
[[ -f $REPO/scripts/lib/cosmx_tiff.R ]] || { echo "cannot find the code clone: set P3_CODE" >&2; exit 1; }

SAMPLES=("$@")
[[ ${#SAMPLES[@]} -gt 0 ]] || SAMPLES=(IB1)

for S in "${SAMPLES[@]}"; do
  sbatch --mem=200G --cpus-per-task=2 --time=4:00:00 --job-name="lcnb-$S" \
    $REPO/scripts/sbatch/run_rscript.sh \
    $REPO/scripts/07_script_lightchain_neighborhoods.R "$S"
done

echo
echo "submitted: ${SAMPLES[*]}"
echo "watch:  squeue -u \$USER | grep lcnb-"
echo "logs:   logs/adhoc_<jobid>.{out,err}"
echo "output: output/07_lightchain/"
