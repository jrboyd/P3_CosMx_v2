#!/bin/bash
#SBATCH --job-name=38_review
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --time=0:45:00
#SBATCH --output=logs/38_review_%j.out
#SBATCH --error=logs/38_review_%j.err
# Step 38: pathologist review results.
#   ingest (repo's committed returns + keys) -> analysis -> report, from the data folder.
#
#   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
#   sbatch ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/sbatch/38_submit.sh [norender]
#
# Code is read from the ~/repos clone (REPO); data and outputs live in the data folder (DATA),
# which is still the pre-migration clone -- its own scripts/ copy is stale, so do not run from it.
set -euo pipefail
. "$HOME/.config/repos-env.sh"
REPO=/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2
DATA=/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
cd "$DATA"
mkdir -p logs
export R_LIBS_USER=/gpfs1/home/j/r/jrboyd/R/x86_64-pc-linux-gnu-library/4.5
RS=/gpfs1/sw/rh9/pkgs/stacks/gcc/13.3.0/R/4.5.1/bin/Rscript
export REVIEW_APP_DIR="$REPO/pathology_review_app"
export REVIEW_OUT="$DATA/output/38_pathology_review/ingest"
export P3_REPO="$REPO"
"$RS" --vanilla "$REPO/pathology_review_app/ingest/ingest_reviews.R"
"$RS" --vanilla "$REPO/scripts/38_script_review_analysis.R"
if [[ "${1:-}" != "norender" ]]; then
  "$RS" --vanilla "$REPO/scripts/sbatch/render_38_summary.R"
fi
