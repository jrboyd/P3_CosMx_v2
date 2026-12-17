#!/bin/bash
# Step 53: IHC pilot (53_ihc_pilot.py). register (CPU, 5 slides in parallel) -> cells (Cellpose, GPU) -> bins (CPU).
# Registration always goes to output/53_ihc_pilot/reg; with "smoke", cells + bins use 6 FOVs per slide and write
# output/53_ihc_pilot_smoke. "skipreg" reuses an existing registration. "chain" re-registers the 2024 slides to
# their sister level A1 H&E L21 (chain stage), then re-runs cells for those three slides only, then bins.
#
#   cd "$P3_ROOT"
#   bash $P3_CODE/scripts/sbatch/53_submit.sh [smoke] [skipreg]
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
S=$REPO/scripts/53_ihc_pilot.py
cd "$DATA"; mkdir -p logs
SMOKE=""; SKIPREG=""
CHAIN=""
for a in "$@"; do [[ $a == smoke ]] && SMOKE=smoke; [[ $a == skipreg ]] && SKIPREG=1; [[ $a == chain ]] && CHAIN=1 && SKIPREG=1; done
SLIDES="cosmx_HE_IB1 A1_HE_L1 A1_HE_L21 A1_CD3 A1_CD30"
OUT=output/53_ihc_pilot; [[ -n $SMOKE ]] && OUT=output/53_ihc_pilot_smoke
DEP=""
if [[ -z $SKIPREG ]]; then
  J0=$(sbatch --parsable --cpus-per-task=5 --mem=60G --time=3:00:00 --job-name=s53reg \
    --output=logs/53_reg_%j.out --error=logs/53_reg_%j.err --wrap="$CPY -I $S output/53_ihc_pilot register")
  DEP="--dependency=afterok:$J0"; echo "register $J0"
fi
if [[ -n $CHAIN ]]; then
  J0=$(sbatch --parsable --cpus-per-task=3 --mem=60G --time=2:00:00 --job-name=s53chain \
    --output=logs/53_chain_%j.out --error=logs/53_chain_%j.err --wrap="$CPY -I $S output/53_ihc_pilot chain")
  DEP="--dependency=afterok:$J0"; echo "chain $J0"; SLIDES="A1_HE_L1 A1_CD3 A1_CD30"
fi
T=3:00:00; [[ -n $SMOKE ]] && T=0:30:00
JOBS=""
for SL in $SLIDES; do      # one GPU job per slide (~7 s/FOV x 758 FOVs)
  J=$(sbatch --parsable $DEP --partition=nvgpu --gres=gpu:1 --constraint=GPU_ANY --cpus-per-task=4 --mem=48G --time=$T \
    --job-name=s53_$SL --output=logs/53_gpu_${SL}_%j.out --error=logs/53_gpu_${SL}_%j.err \
    --wrap="export CELLPOSE_LOCAL_MODELS_PATH=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose_models S53_SLIDES=$SL; $CPY -I $S $OUT cells $SMOKE" 2>/dev/null)
  JOBS="$JOBS:$J"
done
J1=${JOBS#:}
J2=$(sbatch --parsable --dependency=afterok$JOBS --cpus-per-task=1 --mem=32G --time=2:00:00 --job-name=s53bin \
  --output=logs/53_bins_%j.out --error=logs/53_bins_%j.err --wrap="$CPY -I $S $OUT bins $SMOKE")
echo "cells $J1 -> bins $J2   (output: $OUT)"
