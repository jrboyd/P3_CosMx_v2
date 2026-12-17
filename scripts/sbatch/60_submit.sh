#!/bin/bash
# Step 60: KRONOS2 cell embeddings from IB1's own CosMx morphology images -> lineage positive control.
# crops (cellpose env, CPU) -> embed (kronos2 env, Hopper GPU, offline) -> analyse (cellpose env, CPU).
#   cd "$P3_ROOT" && bash <repo>/scripts/sbatch/60_submit.sh [smoke|hrs|drivers|dose]
#   smoke   -- 30 cells per lineage, separate output and scratch dirs
#   hrs     -- the HRS cell set (step-39 pairs + round-1 review cells): crops -> embed -> hrs, drivers, dose
#              (needs the lineage run first, for its PCA basis). With S60_SAMP=RB1: drivers and dose only.
#   drivers -- crops -> embed -> drivers (as before)
#   dose    -- analysis only (dose response on crops already cut), no crops or embed
# S60_AFTER=<jobid> makes the analysis also wait for that job (e.g. the lineage embed it takes its PCA basis from).
# S60_BOX=12 cuts a 12 um box (default 24) into its own dirs: output/60_kronos2_box12, scratch .../60_kronos2_box12.
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
SD=$REPO/scripts
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
ENVS=/gpfs1/pi/avolaric/files_jrboyd/envs
CPY=$ENVS/cellpose/bin/python; KPY=$ENVS/kronos2/bin/python
SAMP=${S60_SAMP:-IB1}; BOX=${S60_BOX:-24}
OUT=output/60_kronos2; S60=/gpfs2/scratch/jrboyd/P3_CosMx_v2/60_kronos2; N=${S60_N:-1000}
if [[ $BOX != 24 ]]; then OUT=${OUT}_box$BOX; S60=${S60}_box$BOX; fi
SET=lineage; AN=analyse
case ${1:-} in
  smoke)   OUT=${OUT}_smoke; S60=${S60}_smoke; N=30 ;;
  hrs)     SET=hrs; if [[ $SAMP == IB1 ]]; then AN="hrs drivers dose"; else AN="drivers dose"; fi ;;
  drivers) SET=hrs; AN=drivers ;;
  dose)    SET=hrs; AN=dose ;;
esac
cd "$DATA"; mkdir -p logs "$OUT"
ENVX="export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 S60_N=$N S60_SAMP=$SAMP S60_BOX=$BOX"
RUN_AN="$ENVX; for m in $AN; do $CPY -I $SD/60_kronos2_cells.py \$m $OUT $S60 $SET || exit 1; done"
if [[ ${1:-} == dose ]]; then
  J3=$(sbatch --parsable --cpus-per-task=1 --mem=16G --time=1:00:00 --job-name=s60dose \
    --output=logs/60_analyse_%j.out --error=logs/60_analyse_%j.err --wrap="$RUN_AN")
  echo "dose $J3  ($OUT)"; exit 0
fi
J1=$(sbatch --parsable --cpus-per-task=1 --mem=16G --time=3:00:00 --job-name=s60crop \
  --output=logs/60_crops_%j.out --error=logs/60_crops_%j.err \
  --wrap="$ENVX; $CPY -I $SD/60_kronos2_cells.py crops $OUT $S60 $SET")
J2=$(sbatch --parsable --dependency=afterok:$J1 --partition=nvgpu --gres=gpu:1 --constraint=GPU_GEN:HOPPER \
  --cpus-per-task=4 --mem=32G --time=1:00:00 --job-name=s60emb \
  --output=logs/60_embed_%j.out --error=logs/60_embed_%j.err \
  --wrap="export S60_SAMP=$SAMP HF_HOME=$ENVS/hf_home HF_HUB_OFFLINE=1 PYTHONNOUSERSITE=1; $KPY $SD/60_kronos2_embed.py $DATA/$OUT $S60 $SET")
J3=$(sbatch --parsable --dependency=afterok:$J2${S60_AFTER:+:$S60_AFTER} --cpus-per-task=1 --mem=16G --time=2:00:00 --job-name=s60an \
  --output=logs/60_analyse_%j.out --error=logs/60_analyse_%j.err --wrap="$RUN_AN")
echo "crops $J1  embed $J2  analyse $J3  ($OUT)"
