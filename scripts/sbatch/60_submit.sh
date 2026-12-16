#!/bin/bash
# Step 60: KRONOS2 cell embeddings from IB1's own CosMx morphology images -> lineage positive control.
# crops (cellpose env, CPU) -> embed (kronos2 env, Hopper GPU, offline) -> analyse (cellpose env, CPU).
#   cd /gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2 && bash <repo>/scripts/sbatch/60_submit.sh [smoke]
#   ("smoke": 30 cells per lineage, separate output and scratch dirs)
#   bash <repo>/scripts/sbatch/60_submit.sh hrs   -- the HRS cell set (step-39 pairs + round-1 review cells) on the
#   same output/scratch (S60_SAMP=RB1 for the negative control; "drivers" ends with the drivers check): crops -> embed -> hrs tests (needs the lineage run first, for its PCA basis and stats)
set -euo pipefail
REPO=/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2
SD=$REPO/scripts
DATA=/gpfs1/pi/avolaric/files_jrboyd/P3_CosMx_v2
ENVS=/gpfs1/pi/avolaric/files_jrboyd/envs
CPY=$ENVS/cellpose/bin/python; KPY=$ENVS/kronos2/bin/python
OUT=output/60_kronos2; S60=/gpfs2/scratch/jrboyd/P3_CosMx_v2/60_kronos2; N=${S60_N:-1000}
SET=lineage; AN=analyse
if [[ ${1:-} == smoke ]]; then OUT=output/60_kronos2_smoke; S60=${S60}_smoke; N=30; fi
if [[ ${1:-} == hrs ]]; then SET=hrs; AN=hrs; fi
if [[ ${1:-} == drivers ]]; then SET=hrs; AN=drivers; fi   # crops + embed + drivers (e.g. S60_SAMP=RB1)
SAMP=${S60_SAMP:-IB1}
cd "$DATA"; mkdir -p logs "$OUT"
J1=$(sbatch --parsable --cpus-per-task=1 --mem=16G --time=3:00:00 --job-name=s60crop \
  --output=logs/60_crops_%j.out --error=logs/60_crops_%j.err \
  --wrap="export OMP_NUM_THREADS=1 S60_N=$N S60_SAMP=$SAMP; $CPY -I $SD/60_kronos2_cells.py crops $OUT $S60 $SET")
J2=$(sbatch --parsable --dependency=afterok:$J1 --partition=nvgpu --gres=gpu:1 --constraint=GPU_GEN:HOPPER \
  --cpus-per-task=4 --mem=32G --time=1:00:00 --job-name=s60emb \
  --output=logs/60_embed_%j.out --error=logs/60_embed_%j.err \
  --wrap="export S60_SAMP=$SAMP HF_HOME=$ENVS/hf_home HF_HUB_OFFLINE=1 PYTHONNOUSERSITE=1; $KPY $SD/60_kronos2_embed.py $DATA/$OUT $S60 $SET")
J3=$(sbatch --parsable --dependency=afterok:$J2 --cpus-per-task=1 --mem=16G --time=1:00:00 --job-name=s60an \
  --output=logs/60_analyse_%j.out --error=logs/60_analyse_%j.err \
  --wrap="export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 S60_SAMP=$SAMP; $CPY -I $SD/60_kronos2_cells.py $AN $OUT $S60 $SET")
echo "crops $J1  embed $J2  analyse $J3  ($OUT)"
