#!/bin/bash
# Step 56: H-optimus-0 embeddings. patches (cellpose env, CPU; dense CosMx-section sets and step-55 tile sets in
# parallel) -> embed (PyTorch container, GPU). "smoke": a few FOVs / tiles, output/56_hoptimus_smoke.
# Container, pylib and weights: /gpfs1/pi/avolaric/files_jrboyd/envs/hoptimus (copied 2026-12-15 from
# ghule_neighborhoods' bigdata/, where they were set up and validated; NO Hugging Face token copied: the weights
# are cached and jobs run with HF_HUB_OFFLINE=1).
#
#   cd "$P3_ROOT"
#   bash $P3_CODE/scripts/sbatch/56_submit.sh [smoke]
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
HO=/gpfs1/pi/avolaric/files_jrboyd/envs/hoptimus
S=$REPO/scripts/56_hoptimus.py
cd "$DATA"; mkdir -p logs
SMOKE=""; [[ ${1:-} == smoke ]] && SMOKE=smoke
OUT=output/56_hoptimus; SCR=/gpfs2/scratch/jrboyd/P3_CosMx_v2/56_patches; T=3:00:00
[[ -n $SMOKE ]] && OUT=output/56_hoptimus_smoke && SCR=${SCR}_smoke && T=0:30:00
JP=""
for PART in dense tiles; do
  J=$(sbatch --parsable --cpus-per-task=1 --mem=16G --time=3:00:00 --job-name=s56p_$PART \
    --output=logs/56_patches_${PART}_%j.out --error=logs/56_patches_${PART}_%j.err \
    --wrap="export S56_PART=$PART; $CPY -I $S $OUT patches $SMOKE")
  JP="$JP:$J"
done
# HOPPER only: the container's torch 2.5.1 / CUDA 12.4 has no kernels for the Blackwell RTX 6000 nodes (sm_120)
RUN="source \${MODULESHOME:-/gpfs1/sw/rh9/lmod/lmod}/init/bash; module load apptainer/1.3.4; \
apptainer exec --nv --cleanenv --bind /gpfs1,/gpfs2 \
  --env PYTHONPATH=$HO/pylib,HF_HOME=$HO/hf,HF_HUB_OFFLINE=1,XDG_CACHE_HOME=$HO/cache,TORCH_HOME=$HO/cache/torch,PYTHONNOUSERSITE=1 \
  $HO/pytorch_2.5.1_cu124.sif python $REPO/scripts/56_hoptimus_embed.py $DATA/$OUT $SCR"
JE=$(sbatch --parsable --dependency=afterok$JP --partition=nvgpu --gres=gpu:1 --constraint=GPU_GEN:HOPPER --cpus-per-task=4 \
  --mem=48G --time=$T --job-name=s56embed --output=logs/56_embed_%j.out --error=logs/56_embed_%j.err --wrap="$RUN" 2>/dev/null)
JA=$(sbatch --parsable --dependency=afterok:$JE --mem=32G --time=2:00:00 --job-name=s56an \
  --output=logs/56_analyse_%j.out --error=logs/56_analyse_%j.err --wrap="$CPY -I $REPO/scripts/56_hoptimus_analyse.py $OUT")
echo "patches ${JP#:} -> embed $JE -> analyse $JA   (output: $OUT; patch pixels: $SCR)"
