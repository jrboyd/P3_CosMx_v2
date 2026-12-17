#!/bin/bash
# Step 59 (H&E-first): nucleus-centred H-optimus-0 embeddings of the H&E nuclei from 59_submit_segment.sh, then
# clusters near the mapped round-1 pass candidates, one independent job per radius.
#   patches (cellpose env, CPU) -> embed (PyTorch container, Hopper GPU) -> cluster x radii (cellpose env, CPU)
#   cd "$P3_ROOT" && bash <repo>/scripts/sbatch/59_submit_he.sh [smoke] [cluster] [radii...]
#   smoke: nuclei of 2 seeds per group, k 4/6, 200 bootstraps (output/59_he_niche_smoke)
#   cluster: skip patches + embed (embeddings already on scratch)
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
HO=/gpfs1/pi/avolaric/files_jrboyd/envs/hoptimus
# S59_NUCSET=r150 -> nuclei from output/59_he_nuclei_r150, embeddings in scratch 59_he_nuclei_r150
SET=${S59_NUCSET:+_$S59_NUCSET}
SCR=/gpfs2/scratch/jrboyd/P3_CosMx_v2/59_he_nuclei$SET
NUC=output/59_he_nuclei$SET
MODE=""; ONLY_CLUSTER=""; RADII=()
for a in "$@"; do
  case $a in smoke) MODE=smoke ;; cluster) ONLY_CLUSTER=1 ;; *) RADII+=("$a") ;; esac
done
[[ ${#RADII[@]} -eq 0 ]] && RADII=(50 75 100)
cd "$DATA"; mkdir -p logs
SFX=${MODE:+_smoke}
DEP=""
if [[ -z $ONLY_CLUSTER ]]; then
  JP=$(sbatch --parsable --cpus-per-task=1 --mem=16G --time=2:00:00 --job-name=s59pat \
    --output=logs/59_patches${SFX}_%j.out --error=logs/59_patches${SFX}_%j.err \
    --wrap="export P3_CODE=$REPO; $CPY -I $REPO/scripts/59_he_patches.py $NUC $SCR $MODE")
  # HOPPER only: the container's torch 2.5.1 / CUDA 12.4 has no kernels for the Blackwell nodes (see 56_submit.sh)
  RUN="source \${MODULESHOME:-/gpfs1/sw/rh9/lmod/lmod}/init/bash; module load apptainer/1.3.4; \
apptainer exec --nv --cleanenv --bind /gpfs1,/gpfs2 \
  --env PYTHONPATH=$HO/pylib,HF_HOME=$HO/hf,HF_HUB_OFFLINE=1,XDG_CACHE_HOME=$HO/cache,TORCH_HOME=$HO/cache/torch,PYTHONNOUSERSITE=1 \
  $HO/pytorch_2.5.1_cu124.sif python $REPO/scripts/59_he_embed.py $SCR $MODE"
  JE=$(sbatch --parsable --dependency=afterok:$JP --partition=nvgpu --gres=gpu:1 --constraint=GPU_GEN:HOPPER \
    --cpus-per-task=4 --mem=32G --time=1:30:00 --job-name=s59emb \
    --output=logs/59_embed${SFX}_%j.out --error=logs/59_embed${SFX}_%j.err --wrap="$RUN" 2>/dev/null)
  DEP="--dependency=afterok:$JE"; echo "patches $JP -> embed $JE"
fi
for R in "${RADII[@]}"; do
  J=$(sbatch --parsable $DEP --cpus-per-task=1 --mem=24G --time=3:00:00 --job-name=s59c$R \
    --output=logs/59_cluster_r${R}${SFX}_%j.out --error=logs/59_cluster_r${R}${SFX}_%j.err \
    --wrap="export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 P3_CODE=$REPO; $CPY -I $REPO/scripts/59_he_cluster.py $NUC $SCR $R $MODE")

  echo "cluster r$R: $J"
done
