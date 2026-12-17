#!/bin/bash
# Step 58: H-optimus-0 patch tokens (7 um) on step 56's dense IB1 patches -> token classes -> HRS candidates and
# the round-1 review within registration error. embed (container, Hopper GPU) -> analyse (cellpose env, CPU).
#   cd "$P3_ROOT" && bash <repo>/scripts/sbatch/58_submit.sh [analyse]
#   ("analyse": rerun the CPU stage only, on tokens already written)
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
SD=${S58_SCRIPTS:-$REPO/scripts}
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
HO=/gpfs1/pi/avolaric/files_jrboyd/envs/hoptimus
S56=/gpfs2/scratch/jrboyd/P3_CosMx_v2/56_patches; S58=/gpfs2/scratch/jrboyd/P3_CosMx_v2/58_tokens
OUT=output/58_hoptimus_tokens
cd "$DATA"; mkdir -p logs
DEP=""
if [[ ${1:-} != analyse ]]; then
  RUN="source \${MODULESHOME:-/gpfs1/sw/rh9/lmod/lmod}/init/bash; module load apptainer/1.3.4; \
apptainer exec --nv --cleanenv --bind /gpfs1,/gpfs2 \
  --env PYTHONPATH=$HO/pylib,HF_HOME=$HO/hf,HF_HUB_OFFLINE=1,XDG_CACHE_HOME=$HO/cache,TORCH_HOME=$HO/cache/torch,PYTHONNOUSERSITE=1 \
  $HO/pytorch_2.5.1_cu124.sif python $SD/58_hoptimus_tokens_embed.py $DATA/$OUT $S56 $S58"
  JE=$(sbatch --parsable --partition=nvgpu --gres=gpu:1 --constraint=GPU_GEN:HOPPER --cpus-per-task=4 --mem=48G \
    --time=1:00:00 --job-name=s58embed --output=logs/58_embed_%j.out --error=logs/58_embed_%j.err --wrap="$RUN" 2>/dev/null)
  DEP="--dependency=afterok:$JE"; echo "embed $JE"
fi
JA=$(sbatch --parsable $DEP --cpus-per-task=1 --mem=24G --time=2:00:00 --job-name=s58an \
  --output=logs/58_analyse_%j.out --error=logs/58_analyse_%j.err \
  --wrap="export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; $CPY -I $SD/58_hoptimus_tokens.py $OUT $S58")
echo "analyse $JA"
