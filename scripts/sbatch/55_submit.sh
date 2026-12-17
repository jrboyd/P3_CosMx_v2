#!/bin/bash
# Step 55: HoVer-Net (PanNuke) classes on the H&Es. plan (cellpose env, CPU) -> hovernet (TIAToolbox container,
# GPU, NSHARD jobs) -> summary (cellpose env, CPU). "smoke": 2 slides, 2 tiles per piece, output/55_he_classes_smoke.
# "norm": Macenko-normalised rerun on the existing plan of output/55_he_classes -> output/55_he_classes_norm.
# Container and weights: /gpfs1/pi/avolaric/files_jrboyd/envs/tiatoolbox (copied 2026-12-14 from
# ghule_neighborhoods' bigdata/, where it was set up and validated; TIAToolbox 2.1.3, hovernet_fast-pannuke).
#
#   cd "$P3_ROOT"
#   bash $P3_CODE/scripts/sbatch/55_submit.sh [smoke]
set -euo pipefail
. "$HOME/.config/repos-env.sh"   # P3_ROOT: the data folder
REPO="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"; export P3_CODE="$REPO"
DATA="$P3_ROOT"   # from ~/.config/repos-env.sh
CPY=/gpfs1/pi/avolaric/files_jrboyd/envs/cellpose/bin/python
TIA=/gpfs1/pi/avolaric/files_jrboyd/envs/tiatoolbox
S=$REPO/scripts/55_he_classes.py
cd "$DATA"; mkdir -p logs
SMOKE=""; NORM=""
for a in "$@"; do [[ $a == smoke ]] && SMOKE=smoke; [[ $a == norm ]] && NORM=1; done
OUT=output/55_he_classes; NSHARD=3; T=3:00:00
[[ -n $SMOKE ]] && OUT=output/55_he_classes_smoke && NSHARD=1 && T=0:30:00
if [[ -n $NORM ]]; then
  SRC=$OUT; OUT=${OUT}_norm; mkdir -p "$OUT"; cp "$SRC/tiles_plan.csv" "$SRC/pieces.csv" "$OUT/"
  J0=$(sbatch --parsable --time=0:05:00 --mem=1G --job-name=s55noop --output=/dev/null --wrap="true")
else
  J0=$(sbatch --parsable --cpus-per-task=1 --mem=16G --time=1:00:00 --job-name=s55plan \
    --output=logs/55_plan_%j.out --error=logs/55_plan_%j.err --wrap="$CPY -I $S $OUT plan $SMOKE")
fi
# apptainer is an Lmod module; Lmod's init reads unset variables, so no set -u inside the wrap
RUN="source \${MODULESHOME:-/gpfs1/sw/rh9/lmod/lmod}/init/bash; module load apptainer/1.3.4; \
apptainer exec --nv --cleanenv --home $TIA/tia_home --bind /gpfs1,/netfiles \
  --env XDG_CACHE_HOME=$TIA/tia_home/cache,PYTHONNOUSERSITE=1 $TIA/tiatoolbox_2.1.3_py3.12.sif \
  python $REPO/scripts/55_hovernet_tiles.py $DATA/$OUT"
JOBS=""
for ((i = 0; i < NSHARD; i++)); do
  J=$(sbatch --parsable --dependency=afterok:$J0 --partition=nvgpu --gres=gpu:1 --constraint=GPU_ANY --cpus-per-task=4 \
    --mem=32G --time=$T --job-name=s55hn$i --output=logs/55_hovernet${i}_%j.out --error=logs/55_hovernet${i}_%j.err \
    --wrap="$RUN --shard=$i/$NSHARD ${NORM:+--norm}" 2>/dev/null)
  JOBS="$JOBS:$J"
done
J2=$(sbatch --parsable --dependency=afterok$JOBS --cpus-per-task=1 --mem=16G --time=1:00:00 --job-name=s55sum \
  --output=logs/55_summary_%j.out --error=logs/55_summary_%j.err --wrap="$CPY -I $S $OUT summary $SMOKE")
echo "plan $J0 -> hovernet ${JOBS#:} -> summary $J2   (output: $OUT)"
