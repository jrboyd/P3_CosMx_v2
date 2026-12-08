#!/bin/bash
# Build the Cellpose environment for P3_CosMx_v2 (step 45 nucleus segmentation). Re-runnable.
#
# WHERE AND WHY: /gpfs1/pi/avolaric/files_jrboyd/envs/cellpose -- the project's own group (pi-avolaric,
# ~1M-file quota, little used), NOT ~/miniforge3: home is group pi-jdragon, whose gpfs1 FILE quota had
# ~35k files of headroom on 2026-12-08 and has been exceeded before. Conda's package cache and pip's cache
# are redirected to the same place so nothing lands in ~/miniforge3/pkgs.
# Run on a LOGIN node (needs internet; compute nodes may not have it):
#   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/setup_cellpose_env.sh
set -euo pipefail
BASE=/gpfs1/pi/avolaric/files_jrboyd/envs
ENV=$BASE/cellpose
export CONDA_PKGS_DIRS=$BASE/.conda_pkgs PIP_CACHE_DIR=$BASE/.pip_cache
# model weights: fetched here once (compute nodes may lack internet); jobs export the same variable
export CELLPOSE_LOCAL_MODELS_PATH=$BASE/cellpose_models
mkdir -p "$BASE"
[[ -x $ENV/bin/python ]] || ~/miniforge3/bin/conda create -y -p "$ENV" python=3.11 pip
"$ENV/bin/pip" install --upgrade pip
"$ENV/bin/pip" install "cellpose" tifffile zarr imagecodecs
"$ENV/bin/python" -c "import cellpose, torch; from importlib.metadata import version; print('cellpose', version('cellpose'), '| torch', torch.__version__, '| cuda build', torch.version.cuda)"
mkdir -p "$CELLPOSE_LOCAL_MODELS_PATH"
"$ENV/bin/python" -c "from cellpose import models; models.CellposeModel(gpu=False); print('model weights cached')"
rm -rf "$PIP_CACHE_DIR"; ~/miniforge3/bin/conda clean -y --all >/dev/null 2>&1 || true
echo "files in env: $(du -s --inodes "$ENV" | cut -f1)"
