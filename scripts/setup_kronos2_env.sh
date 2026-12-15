#!/bin/bash
# Build the KRONOS2 environment for P3_CosMx_v2 (same-section morphology embeddings of the CosMx
# DNA / CD45 / PanCK / Membrane images). Re-runnable.
#
# WHERE AND WHY: /gpfs1/pi/avolaric/files_jrboyd/envs/kronos2 -- group pi-avolaric (~1M-file quota, little
# used), NOT ~/miniforge3 (home is pi-jdragon, whose gpfs1 FILE quota has been exceeded repeatedly).
# Conda's package cache and pip's cache go to the same place.
#
# STACK: CORAL's `kronos2` extra pins (pyproject, fetched 2026-12-15): python >=3.11,<3.13, torch==2.6.0
# (cu124), xformers==0.0.29.post3, transformers==4.56.0, timm==1.0.19, huggingface-hub>=0.34,<1.0. CORAL
# states the embeddings match their reference only on that stack (fp32, batch >= 8), so keep the pins.
# CORAL (github.com/mahmoodlab/CORAL, CC-BY-NC-ND-4.0) is cloned at a recorded commit and used only for its
# KRONOS2 wrapper and marker handling; its ingest/segmentation are not used.
#
# Run on a LOGIN node (needs internet):
#   bash ~/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2/scripts/setup_kronos2_env.sh
# The KRONOS2 weights are gated (Hugging Face access request, approved per user). Fetching them is a separate
# step once access is granted -- see the end of this script; it needs a Hugging Face login by Joe.
set -euo pipefail
BASE=/gpfs1/pi/avolaric/files_jrboyd/envs
ENV=$BASE/kronos2
SRC=$BASE/src/CORAL
export CONDA_PKGS_DIRS=$BASE/.conda_pkgs PIP_CACHE_DIR=$BASE/.pip_cache
mkdir -p "$BASE/src"

[[ -x $ENV/bin/python ]] || ~/miniforge3/bin/conda create -y -p "$ENV" python=3.11 pip git
"$ENV/bin/pip" install --upgrade pip

[[ -d $SRC/.git ]] || git clone https://github.com/mahmoodlab/CORAL.git "$SRC"
git -C "$SRC" rev-parse HEAD > "$ENV/CORAL_COMMIT.txt"

# torch / xformers from the PyTorch cu124 index first, so the CORAL install cannot pull a different build
"$ENV/bin/pip" install --index-url https://download.pytorch.org/whl/cu124 \
    "torch==2.6.0" "xformers==0.0.29.post3"
"$ENV/bin/pip" install --extra-index-url https://download.pytorch.org/whl/cu124 -e "$SRC[kronos2]"
"$ENV/bin/pip" install tifffile zarr imagecodecs

"$ENV/bin/python" - <<'EOF'
import torch, xformers, transformers, timm, huggingface_hub
from importlib.metadata import version
print("torch", torch.__version__, "| cuda build", torch.version.cuda,
      "| xformers", xformers.__version__, "| transformers", transformers.__version__,
      "| timm", timm.__version__, "| hf_hub", huggingface_hub.__version__)
import coral.features.kronos2  # the wrapper imports cleanly
print("CORAL wrapper import OK")
EOF

rm -rf "$PIP_CACHE_DIR"; ~/miniforge3/bin/conda clean -y --all >/dev/null 2>&1 || true
echo "files in env: $(du -s --inodes "$ENV" | cut -f1)"

# --- WEIGHTS (after access is granted; run by hand on a login node) ---
#   export HF_HOME=$BASE/hf_home
#   $ENV/bin/huggingface-cli login        # Joe's own token, entered interactively; never written into git
#   $ENV/bin/python -c "from huggingface_hub import snapshot_download as s; print(s('MahmoodLab/KRONOS2'))"
# Jobs then run with HF_HOME=$BASE/hf_home HF_HUB_OFFLINE=1.
