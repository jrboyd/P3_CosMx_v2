#!/usr/bin/env bash
#SBATCH --job-name=py-adhoc
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --output=logs/pyadhoc_%j.out
#SBATCH --error=logs/pyadhoc_%j.err

# Generic sbatch wrapper for the imaging-side Python work (tifffile / zarr /
# imagecodecs / pyvips). The counterpart of $P3_CODE/scripts/sbatch/run_rscript.sh.
#
# WHY A WRAPPER. None of this stack is on the default PATH and there is no
# python/vips/libtiff module on this cluster -- the only place it exists is the
# cosmx-img conda env below. Invoking that interpreter by absolute path is enough
# for tifffile/numpy/zarr/imagecodecs; PATH is prepended as well so the env's
# vips/tiffinfo/tiffdump CLIs are reachable from the same job.
#
# Usage, from the data folder (cd "$P3_ROOT"), so the logs land in its logs/:
#   sbatch $P3_CODE/scripts/sbatch/run_python.sh path/to/script.py [args...]
#   sbatch $P3_CODE/scripts/sbatch/run_python.sh -c 'import tifffile; print(tifffile.__version__)'
#
# Override the defaults above on the command line as needed, e.g.
#   sbatch --mem=64G --time=4:00:00 $P3_CODE/scripts/sbatch/run_python.sh foo.py
#
# NOTE: compute nodes cannot see the login node's node-local /tmp, so the script
# passed here (and anything it reads or writes) must live on shared GPFS.

set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: sbatch $0 <script.py> [args...] | sbatch $0 -c '<python code>'" >&2
  exit 1
fi

CONDA_ENV="/gpfs1/home/j/r/jrboyd/miniforge3/envs/cosmx-img"
PYTHON="$CONDA_ENV/bin/python"
[[ -x "$PYTHON" ]] || { echo "no interpreter at $PYTHON" >&2; exit 1; }

export PATH="$CONDA_ENV/bin:$PATH"
# The env's ImageMagick loader module is broken (libMagickCore .so missing), which
# makes vips print a harmless warning on startup. Nothing here uses the magick
# path -- native tiffload is what reads the OME-TIFFs.
export VIPS_WARNING=0

# Two roots: the job runs in the data folder ($P3_ROOT, from ~/.config/repos-env.sh), so
# relative output/ and input/ paths land there; code comes from the clone ($P3_CODE). A
# relative script path that exists in the clone (scripts/..., *_review_app/...) is taken from
# the clone, never from the data folder (which held an old clone of this repo until 2026-12).
. "$HOME/.config/repos-env.sh"
: "${P3_ROOT:?P3_ROOT unset: see ~/.config/repos-env.sh}"
export P3_CODE="${P3_CODE:-/gpfs1/home/j/r/jrboyd/repos/projects_ashley/EBV_DLBCL/P3_CosMx_v2}"
if [[ "$1" != -* && "$1" != /* && -f "$P3_CODE/$1" ]]; then
  set -- "$P3_CODE/$1" "${@:2}"
fi
cd "$P3_ROOT"
mkdir -p logs

exec "$PYTHON" "$@"
