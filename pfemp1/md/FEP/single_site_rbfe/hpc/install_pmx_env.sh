#!/usr/bin/env bash
# One-time interactive setup on a Gemini login node (requires internet access).
# Creates conda environment `pmx_env` with Python 3.10 and installs deGrootLab/pmx (develop branch).
#
# Usage (from pfemp1/md/FEP/single_site_rbfe):
#   bash hpc/install_pmx_env.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOCATE_PY="${SCRIPT_DIR}/../scripts/build_hybrid_pmx.py"

if ! command -v conda >/dev/null 2>&1; then
    echo "ERROR: conda not found in PATH." >&2
    exit 1
fi

if conda env list | awk '{print $1}' | grep -qx "pmx_env"; then
    echo "conda env 'pmx_env' already exists; skipping create."
else
    conda create -y -n pmx_env python=3.10 numpy scipy matplotlib pip git
fi

CONDA_BASE="$(conda info --base)"
PMX_PY="${CONDA_BASE}/envs/pmx_env/bin/python"
PMX_PIP="${CONDA_BASE}/envs/pmx_env/bin/pip"

echo "Installing deGrootLab/pmx (develop branch) into pmx_env..."
"${PMX_PIP}" install --upgrade "git+https://github.com/deGrootLab/pmx.git@develop"

echo "Verifying pmx force field lookup..."
"${PMX_PY}" "${LOCATE_PY}" locate_ff
echo "pmx_env setup complete: ${PMX_PY}"
