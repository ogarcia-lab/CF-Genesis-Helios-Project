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
PMX_ENV_DIR=""
if [[ -d "${HOME}/.conda/envs/pmx_env" ]]; then
    PMX_ENV_DIR="${HOME}/.conda/envs/pmx_env"
else
    ENV_LINE="$(conda env list | awk '$1=="pmx_env" {print $NF; exit}')"
    if [[ -n "${ENV_LINE}" ]] && [[ -d "${ENV_LINE}" ]]; then
        PMX_ENV_DIR="${ENV_LINE}"
    elif [[ -d "${CONDA_BASE}/envs/pmx_env" ]]; then
        PMX_ENV_DIR="${CONDA_BASE}/envs/pmx_env"
    fi
fi
if [[ -z "${PMX_ENV_DIR}" ]]; then
    echo "ERROR: Could not locate created pmx_env directory." >&2
    exit 1
fi
PMX_PY="${PMX_ENV_DIR}/bin/python"
PMX_PIP="${PMX_ENV_DIR}/bin/pip"

echo "Installing deGrootLab/pmx (develop branch) into pmx_env..."
"${PMX_PIP}" install "setuptools<70" wheel
"${PMX_PIP}" install --no-build-isolation --upgrade "git+https://github.com/deGrootLab/pmx.git@develop"

echo "Verifying pmx force field lookup..."
"${PMX_PY}" "${LOCATE_PY}" locate_ff
echo "pmx_env setup complete: ${PMX_PY}"
