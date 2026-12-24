#!/usr/bin/env bash
# Shared GROMACS container helper for Gemini SLURM jobs.
# Note: `module load Gromacs` only defines an interactive shell alias `gmx`, which does
# not expand inside non-interactive batch scripts, so batch jobs invoke Singularity directly.
# Any exported SINGULARITYENV_* variables (such as SINGULARITYENV_GMXLIB) pass into the container.

module load singularity

GMX_SIF="${GMX_SIF:-/packages/containers/Gromacs/ub22-2026gro.sif}"

if [[ ! -f "${GMX_SIF}" ]]; then
    echo "Missing GROMACS Singularity container: ${GMX_SIF}" >&2
    exit 1
fi

run_gmx() {
    local nv_flag=()
    if [[ -n "${CUDA_VISIBLE_DEVICES:-}" ]] || [[ "${SLURM_JOB_PARTITION:-}" == *gpu* ]]; then
        nv_flag=(--nv)
    fi
    singularity exec "${nv_flag[@]}" -B /home,/scratch,/tgen_labs,/tmp "${GMX_SIF}" gmx "$@"
}
