#!/usr/bin/env bash
# Run the 2D axisymmetric supersonic aerospike CFD validation in OpenFOAM (Docker).
# Outputs are written to output/openfoam/aerospike/ (gitignored).
#
# Usage:
#   ./validation/openfoam/aerospike/run.sh                      # runs fixed_code_design + fixed_code_sealevel
#   ./validation/openfoam/aerospike/run.sh all                  # runs fixed_code + tilted + legacy comparison
#   ./validation/openfoam/aerospike/run.sh fixed_code 37611.8   # runs a single custom mode & ambient pressure

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$REPO_ROOT"

OF_IMAGE="${OPENFOAM_IMAGE:-opencfd/openfoam-run:2406}"
NP="${OPENFOAM_NP:-4}"
HOST_UID="$(id -u)"
HOST_GID="$(id -g)"
OUT_BASE="output/openfoam/aerospike"

run_case() {
    local name="$1"
    local mode="$2"
    local p_amb="$3"
    local cdir="${OUT_BASE}/${name}"

    echo "=== [${name}] Generating case (mode=${mode}, P_amb=${p_amb} Pa) ==="
    rm -rf "$cdir"
    julia --project=. validation/openfoam/aerospike/gen_case.jl "$cdir" "$mode" "$p_amb"

    echo "=== [${name}] Running OpenFOAM rhoCentralFoam (np=${NP}, image=${OF_IMAGE}) ==="
    docker run --rm \
        -v "${REPO_ROOT}/${cdir}:/case" \
        "$OF_IMAGE" \
        bash -lc "
            trap 'chown -R ${HOST_UID}:${HOST_GID} /case' EXIT
            set -e
            cd /case
            blockMesh > log.blockMesh 2>&1
            checkMesh > log.checkMesh 2>&1
            setFields > log.setFields 2>&1
            decomposePar -force > log.decompose 2>&1
            mpirun --allow-run-as-root -np ${NP} rhoCentralFoam -parallel > log.solve 2>&1
            reconstructPar -latestTime > log.reconstruct 2>&1
            rm -rf processor*
            postProcess -func MachNo -latestTime > log.mach 2>&1
            postProcess -func writeCellCentres -latestTime > log.centres 2>&1
        "
    echo "=== [${name}] Done ==="
}

if [[ $# -eq 0 ]]; then
    run_case "case_fixed_code_design"   "fixed_code" 37611.8
    run_case "case_fixed_code_sealevel" "fixed_code" 101325.0
elif [[ "$1" == "all" ]]; then
    run_case "case_fixed_code_design"   "fixed_code"      37611.8
    run_case "case_fixed_code_sealevel" "fixed_code"      101325.0
    run_case "case_tilted_design"       "tilted_cowl"     37611.8
    run_case "case_tilted_sealevel"     "tilted_cowl"     101325.0
    run_case "case_as_built_design"     "as_built_legacy" 37611.8
else
    MODE="$1"
    P_AMB="${2:-37611.8}"
    TAG="${3:-case_${MODE}_${P_AMB}}"
    run_case "$TAG" "$MODE" "$P_AMB"
fi

if command -v uv >/dev/null 2>&1; then
    echo "=== Post-processing ==="
    uv run validation/openfoam/aerospike/postprocess.py
fi
