#!/usr/bin/env bash
# Run the 2D axisymmetric OpenFOAM study of heat flux under the 20 bar
# aerospike blunt cooled lip & outer LOX collector rim.
#
# Usage:
#   ./validation/openfoam/aerospike_rim/run.sh three   # 25 kPa (25 min cap) -> 2 kPa R_far=0.58m (40 min cap) -> 101 kPa (25 min cap)
#   ./validation/openfoam/aerospike_rim/run.sh pilot   # single coarse sea-level run
#   ./validation/openfoam/aerospike_rim/run.sh custom <name> <p_amb> <r_far> <mesh> <t_wall> <t_rim> <end_time> <max_min>

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
cd "$REPO_ROOT"

OF_IMAGE="${OPENFOAM_IMAGE:-opencfd/openfoam-run:2406}"
NP="${OPENFOAM_NP:-4}"
HUID="$(id -u)"
HGID="$(id -g)"
OUT_BASE="output/openfoam/aerospike_rim"

run_case() {
    local name="$1"
    local p_amb="$2"
    local r_far="$3"
    local mesh="$4"
    local t_wall="$5"
    local t_rim="$6"
    local end_time="$7"
    local max_min="$8"
    local gas="${9:-master}"
    local cdir="${OUT_BASE}/${name}"

    echo ""
    echo "================================================================================"
    echo "=== [${name}] P_amb=${p_amb} Pa, R_far=${r_far} m, mesh=${mesh}, T_w=${t_wall}/${t_rim} K, t_max=${end_time} s, cap=${max_min} min ==="
    echo "================================================================================"
    if [[ -d "$cdir" ]]; then
        docker run --rm -e HUID="$HUID" -e HGID="$HGID" -v "${REPO_ROOT}/${cdir}:/case" "$OF_IMAGE" \
            bash -lc 'chown -R "${HUID}:${HGID}" /case' >/dev/null 2>&1 || true
        rm -rf "$cdir"
    fi

    local extra_rim=()
    if [[ -n "$t_rim" && "$t_wall" != "adiabatic" ]]; then
        extra_rim=(--t-rim "$t_rim")
    fi

    julia -t 1 --project=. validation/openfoam/aerospike_rim/gen_case.jl \
        --dir "$cdir" --p-amb "$p_amb" --r-far "$r_far" --mesh "$mesh" \
        --t-wall "$t_wall" "${extra_rim[@]}" --end-time "$end_time" \
        --gas "$gas" --np "$NP" --max-co 0.25

    local t0 t1 rc=0
    t0=$(date +%s)
    docker run --rm \
        -e HUID="$HUID" -e HGID="$HGID" -e NP="$NP" -e MAX_SEC="$((max_min * 60))" \
        -v "${REPO_ROOT}/${cdir}:/case" \
        "$OF_IMAGE" \
        bash -lc '
            trap "chown -R ${HUID}:${HGID} /case" EXIT
            set -e
            cd /case
            blockMesh > log.blockMesh 2>&1
            checkMesh > log.checkMesh 2>&1
            grep -E "cells:|Mesh OK|FAILED|Max non-orthogonality|Max skewness" log.checkMesh
            topoSet > log.topoSet 2>&1
            grep -E "faceZone|throatFaces|size" log.topoSet | tail -n 5 || true
            setFields > log.setFields 2>&1
            decomposePar -force > log.decompose 2>&1

            mpirun --allow-run-as-root -np "${NP}" rhoCentralFoam -parallel > log.solve 2>&1 &
            SOLVE_PID=$!
            START_S=$(date +%s)
            STOP_REASON="endTime"
            STOP_SENT=0

            while kill -0 "$SOLVE_PID" 2>/dev/null; do
                sleep 10
                NOW_S=$(date +%s)
                ELAPSED=$((NOW_S - START_S))

                # 1. Check hard wall-clock timeout
                if (( ELAPSED >= MAX_SEC )); then
                    if (( STOP_SENT == 0 )); then
                        echo "[watcher] Hard timeout ${MAX_SEC}s reached -> stopAt writeNow"
                        sed -i "s/^stopAt .*/stopAt          writeNow;/" system/controlDict
                        STOP_REASON="timeout_${MAX_SEC}s"
                        STOP_SENT=1
                    elif (( ELAPSED >= MAX_SEC + 45 )); then
                        echo "[watcher] Solver did not exit cleanly -> killing PID ${SOLVE_PID}"
                        kill -9 "$SOLVE_PID" 2>/dev/null || true
                        break
                    fi
                    continue
                fi

                # 2. Check rim heat-flux convergence: stable within 5% over trailing 0.30 ms (after t >= 0.80 ms)
                WHF="postProcessing/wallHeatFlux/0/wallHeatFlux.dat"
                if (( STOP_SENT == 0 )) && [[ -f "$WHF" ]]; then
                    CONV=$(awk '\''
                        $2 == "cowlCollectorRimWall" {
                            n++; t[n] = $1 + 0; q[n] = ($5 + 0) * (-0.072);
                        }
                        END {
                            if (n < 5 || t[n] < 0.0008) { print "wait"; exit }
                            t_end = t[n]; t_win = t_end - 0.0003;
                            if (t[1] > t_win) { print "wait"; exit }
                            cnt = 0; qmin = 1e30; qmax = -1e30; qsum = 0;
                            for (i = 1; i <= n; i++) {
                                if (t[i] >= t_win) {
                                    cnt++;
                                    if (q[i] < qmin) qmin = q[i];
                                    if (q[i] > qmax) qmax = q[i];
                                    qsum += q[i];
                                }
                            }
                            if (cnt < 4) { print "wait"; exit }
                            qavg = qsum / cnt;
                            denom = (qavg < 0 ? -qavg : qavg);
                            if (denom < 0.5) denom = 0.5;
                            rel = (qmax - qmin) / denom;
                            if (rel <= 0.05) printf("CONVERGED t=%.6f Q_avg=%.3f_kW rel=%.4f\n", t_end, qavg, rel);
                            else printf("running t=%.6f Q_avg=%.3f_kW rel=%.4f\n", t_end, qavg, rel);
                        }
                    '\'' "$WHF")
                    if [[ "$CONV" == CONVERGED* ]]; then
                        echo "[watcher] Rim flux converged: $CONV -> stopAt writeNow"
                        sed -i "s/^stopAt .*/stopAt          writeNow;/" system/controlDict
                        STOP_REASON="$CONV"
                        STOP_SENT=1
                    fi
                fi
            done

            wait "$SOLVE_PID" || SOLVE_RC=$?
            SOLVE_RC=${SOLVE_RC:-0}
            echo "[runner] solve_rc=${SOLVE_RC} stop_reason=${STOP_REASON}" | tee run_status.txt
            reconstructPar -latestTime > log.reconstruct 2>&1 || true
            postProcess -func writeCellCentres -latestTime > log.centres 2>&1 || true
            if (( SOLVE_RC == 0 )); then
                rm -rf processor*
            fi
        ' || rc=$?
    t1=$(date +%s)
    echo "=== [${name}] Finished in $((t1 - t0)) s (docker_rc=${rc}) ==="
    return 0
}

MODE="${1:-three}"
case "$MODE" in
    three)
        run_case "design_25kPa"    25074.5 0.40 coarse 600.0 400.0 0.0035 25 master
        run_case "highalt_2kPa"     2000.0 0.58 coarse 600.0 400.0 0.0035 40 master
        run_case "sealevel_101kPa" 101325.0 0.40 coarse 600.0 400.0 0.0035 25 master
        ;;
    pilot)
        run_case "sealevel_101kPa" 101325.0 0.40 coarse 600.0 400.0 0.0025 25 master
        ;;
    custom)
        run_case "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" "${10:-master}"
        ;;
    *)
        echo "Unknown mode: $MODE (expected three|pilot|custom)" >&2
        exit 2
        ;;
esac

if command -v uv >/dev/null 2>&1; then
    echo "=== Post-processing ==="
    uv run validation/openfoam/aerospike_rim/postprocess.py --plot output/openfoam/aerospike_rim/rim_plume_3regimes.png
fi
