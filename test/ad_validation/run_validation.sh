#!/usr/bin/env bash
# Build and run the AD validation against forward- and reverse-mode installs of
# Cantera:
#   gradient_validation    AD Jacobians of thermo, kinetics and transport against FD
#   solver_validation      linear solvers and 1D flame solves in AD builds
#   parameter_sensitivity  flame speed derivatives with respect to kinetic and
#                          transport parameters against FD, reverse against forward
#                          mode and, with a normal build, against Sim1D::solveAdjoint
#   h2_flame_sensitivity   H2/air flame speed, thickness and preferential diffusion
#                          sensitivities against FD, at phi = 0.5, 0.7 and 1.0
#
# Prerequisite (from the repository root), for MODE in forward and reverse:
#   scons build ad_mode=$MODE prefix=$PWD/build/install-ad-$MODE
#   scons install ad_mode=$MODE prefix=$PWD/build/install-ad-$MODE
# Optional, for the adjoint cross-check: a normal build in build/install-double.
#
# Usage: test/ad_validation/run_validation.sh [repo-root]
#   AD_VALIDATION_CH4=1 also validates the CH4 / GRI 3.0 case of parameter_sensitivity
#   (slow).
set -euo pipefail

ROOT="$(cd "${1:-$(dirname "$0")/../..}" && pwd)"
HERE="$ROOT/test/ad_validation"
OUT="$ROOT/build/ad_validation"
CXX="${CXX:-clang++}"
# CoDiPack headers are not installed with Cantera; use the same copy it was built with
CODI="$ROOT/ext/codipack/include"
mkdir -p "$OUT"

compile() { # source, binary, prefix
    "$CXX" -std=c++20 -O2 -isystem "$3/include" -isystem "$CODI" \
        -isystem /opt/homebrew/include "$HERE/$1.cpp" -o "$OUT/$2" \
        -L"$3/lib" -lcantera_shared -Wl,-rpath,"$3/lib"
}

DOUBLE="$ROOT/build/install-double"
HAVE_DOUBLE=0
if [ -f "$DOUBLE/include/cantera/base/config.h" ]; then
    HAVE_DOUBLE=1
    compile parameter_sensitivity parameter_sensitivity_double "$DOUBLE"
fi
CASES=(h2)
[ "${AD_VALIDATION_CH4:-0}" = 1 ] && CASES+=(ch4)

status=0
for MODE in forward reverse; do
    PREFIX="$ROOT/build/install-ad-$MODE"
    if [ ! -f "$PREFIX/include/cantera/base/config.h" ]; then
        echo "Missing $PREFIX; build and install Cantera with ad_mode=$MODE first" >&2
        exit 2
    fi
    # No -DAD_* flags on purpose: the AD mode must come from the installed config.h
    for P in gradient_validation solver_validation parameter_sensitivity \
             h2_flame_sensitivity; do
        compile $P ${P}_$MODE "$PREFIX"
    done

    export CANTERA_DATA="$HERE:$PREFIX/share/cantera/data"
    echo "################ $MODE mode ################"
    if [ "$MODE" = forward ]; then
        "$OUT/gradient_validation_$MODE" --write "$OUT/jacobians_forward.txt" \
            | tee "$OUT/report_$MODE.txt" || status=1
    else
        "$OUT/gradient_validation_$MODE" --compare "$OUT/jacobians_forward.txt" \
            | tee "$OUT/report_$MODE.txt" || status=1
    fi
    "$OUT/solver_validation_$MODE" band || status=1
    for SOLVER in banded-direct eigen-sparse-direct; do
        for TRANSPORT in mixture-averaged multicomponent; do
            "$OUT/solver_validation_$MODE" flame $SOLVER $TRANSPORT || status=1
        done
    done

    # The same converged grid and solution for every build: from the normal build if
    # there is one, else from the forward-mode build
    if [ "$MODE" = forward ]; then
        PREP="$OUT/parameter_sensitivity_forward"
        [ $HAVE_DOUBLE = 1 ] && PREP="$OUT/parameter_sensitivity_double"
        for C in "${CASES[@]}"; do
            for T in mixture-averaged multicomponent; do
                [ $C = ch4 ] && [ $T = multicomponent ] && continue
                CANTERA_DATA="$HERE:$DOUBLE/share/cantera/data:$PREFIX/share/cantera/data" \
                    "$PREP" prepare $C banded-direct $T "$OUT/state_${C}_$T.txt" \
                    || status=1
            done
        done
    fi
    for C in "${CASES[@]}"; do
        for T in mixture-averaged multicomponent; do
            [ $C = ch4 ] && [ $T = multicomponent ] && continue
            for S in banded-direct eigen-sparse-direct; do
                [ $C = ch4 ] && [ $S = eigen-sparse-direct ] && continue
                R="$OUT/params_${C}_${T}_$S"
                ARGS=(validate $C $S $T "$OUT/state_${C}_$T.txt" "${R}_$MODE.txt")
                [ "$MODE" = reverse ] && ARGS+=("${R}_forward.txt")
                if [ $C = ch4 ]; then
                    # CH4 / GRI 3.0: multipliers and Arrhenius parameters only
                    PS_SPECIES="" "$OUT/parameter_sensitivity_$MODE" "${ARGS[@]}" \
                        || status=1
                else
                    "$OUT/parameter_sensitivity_$MODE" "${ARGS[@]}" || status=1
                fi
            done
        done
    done

    "$OUT/h2_flame_sensitivity_$MODE" || status=1
    echo
done

if [ $HAVE_DOUBLE = 1 ]; then
    echo "################ adjoint (normal build) ################"
    rm -f "$OUT/adjoint.csv"
    export CANTERA_DATA="$HERE:$DOUBLE/share/cantera/data"
    for C in "${CASES[@]}"; do
        for T in mixture-averaged multicomponent; do
            [ $C = ch4 ] && [ $T = multicomponent ] && continue
            "$OUT/parameter_sensitivity_double" adjoint $C banded-direct $T \
                "$OUT/state_${C}_$T.txt" "$OUT/params_${C}_${T}_banded-direct_reverse.txt" \
                "$OUT/adjoint.csv" 1 || status=1
        done
    done
fi
exit $status
