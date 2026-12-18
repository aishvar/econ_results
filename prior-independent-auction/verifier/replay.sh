#!/bin/sh
# Run in a clean extracted directory after installing python-flint 0.9.0.
set -eu
unset PYTHONOPTIMIZE
CXX=${CXX:-g++}
temp=$(mktemp -d)
echo "Temporary build directory: $temp"
for f in saddle_certificate candidate_outer localization single_hessian; do
    echo "=== $f.py ==="
    python3 "$f.py"
done
for f in single local2 bpeak pen band; do
    echo "=== $f.cpp ==="
    ompf=''
    if [ "$f" = band ] && [ "${USE_OPENMP:-0}" = 1 ]; then
        ompf=-fopenmp
        OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
        export OMP_NUM_THREADS
    fi
    "$CXX" -std=c++20 -O3 -ffp-contract=off $ompf "$f.cpp" -o "$temp/$f"
    "$temp/$f"
done
echo "=== Optional earlier bounds ==="
python3 certificate_5301.py
python3 outer.py
"$CXX" -std=c++20 -O3 -ftrapv inner.cpp -o "$temp/inner"
"$temp/inner"
echo "Completed all numerical tests."

