#!/bin/bash
# Compare the serial and OpenMP sandpiles: same output, and how long each takes.
# Run from critical_cell/ with: bash checks/timing.sh
set -e
cd "$(dirname "$0")/.."
make -C 2d all >/dev/null 2>&1
make -C multithreading all >/dev/null 2>&1
TIMEFORMAT=%R

compare() {
    echo "$1 x $1 grid, $2 grains (seconds, best of 3)"
    echo "  serial:    $(cd 2d && best "$1" "$2")"
    for threads in 1 2 4 8; do
        echo "  $threads threads: $(cd multithreading && OMP_NUM_THREADS=$threads best "$1" "$2")"
        cmp 2d/output.csv multithreading/output.csv
    done
}

best() {
    for _ in 1 2 3; do
        { time ./critical_cell "$1" "$2" 1 >/dev/null; } 2>&1
    done | sort -n | head -1
}

compare 2000 200
compare 64 3000
echo "All outputs identical"
