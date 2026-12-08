#!/bin/sh
# Whole-machine throughput of the C detectors on the paper's data, without MATLAB.
#
#   make                                   # in this folder
#   ./run_throughput.sh DATA [THREADS]     # THREADS: e.g. 1,2,4,8,16 (default: all cores)
#
# DATA is the folder from `python -m minel_ppg.download` (or download_data.m).
# Packs every recording of the seven databases once (c/make_packs.py, needs
# NumPy and SciPy), then runs each detector over all of them together.
# REPS (default 5) passes per thread count; the fastest wall-clock time is kept.
set -e
here=$(cd "$(dirname "$0")" && pwd)
data=${1:?usage: run_throughput.sh DATA [THREADS]}
threads=${2:-all}
packs=${PACKS:-$HOME/.cache/minel_ppg_bench/packs}
[ -x "$here/throughput" ] || { echo "build first: make -C $here" >&2; exit 1; }
[ -f "$packs/ppgpack_dalia.bin" ] || python "$here/make_packs.py" "$data" "$packs"
for d in minel msptd_pb msptd msptd_bp; do
    REPS=${REPS:-5} "$here/throughput" "$d" "$threads" "$packs/result_$d.bin" "$packs"/ppgpack_*.bin
    echo
done
