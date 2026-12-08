"""Run minel_ppg on every recording of the benchmark databases and report
the beats found and the processing speed (no C compiler or MATLAB needed).

    python -m minel_ppg.download data          # once, 437 MB
    python tests/run_databases.py data [DB ...]

Timing follows the paper: each recording is processed whole, the best of
three runs is kept, and the real-time factor is the total signal duration
divided by the total processing time for the database.
"""
import sys
import time

import numpy as np

from minel_ppg import minel_ppg
from minel_ppg.databases import load_ppg

ALL = ["mimic_large_test", "mimic_test", "mimic_train", "mimic_af", "bidmc", "capnobase", "dalia"]


def main(root, dbs):
    minel_ppg(np.sin(np.arange(125 * 60) * 2 * np.pi * 1.2 / 125), 125)     # JIT warm-up
    print(f"{'database':<18s} {'recordings':>10s} {'hours':>8s} {'beats':>9s} {'time (s)':>9s} {'real-time factor':>17s}")
    for db in dbs:
        n = beats = 0
        dur = cpu = 0.0
        for rec in load_ppg(db, root):
            x = rec.ppg.copy()
            x[~np.isfinite(x)] = 0
            best = np.inf
            for _ in range(3):
                t0 = time.perf_counter()
                b = minel_ppg(x, rec.fs)
                best = min(best, time.perf_counter() - t0)
            n += 1
            beats += b.size
            dur += x.size / rec.fs
            cpu += best
        rtf = dur / cpu if cpu else float("nan")
        print(f"{db:<18s} {n:>10d} {dur / 3600:>8.1f} {beats:>9d} {cpu:>9.3f} {rtf:>17,.0f}", flush=True)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:] or ALL)
