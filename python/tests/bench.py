"""Time the Python port against the C port on a long synthetic recording.

    python tests/bench.py [HOURS]
"""
import os
import struct
import subprocess
import sys
import tempfile
import time

import numpy as np

from minel_ppg import minel_ppg

from compare_c import RUN_DETECTOR, build_c
from test_against_c import synth_ppg


def main(hours=10):
    build_c()
    for fs in (64, 125, 300):
        seg = np.concatenate([synth_ppg(fs, 600, hr=60 + 5 * k, af=0.05 * (k % 3), motion=2.0, seed=k)
                              for k in range(6)])          # one hour
        x = np.tile(seg, hours)
        minel_ppg(x[: fs * 120], fs)                       # JIT warm-up
        best = np.inf
        for _ in range(5):
            t0 = time.perf_counter()
            minel_ppg(x, fs)
            best = min(best, time.perf_counter() - t0)
        with tempfile.TemporaryDirectory() as d:
            fin = os.path.join(d, "in.bin")
            with open(fin, "wb") as f:
                f.write(struct.pack("<i", x.size))
                f.write(struct.pack("<d", float(fs)))
                f.write(x.astype("<f8").tobytes())
            tc = float(subprocess.run([RUN_DETECTOR, "time", fin], capture_output=True,
                                      text=True, check=True).stdout.split()[0])
        dur = hours * 3600
        print(f"{fs:4d} Hz, {hours} h: Python {best * 1e3:7.1f} ms (real-time factor {dur / best:9,.0f})"
              f" | C {tc * 1e3:7.1f} ms (real-time factor {dur / tc:9,.0f})", flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
