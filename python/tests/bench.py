"""Time minel_ppg on a long synthetic recording.

    python tests/bench.py [HOURS]

Prints the best of five runs (after a JIT warm-up) and the real-time factor
(signal duration / processing time) at 64, 125 and 300 Hz.
"""
import sys
import time

import numpy as np

from minel_ppg import minel_ppg

from test_against_c import synth_ppg


def long_signal(fs, hours):
    """One hour of varied synthetic PPG (rates, rhythm, motion), tiled."""
    seg = np.concatenate([synth_ppg(fs, 600, hr=60 + 5 * k, af=0.05 * (k % 3), motion=2.0, seed=k)
                          for k in range(6)])
    return np.tile(seg, hours)


def main(hours=10):
    for fs in (64, 125, 300):
        x = long_signal(fs, hours)
        minel_ppg(x[: fs * 120], fs)                       # JIT warm-up
        best = np.inf
        for _ in range(5):
            t0 = time.perf_counter()
            minel_ppg(x, fs)
            best = min(best, time.perf_counter() - t0)
        print(f"{fs:4d} Hz, {hours} h: {best * 1e3:7.1f} ms, real-time factor {hours * 3600 / best:9,.0f}",
              flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
