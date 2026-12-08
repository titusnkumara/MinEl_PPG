"""Minimal use of minel_ppg on a synthetic PPG (Python version of example.m)."""
import numpy as np

from minel_ppg import minel_ppg

fs = 125                                     # Hz
t = np.arange(0, 60, 1 / fs)                 # one minute
hr = 72                                      # bpm
phase = np.mod(t * hr / 60, 1)
ppg = np.exp(-((phase - 0.20) / 0.08) ** 2) + 0.35 * np.exp(-((phase - 0.45) / 0.06) ** 2)  # pulse + dicrotic wave
ppg = ppg + 0.02 * np.random.default_rng(0).standard_normal(t.size)

beats = minel_ppg(ppg, fs)                   # 0-based sample indices

print(f"{beats.size} beats, mean heart rate {60 / np.mean(np.diff(beats) / fs):.1f} bpm")

try:
    import matplotlib.pyplot as plt
    plt.plot(t, ppg)
    plt.plot(t[beats], ppg[beats], "ro")
    plt.xlabel("Time (s)")
    plt.ylabel("PPG")
    plt.show()
except ImportError:
    pass
