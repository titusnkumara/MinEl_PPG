"""Synthetic PPG for the tests and benchmarks."""
import numpy as np


def synth_ppg(fs, dur, hr=72.0, af=0.0, noise=0.02, motion=0.0, seed=0, neonate=False):
    """Pulse + dicrotic wave with optional irregular rhythm, noise and motion."""
    rng = np.random.default_rng(seed)
    n = int(round(dur * fs))
    t = np.arange(n) / fs
    rr = 60.0 / hr
    beats = []
    tb = rng.uniform(0, rr)
    while tb < dur + 2:
        beats.append(tb)
        tb += rr * (1 + af * rng.uniform(-1, 1)) * (1 + 0.03 * rng.standard_normal())
    x = np.zeros(n)
    w1 = 0.06 if neonate else 0.08
    for b in beats:
        a = rng.uniform(0.6, 1.4) if af else 1.0
        x += a * np.exp(-((t - b - 0.18 * rr) / (w1 * rr)) ** 2)
        x += 0.35 * a * np.exp(-((t - b - 0.45 * rr) / (0.06 * rr)) ** 2)
    x += 0.3 * np.sin(2 * np.pi * 0.25 * t)                      # breathing baseline
    x += noise * rng.standard_normal(n)
    if motion:
        for c in rng.uniform(0, dur, int(dur / 20) + 1):
            m = (t > c) & (t < c + 2)
            x[m] += motion * rng.standard_normal(m.sum()).cumsum() / np.sqrt(fs)
    return 1000 + 50 * x                                         # raw-ish offset and scale
