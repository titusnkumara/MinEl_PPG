# SPDX-License-Identifier: GPL-3.0-or-later
"""The Python port must give exactly the same beats as the C port
(c/msptd_pb.c, which matches the ppg-beats MATLAB code)."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests"))

from compare_c import build_c, c_msptd_pb  # noqa: E402
from synth import synth_ppg  # noqa: E402  (shared synthetic PPG generator)

from msptd_pb import msptd_pb  # noqa: E402

build_c()

CASES = []
for fs in (64, 100, 125, 250, 300, 500):
    CASES.append(dict(fs=fs, dur=120, hr=72, seed=fs))
for hr in (40, 60, 100, 140, 180, 220):
    CASES.append(dict(fs=125, dur=120, hr=hr, seed=hr, neonate=hr > 120))
for af in (0.1, 0.3):
    for fs in (64, 125, 300):
        CASES.append(dict(fs=fs, dur=180, hr=95, af=af, seed=int(af * 100) + fs))
CASES.append(dict(fs=125, dur=120, hr=80, noise=0.3, motion=3.0, seed=7))
CASES.append(dict(fs=64, dur=1800, hr=75, af=0.05, motion=2.0, seed=11))


@pytest.mark.parametrize("case", CASES, ids=lambda c: "-".join(f"{k}{v}" for k, v in c.items()))
def test_synthetic_matches_c(case):
    x = synth_ppg(**case)
    py = msptd_pb(x, case["fs"]) + 1
    c = c_msptd_pb(x, case["fs"])
    assert py.size > 0
    np.testing.assert_array_equal(py, c)


@pytest.mark.parametrize("dur", (3, 5, 6, 7.2, 10, 20))
def test_short_signals_match_c(dur):
    fs = 125
    x = synth_ppg(fs, dur, seed=1)
    np.testing.assert_array_equal(msptd_pb(x, fs) + 1, c_msptd_pb(x, fs))


def test_flat_segment_matches_c():
    fs = 125
    x = synth_ppg(fs, 120, seed=5)
    x[5000:5400] = x[5000]
    np.testing.assert_array_equal(msptd_pb(x, fs) + 1, c_msptd_pb(x, fs))
