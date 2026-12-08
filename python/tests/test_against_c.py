"""The Python port must give exactly the same beats as the C port, which
matches minel_ppg.m (c/compare_with_matlab.m). Signals: synthetic PPG over a
range of heart rates, rhythms, noise and sampling rates."""
import numpy as np
import pytest

from minel_ppg import minel_ppg

from compare_c import build_c, c_minel_ppg
from synth import synth_ppg

build_c()


CASES = []
for fs in (64, 100, 125, 128, 250, 256, 300, 500, 1000):
    CASES.append(dict(fs=fs, dur=120, hr=72, seed=fs))
for hr in (40, 55, 90, 110, 125, 135, 150, 170, 190, 220):
    CASES.append(dict(fs=125, dur=120, hr=hr, seed=hr, neonate=hr > 120))
for af in (0.1, 0.2, 0.35):
    for fs in (64, 125, 300):
        CASES.append(dict(fs=fs, dur=180, hr=95, af=af, seed=int(af * 100) + fs))
for noise in (0.1, 0.3):
    CASES.append(dict(fs=125, dur=120, hr=80, noise=noise, motion=3.0, seed=7))
CASES.append(dict(fs=64, dur=3600, hr=75, af=0.05, motion=2.0, seed=11))   # one hour, daily-life-like


@pytest.mark.parametrize("case", CASES, ids=lambda c: "-".join(f"{k}{v}" for k, v in c.items()))
def test_synthetic_matches_c(case):
    x = synth_ppg(**case)
    py = minel_ppg(x, case["fs"]) + 1
    c = c_minel_ppg(x, case["fs"])
    assert py.size > 0
    np.testing.assert_array_equal(py, c)


@pytest.mark.parametrize("fs_min", (30, 50, 100))
@pytest.mark.parametrize("fs", (125, 300))
def test_fs_min_matches_c(fs, fs_min):
    x = synth_ppg(fs, 120, hr=88, seed=3)
    np.testing.assert_array_equal(minel_ppg(x, fs, fs_min) + 1, c_minel_ppg(x, fs, fs_min))


def test_nonfinite_and_flat_segments_match_c():
    fs = 125
    x = synth_ppg(fs, 120, seed=5)
    x[2000:2600] = np.nan
    x[5000:5400] = x[5000]                     # flat-line dropout
    x[9000] = np.inf
    np.testing.assert_array_equal(minel_ppg(x, fs) + 1, c_minel_ppg(x, fs))


@pytest.mark.parametrize("dur", (1, 3, 4, 4.2, 5, 8))
def test_short_signals_match_c(dur):
    fs = 125
    x = synth_ppg(fs, dur, seed=1)
    np.testing.assert_array_equal(minel_ppg(x, fs) + 1, c_minel_ppg(x, fs))


def test_constant_signal_has_no_beats():
    assert minel_ppg(np.full(125 * 60, 3.0), 125).size == 0


def test_rejects_low_fs_min():
    with pytest.raises(ValueError):
        minel_ppg(np.zeros(1000), 125, fs_min=20)


def test_sliding_movmad_equals_definition():
    from minel_ppg._core import _movmad30_sliding, _movmad_even
    rng = np.random.default_rng(0)
    for n in (30, 31, 45, 200, 1000):
        for x in (rng.standard_normal(n), rng.integers(0, 5, n).astype(float), np.zeros(n)):
            a, b = np.empty(n), np.empty(n)
            _movmad30_sliding(x, n, a)
            _movmad_even(x, n, 30, b)
            np.testing.assert_array_equal(a, b)
