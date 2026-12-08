# SPDX-License-Identifier: GPL-3.0-or-later
"""MSPTD_PB: MSPTDfast v2 run exactly as the ppg-beats benchmark runs it.

    >>> from msptd_pb import msptd_pb, msptd_nofilt
    >>> beats = msptd_pb(ppg, fs)       # pre-filter + MSPTDfast + tidying + mid-amplitude
    >>> beats = msptd_nofilt(ppg, fs)   # the same without the pre-filter

A numba port of the C port in the MinEl_PPG repository (c/msptd_pb.c), which
reproduces the ppg-beats toolbox (Charlton et al 2025, Physiol. Meas. 46
035002). Beat indices are identical to the C port, shifted to Python's
0-based convention.

GPL-3.0-or-later: this package translates GPL-3.0 code from ppg-beats.
"""
from functools import lru_cache

import numpy as np

from ._core import _kaiser_lpf, _msptd_nofilt, _msptd_pb

__all__ = ["msptd_pb", "msptd_nofilt", "filter_taps"]
__version__ = "1.0.0"


@lru_cache(maxsize=16)
def filter_taps(fs):
    """The ppg-beats pre-filter taps at sampling rate fs: (high-frequency
    low-pass, baseline low-pass). Designed once per rate and cached, so
    filter design is excluded from timing after the first call, as in the
    MinEl_PPG paper."""
    bh = _kaiser_lpf(6.93, 10.0, float(fs))
    bl = _kaiser_lpf(0.6, 1.02, float(fs))
    bh.setflags(write=False)
    bl.setflags(write=False)
    return bh, bl


def _prepare(ppg, fs):
    fs = float(fs)
    if not fs > 0:
        raise ValueError("fs must be positive")
    x = np.array(ppg, dtype=np.float64).ravel()
    x[~np.isfinite(x)] = 0.0              # as run_paper.m does before every detector
    return x, fs


def msptd_pb(ppg, fs):
    """MSPTDfast v2 with the ppg-beats pre-filter and post-processing.

    Returns 0-based sample indices of the mid-amplitude point of each pulse
    (the fiducial the ppg-beats benchmark scores). Add 1 to compare with the
    MATLAB or C output.
    """
    x, fs = _prepare(ppg, fs)
    if x.size < 2:
        return np.zeros(0, np.int64)
    bh, bl = filter_taps(fs)
    return _msptd_pb(x, fs, bh, bl) - 1


def msptd_nofilt(ppg, fs):
    """MSPTDfast v2 with the ppg-beats post-processing but no pre-filter."""
    x, fs = _prepare(ppg, fs)
    if x.size < 2:
        return np.zeros(0, np.int64)
    return _msptd_nofilt(x, fs) - 1
