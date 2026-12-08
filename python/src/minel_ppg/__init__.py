"""MinEl_PPG: fast, accurate PPG beat detection from sparse extremum coding.

    >>> from minel_ppg import minel_ppg
    >>> beats = minel_ppg(ppg, fs)        # 0-based sample indices

A numba port of minel_ppg.m. Beat indices are identical to the MATLAB and C
implementations, shifted to Python's 0-based convention (MATLAB index - 1).
"""
import numpy as np

from ._core import FS_MIN_DEFAULT, _minel_ppg

__all__ = ["minel_ppg", "FS_MIN_DEFAULT"]
__version__ = "1.0.0"


def minel_ppg(ppg, fs, fs_min=FS_MIN_DEFAULT):
    """Detect heartbeats in a raw photoplethysmogram.

    Parameters
    ----------
    ppg : array_like
        Raw PPG signal (1-D). Non-finite samples are treated as 0.
    fs : float
        Sampling frequency in Hz.
    fs_min : float, optional
        Lowest rate kept by the decimation step, in Hz (default 30, minimum
        30). The signal is reduced by keeping every D-th sample, where D is
        the largest integer that leaves at least ``fs_min``. A higher value
        keeps more samples, e.g. 100.

    Returns
    -------
    beats : ndarray of int64
        0-based sample indices of the detected beats, sorted, at the point
        of steepest upslope of each pulse. Add 1 to compare with the MATLAB
        or C output.
    """
    if not fs_min >= FS_MIN_DEFAULT:
        raise ValueError(f"fs_min must be at least {FS_MIN_DEFAULT:g} Hz")
    fs = float(fs)
    if not fs > 0:
        raise ValueError("fs must be positive")
    x = np.ascontiguousarray(np.asarray(ppg, dtype=np.float64).ravel())
    if x.size == 0:
        return np.zeros(0, np.int64)
    return _minel_ppg(x, fs, float(fs_min)) - 1
