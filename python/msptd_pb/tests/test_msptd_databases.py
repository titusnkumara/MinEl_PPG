# SPDX-License-Identifier: GPL-3.0-or-later
"""Python vs C MSPTD_PB on every recording of the benchmark databases.

Runs only when MINEL_DATA points at the folder filled by
`python -m minel_ppg.download` (needs minel_ppg[data] for the loader):

    MINEL_DATA=/path/to/data pytest python/msptd_pb/tests/test_msptd_databases.py
"""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests"))

from compare_c import build_c, c_msptd_pb  # noqa: E402

from msptd_pb import msptd_pb  # noqa: E402

ROOT = os.environ.get("MINEL_DATA")
DBS = os.environ.get("MINEL_DBS", "capnobase bidmc mimic_af mimic_large_test mimic_test mimic_train dalia").split()

pytestmark = pytest.mark.skipif(not ROOT, reason="set MINEL_DATA to the downloaded databases")


@pytest.mark.parametrize("db", DBS)
def test_database_matches_c(db):
    from minel_ppg.databases import load_ppg
    build_c()
    n = mismatches = beats = 0
    for rec in load_ppg(db, ROOT):
        x = rec.ppg.copy()
        x[~np.isfinite(x)] = 0
        py = msptd_pb(x, rec.fs) + 1
        c = c_msptd_pb(x, rec.fs)
        n += 1
        beats += c.size
        if not np.array_equal(py, c):
            mismatches += 1
            print(f"{rec.name}: python {py.size} beats, C {c.size} beats")
    print(f"{db}: {n} recordings, {n - mismatches} identical, {beats} beats")
    assert n > 0
    assert mismatches == 0
