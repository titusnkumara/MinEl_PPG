"""Python vs C on every recording of the benchmark databases.

Runs only when MINEL_DATA points at the folder filled by
`python -m minel_ppg.download` (the CI workflow does this):

    MINEL_DATA=/path/to/data pytest tests/test_databases.py
"""
import os

import numpy as np
import pytest

from minel_ppg import minel_ppg
from minel_ppg.databases import load_ppg

from compare_c import build_c, c_minel_ppg

ROOT = os.environ.get("MINEL_DATA")
DBS = os.environ.get("MINEL_DBS", "capnobase bidmc mimic_af mimic_large_test mimic_test mimic_train dalia").split()

pytestmark = pytest.mark.skipif(not ROOT, reason="set MINEL_DATA to the downloaded databases")


@pytest.mark.parametrize("db", DBS)
def test_database_matches_c(db):
    build_c()
    n = mismatches = 0
    for rec in load_ppg(db, ROOT):
        x = rec.ppg.copy()
        x[~np.isfinite(x)] = 0
        py = minel_ppg(x, rec.fs) + 1
        c = c_minel_ppg(x, rec.fs)
        n += 1
        if not np.array_equal(py, c):
            mismatches += 1
            print(f"{rec.name}: python {py.size} beats, C {c.size} beats")
    print(f"{db}: {n} recordings, {n - mismatches} identical")
    assert n > 0
    assert mismatches == 0
