"""Load the benchmark databases (as fetched by minel_ppg.download).

Python counterpart of benchmark/load_databases.m for the PPG signals and
their sampling rates, which is what the detector needs:

    for rec in load_ppg("capnobase", root):
        beats = minel_ppg(rec.ppg, rec.fs)

Needs scipy (``pip install minel-ppg[data]``).
"""
import os
from dataclasses import dataclass

import numpy as np

PATHS = {
    "mimic_large_test": ["mimic-large-test/mimic_perform_large_test_a_data.mat"],
    "mimic_test": ["mimic_test/mimic_perform_test_all_data.mat"],
    "mimic_train": ["mimic_train/mimic_perform_train_all_data.mat"],
    "mimic_af": ["mimic_perform_af/mimic_perform_non_af_data.mat",
                 "mimic_perform_af/mimic_perform_af_data.mat"],
    "bidmc": ["bidmc/bidmc_data.mat"],
    "capnobase": ["capnobase/capnobase_db.mat"],
}


@dataclass
class Recording:
    name: str
    ppg: np.ndarray
    fs: float


def _loadmat(path):
    from scipy.io import loadmat
    return loadmat(path, squeeze_me=True, struct_as_record=False)


def _records(x):
    return list(np.atleast_1d(x))


def load_ppg(db, root="."):
    """Yield the recordings of one database (all of them; the held-out
    filtering of MIMIC Large Testing is a benchmark step, done in MATLAB)."""
    if db == "dalia":
        d = os.path.join(root, "dalia", "dalia_mat")
        for s in range(1, 16):
            f = os.path.join(d, f"S{s}.mat")
            if os.path.exists(f):
                D = _loadmat(f)
                yield Recording(f"S{s}", np.asarray(D["ppg"], float).ravel(), 64.0)
        return
    if db not in PATHS:
        raise ValueError(f"unknown database {db!r}")
    for rel in PATHS[db]:
        S = _loadmat(os.path.join(root, rel))
        D = S["data"]
        for i, r in enumerate(_records(D)):
            if db == "capnobase":
                if np.size(getattr(r, "ref_peaks", [])) == 0:
                    continue
                yield Recording(f"{db}/{i + 1}", np.asarray(r.ppg, float).ravel(), float(r.fs))
            else:
                yield Recording(f"{os.path.basename(rel)}/{i + 1}",
                                np.asarray(r.ppg.v, float).ravel(), float(r.ppg.fs))
