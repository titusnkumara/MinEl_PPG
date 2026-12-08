"""Write the paper's databases to throughput packs, without MATLAB.

    python c/make_packs.py DATA PACKDIR [--databases mimic_test bidmc ...]

DATA is the folder from `python -m minel_ppg.download` (or download_data.m).
Writes PACKDIR/ppgpack_<database>.bin in the format run_throughput.m writes:
int32 nrec, then per recording float64 fs, int32 n, float64 x[n]. Every
recording is kept whole; non-finite samples are set to 0, as in run_paper.m.
Needs NumPy and SciPy.
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python", "benchmarks"))
from compare import DATABASES, load  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("data")
    ap.add_argument("packdir")
    ap.add_argument("--databases", nargs="+", default=DATABASES, choices=DATABASES)
    a = ap.parse_args()
    os.makedirs(a.packdir, exist_ok=True)
    data = load(a.data, a.packdir, a.databases)
    nrec = hours = 0
    for db in a.databases:
        recs = data[db]
        with open(os.path.join(a.packdir, f"ppgpack_{db}.bin"), "wb") as f:
            np.int32(len(recs)).tofile(f)
            for r in recs:
                x = np.ascontiguousarray(r["ppg"], dtype="<f8").ravel()
                np.float64(r["fs"]).tofile(f)
                np.int32(x.size).tofile(f)
                x.tofile(f)
                hours += x.size / r["fs"] / 3600
        nrec += len(recs)
        print(f"{db:<17} {len(recs):4d} recordings packed")
    print(f"total {nrec} recordings, {hours:.1f} h of PPG")


if __name__ == "__main__":
    main()
