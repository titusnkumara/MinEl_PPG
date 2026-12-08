"""Run the C port (c/run_detector) on a signal, for comparison with Python."""
import os
import struct
import subprocess
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
C_DIR = os.path.normpath(os.path.join(HERE, "..", "..", "c"))
RUN_DETECTOR = os.path.join(C_DIR, "run_detector")


def c_available():
    return os.path.exists(RUN_DETECTOR)


def build_c():
    """Build c/run_detector with the repository Makefile (no-op if built)."""
    if not c_available():
        subprocess.run(["make", "-s", "run_detector"], cwd=C_DIR, check=True)


def c_minel_ppg(ppg, fs, fs_min=30.0):
    """1-based beat indices from the C port."""
    x = np.asarray(ppg, dtype="<f8").ravel()
    with tempfile.TemporaryDirectory() as d:
        fin, fout = os.path.join(d, "in.bin"), os.path.join(d, "out.bin")
        with open(fin, "wb") as f:
            f.write(struct.pack("<i", x.size))
            f.write(struct.pack("<d", float(fs)))
            f.write(x.tobytes())
        subprocess.run([RUN_DETECTOR, "-f", repr(float(fs_min)), "minel", fin, fout], check=True)
        with open(fout, "rb") as f:
            (m,) = struct.unpack("<i", f.read(4))
            return np.frombuffer(f.read(4 * max(m, 0)), dtype="<i4").astype(np.int64)
