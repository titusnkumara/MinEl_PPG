# MinEl_PPG for Python

A numba port of `minel_ppg.m`. It returns exactly the same beats as the MATLAB and C versions, shifted to Python's 0-based indexing.

## Install

```bash
pip install "git+https://github.com/titusnkumara/MinEl_PPG.git#subdirectory=python"
```

Requires Python 3.9+, NumPy and numba. Add `[data]` (SciPy) to load the benchmark databases.

## Use

```python
from minel_ppg import minel_ppg

beats = minel_ppg(ppg, fs)                 # raw PPG and sampling rate (Hz) in, 0-based beat indices out
beats = minel_ppg(ppg, fs, fs_min=100)     # keep more samples: decimation floor in Hz, at least 30
```

Each beat is at the point of steepest upslope, refined by parabolic interpolation on the reduced-rate derivative and mapped to the nearest sample of the original recording. Add 1 to an index to compare with MATLAB or C. See `example.py`.

The first call compiles the detector (a few seconds); the compiled code is cached on disk, so later sessions start immediately.

## Same results as MATLAB and C

The code is a line-by-line port of `c/minel_ppg.c`, which matches `minel_ppg.m` sample for sample. Arithmetic runs in the same order, without fused multiply-add, and rounding follows C's `round()`, so the beat indices are identical, not just close.

`tests/test_against_c.py` checks this against the compiled C port on synthetic signals at 64–1000 Hz and 40–220 bpm, with irregular rhythm, noise, motion, missing and flat segments, and short recordings. `tests/test_databases.py` checks every recording of the seven benchmark databases: all 1,802 recordings (about 138 hours, 796,000 beats, including all 1,257 MIMIC PERform Large Testing recordings) give identical beats. Both run in CI (`.github/workflows/python.yml`).

```bash
pip install -e "python[test]"
make -C c run_detector
pytest python/tests/test_against_c.py
python -m minel_ppg.download data && MINEL_DATA=data pytest -s python/tests/test_databases.py
```

## Speed

On a 10-hour synthetic recording, the Python port runs at about 260,000 times real time, within about 10% of the C port. On the seven benchmark databases it ran at 280,000 (PPG-DaLiA) to 620,000 (CapnoBase) times real time on a 4-core Linux machine. Timings depend on the machine. `python tests/bench.py` times synthetic signals; `python tests/run_databases.py data` times every benchmark database.

## Data

`python -m minel_ppg.download [folder] [--only capnobase bidmc ...]` fetches the seven databases from Zenodo ([10.5281/zenodo.23721153](https://doi.org/10.5281/zenodo.23721153)) into the same layout as `download_data.m`. It checks each file's MD5, resumes interrupted downloads and unzips PPG-DaLiA. `minel_ppg.databases.load_ppg(db, folder)` yields each recording's PPG and sampling rate.

## Not included

The ablation arms PLAIN and PLAINREF (`opts.stream = 'uniform'`) and the benchmark statistics remain MATLAB-only.
