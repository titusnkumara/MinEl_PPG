# MinEl_PPG for Python

A numba port of `minel_ppg.m`. It returns exactly the same beats as the MATLAB and C versions, shifted to Python's 0-based indexing.

## Install

```bash
pip install "git+https://github.com/titusnkumara/MinEl_PPG.git#subdirectory=python"
```

Requires Python 3.10+, NumPy and numba. Add `[data]` (SciPy) to load the benchmark databases.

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

On a 10-hour synthetic recording, the Python port runs at about 260,000 times real time, within about 10% of the C port. On the seven benchmark databases it ran at 280,000 (PPG-DaLiA) to 620,000 (CapnoBase) times real time on a 4-core Linux machine. Timings depend on the machine. `python tests/bench.py` times synthetic signals; `python tests/run_databases.py data` times every benchmark database. For the compiled C port on all cores, without MATLAB, see `c/run_throughput.sh` (`c/README.md`): 4.7 million times real time on 16 threads.

## Benchmark

![Median F1 and speed-up of MinEl_PPG against other PPG beat detectors on seven databases](benchmarks/results/benchmark.png)

All 1,802 recordings of the seven databases (138 hours), each processed whole. Panel a shows median F1 with interquartile range (one value per patient on the held-out MIMIC PERform Large Testing set, one per recording elsewhere). Panel b shows how many times faster MinEl_PPG ran than each other detector (wall clock, log scale).

| Database | MinEl_PPG | MSPTDfast (ppg-beats chain) | MSPTDfast (no pre-filter) | pyPPG (PPGdet) |
|---|---|---|---|---|
| MIMIC Large Testing (held out) | **0.948** | 0.934 | 0.870 | 0.832 |
| MIMIC Testing | **0.916** | 0.900 | 0.785 | 0.658 |
| MIMIC Training | **0.924** | 0.914 | 0.782 | 0.665 |
| MIMIC AF | 0.826 | **0.841** | 0.613 | 0.772 |
| BIDMC | **0.987** | 0.984 | 0.773 | 0.973 |
| CapnoBase | **0.999** | 0.998 | 0.719 | 0.992 |
| PPG-DaLiA | **0.615** | 0.610 | 0.603 | 0.514 |
| Wall clock, all databases | **0.26 s** | 11.08 s | 0.29 s | 79.46 s |
| MinEl_PPG speed-up | | 43x | 1.1x | 306x |

MinEl_PPG has the highest median F1 on six of the seven databases and is 43 times faster than the MSPTDfast chain that comes closest in accuracy. MSPTDfast without its pre-filter runs at about the same speed but loses 0.08–0.28 F1 on most databases. On all databases together MinEl_PPG ran at about 1.9 million times real time.

How it was measured:

- **Detectors.** MinEl_PPG is this package. MSPTDfast (ppg-beats chain) is `msptd-pb` (in `msptd_pb/`), a numba port of ppg-beats' `detect_ppg_beats(..., 'MSPTDfastv2')` with its default pre-filter, checked to give identical beats to the C port on all 1,802 recordings. MSPTDfast (no pre-filter) is the same detector on the raw signal. pyPPG is pyPPG 1.0.73: its `Preprocess` filter followed by `FpCollection.get_peak_onset` with the PPGdet algorithm.
- **References.** Pan–Tompkins R peaks on the simultaneous ECG (neurokit2 0.2.12, `pantompkins1985`) for the MIMIC and BIDMC databases, the expert beat annotations for CapnoBase and the provided R peaks for PPG-DaLiA. A detected beat counts as correct within 150 ms of a reference beat after removing the pulse-arrival delay (median over a sliding window), as in `benchmark/metrics.m`. Scoring the MIMIC and BIDMC recordings against two other ECG detectors (MinEl and TiTen from [tenhz-qrs](https://github.com/titusnkumara/tenhz-qrs)) changes the medians by up to 0.03 and does not change the ranking; those scores are in `summary.csv`.
- **Timing.** WSL2 on a 16-thread x86-64 machine, 16 worker processes, each detector run three times over every database; the shortest wall-clock time of the three runs is reported, from first recording sent to last result returned. Workers are compiled and warmed at every sampling rate before timing. `results/environment.txt` lists the package versions.

To reproduce (Linux or WSL; uses a separate environment because pyPPG needs NumPy 1.x):

```bash
python -m venv bench && . bench/bin/activate
pip install -r python/benchmarks/requirements.txt
pip install --no-deps pyPPG==1.0.73
pip install -e python -e python/msptd_pb
python -m minel_ppg.download data
python python/benchmarks/compare.py --data data --out results --workers 16 --repeats 3
```

`compare.py` writes per-recording scores (`results.csv`), the summary (`summary.csv`, `summary.md`) and the figure; `python python/benchmarks/plot.py results` redraws the figure. Timings depend on the machine.

## Data

`python -m minel_ppg.download [folder] [--only capnobase bidmc ...]` fetches the seven databases from Zenodo ([10.5281/zenodo.23721153](https://doi.org/10.5281/zenodo.23721153)) into the same layout as `download_data.m`. It checks each file's MD5, resumes interrupted downloads and unzips PPG-DaLiA. `minel_ppg.databases.load_ppg(db, folder)` yields each recording's PPG and sampling rate.

## Not included

The ablation arms PLAIN and PLAINREF (`opts.stream = 'uniform'`) and the benchmark statistics remain MATLAB-only.
