"""Compare MinEl_PPG with MSPTDfast and pyPPG on the seven benchmark databases.

    python python/benchmarks/compare.py --data DATA --out OUT [--workers 16] [--repeats 3]

DATA is the folder from `python -m minel_ppg.download`, or any folder holding
the eight Zenodo files (10.5281/zenodo.23721153) as downloaded.

Detectors (all run on the raw PPG of each whole recording):
  MinEl_PPG        minel_ppg (this repository)
  MSPTD_PB         MSPTDfast v2 with the ppg-beats pre-filter, as benchmarked by
                   ppg-beats (msptd_pb, a port of the ppg-beats MATLAB code)
  MSPTDfast        the same without the pre-filter
  pyPPG            pyPPG 1.0.73 standard pipeline up to beat detection
                   (Preprocess, then FpCollection.get_peak_onset('PPGdet'))

Speed: for each detector and database, the recordings are grouped into up to
4 x --workers jobs of similar total length (identical for every detector),
spread over --workers processes, and the wall-clock time from the first
submission to the last result is measured; the minimum of --repeats runs is
kept. Workers are started, JIT-compiled and their filters designed before
timing.

Accuracy follows the MinEl_PPG paper (benchmark/metrics.m): per-recording
pulse-transit offset removed by a windowed median (60 s windows for PPG-DaLiA,
300 s otherwise), beats matched within 150 ms, F1 per recording; median F1
over recordings, or over patients (mean of each patient's recordings) on the
held-out set, which keeps the 796 MIMIC PERform Large Testing recordings of
patients in no other MIMIC PERform dataset. References: CapnoBase pulse
annotations and PPG-DaLiA R peaks as provided; for the ECG databases,
Pan-Tompkins (neurokit2, primary), MinEl and TiTen (tenhz) on the ECG, with
beats closer than 0.22 s merged.

Outputs in OUT: results.csv (per recording), summary.csv and summary.md
(per database), benchmark.png / benchmark.pdf (README figure), environment.txt.
"""
import argparse
import csv
import multiprocessing as mp
import os
import platform
import sys
import time
import zipfile
from collections import defaultdict

import numpy as np

DETECTORS = ["MinEl_PPG", "MSPTD_PB", "MSPTDfast", "pyPPG"]
DATABASES = ["mimic_large_test", "mimic_test", "mimic_train", "mimic_af", "bidmc", "capnobase", "dalia"]
LABELS = {
    "mimic_large_test": "MIMIC Large\nTesting (held out)",
    "mimic_test": "MIMIC\nTesting",
    "mimic_train": "MIMIC\nTraining",
    "mimic_af": "MIMIC\nAF",
    "bidmc": "BIDMC",
    "capnobase": "CapnoBase",
    "dalia": "PPG-DaLiA",
}
FILES = {
    "mimic_large_test": ["mimic_perform_large_test_a_data.mat"],
    "mimic_test": ["mimic_perform_test_all_data.mat"],
    "mimic_train": ["mimic_perform_train_all_data.mat"],
    "mimic_af": ["mimic_perform_non_af_data.mat", "mimic_perform_af_data.mat"],
    "bidmc": ["bidmc_data.mat"],
    "capnobase": ["capnobase_db.mat"],
}
MATCH_TOL = 0.15            # s
REF_REFRAC = 0.22           # s, merge reference beats closer than this
LAG_INITIAL_S = 0.8
LAG_LADDER_S = (0.2, 0.5, 0.8)
LAG_MIN_MATCHES = 5


# ==========================================================================
# data
# ==========================================================================
def find_file(root, name):
    for d, _, files in os.walk(root):
        if name in files:
            return os.path.join(d, name)
    raise FileNotFoundError(f"{name} not found under {root}")


def dalia_dir(root, out):
    """Folder holding PPG-DaLiA S1.mat ... S15.mat. An unzipped dalia_mat folder
    under root is used as is; otherwise dalia_mat.zip is extracted to a local
    cache (~/.cache/minel_ppg_bench, not the possibly network- or
    Windows-mounted data or output folder), and every file is checked against
    its size in the zip, so a truncated extraction is redone, not read."""
    for d, dirs, files in os.walk(root):
        if os.path.basename(d) == "dalia_mat" and "S1.mat" in files:
            return d
    z = find_file(root, "dalia_mat.zip")
    dest = os.path.join(os.path.expanduser("~"), ".cache", "minel_ppg_bench", "dalia")
    with zipfile.ZipFile(z) as f:
        members = [m for m in f.infolist() if m.filename.endswith(".mat") and "__MACOSX" not in m.filename]
        bad = [m for m in members
               if not os.path.exists(os.path.join(dest, m.filename))
               or os.path.getsize(os.path.join(dest, m.filename)) != m.file_size]
        if bad:
            print(f"  extracting PPG-DaLiA ({len(bad)} files) to {dest}", flush=True)
            for m in bad:
                f.extract(m, dest)
                if os.path.getsize(os.path.join(dest, m.filename)) != m.file_size:
                    raise IOError(f"{m.filename}: extracted size does not match the zip; "
                                  f"check free space in {dest}")
    for d, dirs, files in os.walk(dest):
        if "S1.mat" in files:
            return d
    raise FileNotFoundError(f"S1.mat not found in {z}")


def _s(x):
    return str(np.atleast_1d(x)[0]) if np.size(x) else ""


def load(root, out, dbs=DATABASES):
    """{db: [dict(name, ppg, fs, ecg, efs, annot, pid, group)]} with all
    recordings of the databases in dbs; the held-out flag is set on MIMIC
    Large Testing (whose filter reads the subject IDs of the other MIMIC sets)."""
    from scipy.io import loadmat

    def lm(path):
        return loadmat(path, squeeze_me=True, struct_as_record=False)

    need = set(dbs)
    if "mimic_large_test" in need:
        need |= {"mimic_test", "mimic_train", "mimic_af"}
    data = {}
    for db, names in FILES.items():
        if db not in need:
            continue
        recs = []
        for fname in names:
            S = lm(find_file(root, fname))
            for i, r in enumerate(np.atleast_1d(S["data"])):
                name = f"{db}/{fname.split('.')[0]}/{i + 1}"
                if db == "capnobase":
                    if np.size(r.ref_peaks) == 0:
                        continue
                    recs.append(dict(name=name, ppg=np.asarray(r.ppg, float).ravel(), fs=float(r.fs),
                                     ecg=None, efs=None, pid=name, group=str(r.group),
                                     annot=np.unique(np.asarray(r.ref_peaks, float).ravel().astype(np.int64) - 1)))
                    continue
                if db == "mimic_large_test":
                    pid = _s(r.fix.mimic_details.subj_id)
                else:
                    fx = r.fix
                    pid = _s(getattr(fx, "subj_id", getattr(fx, "id", name)))
                group = ""
                if db in ("mimic_test", "mimic_train"):
                    group = "adult" if _s(r.fix.group).lower().startswith("a") else "neonate"
                elif db == "mimic_af":
                    group = "AF" if "non_af" not in fname else "non-AF"
                recs.append(dict(name=name, ppg=np.asarray(r.ppg.v, float).ravel(), fs=float(r.ppg.fs),
                                 ecg=np.asarray(r.ekg.v, float).ravel(), efs=float(r.ekg.fs),
                                 annot=None, pid=pid, group=group))
            del S
        data[db] = recs

    # held-out set: Large Testing patients in no other MIMIC PERform dataset (patient_overlap.m)
    if "mimic_large_test" in data:
        others = {r["pid"] for db in ("mimic_test", "mimic_train", "mimic_af") for r in data[db]}
        for r in data["mimic_large_test"]:
            r["heldout"] = r["pid"] not in others
    data = {db: v for db, v in data.items() if db in dbs}
    if "dalia" not in dbs:
        return _sanitise(data)
    d = dalia_dir(root, out)
    recs = []
    for s in range(1, 16):
        f = os.path.join(d, f"S{s}.mat")
        if not os.path.exists(f):
            continue
        try:
            D = loadmat(f, squeeze_me=True)
        except Exception as e:   # noqa: BLE001
            raise IOError(f"could not read {f} ({e}); delete it and run again to re-extract") from e
        p = np.asarray(D["ppg"], float).ravel()
        rp = np.round(np.sort(np.asarray(D["rpeaks_ppg"], float).ravel())).astype(np.int64)
        rp = np.unique(rp[(rp >= 1) & (rp <= p.size)]) - 1
        recs.append(dict(name=f"dalia/S{s}", ppg=p, fs=64.0, ecg=None, efs=None, annot=rp, pid=f"S{s}", group=""))
    data["dalia"] = recs
    return _sanitise(data)


def _sanitise(data):
    for db in data:
        for r in data[db]:
            r["ppg"][~np.isfinite(r["ppg"])] = 0.0
            if r["ecg"] is not None:
                r["ecg"][~np.isfinite(r["ecg"])] = 0.0
    return {db: data[db] for db in DATABASES if db in data}


# ==========================================================================
# detectors (run in worker processes)
# ==========================================================================
def pyppg_beats(x, fs):
    import pandas as pd
    from dotmap import DotMap
    from pyPPG import PPG
    import pyPPG.fiducials as FP
    import pyPPG.preproc as PP

    s = DotMap()
    s.v = np.asarray(x, float)
    s.fs = fs
    s.start_sig = 0
    s.end_sig = len(x)
    s.name = "rec"
    s.filtering = True
    s.fL = 0.5000001
    s.fH = 12
    s.order = 4
    s.sm_wins = {"ppg": 50, "vpg": 10, "apg": 10, "jpg": 10}
    s.ppg, s.vpg, s.apg, s.jpg = PP.Preprocess(fL=s.fL, fH=s.fH, order=s.order, sm_wins=s.sm_wins).get_signals(s=s)
    s.correction = pd.DataFrame()
    peaks, _ = FP.FpCollection(s=PPG(s=s, check_ppg_len=False)).get_peak_onset(peak_detector="PPGdet")
    return np.asarray(peaks, np.int64)


def run_detector(det, x, fs):
    if det == "MinEl_PPG":
        from minel_ppg import minel_ppg
        return minel_ppg(x, fs)
    if det == "MSPTD_PB":
        from msptd_pb import msptd_pb
        return msptd_pb(x, fs)
    if det == "MSPTDfast":
        from msptd_pb import msptd_nofilt
        return msptd_nofilt(x, fs)
    if det == "pyPPG":
        return pyppg_beats(x, fs)
    raise ValueError(det)


DATA = None                      # filled in the parent before the pool forks


def _detect(task):
    """One job: a batch of recordings of one database, run with one detector."""
    det, db, idx = task
    out = []
    for i in idx:
        r = DATA[db][i]
        try:
            b = run_detector(det, r["ppg"], r["fs"])
            out.append((i, np.asarray(b, np.int64), ""))
        except Exception as e:  # noqa: BLE001  (a detector failing on a recording scores zero)
            out.append((i, np.zeros(0, np.int64), f"{type(e).__name__}: {e}"))
    return db, out


def batches(recs, workers):
    """Split recordings into up to 4 x workers jobs of similar total length
    (longest first, each to the currently shortest job), so that many short
    recordings are timed as detection rather than as job hand-off, and long
    recordings still spread over every worker. Identical for every detector."""
    n_jobs = min(len(recs), 4 * workers)
    jobs = [[] for _ in range(n_jobs)]
    load_ = np.zeros(n_jobs)
    for i in sorted(range(len(recs)), key=lambda i: -recs[i]["ppg"].size):
        j = int(np.argmin(load_))
        jobs[j].append(i)
        load_[j] += recs[i]["ppg"].size
    order = np.argsort(-load_)
    return [jobs[j] for j in order if jobs[j]]


def _warm(_):
    """JIT-compile every detector and design its filters at every sampling
    rate in the data, so neither is timed (filter design is cached per rate,
    as in the paper)."""
    import warnings
    warnings.filterwarnings("ignore")
    rates = sorted({r["fs"] for recs in DATA.values() for r in recs})
    for fs in rates:
        x = np.sin(2 * np.pi * 1.2 * np.arange(int(fs * 60)) / fs) + 2
        for det in DETECTORS:
            try:
                run_detector(det, x, fs)
            except Exception:    # noqa: BLE001
                pass
    time.sleep(0.5)              # keep this worker busy so every worker gets a warm-up task
    return os.getpid()


# ==========================================================================
# references
# ==========================================================================
def _merge(b, fs):
    b = np.unique(np.asarray(b, np.int64))
    if b.size == 0:
        return b
    keep = np.r_[True, np.diff(b) > round(REF_REFRAC * fs)]
    return b[keep]


def _refs(task):
    db, i = task
    r = DATA[db][i]
    if r["ecg"] is None:
        return db, i, {"annot": r["annot"]}
    import warnings
    warnings.filterwarnings("ignore")
    import neurokit2 as nk
    import tenhz
    ecg, fs = r["ecg"], r["efs"]
    out = {}
    try:
        clean = nk.ecg_clean(ecg, sampling_rate=fs, method="pantompkins1985")
        out["PT"] = _merge(nk.ecg_findpeaks(clean, sampling_rate=fs, method="pantompkins1985")["ECG_R_Peaks"], fs)
    except Exception:            # noqa: BLE001
        out["PT"] = np.zeros(0, np.int64)
    for name, det in (("MinEl-ECG", "minel"), ("TiTen-ECG", "titen")):
        try:
            out[name] = _merge(tenhz.qrs_locations(ecg, fs=fs, detector=det), fs)
        except Exception:        # noqa: BLE001
            out[name] = np.zeros(0, np.int64)
    return db, i, out


# ==========================================================================
# scoring (benchmark/metrics.m)
# ==========================================================================
def knn(points, queries):
    """Index of the nearest point (sorted) to each query; ties to the lower index."""
    j = np.searchsorted(points, queries)
    j = np.clip(j, 1, points.size - 1) if points.size > 1 else np.zeros_like(j)
    if points.size > 1:
        left = points[j - 1]
        right = points[j]
        j = np.where(np.abs(queries - left) <= np.abs(right - queries), j - 1, j)
    return j


def est_lag(ref, det, max_samp):
    if ref.size < 3 or det.size < 3:
        return 0.0
    d = det[knn(det, ref)] - ref
    d = d[np.abs(d) <= max_samp]
    return float(np.median(d)) if d.size else 0.0


def lag_per_detection(ref, det, fs, win_sec):
    lag = np.zeros(det.size)
    if det.size == 0 or ref.size == 0:
        return lag
    t_det = det / fs
    t_ref = ref / fs
    total = max(t_det.max(), t_ref.max())
    if total < 2 * win_sec:
        lag[:] = est_lag(ref, det, round(0.8 * fs))
        return lag
    prev = est_lag(ref, det, round(LAG_INITIAL_S * fs))
    starts = np.arange(0, total - win_sec / 2 + 1e-9, win_sec)
    for w, t0 in enumerate(starts):
        t1 = total + 1 if w == len(starts) - 1 else t0 + win_sec
        in_w = (t_det >= t0) & (t_det < t1)
        r_in = (t_ref >= t0) & (t_ref < t1)
        if not in_w.any():
            continue
        p_win = det[in_w]
        r_win = ref[r_in]
        cur = prev
        if p_win.size >= LAG_MIN_MATCHES and r_win.size >= LAG_MIN_MATCHES:
            for s in ((LAG_INITIAL_S,) if w == 0 else LAG_LADDER_S):
                p_adj = (p_win - prev).astype(float)
                d = p_adj[knn(p_adj, r_win)] - r_win
                d = d[np.abs(d) <= round(s * fs)]
                if d.size >= LAG_MIN_MATCHES:
                    med = np.median(d)
                    mad = np.median(np.abs(d - med))
                    if mad > 0:
                        d = d[np.abs(d - med) <= 3 * mad]
                    if d.size >= LAG_MIN_MATCHES:
                        cur = float(np.median(d)) + prev
                        break
        lag[in_w] = cur
        prev = cur
    return lag


def f1_score(ref, det, fs, win_sec):
    """Sensitivity, PPV and F1 of one recording (compute_metrics + detection_metrics)."""
    ref = np.asarray(ref, float)
    det = np.asarray(det, float)
    if ref.size == 0 or det.size == 0:
        return 0.0, 0.0, 0.0
    det = np.round(det - lag_per_detection(ref, det, fs, win_sec))
    det = np.unique(det[det >= 0])
    if det.size == 0:
        return 0.0, 0.0, 0.0
    j = knn(ref, det)
    ok = np.abs(ref[j] - det) / fs <= MATCH_TOL
    tp = np.unique(j[ok]).size
    sens = tp / ref.size
    ppv = tp / det.size
    f1 = 2 * sens * ppv / (sens + ppv) if sens + ppv > 0 else 0.0
    return sens, ppv, f1


# ==========================================================================
# main
# ==========================================================================
def main():
    global DATA
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--databases", nargs="+", default=DATABASES, choices=DATABASES)
    ap.add_argument("--detectors", nargs="+", default=DETECTORS, choices=DETECTORS)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    mp.set_start_method("fork", force=True)

    t0 = time.time()
    print("Loading databases ...", flush=True)
    DATA = load(a.data, a.out, a.databases)
    if "mimic_large_test" in DATA:
        ho = [r for r in DATA["mimic_large_test"] if r["heldout"]]
        print(f"  held-out set: {len(ho)} of {len(DATA['mimic_large_test'])} recordings, "
              f"{len({r['pid'] for r in ho})} patients", flush=True)
    hours = {db: sum(r["ppg"].size / r["fs"] for r in v) / 3600 for db, v in DATA.items()}
    print(f"  {sum(len(v) for v in DATA.values())} recordings, {sum(hours.values()):.1f} h "
          f"({time.time() - t0:.0f} s)", flush=True)

    # ---- references (cached) ----
    ref_cache = os.path.join(a.out, "references.npz")
    REFS = {}
    if os.path.exists(ref_cache):
        z = np.load(ref_cache, allow_pickle=True)
        REFS = z["refs"].item()
    todo = [(db, i) for db in DATA for i in range(len(DATA[db])) if (db, i) not in REFS]
    if todo:
        print(f"Computing ECG references for {len(todo)} recordings ...", flush=True)
        with mp.Pool(a.workers) as pool:
            for db, i, r in pool.imap_unordered(_refs, todo, chunksize=4):
                REFS[(db, i)] = r
        np.savez(ref_cache, refs=np.array(REFS, dtype=object))

    # ---- detection, timed ----
    with mp.Pool(a.workers) as pool:
        pids = set(pool.map(_warm, range(a.workers), chunksize=1))
        print(f"{len(pids)} of {a.workers} workers warmed up", flush=True)
        JOBS = {db: batches(DATA[db], a.workers) for db in DATA}
        BEATS = {}
        WALL = defaultdict(lambda: np.inf)
        errors = defaultdict(list)
        for rep in range(a.repeats):
            for det in a.detectors:
                for db in DATA:
                    tasks = [(det, db, job) for job in JOBS[db]]
                    t = time.perf_counter()
                    res = list(pool.imap_unordered(_detect, tasks, chunksize=1))
                    wall = time.perf_counter() - t
                    WALL[(det, db)] = min(WALL[(det, db)], wall)
                    if rep == 0:
                        for _, out in res:
                            for i, b, err in out:
                                BEATS[(det, db, i)] = b
                                if err:
                                    errors[(det, db)].append(f"{DATA[db][i]['name']}: {err}")
                    print(f"  run {rep + 1}/{a.repeats}  {det:<10s} {db:<17s} {wall:8.3f} s", flush=True)

    # ---- scoring ----
    rows = []
    for det in a.detectors:
        for db in DATA:
            win = 60 if db == "dalia" else 300
            for i, r in enumerate(DATA[db]):
                refs = REFS[(db, i)]
                b = BEATS[(det, db, i)]
                fs = r["fs"]
                row = dict(detector=det, database=db, recording=r["name"], pid=r["pid"], group=r["group"],
                           heldout=r.get("heldout", ""), fs=fs, duration_s=r["ppg"].size / fs, n_beats=b.size)
                for rn, ref in refs.items():
                    if r["efs"] is not None and r["efs"] != fs:
                        ref = np.round(ref * fs / r["efs"]).astype(np.int64)
                    sens, ppv, f1 = f1_score(ref, b, fs, win)
                    key = "annot" if rn == "annot" else rn
                    row[f"F1_{key}"] = f1
                    row[f"sens_{key}"] = sens
                    row[f"ppv_{key}"] = ppv
                rows.append(row)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(a.out, "results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)

    # ---- summary ----
    summ = []
    for det in a.detectors:
        for db in DATA:
            rr = [r for r in rows if r["detector"] == det and r["database"] == db]
            prim = "F1_annot" if db in ("capnobase", "dalia") else "F1_PT"
            if db == "mimic_large_test":
                rr = [r for r in rr if r["heldout"]]
                by_p = defaultdict(list)
                for r in rr:
                    by_p[r["pid"]].append(r)
                units = [{k: np.mean([x[k] for x in v]) for k in v[0] if k.startswith(("F1_", "sens_", "ppv_"))}
                         for v in by_p.values()]
            else:
                units = rr
            s = dict(detector=det, database=db, n=len(units), reference=prim[3:])
            for k in ("F1_PT", "F1_MinEl-ECG", "F1_TiTen-ECG", "F1_annot", "sens_PT", "ppv_PT", "sens_annot", "ppv_annot"):
                v = [u[k] for u in units if k in u]
                if v:
                    s[k + "_median"] = float(np.median(v))
                    s[k + "_q1"] = float(np.percentile(v, 25))
                    s[k + "_q3"] = float(np.percentile(v, 75))
            s["F1_median"] = s[prim + "_median"]
            s["F1_q1"] = s[prim + "_q1"]
            s["F1_q3"] = s[prim + "_q3"]
            s["wall_s"] = WALL[(det, db)]
            s["hours"] = hours[db]
            s["rtf"] = hours[db] * 3600 / WALL[(det, db)]
            s["failed"] = len(errors[(det, db)])
            summ.append(s)
    for s in summ:
        base = next(x for x in summ if x["detector"] == "MinEl_PPG" and x["database"] == s["database"])
        s["minel_speedup"] = s["wall_s"] / base["wall_s"]
    keys = list(dict.fromkeys(k for s in summ for k in s))
    with open(os.path.join(a.out, "summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(summ)

    total = {det: sum(WALL[(det, db)] for db in DATA) for det in a.detectors}
    lines = [f"| Database | {' | '.join(a.detectors)} |", "|---" * (len(a.detectors) + 1) + "|"]
    for db in DATA:
        cells = []
        for det in a.detectors:
            s = next(x for x in summ if x["detector"] == det and x["database"] == db)
            cells.append(f"{s['F1_median']:.3f}")
        lines.append(f"| {LABELS[db].replace(chr(10), ' ')} | {' | '.join(cells)} |")
    lines.append(f"| **Wall-clock, all databases ({a.workers} workers)** | "
                 + " | ".join(f"{total[d]:.2f} s" for d in a.detectors) + " |")
    lines.append("| **MinEl_PPG speed-up** | " + " | ".join(
        "-" if d == "MinEl_PPG" else f"{total[d] / total['MinEl_PPG']:.0f}x" for d in a.detectors) + " |")
    md = ("Median F1 per database (patients on the held-out set; references: Pan-Tompkins on the ECG, "
          "CapnoBase annotations, PPG-DaLiA R peaks).\n\n" + "\n".join(lines) + "\n")
    with open(os.path.join(a.out, "summary.md"), "w") as f:
        f.write(md)
    for k, v in errors.items():
        if v:
            print(f"{k[0]} failed on {len(v)} recordings of {k[1]}, e.g. {v[0]}")
    print("\n" + md)

    with open(os.path.join(a.out, "environment.txt"), "w") as f:
        import importlib.metadata as im
        f.write(f"{platform.platform()} | {platform.processor()} | cpu_count {os.cpu_count()} | workers {a.workers}"
                f" | repeats {a.repeats}\nPython {sys.version.split()[0]}\n")
        for p in ("numpy", "scipy", "numba", "minel-ppg", "msptd-pb", "pyPPG", "neurokit2", "tenhz"):
            try:
                f.write(f"{p} {im.version(p)}\n")
            except Exception:    # noqa: BLE001
                pass

    from plot import plot
    plot(summ, a.detectors, list(DATA), total, a.workers, a.repeats, os.path.join(a.out, "benchmark"))
    print(f"Done in {time.time() - t0:.0f} s. Results in {a.out}")


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main()
