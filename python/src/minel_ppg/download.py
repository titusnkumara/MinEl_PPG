"""Fetch the MinEl_PPG benchmark databases from Zenodo.

Python version of download_data.m: same files, same folder layout, same MD5
checks. Interrupted downloads resume from the partial file, files already
present with the correct MD5 are skipped, and PPG-DaLiA is unzipped into
dalia/dalia_mat.

    python -m minel_ppg.download [ROOT] [--only capnobase bidmc ...]

Source: MinEl_PPG: Benchmarking Dataset, Zenodo,
https://doi.org/10.5281/zenodo.23721153 (standard library only).
"""
import argparse
import hashlib
import json
import os
import shutil
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zipfile

RECORD = "23721153"
API = f"https://zenodo.org/api/records/{RECORD}"
URL = f"https://zenodo.org/records/{RECORD}/files/{{name}}?download=1"

# file name, folder, md5 (as in download_data.m)
FILES = [
    ("mimic_perform_large_test_a_data.mat", "mimic-large-test", "f75a87885ae1dffc0a33d3ce6446abeb"),
    ("mimic_perform_test_all_data.mat", "mimic_test", "4cf66ff255ab369433ae2d733444edf6"),
    ("mimic_perform_train_all_data.mat", "mimic_train", "1003ac99d4a4c01fbbe8c54e3f981e43"),
    ("mimic_perform_af_data.mat", "mimic_perform_af", "38adc07e4420226a0edfe9769a23284f"),
    ("mimic_perform_non_af_data.mat", "mimic_perform_af", "d1c4f93442a3b4c9cb95718ca0a57013"),
    ("bidmc_data.mat", "bidmc", "c0294ec2bb5494c756e48044e4ca93b5"),
    ("capnobase_db.mat", "capnobase", "9d2c6b5c2764b5d1a1e8f35fdc610fc4"),
    ("dalia_mat.zip", "dalia", "9d5b91adb421a4ff9101e2f47f903ff0"),
]
# short names for --only
DATABASES = {
    "mimic_large_test": ["mimic_perform_large_test_a_data.mat"],
    "mimic_test": ["mimic_perform_test_all_data.mat"],
    "mimic_train": ["mimic_perform_train_all_data.mat"],
    "mimic_af": ["mimic_perform_af_data.mat", "mimic_perform_non_af_data.mat"],
    "bidmc": ["bidmc_data.mat"],
    "capnobase": ["capnobase_db.mat"],
    "dalia": ["dalia_mat.zip"],
}
MAX_TRY = 30
CHUNK = 1 << 20


def md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def zenodo_sizes():
    """File sizes from the Zenodo API, for the progress bar (empty if unavailable)."""
    try:
        with urllib.request.urlopen(API, timeout=30) as r:
            rec = json.load(r)
        return {f["key"]: int(f["size"]) for f in rec.get("files", [])}
    except (urllib.error.URLError, OSError, ValueError):
        print("(Zenodo API not reachable: progress shown in MB only)")
        return {}


def _progress(name, got, total, t0, attempt):
    rate = got / max(time.time() - t0, 1e-3) / 2**20
    if total:
        frac = min(1.0, got / total)
        n = round(30 * frac)
        line = (f"{name:<38s} [{'#' * n}{'.' * (30 - n)}] {100 * frac:5.1f}%  "
                f"{got / 2**20:6.1f}/{total / 2**20:6.1f} MB  {rate:5.2f} MB/s")
    else:
        line = f"{name:<38s} {got / 2**20:6.1f} MB  {rate:5.2f} MB/s"
    if attempt > 1:
        line += f"  (resume {attempt - 1})"
    sys.stdout.write("\r" + line)
    sys.stdout.flush()


def fetch(url, dest, name, total):
    """Download url to dest, resuming a partial dest + '.part' with HTTP Range."""
    tmp = dest + ".part"
    t0 = time.time()
    for attempt in range(1, MAX_TRY + 1):
        have = os.path.getsize(tmp) if os.path.exists(tmp) else 0
        if total and have >= total:
            break
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                if have and r.status != 206:      # server ignored the range: start over
                    have = 0
                with open(tmp, "ab" if have else "wb") as f:
                    got = have
                    while True:
                        block = r.read(CHUNK)
                        if not block:
                            break
                        f.write(block)
                        got += len(block)
                        _progress(name, got, total, t0, attempt)
            if not total or os.path.getsize(tmp) >= total:
                break
        except (urllib.error.URLError, OSError) as e:
            sys.stdout.write(f"\n{name}: {e}; resuming\n")
            time.sleep(2)
    sys.stdout.write("\n")
    if total and os.path.getsize(tmp) < total:
        raise RuntimeError(f"{name}: still incomplete after {MAX_TRY} attempts; run again to resume")
    os.replace(tmp, dest)


def unzip_dalia(zip_path, dalia_dir):
    """Unzip PPG-DaLiA into dalia/dalia_mat, whether or not the zip has a top folder."""
    print(f"{'':<38s} unzipping ...")
    with tempfile.TemporaryDirectory() as tmpd:
        with zipfile.ZipFile(zip_path) as z:
            z.extractall(tmpd)
        shutil.rmtree(os.path.join(tmpd, "__MACOSX"), ignore_errors=True)
        top = [e for e in os.listdir(tmpd)]
        shutil.rmtree(dalia_dir, ignore_errors=True)
        if len(top) == 1 and os.path.isdir(os.path.join(tmpd, top[0])):
            shutil.move(os.path.join(tmpd, top[0]), dalia_dir)
        else:
            os.makedirs(dalia_dir)
            for e in top:
                shutil.move(os.path.join(tmpd, e), dalia_dir)
    open(os.path.join(dalia_dir, ".complete"), "w").close()
    print(f"{'':<38s} unzipped to {dalia_dir}")


def download_data(root=".", only=None):
    """Download the databases (all, or those named in ``only``) into ``root``."""
    root = os.path.abspath(root)
    wanted = None
    if only:
        unknown = set(only) - set(DATABASES)
        if unknown:
            raise ValueError(f"unknown database(s): {', '.join(sorted(unknown))}; "
                             f"choose from {', '.join(DATABASES)}")
        wanted = {f for db in only for f in DATABASES[db]}
    sizes = zenodo_sizes()
    print(f"\nDownloading to {root}\n")
    for name, folder, md5 in FILES:
        if wanted is not None and name not in wanted:
            continue
        dest = os.path.join(root, folder, name)
        is_zip = name == "dalia_mat.zip"
        dalia_dir = os.path.join(root, "dalia", "dalia_mat")
        if is_zip and os.path.exists(os.path.join(dalia_dir, ".complete")):
            print(f"{name:<38s} already unzipped, skipped")
            continue
        if os.path.exists(dest) and md5_file(dest) == md5:
            print(f"{name:<38s} present, MD5 ok, skipped")
        else:
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            fetch(URL.format(name=name), dest, name, sizes.get(name, 0))
            got = md5_file(dest)
            if got != md5:
                os.remove(dest)
                raise RuntimeError(f"{name}: MD5 mismatch (got {got}, expected {md5}); run again")
            print(f"{'':<38s} MD5 ok")
        if is_zip:
            unzip_dalia(dest, dalia_dir)
    print(f"\nDatabases ready in {root}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("root", nargs="?", default=".", help="destination folder (default: current folder)")
    ap.add_argument("--only", nargs="+", metavar="DB", choices=list(DATABASES),
                    help="download only these databases")
    a = ap.parse_args(argv)
    download_data(a.root, a.only)


if __name__ == "__main__":
    main()
