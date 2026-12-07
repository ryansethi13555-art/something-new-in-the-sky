"""Download the selected public TESS-SPOC curves and run the recorded search."""
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import urlopen

import numpy as np

from search import read_curve, search
from tess_fits import read_header


ARCHIVE = "https://archive.stsci.edu/hlsps/tess-spoc"
CONTROL_IDS = (177315555, 202088205, 313506357, 176854066)
RESULTS = Path("results")
LIMIT_BYTES = 1_400_000


def file_url(tic, sector=84, kind="lc"):
    identity = f"{tic:016d}"
    groups = "/".join(identity[i:i + 4] for i in range(0, 16, 4))
    name = f"hlsp_tess-spoc_tess_phot_{identity}-s{sector:04d}_tess_v1_{kind}.fits"
    return f"{ARCHIVE}/s{sector:04d}/target/{groups}/{name}"


def write_target_list(group):
    rows = list(csv.DictReader((RESULTS / "sector84_targets.csv").open()))
    ra = np.radians([float(row["RA"]) for row in rows])
    dec = np.radians([float(row["DEC"]) for row in rows])
    center_ra, center_dec = np.radians([356.050, 46.876])
    cos_dist = (np.sin(dec) * np.sin(center_dec)
                + np.cos(dec) * np.cos(center_dec) * np.cos(ra - center_ra))
    eligible = [row for row, keep in zip(rows, cos_dist >= np.cos(np.radians(6))) if keep]
    eligible.sort(key=lambda row: row["#TIC_ID"])
    if group == "extension":
        with (RESULTS / "pilot_targets.csv").open() as first_sample:
            excluded = {row["#TIC_ID"] for row in csv.DictReader(first_sample)}
        excluded.update(f"{tic:016d}" for tic in CONTROL_IDS)
        eligible = [row for row in eligible if row["#TIC_ID"] not in excluded]
    rng = np.random.default_rng(20261208 if group == "pilot" else 20261209)
    selection = [eligible[i] for i in rng.choice(len(eligible), size=100, replace=False)]
    with (RESULTS / f"{group}_targets.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=("#TIC_ID", "RA", "DEC"))
        writer.writeheader()
        writer.writerows(selection)
    return [int(row["#TIC_ID"]) for row in selection]


def fetch(tic, group):
    url = file_url(tic)
    path = Path("observations") / group / url.rsplit("/", 1)[-1]
    record = {"TICID": tic, "file": str(path), "url": url}
    if path.is_file():
        return record
    for attempt in range(2):
        try:
            with urlopen(url, timeout=20) as response:
                content = response.read(LIMIT_BYTES + 1)
            if len(content) > LIMIT_BYTES:
                raise ValueError("download size limit exceeded")
            if not content.startswith(b"SIMPLE  =") or len(content) % 2880:
                raise ValueError("file format or size is inconsistent with FITS")
            path.write_bytes(content)
            record.pop("error", None)
            return record
        except (OSError, ValueError) as error:
            record["error"] = str(error)
            if isinstance(error, HTTPError) and error.code in (403, 404):
                break
    return record


def analyze(record):
    if "error" in record:
        return record
    path = Path(record["file"])
    try:
        with path.open("rb") as stream:
            record["sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
            stream.seek(0)
            primary = read_header(stream)
            table = read_header(stream)
        record.update({
            name: float(primary[name]) for name in ("RA_OBJ", "DEC_OBJ", "TESSMAG")
            if name in primary
        })
        record.update({
            name: float(table[name]) for name in ("CROWDSAP", "FLFRCSAP")
            if name in table
        })
        time, flux, quality, metadata = read_curve(path, "PDCSAP_FLUX")
        if metadata.get("TICID") != record["TICID"] or metadata.get("SECTOR") != 84:
            raise ValueError("FITS target or sector does not match selection")
        record.update(metadata)
        if metadata.get("CAMERA") != 2:
            raise ValueError("the data are outside Camera 2")
        record.update(search(time, flux, quality))
    except (OSError, ValueError, KeyError) as error:
        record["error"] = str(error)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=("cadence_controls", "pilot", "extension"))
    args = parser.parse_args()
    ids = CONTROL_IDS if args.group == "cadence_controls" else write_target_list(args.group)
    (Path("observations") / args.group).mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=5) as downloader:
        fetches = list(downloader.map(fetch, ids, [args.group] * len(ids)))
    print(f"Downloaded {sum('error' not in row for row in fetches)} of {len(ids)}.", flush=True)
    with ProcessPoolExecutor(max_workers=5) as pool:
        with (RESULTS / f"{args.group}.jsonl").open("w") as stream:
            for result in pool.map(analyze, fetches):
                print(json.dumps(result, allow_nan=False), file=stream, flush=True)


if __name__ == "__main__":
    main()
