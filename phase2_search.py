"""Search a frozen sample with the pilot eclipse screen and a sinusoid search."""
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import urlopen

from astropy.io import fits
from astropy.timeseries import LombScargle
import numpy as np

from phase2_boxes import box_fitter
from pilot import file_url
from review_pilot import assess
from search import clean, search


FIELDS = {40: (277.614, 50.011), 54: (293.090, 20.902), 69: (8.571, -44.785)}
ROOT = Path("results/phase2")
CACHE = Path("observations/phase2_cache")
SAMPLE_PER_FIELD = 800
BOX_FIT = None


def load_gao(sector):
    for line in (ROOT / f"sector{sector}_gao.tsv").read_text().splitlines():
        col = line.split("\t")
        if len(col) == 6 and col[0].strip().isdigit():
            yield int(col[0]), float(col[3]), col[5].strip()


def select():
    """Pick controls from publications and random survey targets by TIC number."""
    excluded = set()
    for group in ("pilot", "extension", "cadence_controls"):
        for line in Path(f"results/{group}.jsonl").read_text().splitlines():
            excluded.add(json.loads(line)["TICID"])
    with Path("results/prsa_catalog.csv").open() as f:
        eclipses = {
            int(r["tess_id"]): float(r["period"]) for r in csv.DictReader(f)
            if r["period"] and r["prim_depth_pf"] and .6 < float(r["period"]) < 7
            and .010 < float(r["prim_depth_pf"]) and r["Tmag"] and float(r["Tmag"]) < 13
        }
    controls, sample = [], []
    for sector, (ra, dec) in FIELDS.items():
        data = np.loadtxt(ROOT / f"sector{sector}_targets.csv", delimiter=",")
        sky_rad, center_rad = np.deg2rad(data[:, 1:]), np.deg2rad((ra, dec))
        cos = np.sin(sky_rad[:, 1]) * np.sin(center_rad[1]) + (
            np.cos(sky_rad[:, 1]) * np.cos(center_rad[1]) * np.cos(sky_rad[:, 0]-center_rad[0]))
        field = sorted(data[cos >= np.cos(np.deg2rad(6))], key=lambda r: r[0])
        possible = {int(row[0]): row[1:] for row in field}
        rng = np.random.default_rng(2026120800+sector)
        known_smooth = {tic: period for tic, period, kind in load_gao(sector)
                        if kind == "DSCT" and 5 < 1/period < 55}
        for label, catalog in (("eclipse", eclipses), ("smooth", known_smooth)):
            common = sorted((possible.keys() & catalog.keys()) - excluded)
            for tic in rng.choice(common, size=min(4, len(common)), replace=False).tolist():
                position = possible[tic]
                controls.append({"tic": tic, "sector": sector, "ra": float(position[0]),
                                 "dec": float(position[1]), "kind": label, "period": catalog[tic]})
                excluded.add(tic)
        eligible = sorted(possible.keys()-excluded)
        for tic in rng.choice(eligible, size=SAMPLE_PER_FIELD, replace=False).tolist():
            position = possible[tic]
            sample.append({"tic": tic, "sector": sector, "ra": float(position[0]),
                           "dec": float(position[1])})
            excluded.add(tic)
    for name, rows in (("controls", controls), ("sample", sample)):
        with (ROOT / f"{name}.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)


def download(row):
    tic, sector = int(row["tic"]), int(row["sector"])
    url = file_url(tic, sector)
    fold = CACHE if "kind" not in row else Path("observations/phase2_controls")
    path = fold / url.rsplit("/", 1)[-1]
    record = {"TICID": tic, "SECTOR": sector, "ra": float(row["ra"]),
              "dec": float(row["dec"]), "url": url, "file": str(path)}
    if "kind" in row:
        record.update(reference_kind=row["kind"], reference_period=float(row["period"]))
    if path.exists():
        return record
    for _ in range(3):
        try:
            with urlopen(url, timeout=24) as response:
                payload = response.read(2_500_001)
            if len(payload) > 2_500_000 or not payload.startswith(b"SIMPLE  =") or len(payload) % 2880:
                raise ValueError("unexpected FITS content or size")
            tmp = path.with_suffix(".part")
            tmp.write_bytes(payload)
            tmp.replace(path)
            record.pop("error", None)
            return record
        except (OSError, ValueError) as error:
            record["error"] = str(error)
            if isinstance(error, HTTPError) and error.code in (403, 404):
                break
    return record


def periodic_fit(t, flux, frequency):
    centered = t - t[0]
    model = LombScargle(centered, flux)
    pars = model.model_parameters(frequency)
    semi = np.linalg.norm(pars[1:])
    return {"frequency": float(frequency), "power": float(model.power(frequency)),
            "full_amplitude_mag": float(2.5*np.log10((1+semi)/(1-semi))) if semi < 1 else None,
            "epoch_btjd": float(t[0]+(np.arctan2(pars[1], pars[2])/(2*np.pi) % 1)/frequency)}


def smooth_screen(time, flux, raw, quality, cadence_days):
    t, y = clean(time, flux, quality)
    model = LombScargle(t-t[0], y)
    freqs, power = model.autopower(minimum_frequency=5, maximum_frequency=min(60, .45/cadence_days),
                                  samples_per_peak=8)
    peak = int(np.argmax(power))
    f = float(freqs[peak])
    trial = periodic_fit(t, y, f)
    if float(power[peak]) < .06 or (trial["full_amplitude_mag"] or 0) < .0005:
        return {**trial, "status": "screened out", "reason": "weak full record peak"}
    halves = [periodic_fit(t[i], y[i], f)
              for i in (t < (t[0]+t[-1])/2, t >= (t[0]+t[-1])/2) if i.sum() >= 100]
    try:
        t_raw, y_raw = clean(time, raw, quality)
        uncorrected = periodic_fit(t_raw, y_raw, f)
    except ValueError:
        uncorrected = None
    stable = len(halves) == 2 and min(h["power"] for h in halves) >= .025
    phase = [h["epoch_btjd"]*f % 1 for h in halves]
    coherent = len(phase) == 2 and abs((phase[1]-phase[0]+.5)%1-.5) <= .18
    raw_present = uncorrected is not None and uncorrected["power"] >= .004
    return {**trial, "halves": halves, "sap": uncorrected,
            "status": "review" if stable and coherent and raw_present else "screened out",
            "reason": ("repeats in both halves and aperture data" if stable and coherent and raw_present
                       else "fails split observation or aperture check")}


def analyze(record):
    if "error" in record:
        return record
    path = Path(record["file"])
    try:
        with path.open("rb") as f:
            record.update(sha256=hashlib.file_digest(f, "sha256").hexdigest(),
                          bytes=path.stat().st_size)
        with fits.open(path, memmap=False) as h:
            primary, table = h[0].header, h[1].header
            if (primary["TICID"], primary["SECTOR"], primary["CAMERA"]) != (
                    record["TICID"], record["SECTOR"], 2):
                raise ValueError("target, sector or camera does not match")
            record.update({k: primary.get(k) for k in ("CCD", "CAMERA", "TESSMAG")})
            record.update({k: table.get(k) for k in ("CROWDSAP", "FLFRCSAP", "TIMEDEL")})
            t, y, raw, q = [np.array(h[1].data[k]) for k in ("TIME", "PDCSAP_FLUX", "SAP_FLUX", "QUALITY")]
        record["smooth"] = smooth_screen(t, y, raw, q, record["TIMEDEL"])
        record.update(search(t, y, q, fit_box=BOX_FIT))
        record["eclipse"] = assess(record)
    except (ValueError, KeyError, OSError) as error:
        record["error"] = str(error)
    return record


def recovered(row):
    if "error" in row:
        return False
    known = row["reference_period"]
    if row["reference_kind"] == "smooth":
        return row["smooth"]["status"] == "review" and abs(1/row["smooth"]["frequency"]/known-1) < .003
    observed = row["period_days"]
    return observed is not None and any(abs(observed*x/known-1) < .01 for x in (1, 2))


def initialize_search():
    global BOX_FIT
    BOX_FIT = box_fitter()


def run(group, retry_errors=False):
    initialize_search()
    with (ROOT / f"{group}.csv").open() as f:
        rows = list(csv.DictReader(f))
    dest = ROOT / f"{group}.jsonl"
    complete = {}
    if dest.exists():
        for line in dest.read_text().splitlines():
            row = json.loads(line)
            complete[(row["SECTOR"], row["TICID"])] = row
    pending = [row for row in rows if (int(row["sector"]), int(row["tic"])) not in complete
               or (retry_errors and "error" in complete[int(row["sector"]), int(row["tic"])])]
    CACHE.mkdir(parents=True, exist_ok=True)
    Path("observations/phase2_controls").mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=6, initializer=initialize_search) as cpu, ThreadPoolExecutor(max_workers=8) as network:
        for start in range(0, len(pending), 32):
            records = network.map(download, pending[start:start+32])
            for result in cpu.map(analyze, records):
                if group == "controls":
                    result["recovered"] = recovered(result)
                complete[result["SECTOR"], result["TICID"]] = result
            temp = dest.with_suffix(".part")
            temp.write_text("".join(json.dumps(row, allow_nan=False)+"\n" for row in complete.values()))
            temp.replace(dest)
            print(f"{group}: {len(complete)}/{len(rows)}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("select", "controls", "sample"))
    parser.add_argument("--retry-errors", action="store_true")
    args = parser.parse_args()
    if args.stage == "select":
        select()
    else:
        run(args.stage, args.retry_errors)


if __name__ == "__main__":
    main()
