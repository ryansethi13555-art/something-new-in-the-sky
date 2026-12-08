"""Check detections in other sectors and identify the changing source in image cutouts."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from io import BytesIO
import json
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen
from zipfile import BadZipFile, ZipFile

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.timeseries import LombScargle
from astropy.wcs import WCS
import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PRF import TESS_PRF

from phase2_boxes import box_fitter
from phase2_catalogues import SEC_QUERY, fetch
from phase2_search import ROOT, periodic_fit
from pilot import file_url
from pixel_check import difference_images
from review_pilot import assess
from search import clean, read_curve, search
from smooth_pixel_check import channel_maps, locate_profiles
from verify_candidate import checks, sha256


CACHE = Path("observations/phase2_cache/followup")
ARCHIVE = Path("observations/phase2_evidence")
CUT_URL = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut"


def archive_file(url, path, limit):
    if not path.exists():
        with urlopen(url, timeout=50) as stream:
            payload = stream.read(limit+1)
        if len(payload) > limit:
            raise ValueError("download exceeded the file size limit")
        tmp = path.with_suffix(".part")
        tmp.write_bytes(payload)
        tmp.replace(path)
    return {"file": str(path), "url": url, "sha256": sha256(path), "bytes": path.stat().st_size}


def refine_smooth(path, guess):
    t, y, q, metadata = read_curve(path, "PDCSAP_FLUX")
    _, raw, _, _ = read_curve(path, "SAP_FLUX")
    t0, corrected = clean(t, y, q)
    t_raw, original = clean(t, raw, q)
    if guess > .49/np.median(np.diff(t0)):
        raise ValueError("sampling too slow to test this frequency without ambiguity")
    grid = np.linspace(guess-.095, guess+.095, 381)
    periodogram = LombScargle(t0-t0[0], corrected)
    frequency = float(grid[np.argmax(periodogram.power(grid))])
    result = periodic_fit(t0, corrected, frequency)
    sap = periodic_fit(t_raw, original, frequency)
    half = [periodic_fit(t0[m], corrected[m], frequency)
            for m in (t0 < (t0[0]+t0[-1])/2, t0 >= (t0[0]+t0[-1])/2) if m.sum() >= 100]
    phase = [h["epoch_btjd"]*frequency % 1 for h in half]
    shift = abs((phase[1]-phase[0]+.5)%1-.5) if len(phase) == 2 else .5
    return {**metadata, "frequency": frequency, "corrected": result, "sap": sap, "phase_shift": shift,
            "usable": abs(frequency-guess) < .025 and result["power"] > .04
            and sap["power"] > .004 and len(half) == 2 and min(r["power"] for r in half) > .012
            and shift < .20, "halves": half}


def refine_eclipse(path, reference, fit_box):
    t, y, q, metadata = read_curve(path, "PDCSAP_FLUX")
    data = {**search(t, y, q, fit_box=fit_box), **metadata, "file": str(path)}
    data["screen"] = assess(data)
    period = data["period_days"]
    if period is None:
        return {**data, "usable": False}
    _, raw, _, _ = read_curve(path, "SAP_FLUX")
    t_raw, original = clean(t, raw, q)
    d = abs(((t_raw-data["epoch"])/period+.5) % 1-.5)*period
    inner = original[d < .45*data["duration_days"]]
    outer = original[(d >= data["duration_days"]) & (d < 2*data["duration_days"])]
    data["sap_depth"] = float(np.median(outer)-np.median(inner)) if len(inner) and len(outer) else 0.
    data["usable"] = (data["screen"]["status"] == "review" and data["sap_depth"] >= .002
                      and min(abs(period/reference*m-1) for m in (.5, 1, 2)) < .006)
    return data


def catalog_positions(folder, year, reference):
    with (folder/"gaia.csv").open() as source:
        nearby = [r for r in csv.DictReader(source) if float(r["arcsec"]) < 82]
    coords = SkyCoord([float(r["ra"]) for r in nearby], [float(r["dec"]) for r in nearby], unit="deg")
    east = np.array([float(r["pmra"] or 0)*(year-float(r["ref_epoch"])) for r in nearby])
    north = np.array([float(r["pmdec"] or 0)*(year-float(r["ref_epoch"])) for r in nearby])
    positions = coords.spherical_offsets_by(east*u.mas, north*u.mas)
    if positions[0].separation(reference).arcsec >= 2.5:
        raise ValueError("the nearest Gaia star is too far from the target after proper motion")
    return nearby, positions


def eclipse_maps(d, trial):
    try:
        typical, images, stamps = difference_images(d, trial["events"], trial["duration_days"])
    except ValueError:
        # Longer cadences can still yield several samples per dip.
        time = d["TIME"]
        order = (d["QUALITY"] == 0) & np.isfinite(time)
        typical = np.nanmedian(d["FLUX"][order], axis=0)
        images, stamps = [], []
        for event in trial["events"]:
            dt = (time-event["time"])/trial["duration_days"]
            a = order & (abs(dt) < .43)
            b = order & (-2.3 < dt) & (dt < -1)
            c = order & (1 < dt) & (dt < 2.3)
            if a.sum() < 3 or min(b.sum(), c.sum()) < 4:
                continue
            frames = [np.nanmedian(d["FLUX"][mask], axis=0) for mask in (a, b, c)]
            weight = (np.median(time[a])-np.median(time[b]))/(np.median(time[c])-np.median(time[b]))
            images.append((1-weight)*frames[1]+weight*frames[2]-frames[0])
            stamps.append({"time": event["time"], "cadences_in_before_after":
                           [int(mask.sum()) for mask in (a, b, c)]})
    if len(stamps) < 3:
        raise ValueError("fewer than three eclipses with balanced coverage in the images")
    array = np.median(images, axis=0)
    mask = np.isfinite(array) & np.isfinite(typical)
    return typical, mask, array[None, mask], stamps


def fit_cutout(path, folder, ref, trial, mode, panel):
    with ZipFile(path) as archive:
        member, = archive.namelist()
        if archive.testzip():
            raise ValueError("cutout archive failed its integrity check")
        raw = archive.read(member)
    with fits.open(BytesIO(raw)) as h:
        h.verify("exception")
        integrity = checks(h)
        if any(r["checksum"] != 1 or r["datasum"] != 1 for r in integrity):
            raise ValueError("cutout FITS checksum failed")
        if (h[0].header["SECTOR"], h[0].header["CAMERA"], h[0].header["CCD"]) != (
                trial["SECTOR"], trial["CAMERA"], trial["CCD"]):
            raise ValueError("cutout points to a different detector")
        d = h[1].data
        year = Time(2457000+np.nanmedian(d["TIME"]), format="jd").jyear
        neighbours, coords = catalog_positions(folder, year, ref)
        w = WCS(h[2].header)
        xy = np.array(w.world_to_pixel(coords))
        header = h[1].header
        prf = TESS_PRF(trial["CAMERA"], trial["CCD"], trial["SECTOR"],
                       header["1CRV5P"]+xy[0, 0], header["2CRV5P"]+xy[1, 0])
        if mode == "smooth":
            per_day = int(np.clip(.15/np.nanmedian(np.diff(d["TIME"])), 10, 60))
            static, mask, coeff = channel_maps(d, trial["frequency"], min_per_day=per_day)
            flags = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
            telemetry = {}
            yy, xx = np.indices(mask.shape)
            outer = np.hypot(xx-xy[0, 0], yy-xy[1, 0]) >= 3.6
            background = np.nanmedian(d["FLUX"][:, outer], axis=1)
            quantities = {name: d[name] for name in ("POS_CORR1", "POS_CORR2")}
            quantities["outer_pixels"] = background
            for name, raw in quantities.items():
                selected = flags & np.isfinite(raw)
                tv, values = d["TIME"][selected], raw[selected]
                power = (float(LombScargle(tv-tv[0], values).power(trial["frequency"]))
                         if len(tv) >= 100 and np.ptp(values) > 0 else None)
                telemetry[name] = power if power is None or np.isfinite(power) else None
            events = None
        else:
            static, mask, coeff, events = eclipse_maps(d, trial)
            telemetry = {}
        modeled = locate_profiles(prf, xy, mask, static, coeff)
    y = np.full(mask.shape, np.nan)
    y[mask] = np.hypot(*coeff) if mode == "smooth" else coeff[0]
    options = np.array(modeled["fixed_corrected_positions"])
    fitted = np.array(modeled["signal_fit"])
    distances = np.linalg.norm(options-fitted, axis=1)
    misfits = modeled["residual_fractions_at_positions"]
    next_best = min(range(1, len(neighbours)), key=lambda j: misfits[j], default=None)
    alternate = misfits[next_best] if next_best is not None else 1.
    margin = alternate-misfits[0]
    quality = (distances[0] < .15 and np.argmin(misfits) == 0 and margin > .015
               and misfits[0] < .20 and np.linalg.norm(modeled["wcs_shift"]) < .40
               and all(power < .04 and power < trial["sap"]["power"]
                       for power in telemetry.values() if power is not None))
    if mode == "eclipse":
        quality = bool(quality and np.nanmax(y) > abs(np.nanmin(y))
                       and y[tuple(np.rint(options[0])[::-1].astype(int))] > 0)
    im = panel.imshow(y, origin="lower", cmap="magma")
    visible = np.logical_and(options >= -.5, options < np.array(mask.shape[::-1])-.5).all(axis=1)
    brightest = sorted((i for i in range(1,len(neighbours)) if visible[i]),
                       key=lambda i: float(neighbours[i]["phot_g_mean_mag"] or 99))[:8]
    shown = sorted(set(brightest) | ({next_best} if next_best and visible[next_best] else set()))
    panel.scatter(*options[shown].T, s=35, color="white", marker="+")
    panel.scatter(*options[0], s=85, edgecolors="#52edbd", facecolors="none")
    panel.scatter(*fitted, s=42, color="orange", marker="x")
    panel.set(title=f"TESS Sector {trial['SECTOR']}", xlabel="Image column", ylabel="Image row")
    panel.figure.colorbar(im, ax=panel, label="Change in light (electrons per second)")
    return {**modeled, "pass": bool(quality), "target_distance_pixels": float(distances[0]),
            "target_gaia_id": neighbours[0]["source_id"], "alternative_misfit_margin": float(margin),
            "best_fixed_source": neighbours[int(np.argmin(misfits))]["source_id"],
            "next_best_gaia_id": neighbours[next_best]["source_id"] if next_best else None,
            "next_best_gaia_magnitude": neighbours[next_best]["phot_g_mean_mag"] if next_best else None,
            "next_best_distance_pixels": float(distances[next_best]) if next_best else None,
            "gaia_sources_in_order": [r["source_id"] for r in neighbours], "events": events,
            "pointing_power": telemetry, "file_checks": integrity}


def fit_or_error(path, row, mode, fit_box):
    try:
        trial = (refine_smooth(path, row["smooth"]["frequency"]) if mode == "smooth"
                 else refine_eclipse(path, row["period_days"], fit_box))
        return trial
    except (ValueError, IndexError, KeyError, OSError) as err:
        return {"usable": False, "reason": str(err)}


def vet(lead, row, fit_box):
    tic = lead["TICID"]
    folder = ROOT/"catalogues"/str(tic)
    ref = SkyCoord(lead["ra"], lead["dec"], unit="deg")
    case = {key: lead[key] for key in ("TICID", "ra", "dec", "gaia", "SECTOR")}
    case_dir = ARCHIVE/str(tic)
    case_dir.mkdir(parents=True, exist_ok=True)
    try:
        query = fetch(folder, "sectors.json", SEC_QUERY, {"ra": lead["ra"], "dec": lead["dec"]})
        sectors = json.loads(Path(query["file"]).read_text())["results"]
        case["sector_query"] = query
    except (OSError, KeyError, ValueError) as err:
        return {**case, "status": "sector lookup failed", "reason": str(err)}
    candidates = [s for s in sectors if int(s["sector"]) != row["SECTOR"]]
    candidates.sort(key=lambda s: (s["camera"] == str(row["CAMERA"]) and s["ccd"] == str(row["CCD"]),
                                   int(s["sector"]) < 56, -int(s["sector"])))
    approved = []
    for mode in ("smooth", "eclipse"):
        if not lead[mode]:
            continue
        trial = fit_or_error(Path(row["file"]), row, mode, fit_box)
        case[mode] = {"trials": [trial], "pixel_checks": [], "status": "original signal fails refinement"}
        entry = case[mode]
        if not trial["usable"]:
            continue
        repeats = [trial]
        entry["status"] = "not replicated in the checked sectors"
        for sector in (int(s["sector"]) for s in candidates[:8]):
            path = CACHE/f"tic{tic}_s{sector:04d}_lc.fits"
            url = file_url(tic, sector)
            try:
                product = archive_file(url, path, 6_000_000)
                check = fit_or_error(path, row, mode, fit_box)
                entry["trials"].append({**product, **check, "requested_sector": sector})
                if check["usable"]:
                    repeats.append({**product, **check})
                if len(repeats) == 3:
                    break
            except (ValueError, HTTPError, OSError) as error:
                entry["trials"].append({"sector": sector, "url": url, "error": str(error)})
        if len(repeats) < 2:
            continue
        entry["status"] = "pixel source check failed"
        fig, axes = plt.subplots(1, len(repeats), figsize=(4.2*len(repeats), 3.8), layout="constrained")
        for panel, trial in zip(axes, repeats):
            sector = trial["SECTOR"]
            pas = case_dir/f"cutout_s{sector}.zip"
            query_params = {"ra": ref.ra.deg, "dec": ref.dec.deg, "x": 7, "y": 7, "sector": sector}
            url = CUT_URL+"?"+urlencode(query_params)
            try:
                product = archive_file(url, pas, 16_000_000)
                result = {**product, **fit_cutout(pas, folder, ref, trial, mode, panel), "sector": sector}
                entry["pixel_checks"].append(result)
            except (ValueError, KeyError, OSError, IndexError, FloatingPointError,
                    BadZipFile, np.linalg.LinAlgError) as error:
                entry["pixel_checks"].append({"sector": sector, "url": url, "error": str(error)})
        fig.suptitle(f"TIC {tic} · {mode} signal location")
        fig.supxlabel("Green circle · target    White crosses · selected Gaia neighbours    Orange cross · fitted signal")
        image = folder/f"{mode}_pixels.png"
        fig.savefig(image, dpi=140)
        plt.close(fig)
        entry["pixel_plot"] = str(image)
        good = [r for r in entry["pixel_checks"] if r.get("pass")]
        conflicts = [r for r in entry["pixel_checks"] if "best_fixed_source" in r and
                     r["best_fixed_source"] != lead["gaia"]["source_id"]
                     and r["target_distance_pixels"] > .22]
        if len(good) >= 2 and not conflicts:
            entry["status"] = "passes replication and pixel checks"
            approved.append(mode)
        elif conflicts:
            entry["status"] = "off-target or ambiguous pixel source"
    return {**case, "status": "dossier review" if approved else "did not meet evidence rules",
            "passed_modes": approved}


def vet_worker(pair):
    lead, row = pair
    try:
        return vet(lead, row, box_fitter())
    except (ValueError, OSError, IndexError, KeyError, FloatingPointError, ZeroDivisionError) as error:
        return {"TICID": lead["TICID"], "SECTOR": lead["SECTOR"],
                "status": "followup error", "reason": str(error)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tic", type=int, nargs="+")
    args = parser.parse_args()
    led = ROOT/"followup.jsonl"
    prior = {x["TICID"]: x for x in map(json.loads, led.read_text().splitlines())} if led.exists() else {}
    sample = {x["TICID"]: x for x in map(json.loads, (ROOT/"sample.jsonl").read_text().splitlines())}
    cats = list(map(json.loads, (ROOT/"catalogue_review.jsonl").read_text().splitlines()))
    todo = [r for r in cats if r["status"] == "needs replication" and
            (r["TICID"] in args.tic if args.tic else r["TICID"] not in prior)]
    if not todo:
        return
    CACHE.mkdir(parents=True, exist_ok=True)
    box_fitter()
    with ProcessPoolExecutor(max_workers=3) as pool:
        for review in pool.map(vet_worker, [(lead, sample[lead["TICID"]]) for lead in todo]):
            prior[review["TICID"]] = review
            temp = led.with_suffix(".part")
            temp.write_text("".join(json.dumps(item, allow_nan=False)+"\n" for item in prior.values()))
            temp.replace(led)
            print(review["TICID"], review["status"],
                  *[review[k]["status"] for k in ("smooth", "eclipse") if k in review], flush=True)



if __name__ == "__main__":
    main()
