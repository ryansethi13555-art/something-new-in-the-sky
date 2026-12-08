"""Rank repeated brightness dips in one sector. Scores are for triage."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


PHASE_BINS = 160
WIDTHS = (2, 3, 5, 8, 13, 20, 32)
MIN_PERIOD = 0.25
MAX_PERIOD = 9.0


def read_curve(path, column):
    if path.suffix.lower() == ".csv":
        rows = np.genfromtxt(path, delimiter=",", names=True, ndmin=1)
        return rows["time"], rows["flux"], rows["quality"], {}
    try:
        from astropy.io import fits
    except ImportError:
        from tess_fits import read_lightcurve

        return read_lightcurve(path, column)

    with fits.open(path, memmap=False) as hdus:
        header = hdus[0].header
        meta = {key: header[key] for key in ("TICID", "SECTOR", "CAMERA", "CCD")
                if key in header}
        rows = hdus[1].data
        return (np.array(rows["TIME"]), np.array(rows[column]),
                np.array(rows["QUALITY"]), meta)


def clean(time, flux, quality):
    keep = np.isfinite(time) & np.isfinite(flux) & (quality == 0)
    time = np.asarray(time[keep], dtype=float)
    flux = np.asarray(flux[keep], dtype=float)
    time, first = np.unique(time, return_index=True)
    flux = flux[first]
    if len(time) < 100:
        raise ValueError("fewer than 100 good observations")
    baseline = float(np.median(flux))
    if baseline <= 0:
        raise ValueError("normalization requires a positive median brightness")
    return time, flux / baseline - 1.0


def best_box(time, flux):
    span = np.ptp(time)
    max_period = min(MAX_PERIOD, span / 2.5)
    if max_period <= MIN_PERIOD:
        raise ValueError("observation span is too short")
    df = 1 / (2 * PHASE_BINS * span)
    frequencies = np.arange(1 / max_period, 1 / MIN_PERIOD, df)
    frequencies = np.append(frequencies, 1 / MIN_PERIOD)

    widths = np.array(WIDTHS)[:, None]
    starts = np.arange(PHASE_BINS)
    stops = starts + widths
    total = flux.sum()
    n = len(flux)
    best = (0.0, None, None, None)
    for frequency in frequencies:
        bins = ((time * frequency % 1) * PHASE_BINS).astype(int)
        count = np.bincount(bins, minlength=PHASE_BINS)
        sums = np.bincount(bins, weights=flux, minlength=PHASE_BINS)
        count = np.r_[0, np.tile(count, 2).cumsum()]
        sums = np.r_[0, np.tile(sums, 2).cumsum()]
        inside = count[stops] - count[starts]
        outside = n - inside
        safe = (inside >= 9) & (outside >= 20)
        delta = total * inside / n - (sums[stops] - sums[starts])
        score = np.zeros_like(delta)
        np.divide(delta, np.sqrt(inside * outside / n), out=score, where=safe)
        index = np.unravel_index(np.argmax(score), score.shape)
        if score[index] > best[0]:
            width, start = WIDTHS[index[0]], index[1]
            best = (float(score[index]), 1 / frequency,
                    (start + width / 2) / PHASE_BINS, width / PHASE_BINS)
    return best


def search(time, flux, quality, fit_box=best_box):
    time, flux = clean(time, flux, quality)
    origin = time[0]
    time = time - origin
    score, period, phase, width = fit_box(time, flux)
    result = {"good_observations": len(time), "span_days": float(time[-1]),
              "box_score": score, "period_days": period, "events": []}
    if period is None:
        return result

    epoch = phase * period
    duration = width * period
    cycle = np.rint((time - epoch) / period).astype(int)
    distance = np.abs(time - (epoch + cycle * period))
    in_eclipse = distance < duration / 2
    sideband = (distance >= duration) & (distance < 2 * duration)
    result.update(epoch=float(origin + epoch), duration_days=float(duration))
    for index in np.unique(cycle[in_eclipse]):
        event = cycle == index
        inner = flux[event & in_eclipse]
        outer = flux[event & sideband]
        if len(inner) < 3 or len(outer) < 5:
            continue
        result["events"].append({
            "time": float(origin + epoch + index * period),
            "samples": len(inner),
            "sideband_samples": len(outer),
            "median_depth_fraction": float(np.median(outer) - np.median(inner)),
            "sideband_mad": float(np.median(np.abs(outer - np.median(outer)))),
        })
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+", type=Path)
    parser.add_argument("--column", choices=("PDCSAP_FLUX", "SAP_FLUX"),
                        default="PDCSAP_FLUX")
    args = parser.parse_args()
    failures = 0
    for path in args.files:
        record = {"file": str(path), "column": args.column if path.suffix.lower() != ".csv" else "flux"}
        try:
            with path.open("rb") as source:
                record["sha256"] = hashlib.file_digest(source, "sha256").hexdigest()
            time, flux, quality, meta = read_curve(path, args.column)
            record.update(meta)
            record.update(search(time, flux, quality))
        except (OSError, ValueError, KeyError, ImportError) as error:
            record["error"] = str(error)
            failures += 1
        print(json.dumps(record, allow_nan=False))
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
