"""Fit the spatial profile of the 19.254 cycles per day signal."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PRF import TESS_PRF
import numpy as np
from scipy.optimize import minimize


def channel_maps(data, frequency, min_per_day=60):
    track = np.column_stack([data[key] for key in ("POS_CORR1", "POS_CORR2")])
    keep = (data["QUALITY"] == 0) & np.isfinite(data["TIME"]) & np.isfinite(track).all(axis=1)
    t = data["TIME"][keep].astype(float)
    pixels = data["FLUX"][keep].astype(float)
    track = track[keep].astype(float)
    t -= t[0]
    bins = np.floor(t).astype(int)
    ang = 2 * np.pi * frequency * t
    periodic = np.column_stack((np.cos(ang), np.sin(ang)))
    residuals = np.full_like(pixels, np.nan)
    pix_median = np.nanmedian(pixels, axis=0)
    good_pixels = np.isfinite(pixels).all(axis=0)
    y = pixels[:, good_pixels]
    regimes = []
    for day in np.unique(bins):
        group = bins == day
        if group.sum() < min_per_day:
            continue
        tt = t[group] - np.mean(t[group])
        xy = track[group] - np.mean(track[group], axis=0)
        nuisance = np.column_stack((np.ones(len(tt)), tt, tt**2, xy))
        y_day = y[group]
        basis = periodic[group]
        coefficients, *_ = np.linalg.lstsq(np.column_stack((nuisance, basis)), y_day, rcond=None)
        residuals[group[:, None, None] & np.broadcast_to(good_pixels, residuals.shape)] = (
            y_day - nuisance @ coefficients[:-2]
        ).ravel()
        regimes.extend(np.flatnonzero(group))
    selected = np.array(regimes)
    coeff, *_ = np.linalg.lstsq(periodic[selected], residuals[selected][:, good_pixels], rcond=None)
    return pix_median, good_pixels, coeff


def locate_profiles(prf, xy, good, static_image, coeff):
    near = (np.indices(good.shape)[0] - xy[1,0])**2 + (np.indices(good.shape)[1] - xy[0,0])**2 < 4.5**2
    mask = good & near
    ys = static_image[mask]
    cs = coeff[:, near[good]]

    def model(location):
        vector = prf.locate(*location, stampsize=good.shape)[mask]
        return vector / np.linalg.norm(vector)

    def residual(location, values):
        vector = model(location)
        return np.linalg.norm(values - (values @ vector)[..., None] * vector)**2

    initial = xy[:, 0]
    scene = minimize(lambda q: residual(q, ys), initial, method="Nelder-Mead",
                     options={"xatol": .0003, "fatol": .00001}).x
    move = scene - initial
    power_site = minimize(lambda q: residual(q, cs), scene, method="Nelder-Mead",
                          options={"xatol": .0003, "fatol": .00001}).x
    fixed = xy + move[:, None]
    errors = [float(residual(loc, cs)) for loc in fixed.T]
    norm = np.linalg.norm(cs)**2
    return {"image_fit": scene.tolist(), "signal_fit": power_site.tolist(),
            "wcs_shift": move.tolist(), "fixed_corrected_positions": fixed.T.tolist(),
            "residual_fractions_at_positions": [value / norm for value in errors],
            "unconstrained_residual_fraction": residual(power_site, cs) / norm}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=Path("observations/vetting"))
    parser.add_argument("--output", type=Path, default=Path("results/smooth_signal_pixels"))
    args = parser.parse_args()
    candidates = list(csv.DictReader(open("results/catalogues/440006557/gaia_dr4.txt")))
    candidates = [row for row in candidates if float(row["arcsec"]) < 45]
    coords = SkyCoord([float(x["ra"]) for x in candidates], [float(x["dec"]) for x in candidates], unit="deg")
    results = []
    fig, panels = plt.subplots(1, 2, figsize=(9, 4.3), layout="constrained")
    for path, panel in zip(sorted(args.directory.glob("tic440006557*_tp.fits")), panels):
        with fits.open(path) as h:
            sector = h[0].header["SECTOR"]
            stamp = h[2].header
            sky = np.array(WCS(stamp).world_to_pixel(coords))
            prf = TESS_PRF(h[0].header["CAMERA"],h[0].header["CCD"],sector,
                           stamp["CRVAL1P"] + sky[0,0],stamp["CRVAL2P"] + sky[1,0])
            freq = {57:19.254494416,84:19.253659982}[sector]
            static, good, coeff = channel_maps(h[1].data, freq)
            result = locate_profiles(prf, sky, good, static, coeff)
        with path.open("rb") as source:
            digest = hashlib.file_digest(source, "sha256").hexdigest()
        result.update(sector=sector, freq=freq, file=str(path), sha256=digest)
        print(json.dumps(result), flush=True)
        results.append(result)

        template = np.full(good.shape, np.nan)
        template[good] = np.hypot(*coeff)
        im = panel.imshow(template, origin="lower", cmap="magma")
        panel.set(title=f"TESS Sector {sector}", xlabel="Image column", ylabel="Image row")
        for i, pos in enumerate(result["fixed_corrected_positions"]):
            panel.scatter(*pos, s=55, marker=("o" if i == 0 else "+"), color=("#3ceabd" if i == 0 else "#edf0f5"),
                          facecolors="none" if i == 0 else None)
        panel.scatter(*result["signal_fit"], s=25, marker="x", color="#fdae61")
        fig.colorbar(im, ax=panel, shrink=.75, label="Signal amplitude (electrons per second)")
    fig.suptitle("The 75 minute brightness signal")
    fig.savefig(args.output.with_suffix(".png"), dpi=160)
    args.output.with_suffix(".json").write_text(
        json.dumps({"positions_in_order": candidates, "sectors": results}, indent=2)+"\n"
    )


if __name__ == "__main__":
    main()
