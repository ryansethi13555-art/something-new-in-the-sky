"""Check fresh MAST bytes and verify the signal in separate TESScut products."""
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.timeseries import LombScargle
from astropy.wcs import WCS
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PRF import TESS_PRF

from pilot import file_url
from smooth_pixel_check import channel_maps, locate_profiles


OUTPUT = Path("results/recheck")
SOURCE = 440006557
FREQUENCY = 19.254113
TESSCUT_URL = ("https://mast.stsci.edu/tesscut/api/v0.1/astrocut"
               "?ra=2.75364376&dec=46.20155866&x=7&y=7&sector=")


def sha256(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def checks(hdus):
    return [{"extension": h.name, "checksum": h.verify_checksum(),
             "datasum": h.verify_datasum()} for h in hdus]


def archive_recheck():
    records = []
    for sector in (57, 84):
        name = f"tic{SOURCE}_s{sector:04d}_tp.fits"
        first = Path("observations/vetting") / name
        fresh = Path("observations/recheck") / name
        url = file_url(SOURCE, sector, "tp").split("/hlsps/")[1]
        with fits.open(fresh) as hdus:
            hdus.verify("exception")
            values = checks(hdus)
        records.append({"sector": sector, "original_path": str(first),
                        "original_sha256": sha256(first), "fresh_path": str(fresh),
                        "fresh_sha256": sha256(fresh), "bytes": fresh.stat().st_size,
                        "mast_api_url": "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/" + url,
                        "fits_checks": values})
    return records


def check_cutout(path, panel, coords, frequency=FREQUENCY, url_prefix=TESSCUT_URL):
    with ZipFile(path) as z:
        if z.testzip() is not None:
            raise ValueError(f"archive CRC failed for {path}")
        name, = z.namelist()
        payload = z.read(name)
    with fits.open(io.BytesIO(payload)) as hdus:
        hdus.verify("exception")
        values = checks(hdus)
        if any(h["checksum"] != 1 or h["datasum"] != 1 for h in values):
            raise ValueError(f"required FITS checks failed for {path}")
        d = hdus[1].data
        sector = int(hdus[0].header["SECTOR"])
        rel = np.array(WCS(hdus[2].header).world_to_pixel(coords))
        h = hdus[1].header
        prf = TESS_PRF(hdus[0].header["CAMERA"], hdus[0].header["CCD"], sector,
                       h["1CRV5P"] + rel[0, 0], h["2CRV5P"] + rel[1, 0])
        static, mask, coeff = channel_maps(d, frequency, min_per_day=23 if sector == 17 else 60)
        result = locate_profiles(prf, rel, mask, static, coeff)
        keep = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
        y, x = np.indices(mask.shape)
        inside = (x-rel[0,0])**2 + (y-rel[1,0])**2 < 2.6**2
        outside = (x-rel[0,0])**2 + (y-rel[1,0])**2 > 3.8**2
        stars = np.sum(d["FLUX"][keep][:, inside], axis=1)
        sky = np.median(d["FLUX"][keep][:, outside], axis=1)
        flux = stars - inside.sum() * sky
        valid = np.isfinite(flux)
        t = d["TIME"][keep][valid].astype(float)
        ratio = flux[valid] / np.median(flux[valid])
        model = LombScargle(t - t[0], ratio - 1)
        grid = frequency + np.linspace(-.055, .055, 441)
        f = float(grid[np.argmax(model.power(grid))])
        result.update(sector=sector, cutout=str(path), zip_sha256=sha256(path),
                      fits_member=name, fits_sha256=hashlib.sha256(payload).hexdigest(),
                      fits_checks=values, cutout_url=url_prefix+str(sector),
                      aperture_peak_frequency=f, aperture_peak_power=float(model.power(f)),
                      aperture_rows=int(valid.sum()), camera=int(hdus[0].header["CAMERA"]),
                      ccd=int(hdus[0].header["CCD"]))
    strength = np.full(mask.shape, np.nan)
    strength[mask] = np.hypot(*coeff)
    im = panel.imshow(strength, origin="lower", cmap="magma")
    panel.set(title=f"TESS Sector {sector}", xlabel="Image column", ylabel="Image row")
    for j, pos in enumerate(result["fixed_corrected_positions"]):
        if all(-.5 < v < 6.5 for v in pos):
            panel.scatter(*pos, s=65, marker="o" if j == 0 else "+",
                          edgecolors="#50e9ba" if j == 0 else None,
                          facecolors="none" if j == 0 else "#f4f4f4")
    panel.scatter(*result["signal_fit"], s=20, marker="x", color="#ffa03a")
    plt.colorbar(im, ax=panel, shrink=.8, label="Signal amplitude (electrons per second)")
    return result


def exposure_check():
    fits_summary = json.loads(Path("results/smooth_signal_measurements.json").read_text())
    model = {r["sector"]: r for r in fits_summary["separate_sector_fits"]}
    sources = json.loads(Path("results/candidate_sources.json").read_text())["files"]
    values = []
    for row in sources:
        if row["product"] != "lc":
            continue
        with fits.open(row["file"]) as h:
            cadence = float(h[1].header["TIMEDEL"]) * 86400
        sector = row["sector"]
        attenuation = float(np.sinc(cadence * FREQUENCY / 86400))
        values.append({"sector": sector, "seconds_per_cadence": cadence,
                       "sinusoid_retained_fraction": attenuation,
                       "observed_full_amplitude_mag": model[sector]["range_TESS_mag"]})
    reference = np.mean([v["observed_full_amplitude_mag"]/v["sinusoid_retained_fraction"]
                         for v in values if v["sector"] != 17])
    for value in values:
        value["full_amplitude_predicted_from_later_sectors_mag"] = float(
            reference * value["sinusoid_retained_fraction"]
        )
    return sorted(values, key=lambda v: v["sector"])


def main():
    with open("results/catalogues/440006557/gaia_dr4.txt") as source:
        nearby = [row for row in csv.DictReader(source) if float(row["arcsec"]) < 45]
    coordinates = SkyCoord([float(r["ra"]) for r in nearby],
                           [float(r["dec"]) for r in nearby], unit="deg")
    fig, panels = plt.subplots(1, 3, figsize=(12.5,4.6), layout="constrained")
    cutouts = [check_cutout(Path(f"observations/recheck/tesscut_s{sector}.zip"),
                            panel, coordinates) for sector,panel in zip((17,57,84),panels)]
    fig.suptitle("TIC 440006557 · Signal in verified image cutouts")
    fig.supxlabel("Green circle · target    White crosses · neighbours    Orange cross · fitted signal",
                  fontsize=10)
    fig.savefig(OUTPUT / "tesscut_signal_pixels.png", dpi=160)
    results = {"archive_redownloads": archive_recheck(), "cutouts": cutouts,
               "gaia_sources_in_order": [r["source_id"] for r in nearby],
               "exposure_attenuation": exposure_check()}
    (OUTPUT / "verification.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results["exposure_attenuation"], indent=2))


if __name__ == "__main__":
    main()
