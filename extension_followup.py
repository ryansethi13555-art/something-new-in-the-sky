"""Check the repeating signal in an exploratory extension light curve."""
import csv
import json
from pathlib import Path
from urllib.parse import urlencode

from astropy.coordinates import SkyCoord
from astropy.timeseries import LombScargle
import numpy as np

from search import clean, read_curve
from verify_candidate import check_cutout, plt, sha256


FREQUENCY = 10.07118
TARGET = 177134594
NEIGHBOUR = 177134581
NEIGHBOUR_GAIA = "1922458289752505216"
ARCHIVE = Path("observations/extension")
FIELD = Path(f"results/catalogues/{TARGET}")


def check_light_curves(tic):
    rows = []
    for path in sorted(ARCHIVE.glob(f"*{tic}*lc.fits")):
        digest = sha256(path)
        for column in ("PDCSAP_FLUX", "SAP_FLUX"):
            time, flux, quality, metadata = read_curve(path, column)
            t, relative_flux = clean(time, flux, quality)
            model = LombScargle(t - t[0], relative_flux)
            grid, power = model.autopower(minimum_frequency=5, maximum_frequency=45,
                                          samples_per_peak=12)
            near = np.flatnonzero(abs(grid - FREQUENCY) < .055)
            match = near[np.argmax(power[near])]
            amplitude = np.linalg.norm(model.model_parameters(grid[match])[1:])
            rows.append({"file": str(path), "sha256": digest, **metadata, "column": column,
                         "cadences": len(t), "peak_frequency": float(grid[np.argmax(power)]),
                         "peak_power": float(power.max()), "match_frequency": float(grid[match]),
                         "match_power": float(power[match]),
                         "full_amplitude_mag": float(2.5*np.log10((1+amplitude)/(1-amplitude)))})
    return rows


def main():
    with (FIELD / "gaia_dr4.txt").open() as handle:
        nearby = [row for row in csv.DictReader(handle) if float(row["arcsec"]) < 55 or row["source_id"] == NEIGHBOUR_GAIA]
    coords = SkyCoord([float(row["ra"]) for row in nearby],
                      [float(row["dec"]) for row in nearby], unit="deg")
    url = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?" + urlencode(
        {"ra": 356.558842759181, "dec": 42.9312707815668, "x": 7, "y": 7}) + "&sector="
    fig, panels = plt.subplots(1, 2, figsize=(9, 4.5), layout="constrained")
    cutouts = [check_cutout(ARCHIVE / f"tic{TARGET}_s{sector:04d}_tesscut.zip", panel,
                           coords, FREQUENCY, url)
               for sector, panel in zip((57, 84), panels)]
    for panel, cutout in zip(panels, cutouts):
        position = cutout["fixed_corrected_positions"][-1]
        panel.scatter(*position, facecolors="none", edgecolors="#b6a6ff", s=90)
        cutout["target_offset_pixels"] = float(np.linalg.norm(
            np.subtract(cutout["signal_fit"], cutout["fixed_corrected_positions"][0])))
        cutout["known_neighbour_offset_pixels"] = float(np.linalg.norm(
            np.subtract(cutout["signal_fit"], position)))
    fig.suptitle(f"TIC {TARGET} · Exploratory periodic signal")
    fig.supxlabel("Green circle · target    Purple circle · known variable    Orange cross · fitted signal")
    fig.savefig("results/extension_177134594_pixels.png", dpi=160)
    results = {"light_curves": check_light_curves(TARGET),
               "neighbour_light_curves": check_light_curves(NEIGHBOUR), "cutouts": cutouts,
               "gaia_sources": nearby}
    Path("results/extension_177134594.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
