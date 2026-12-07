"""Locate the repeated loss of light in the pilot target's TESS pixel data."""
import hashlib
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


TARGET = 26993764
NEIGHBOR = 26993740
COORDS = SkyCoord(
    [356.23617837641, 356.247519, 356.231993],
    [50.1110382231387, 50.097079, 50.105057],
    unit="deg",
)


def difference_images(data, events, width):
    good = np.isfinite(data["TIME"]) & (data["QUALITY"] == 0)
    time, flux = data["TIME"][good], data["FLUX"][good]
    good_images = np.isfinite(flux).any(axis=(1, 2))
    time, flux = time[good_images], flux[good_images]
    differences, sizes = [], []
    for event in events:
        delta = (time - event["time"]) / width
        inside = np.abs(delta) < .40
        before = (-2.5 < delta) & (delta < -1)
        after = (1 < delta) & (delta < 2.5)
        counts = [int(mask.sum()) for mask in (inside, before, after)]
        if counts[0] < 8 or min(counts[1:]) < 12:
            continue
        images = [np.nanmedian(flux[mask], axis=0) for mask in (inside, before, after)]
        times = [np.median(time[mask]) for mask in (inside, before, after)]
        weight = (times[0] - times[1]) / (times[2] - times[1])
        baseline = (1 - weight) * images[1] + weight * images[2]
        differences.append(baseline - images[0])
        sizes.append({"time": event["time"], "cadences_in_before_after": counts})
    if not differences:
        raise ValueError("no eclipses had usable and balanced coverage")
    return np.nanmedian(flux, axis=0), np.array(differences), sizes


def maximum(data):
    y, x = np.unravel_index(np.nanargmax(data), data.shape)
    return int(x), int(y)


def main():
    results = map(json.loads, Path("results/pilot.jsonl").read_text().splitlines())
    detected = next(row for row in results if row["TICID"] == TARGET)
    path = Path(f"observations/vetting/tic{TARGET}_s0084_tp.fits")
    with fits.open(path, checksum=True) as hdus:
        hdus.verify("exception")
        assert hdus[0].header["TICID"] == TARGET
        assert hdus[0].header["SECTOR"] == 84
        wcs = WCS(hdus[2].header)
        aperture = (hdus[2].data & 2) != 0
        typical, differences, events = difference_images(
            hdus[1].data, detected["events"], detected["duration_days"]
        )
    difference = np.nanmedian(differences, axis=0)
    x, y = wcs.world_to_pixel(COORDS)
    index_x, index_y = np.rint(x).astype(int), np.rint(y).astype(int)
    for event, frame in zip(events, differences):
        event["brightest_loss_pixel"] = maximum(frame)
        event["loss_at_star_pixels"] = frame[index_y, index_x].tolist()
    peak = maximum(difference)
    distances = np.hypot(x - peak[0], y - peak[1])
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()

    result = {
        "tp_file": str(path),
        "tp_sha256": digest,
        "stars_in_table_order": [TARGET, NEIGHBOR, 26993756],
        "star_pixel_coordinates": list(zip(x.tolist(), y.tolist())),
        "peak_loss_pixel": peak,
        "star_distance_to_peak_in_pixels": distances.tolist(),
        "median_eclipse_loss_at_star_pixels": difference[index_y, index_x].tolist(),
        "events": events,
    }
    Path("results/pixel_vetting_26993764.json").write_text(json.dumps(result, indent=2) + "\n")

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.35), layout="constrained")
    left = axes[0].imshow(np.log10(np.maximum(typical, 1)), origin="lower", cmap="cividis")
    fig.colorbar(left, ax=axes[0], shrink=.72, label="Log brightness")
    bound = np.nanmax(np.abs(difference))
    right = axes[1].imshow(difference, origin="lower", cmap="RdBu_r", vmin=-bound, vmax=bound)
    fig.colorbar(right, ax=axes[1], shrink=.72, label="Lost light (electrons per second)")
    axes[0].set_title("Typical telescope image")
    axes[1].set_title(f"Where light was lost across {len(events)} dips")
    for angle in axes:
        angle.contour(aperture.astype(float), levels=[.5], colors=["#88909d"],
                      linewidths=.8, linestyles="dashed")
        for i, (mark, color) in enumerate(zip(("o", "s", "D"), ("#49d1ca", "#ed882d", "#ab76e1"))):
            angle.scatter(x[i], y[i], marker=mark, s=93, facecolors="none",
                          edgecolors=color, linewidths=1.7)
        angle.set(xlabel="Image column", ylabel="Image row")
    fig.suptitle("TIC 26993764 (circle) and two neighbours (square and diamond)")
    fig.savefig("results/pixel_vetting_26993764.png", dpi=165)
    plt.close(fig)
    print(json.dumps({k: v for k, v in result.items() if k != "events"}))


if __name__ == "__main__":
    main()
