"""Apply the recorded pilot screen and make review plots."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median

import numpy as np

from search import clean, read_curve


def assess(row):
    if "error" in row:
        return {"status": "unsearched", "detail": row["error"]}
    period = row["period_days"]
    events = row["events"]
    if not events:
        return {"status": "screened out", "detail": "no dips with adequate coverage"}
    good = [
        event for event in events
        if event["median_depth_fraction"] >= .003
        and event["median_depth_fraction"] >= 3 * 1.4826 * event["sideband_mad"]
    ]
    time, flux, quality, _ = read_curve(Path(row["file"]), "PDCSAP_FLUX")
    time, _ = clean(time, flux, quality)
    midpoint = sum(time[[0, -1]]) / 2
    both_halves = bool(good and good[0]["time"] < midpoint <= good[-1]["time"])
    passed = len(good) >= 3 and 2 * len(good) >= len(events) and both_halves
    return {
        "status": "review" if passed else "screened out",
        "period_days": period,
        "events_measured": len(events),
        "events_passing": len(good),
        "both_halves": both_halves,
        "typical_depth_percent": 100 * median(event["median_depth_fraction"] for event in events),
    }


def plot(row, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    path = Path(path)
    fig, axes = plt.subplots(2, 3, figsize=(13.2, 6.0), layout="constrained")
    fig.suptitle(f"TIC {row['TICID']} · TESS Sector {row['SECTOR']}")
    for plots, column, caption in zip(
        axes, ("PDCSAP_FLUX", "SAP_FLUX"), ("Corrected brightness", "Aperture brightness")
    ):
        t, y, flags, _ = read_curve(Path(row["file"]), column)
        t, y = clean(t, y, flags)
        plots[0].scatter(t, 100 * y, s=2, color="#264d75", alpha=.4, linewidths=0)
        for event in row["events"]:
            plots[0].axvline(event["time"], color="#a34a22", linewidth=.7, alpha=.35)
        plots[0].set(xlabel="TESS Julian date (days)", ylabel=f"{caption} change (%)")
        for axis, multiple in zip(plots[1:], (1, 2)):
            p = row["period_days"] * multiple
            phase = ((t - row["epoch"]) / p + .25) % 1 - .25
            axis.scatter(phase, 100 * y, s=2, color="#264d75", alpha=.35, linewidths=0)
            axis.set(xlabel=f"Phase at {p:.5f} days", xlim=(-.25, .75))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=("pilot", "extension", "cadence_controls", "controls"))
    parser.add_argument("--plots", action="store_true")
    args = parser.parse_args()
    rows = [json.loads(line) for line in Path(f"results/{args.group}.jsonl").read_text().splitlines()]
    assessments = []
    for row in rows:
        assessment = {"TICID": row["TICID"], **assess(row)}
        assessments.append(assessment)
        if args.plots and row.get("period_days") and (
            args.group in ("controls", "cadence_controls") or assessment["status"] == "review"
        ):
            plot(row, f"results/{args.group}_{row['TICID']}.png")
    with Path(f"results/{args.group}_screen.csv").open("w", newline="") as outf:
        columns = ("TICID", "status", "detail", "period_days", "events_measured",
                   "events_passing", "both_halves", "typical_depth_percent")
        writer = csv.DictWriter(outf, fieldnames=columns)
        writer.writeheader()
        writer.writerows(assessments)
    for assessment in assessments:
        if assessment["status"] != "screened out":
            print(json.dumps(assessment))


if __name__ == "__main__":
    main()
