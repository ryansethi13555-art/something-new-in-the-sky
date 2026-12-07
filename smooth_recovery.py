"""Recover three published periods in independent Sector 84 light curves."""
import json
from pathlib import Path

from astropy.timeseries import LombScargle
import numpy as np

from pilot import file_url
from search import clean, read_curve
from verify_candidate import sha256


CONTROLS = (176973532, 177244606, 440004999)
TABLE = Path("results/smooth_known_gao.tsv")


def main():
    reference = {}
    for line in TABLE.read_text().splitlines():
        fields = line.split()
        if len(fields) == 5 and fields[0].isdigit() and fields[-1] == "DSCT":
            reference[int(fields[0])] = float(fields[3])
    records = []
    for tic in CONTROLS:
        path = Path(f"observations/cadence_controls/tic{tic}_s0084_lc.fits")
        time, flux, flags, metadata = read_curve(path, "PDCSAP_FLUX")
        t, y = clean(time, flux, flags)
        periodogram = LombScargle(t-t[0], y)
        frequency, power = periodogram.autopower(minimum_frequency=5, maximum_frequency=60,
                                                samples_per_peak=12)
        peak = int(np.argmax(power))
        period = float(1/frequency[peak])
        records.append({**metadata, "file": str(path), "url": file_url(tic),
                        "sha256": sha256(path), "published_period_days": reference[tic],
                        "recovered_period_days": period, "peak_power": float(power[peak]),
                        "fractional_period_error": abs(period/reference[tic]-1)})
    Path("results/smooth_recovery.json").write_text(json.dumps(records, indent=2)+"\n")


if __name__ == "__main__":
    main()
