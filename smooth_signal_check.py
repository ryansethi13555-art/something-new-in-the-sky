"""Check whether the smooth signal repeats in other sectors and raw photometry."""
import hashlib
import json
from pathlib import Path

from astropy.timeseries import LombScargle
import numpy as np

from search import clean, read_curve


SOURCE = 440006557
FREQUENCY = 19.25505


def main():
    paths = list(Path("observations/vetting").glob(f"tic{SOURCE}*_lc.fits"))
    paths += list(Path("observations/pilot").glob(f"*{SOURCE:016d}*.fits"))
    records = []
    for path in sorted(paths):
        for column in ("PDCSAP_FLUX", "SAP_FLUX"):
            time, flux, quality, metadata = read_curve(path, column)
            t, y = clean(time, flux, quality)
            t = t - t.min()
            model = LombScargle(t, y * 100)
            freq, power = model.autopower(minimum_frequency=5, maximum_frequency=60,
                                          samples_per_peak=12)
            near = abs(freq - FREQUENCY) <= .055
            i = np.flatnonzero(near)[np.argmax(power[near])]
            a, b = model.model_parameters(freq[i])[1:]
            record = {"file": str(path), **metadata, "column": column,
                      "best_frequency_per_day": float(freq[np.argmax(power)]),
                      "best_power": float(power.max()),
                      "matched_frequency_per_day": float(freq[i]),
                      "matched_amplitude_percent": float(np.hypot(a, b)),
                      "matched_power": float(power[i]),
                      "background_power_median": float(np.median(power)),
                      "cadences": len(t)}
            with path.open("rb") as stream:
                record["sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
            records.append(record)
            print(json.dumps(record))
    Path("results/smooth_signal_440006557.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
