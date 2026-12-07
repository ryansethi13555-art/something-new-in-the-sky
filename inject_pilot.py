"""Check recovery of inserted eclipses against three actual pilot backgrounds."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from review_pilot import assess
from search import read_curve, search


# These were the first three lists of measurements without a flag in
# the initial pilot review. Their intrinsic variability is unknown.
BACKGROUND_IDS = (470080593, 201896043, 177696113)
# Period (days), depth (fraction), and full triangular dip width (days).
MODELS = ((1.357, .020, .095), (3.137, .004, .130))


def inject(bundle):
    tic, model = bundle
    period, depth, duration = model
    path, = Path("observations/pilot").glob(f"*{tic:016d}*.fits")
    t, flux, quality, _ = read_curve(path, "PDCSAP_FLUX")
    epoch = np.nanmin(t) + .51
    displacement = (t - epoch + period / 2) % period - period / 2
    shape = np.clip(1 - 2 * np.abs(displacement) / duration, 0, 1)
    result = search(t, flux * (1 - depth * shape), quality)
    result["file"] = str(path)
    selected = assess(result)
    return {"background_tic": tic, "injected_period": period,
            "injected_depth_percent": 100 * depth, "injected_width_days": duration,
            "recovered_within_one_percent": bool(
                result["period_days"] is not None
                and abs(result["period_days"] / period - 1) <= .01
            ), **selected}


if __name__ == "__main__":
    configs = [(tic, model) for tic in BACKGROUND_IDS for model in MODELS]
    with ProcessPoolExecutor(max_workers=2) as pool:
        for record in pool.map(inject, configs):
            print(json.dumps(record), flush=True)
