"""Run the recorded software check on simulated measurements."""
import json

import numpy as np

from search import search


def main():
    rng = np.random.default_rng(124)
    time = np.arange(0, 26, 1 / 144)
    time = time[(time < 12.4) | (time > 14.1)]
    cases = [(0.743, 0.025, 0.003), (2.731, 0.024, 0.008), (7.582, 0.027, 0.004)]
    results = []
    for expected, depth, noise in cases:
        phase = (time - 0.4 + expected / 2) % expected - expected / 2
        flux = 1 + rng.normal(0, noise, len(time))
        flux -= depth * np.maximum(0, 1 - np.abs(phase) / (0.036 * expected))
        quality = np.zeros(len(time), int)
        flags = rng.choice(len(time), 20, replace=False)
        quality[flags] = 1
        flux[flags] = 0.5
        flux[0] = np.nan
        found = search(time, flux, quality)
        assert abs(found["period_days"] / expected - 1) < .01
        assert len(found["events"]) >= 3
        assert found["good_observations"] == len(time) - 21 + int(0 in flags)
        results.append({"inserted_period_days": expected, **found})
    noise = search(time, 1 + rng.normal(0, .004, len(time)), np.zeros(len(time), int))
    print(json.dumps({"data": "simulated", "eclipse_cases": results, "noise_only": noise}, indent=2))


if __name__ == "__main__":
    main()
