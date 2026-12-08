"""Check that the smooth screen can find faint cycles in real TESS noise."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from phase2_search import FIELDS, ROOT, smooth_screen


FREQUENCY = 19.317


def exercise(row):
    path = Path(row["file"])
    with fits.open(path, memmap=False) as h:
        data = h[1].data
        time, pd, sap, flags = [data[key] for key in
                                ("TIME", "PDCSAP_FLUX", "SAP_FLUX", "QUALITY")]
    # Keep the same flagged timings and relative aperture contribution as the archive.
    crowding = row.get("CROWDSAP") or 1.
    result = []
    for amplitude in (.001, .002, .004):
        bracket = 10**(.4*amplitude)
        semi = (bracket-1)/(bracket+1)
        wave = np.cos(2*np.pi*FREQUENCY*(time-time[np.isfinite(time)][0])+.8)
        p = pd + np.nanmedian(pd)*semi*wave
        a = sap + np.nanmedian(sap)*semi*crowding*wave
        trial = smooth_screen(time,p,a,flags,row["TIMEDEL"])
        result.append({"injected_full_amplitude_mag":amplitude,"detected_frequency":trial["frequency"],
                       "passed": trial["status"]=="review" and abs(trial["frequency"]-FREQUENCY)<.025,
                       "screen":trial})
    return {"tic":row["TICID"],"sector":row["SECTOR"],"url":row["url"],
            "sha256":row["sha256"],"tess_mag":row["TESSMAG"],"trials":result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--available", action="store_true")
    args = parser.parse_args()
    sample = list(map(json.loads,(ROOT/"sample.jsonl").read_text().splitlines()))
    results = []
    for sector in FIELDS:
        pool = [r for r in sample if not r.get("error") and r["SECTOR"]==sector
                and r["smooth"]["status"]!="review" and r["eclipse"]["status"]!="review"
                and 9 <= r["TESSMAG"] <= 13 and Path(r["file"]).is_file()]
        if len(pool)<12 and args.available:
            continue
        if len(pool)<12:
            raise ValueError(f"insufficient public sample records in field {sector}")
        selected = np.random.default_rng(867530900+sector).choice(len(pool),size=12,replace=False)
        results.extend(exercise(pool[i]) for i in selected)
    (ROOT/"smooth_injections.json").write_text(json.dumps({"frequency":FREQUENCY,"targets":results},
                                                          indent=2)+"\n")


if __name__ == "__main__":
    main()
