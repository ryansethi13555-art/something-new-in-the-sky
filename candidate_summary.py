"""Measure the repeating signal, and check neighbouring stars and detector telemetry."""
import json
import re
from pathlib import Path

from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.timeseries import LombScargle
import astropy.units as u
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar

from search import clean, read_curve


SOURCE = 440006557
REFERENCE = 19.254


def frequency_at(t, y):
    ls = LombScargle(t, y)
    best = minimize_scalar(lambda f: -ls.power(f), bounds=(19.245, 19.264),
                           method="bounded", options={"xatol": 1e-10})
    return best.x, ls


def fit_curves():
    records = []
    fig, axes = plt.subplots(1, 3, figsize=(11.7, 3.6), layout="constrained")
    curves = list(Path("observations/vetting").glob(f"tic{SOURCE}*_lc.fits"))
    curves += list(Path("observations/pilot").glob(f"*{SOURCE:016d}*.fits"))
    curves.sort(key=lambda path: re.search(r"s(\d{4})", path.name)[1])
    for path, ax in zip(curves, axes):
        time, flux, quality, metadata = read_curve(path, "PDCSAP_FLUX")
        t, y = clean(time, flux, quality)
        centre = np.median(t)
        y = -2.5 * np.log10(1+y)
        f, model = frequency_at(t - centre, y)
        offset, sin, cos = model.model_parameters(f)
        amplitude = float(np.hypot(sin, cos))
        # Minimum magnitude is maximum brightness.
        ref_epoch = centre + (np.arctan2(-sin, -cos) / (2 * np.pi * f))
        phase = ((t - ref_epoch) * f + .5) % 1 - .5
        phase = np.concatenate((phase, phase + 1))
        plotted = np.tile(y, 2)
        bins = np.linspace(-.25, 1.25, 76)
        centres = (bins[:-1] + bins[1:]) / 2
        binned = [1000 * np.mean(plotted[(phase >= l) & (phase < r)])
                  for l, r in zip(bins[:-1], bins[1:])]
        sector = metadata["SECTOR"]
        ax.scatter(phase,1000*plotted,s=2,alpha=.15,c="#395c7e",linewidths=0)
        ax.plot(centres,binned,c="#b85d28",lw=1.5)
        ax.set(xlabel="Fraction of a cycle",title=f"TESS Sector {sector}",xlim=(-.25,1.25),ylim=(5,-5))
        if ax is axes[0]:
            ax.set_ylabel("Magnitude change (millimagnitudes)")
        record = {"sector": sector, "frequency_per_day": float(f), "period_days": float(1/f),
                  "epoch_maximum_btjd": float(ref_epoch), "range_TESS_mag": 2*amplitude}
        parts = np.floor(t-t[0]).astype(int) // 2
        block_values = [frequency_at(t[parts != b] - centre,y[parts != b])[0]
                        for b in np.unique(parts)]
        n = len(block_values)
        record["frequency_block_jackknife"] = float(
            np.sqrt((n - 1) / n * np.sum((block_values - np.mean(block_values))**2))
        )
        if sector == 84:
            c = SkyCoord(2.7536250566463605,46.201529459894694,unit="deg")
            with fits.open(path) as hdu:
                data = hdu[1].data
                k = np.nanargmin(np.abs(data["TIME"] - ref_epoch))
                approx_observed = Time(2457000 + ref_epoch - float(data["TIMECORR"][k]),
                                       format="jd",scale="tdb",
                                       location=EarthLocation.from_geocentric(0,0,0,unit=u.m))
                helio = approx_observed.light_travel_time(c,kind="heliocentric",ephemeris="builtin")
            record["approximate_heliocentric_utc_jd"] = float((approx_observed+helio).utc.jd)
        records.append(record)
    fig.suptitle("TIC 440006557 · Brightness measurements aligned by cycle")
    fig.savefig("results/smooth_signal_folded.png",dpi=160)
    return records


def same_detector_checks():
    summary = []
    for row in map(json.loads,Path("results/pilot.jsonl").read_text().splitlines()):
        if row["CCD"] != 4 or row["TICID"] == SOURCE:
            continue
        t, y, q, _ = read_curve(Path(row["file"]),"SAP_FLUX")
        t, y = clean(t,y,q)
        model = LombScargle(t-t[0],y*100)
        offset, sine, cosine = model.model_parameters(REFERENCE)
        summary.append({"tic":row["TICID"],"relative_power":float(model.power(REFERENCE)),
                        "amplitude_percent":float(np.hypot(sine,cosine))})
    return summary


def telemetry():
    results = []
    for path in sorted(Path("observations/vetting").glob(f"tic{SOURCE}*_tp.fits")):
        with fits.open(path) as hdu:
            d = hdu[1].data
            good = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
            t = d["TIME"][good]
            data = [d[key][good].astype(float) for key in ("POS_CORR1","POS_CORR2")]
            data.append(np.nanmean(d["FLUX_BKG"][good].astype(float),axis=(1,2)))
            for value, name in zip(data,("position_1","position_2","sky_background")):
                valid = np.isfinite(value)
                m = LombScargle(t[valid]-t[valid][0],value[valid])
                f, power = m.autopower(minimum_frequency=17,maximum_frequency=22,samples_per_peak=12)
                i = np.argmin(abs(f-REFERENCE))
                j = np.argmax(power)
                results.append({"sector":hdu[0].header["SECTOR"],"quantity":name,
                                "power_at_signal":float(power[i]),"max_band_power":float(power[j]),
                                "max_band_frequency":float(f[j])})
    return results


if __name__ == "__main__":
    results = {"separate_sector_fits":fit_curves(),"same_detector":same_detector_checks(),
               "position_and_background":telemetry()}
    Path("results/smooth_signal_measurements.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results["separate_sector_fits"],indent=2))
