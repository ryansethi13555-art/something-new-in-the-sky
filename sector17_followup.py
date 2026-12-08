"""Measure the BD+45 19 amplitude with independent flux extractions."""
from io import BytesIO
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

from verify_candidate import FREQUENCY, checks, sha256


NAME = "TIC 440006557"
POSITION = SkyCoord(2.75364376, 46.20155866, unit="deg")
SECTORS = (17, 57, 84)


def fit(t, flux, check_residuals=False):
    """Fit the periodic term and local linear baselines jointly."""
    centered = t - t.min()
    days = centered.astype(int)
    angle = 2*np.pi*FREQUENCY*centered
    signal = np.column_stack((np.cos(angle), np.sin(angle)))
    y = flux/np.median(flux) - 1
    design, values, groups, sampled_times = [], [], [], []
    for day in np.unique(days):
        sl = days == day
        if sl.sum() < 12:
            continue
        local = centered[sl] - centered[sl].mean()
        nuisance = np.column_stack((np.ones(sl.sum()), local))
        projection, *_ = np.linalg.lstsq(nuisance, np.column_stack((y[sl], signal[sl])), rcond=None)
        clean = np.column_stack((y[sl], signal[sl])) - nuisance @ projection
        values.append(clean[:, 0])
        design.append(clean[:, 1:])
        groups.append(day)
        sampled_times.append(centered[sl])
    x, y = np.concatenate(design), np.concatenate(values)
    beta, *_ = np.linalg.lstsq(x, y, rcond=None)
    draws = []
    for removed in range(len(groups)):
        ix = np.repeat(np.arange(len(groups)) != removed, [len(a) for a in values])
        coeff, *_ = np.linalg.lstsq(x[ix], y[ix], rcond=None)
        draws.append(np.linalg.norm(coeff))
    variance = (len(draws)-1)*np.var(draws)
    out = {"amplitude_ppt": float(np.linalg.norm(beta)*2000),
            "block_uncertainty_ppt": float(np.sqrt(variance)*2000),
            "blocks": len(draws), "observations": len(y),
            "phase_degrees_at_reference": float(np.degrees(np.arctan2(beta[1], beta[0])
                                               -2*np.pi*FREQUENCY*(t.min()-1764)) % 360)}
    if check_residuals:
        tt = np.concatenate(sampled_times)
        residual = LombScargle(tt, y-x@beta)
        frequencies = FREQUENCY + np.linspace(-.30, .30, 2401)
        grid = frequencies[abs(frequencies-FREQUENCY)>=1.5/np.ptp(tt)]
        power = residual.power(grid)
        peak = grid[np.argmax(power)]
        semi = np.linalg.norm(residual.model_parameters(peak)[1:])
        out["resolved_residual_peak"] = {"cycles_per_day": float(peak),
                                          "relative_power": float(power.max()),
                                          "full_amplitude_ppt": float(2000*semi),
                                          "frequency_exclusion_half_width": float(1.5/np.ptp(tt))}
    return out


def aperture(curve, radius):
    pixels, x, y, px, py = curve
    inner = np.hypot(x-px, y-py) <= radius
    outer = np.hypot(x-px, y-py) >= 3.8
    return pixels[:, inner].sum(axis=1) - inner.sum()*np.nanmedian(pixels[:, outer], axis=1)


def record(t, flux, quality, sector, label, path, retention):
    keep = np.isfinite(t) & np.isfinite(flux) & (quality == 0)
    tc, fc = t[keep].astype(float), flux[keep].astype(float)
    result = fit(tc, fc, check_residuals=label == "PDCSAP_FLUX")
    middle = (tc[0]+tc[-1])/2
    return {**result, "retention": retention, "adjusted_ppt": result["amplitude_ppt"]/retention,
            "half_amplitudes_ppt": [fit(tc[m], fc[m])["amplitude_ppt"]
                                   for m in (tc < middle, tc >= middle)],
            "sector": sector, "extraction": label, "file": str(path), "sha256": sha256(path)}


def main():
    records, headers = [], []
    for sector in SECTORS:
        path = (next(Path("observations/pilot").glob("*440006557*fits")) if sector == 84
                else Path(f"observations/vetting/tic440006557_s{sector:04d}_lc.fits"))
        with fits.open(path) as hdus:
            data = hdus[1].data
            header = hdus[1].header
            retention = float(np.sinc(FREQUENCY*header["TIMEDEL"]))
            headers.append({"sector": sector, "target_flux_fraction": header["CROWDSAP"],
                            "aperture_capture_fraction": header["FLFRCSAP"]})
            for col in ("SAP_FLUX", "PDCSAP_FLUX"):
                records.append(record(data["TIME"], data[col], data["QUALITY"], sector,
                                      col, path, retention))
        path = Path(f"observations/recheck/tesscut_s{sector}.zip")
        with ZipFile(path) as archive, fits.open(BytesIO(archive.read(archive.namelist()[0]))) as hdus:
            assert not archive.testzip() and all(x["checksum"] == x["datasum"] == 1 for x in checks(hdus))
            data = hdus[1].data
            px, py = WCS(hdus[2].header).world_to_pixel(POSITION)
            yy, xx = np.indices(data["FLUX"].shape[1:])
            for radius in (1.4, 2.1, 2.6):
                flux = aperture((data["FLUX"], xx, yy, px, py), radius)
                records.append(record(data["TIME"], flux, data["QUALITY"], sector,
                                      f"cutout radius {radius}", path, retention))
    fig, ax = plt.subplots(figsize=(7.5, 4.0), layout="constrained")
    for index, label in enumerate(dict.fromkeys(r["extraction"] for r in records)):
        selected = [r for r in records if r["extraction"] == label]
        ax.errorbar(np.arange(3)+(index-2)*.065,
                    [r["adjusted_ppt"] for r in selected],
                    [r["block_uncertainty_ppt"]/r["retention"] for r in selected],
                    marker="o", capsize=3, ls="none", label=label)
    ax.set(ylabel="Full change in light (parts per thousand)", title=f"{NAME} · after averaging correction",
           xticks=range(3), xticklabels=[f"Sector {s}" for s in SECTORS])
    ax.legend(fontsize=8)
    fig.savefig("results/phase2/sector17_amplitude.png", dpi=160)
    Path("results/phase2/sector17_amplitude.json").write_text(
        json.dumps({"frequency_cycles_per_day": FREQUENCY, "aperture_headers": headers,
                    "measurements": records}, indent=2)+"\n")


if __name__ == "__main__":
    main()
