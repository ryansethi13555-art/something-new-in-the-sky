"""Export public evidence for candidates which passed the observing checks."""
import csv
import json
from pathlib import Path
import re
import shutil

from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from phase2_catalogues import GAIA, VIZIER, fetch, read_tsv
from phase2_search import ROOT, periodic_fit
from search import clean, read_curve
from verify_candidate import sha256


PUBLIC = Path("candidates")
SIMBAD = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"


def target_metadata(row, folder):
    gaia = row["gaia"]
    coord = SkyCoord(float(gaia["ra"]), float(gaia["dec"]), unit="deg")
    years = 2000-float(gaia["ref_epoch"])
    j2000 = coord.spherical_offsets_by(float(gaia["pmra"] or 0)*years*u.mas,
                                     float(gaia["pmdec"] or 0)*years*u.mas)
    data = {"-source": "IV/39/tic82", "-c": f"{j2000.ra.deg:+.9f}{j2000.dec.deg:+.9f}",
            "-c.rs": 5, "-out.add": "_r", "-out.max": 20,
            "-out": "TIC,RAJ2000,DEJ2000,Vmag,Tmag,Teff,logg,GAIA,TYC,2MASS"}
    tic = fetch(folder, "tic.tsv", VIZIER, data)
    singular = [rec for _, rec in read_tsv(tic["file"]) if rec["TIC"] == str(row["TICID"])]
    if len(singular) != 1 or not singular[0]["Vmag"]:
        raise ValueError("missing unambiguous TIC V magnitude")
    meta = singular[0]
    if not gaia["pmra"] or not gaia["pmdec"]:
        j2000 = SkyCoord(float(meta["RAJ2000"]), float(meta["DEJ2000"]), unit="deg")
    extras = {"-c": f"{j2000.ra.deg:+.9f}{j2000.dec.deg:+.9f}", "-c.rs": 120, "-out.max": 120,
              "-out.add": "_r", "-source": "J/MNRAS/490/4040,J/MNRAS/516/2080,J/MNRAS/552/G1780,J/A+A/686/A174"}
    extra = fetch(folder, "pulsation_catalogues.tsv", VIZIER, extras)
    matches = [(table, values) for table, values in read_tsv(extra["file"])
               if table != "J/MNRAS/516/2080/table1" and
               (float(values["_r"]) < 2.5 or str(row["TICID"]) == values.get("TIC"))]
    if matches:
        raise ValueError(f"prior report in pulsation catalogue {matches[0][0]}")
    gaia_dr3 = fetch(folder, "gaia_dr3.csv", GAIA, {"REQUEST":"doQuery", "LANG":"ADQL",
        "FORMAT":"csv", "QUERY":
        f"SELECT TOP 30 source_id,ra,dec,phot_variable_flag FROM gaiadr3.gaia_source"
        f" WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{j2000.ra.deg},{j2000.dec.deg},0.0007))"})
    with open(gaia_dr3["file"]) as data:
        candidates = csv.DictReader(data)
        if candidates.fieldnames is None or "phot_variable_flag" not in candidates.fieldnames:
            raise ValueError("Gaia DR3 reply could not be validated")
        if any(c["phot_variable_flag"] == "VARIABLE" for c in candidates):
            raise ValueError("Gaia DR3 lists a variable within 2.52 arcseconds")
    query = (f"SELECT TOP 20 main_id,otype,ra,dec,ids.ids FROM basic"
             f" JOIN ids ON ids.oidref=basic.oid WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
             f"CIRCLE('ICRS',{j2000.ra.deg},{j2000.dec.deg},0.0014))")
    simbad = fetch(folder, "simbad.csv", SIMBAD, {"REQUEST":"doQuery", "LANG":"ADQL",
                                                "FORMAT":"csv", "QUERY":query})
    with open(simbad["file"]) as source:
        reader = csv.DictReader(source)
        if reader.fieldnames is None or "otype" not in reader.fieldnames:
            raise ValueError("SIMBAD response could not be validated")
        objects = list(reader)
    excluded = r"V\*|EB\*|E[ABW]\*|PulsV|RRL|RR\*|dS\*|gD\*|Cep|Ell|RotV|LPV|LP\*|Pu\*|Mi\*|bC\*|SX\*|BY\*|RS\*"
    if any(re.search(excluded, obj["otype"]) for obj in objects):
        raise ValueError("SIMBAD already has a variable star within 5 arcseconds")
    aliases = list(dict.fromkeys(o["main_id"] for o in objects))
    bibliography = None
    if aliases:
        terms = ",".join("'"+a.replace("'", "''")+"'" for a in aliases)
        bib_query = ("SELECT DISTINCT bibcode,title,doi FROM ref"
                     " JOIN has_ref ON ref.oidbib=has_ref.oidbibref"
                     " JOIN ident ON ident.oidref=has_ref.oidref"
                     f" WHERE ident.id IN ({terms})")
        bibliography = fetch(folder, "simbad_bibliography.csv", SIMBAD,
                             {"REQUEST":"doQuery", "LANG":"ADQL", "FORMAT":"csv", "QUERY":bib_query})
    return meta, j2000, {"TIC": tic, "SIMBAD": simbad, "SIMBAD_objects": objects,
                         "bibliography": bibliography, "pulsation_catalogues": extra, "Gaia_DR3": gaia_dr3}


def detector_comparison(row, sample, frequency, power):
    coords = SkyCoord(row["ra"], row["dec"], unit="deg")
    usable = [r for r in sample if not r.get("error") and r["SECTOR"] == row["SECTOR"]
              and r["CCD"] == row["CCD"] and r["TICID"] != row["TICID"]]
    usable.sort(key=lambda r: abs(r["TESSMAG"]-row["TESSMAG"]))
    results = []
    for r in usable:
        if len(results) == 25:
            break
        if coords.separation(SkyCoord(r["ra"], r["dec"], unit="deg")).arcmin < 5:
            continue
        try:
            t, y = clean(*read_curve(Path(r["file"]), "SAP_FLUX")[:3])
        except ValueError:
            continue
        fit = periodic_fit(t, y, frequency)
        results.append({"tic": r["TICID"], "url": r["url"], "sha256": r["sha256"], **fit})
    max_other = max((r["power"] for r in results), default=1.)
    return {"comparison_power": max_other, "target_power": power, "targets": results,
            "pass": len(results)>=10 and max_other < .5*power}


def heliocentric(path, epoch, coordinates):
    with fits.open(path) as h:
        data = h[1].data
        ix = np.nanargmin(abs(data["TIME"]-epoch))
        observed = Time(2457000+epoch-float(data["TIMECORR"][ix]), format="jd", scale="tdb",
                        location=EarthLocation.from_geocentric(0,0,0,unit=u.m))
    return float((observed+observed.light_travel_time(coordinates,kind="heliocentric")).utc.jd)


def draw(folder, inputs, period, epoch, mode):
    fig, panels = plt.subplots(len(inputs), 2, figsize=(9, 2.7*len(inputs)), squeeze=False,
                              layout="constrained")
    with (folder/"photometry.csv").open("w", newline="") as stream:
        out = csv.writer(stream)
        out.writerow(("sector", "series", "bjd_tdb", "normalized_flux"))
        for axes, (sector, path, actual_epoch, actual_period) in zip(panels, inputs):
            for name, alpha, color in (("SAP_FLUX", .16, "#718095"), ("PDCSAP_FLUX", .3, "#0d517a")):
                t, y = clean(*read_curve(path, name)[:3])
                change = -2500*np.log10(1+y)
                out.writerows((sector, name, f"{2457000+tx:.9f}", f"{1+val:.9f}") for tx,val in zip(t,y))
                axes[0].scatter(t, change, s=2, alpha=alpha, color=color, linewidths=0)
                phase = (t-actual_epoch)/actual_period
                phase = (phase+.12)%1-.12
                axes[1].scatter(phase, change, s=2, alpha=alpha, color=color, linewidths=0)
                if name == "PDCSAP_FLUX":
                    bins = np.linspace(-.12, .88, 65)
                    medians = [np.median(change[(phase>=a)&(phase<b)]) if np.any((phase>=a)&(phase<b)) else np.nan
                               for a,b in zip(bins[:-1],bins[1:])]
                    axes[1].plot((bins[1:]+bins[:-1])/2, medians, lw=1.5, color="#d7522a")
            axes[0].set(xlabel="TESS Julian date (days)", ylabel=f"Sector {sector} (millimagnitudes)")
            axes[1].set(xlabel=f"Fraction of {actual_period:.6f} day cycle")
            for ax in axes:
                ax.invert_yaxis()
    fig.suptitle(f"TESS {mode} variability · fitted interval {period:.6f} days")
    fig.savefig(folder/"brightness.png", dpi=155)
    plt.close(fig)


def create(row, mode, sample, original):
    if row["gaia"]["phot_variable_flag"] == "POSSIBLE":
        raise ValueError("Gaia DR4 previously flagged this star as possibly variable")
    tic = row["TICID"]
    evidence = ROOT/"catalogues"/str(tic)
    entry = row[mode]
    meta, coord, sources = target_metadata(row, evidence)
    good = {p["sector"]:p for p in entry["pixel_checks"] if p.get("pass")}
    trials = [t for t in entry["trials"] if t.get("usable") and t["SECTOR"] in good]
    sources["detector"] = None
    if mode == "smooth":
        own = entry["trials"][0]
        sources["detector"] = detector_comparison(original, sample, own["frequency"],
                                                 own["sap"]["power"])
        if not sources["detector"]["pass"]:
            raise ValueError("similar frequency in same detector comparison stars")
        trials.sort(key=lambda t:t["corrected"]["power"], reverse=True)
    else:
        trials.sort(key=lambda t:t["screen"]["events_passing"], reverse=True)
    inputs, stats = [], []
    for trial in trials:
        original_sector = trial["SECTOR"] == original["SECTOR"]
        path = Path(original["file"] if original_sector else trial["file"])
        if mode == "smooth":
            fit = trial["corrected"]
            period, epoch = 1/trial["frequency"], fit["epoch_btjd"]
            amplitude = fit["full_amplitude_mag"]
        else:
            period = trial["period_days"]
            epoch = trial["epoch"]
            depth = trial["screen"]["typical_depth_percent"]/100
            amplitude = float(-2.5*np.log10(1-depth))
        inputs.append((trial["SECTOR"],path,epoch,period))
        stats.append({"sector": trial["SECTOR"], "period": period, "epoch": epoch,
                      "amplitude_mag": amplitude, "target_offset_pixels":
                       good[trial["SECTOR"]]["target_distance_pixels"]})
    period = stats[0]["period"]
    if mode == "eclipse":
        # The pilot can select a half period. Reserve eclipses for individual review.
        raise ValueError("requires manual orbital period and eclipse-type review")
    uncertainty = max(abs(s["period"]-period) for s in stats)
    epoch = stats[0]["epoch"]
    hjd = heliocentric(inputs[0][1], epoch, coord)
    magnitude = float(meta["Vmag"])
    names = [f"TIC {tic}", f"Gaia DR4 {row['gaia']['source_id']}"]
    simbad_names = [r["main_id"] for r in sources["SIMBAD_objects"]]
    preferred = next((name for name in simbad_names if name.startswith(("HD ", "BD+"))), None)
    if preferred:
        names.insert(0, preferred)
    if meta.get("TYC"):
        names.append("TYC "+meta["TYC"])
    if meta.get("2MASS"):
        names.append("2MASS J"+meta["2MASS"])
    teff = float(meta["Teff"]) if meta["Teff"] else None
    classification = "DSCT uncertain" if teff and 6500 <= teff <= 9000 and 5 < 1/period < 50 else "VAR"
    sector_text = ", ".join(str(s["sector"]) for s in sorted(stats,key=lambda s:s["sector"]))
    direct_amp = stats[0]["amplitude_mag"]
    remarks = (f"TESS Sectors {sector_text} show a {period:.6f} d cycle. "
               f"Full TESS amplitude {direct_amp:.4f} mag. The image cutouts localize the signal to the target.")
    if classification.startswith("DSCT"):
        remarks += " Delta Scuti type is tentative."
    folder = PUBLIC/str(tic)
    folder.mkdir(parents=True, exist_ok=True)
    draw(folder, inputs, period, epoch, mode)
    shutil.copyfile(entry["pixel_plot"], folder/"pixels.png")
    archived = []
    for sector, src, *_ in inputs:
        target = Path("observations/phase2_evidence")/str(tic)/src.name
        if not target.exists():
            shutil.copyfile(src, target)
        trial = next(t for t in trials if t["SECTOR"] == sector)
        archived.append({"sector":sector, "file":str(target), "sha256":sha256(target),
                         "url": trial.get("url",original["url"])})
    position = coord.to_string("hmsdms", sep=" ", precision=3)
    json_record = {"inputs": archived, "observations": stats, "coord_2000": position,
                   "tic_fields": meta, "extra_checks": sources, "classification": classification,
                   "reference_hjd_utc": hjd, "remarks": remarks, "period_spread_days": uncertainty,
                   "gaia_variability_flag": row["gaia"]["phot_variable_flag"]}
    (folder/"measurements.json").write_text(json.dumps(json_record,indent=2)+"\n")
    rows = "\n".join(f"| {r['sector']} | {r['period']:.8f} | {r['amplitude_mag']:.5f} | {r['target_offset_pixels']:.3f} |"
                     for r in stats)
    temp_text = f" The TIC temperature estimate is {teff:.0f} K." if teff else ""
    peculiar = any(s["otype"] == "Pe*" for s in sources["SIMBAD_objects"])
    cameras = ", ".join(f"{t['CAMERA']}.{t['CCD']}" for t in trials)
    detector_count = len({(t["CAMERA"],t["CCD"]) for t in trials})
    note = ("**Sure.** SIMBAD lists this object as a peculiar star. The SIMBAD type by itself records "
            "a stellar classification. [SIMBAD object types](https://simbad.cds.unistra.fr/Pages/guide/otypes_desc.htx)\n\n"
            if peculiar else "")
    bib_link = (f" · [SIMBAD bibliography](../../results/phase2/catalogues/{tic}/simbad_bibliography.csv)"
                if sources["bibliography"] else "")
    dossier = f"""# {' · '.join(names[:2])}

**Sure.** The brightness changes are present in multiple TESS sectors, in the measured aperture brightness and the corrected curves. The mapped change in light is closer to the target than to the tested Gaia neighbours. The observing checks and archive hashes are in the public ledger. [Brightness plot](brightness.png) · [Source images](pixels.png) · [Photometry](photometry.csv) · [Measurements](measurements.json) · [Pixel check ledger](../../results/phase2/followup.jsonl)

| Sector | Period in days | Full amplitude in TESS magnitudes | Distance from target in pixels |
| --- | ---: | ---: | ---: |
{rows}

**Sure.** The usable sectors span {detector_count} camera and detector pairings. Their camera and detector numbers, in the order above, are {cameras}. I checked available motion measurements and outer image pixels. The cutouts record missing motion measurements where those data are absent. [Image checks](../../results/phase2/followup.jsonl)

**Sure.** The position at J2000 is {position}. The catalogue mean in Johnson V is {magnitude:.3f}. The best reference period is {period:.8f} days. The largest difference between the usable estimates is {uncertainty:.8f} day. The fitted brightness maximum is BJD TDB {2457000+epoch:.8f}. The approximate corresponding HJD UTC is {hjd:.6f}. The two reported dates refer to the same maximum using different clocks. [Input catalogue](../../results/phase2/catalogues/{tic}/tic.tsv)

**Sure.** I found no earlier variability entry for the target in the checked sources. The search covered the live VSX and the survey catalogues returned by VizieR, Gaia DR3 and DR4, published TESS variables, and SIMBAD. The strongest peak at the candidate frequency in the same detector comparison had normalized power {sources['detector']['comparison_power']:.5f}, compared with {sources['detector']['target_power']:.5f} in the target aperture measurements. [Catalogue results](../../results/phase2/catalogues/{tic}/vizier.tsv) · [Live VSX result](../../results/phase2/catalogues/{tic}/vsx.json) · [Gaia DR4 field](../../results/phase2/catalogues/{tic}/gaia.csv) · [Gaia DR3 close sources](../../results/phase2/catalogues/{tic}/gaia_dr3.csv) · [SIMBAD result](../../results/phase2/catalogues/{tic}/simbad.csv) · [Pulsation catalogue queries](../../results/phase2/catalogues/{tic}/pulsation_catalogues.tsv){bib_link}

{note}**Guessing.** The proposed VSX type is {classification}.{temp_text} The presence of a repeatable signal does not determine the physical cause.

## VSX fields

| Field | Value | Confidence |
| --- | --- | --- |
| Name and aliases | {', '.join(names)} | Sure |
| Position at J2000 | {position} | Sure |
| Type | {classification} | Guessing |
| Period | {period:.7f} day | Sure for the measured interval |
| Epoch of maximum | HJD UTC {hjd:.6f} | Approximate |
| Magnitude | {magnitude:.2f} V mean, amplitude checkbox {direct_amp:.4f} TESS | Sure |
| Attachments | Brightness plot, pixel maps, photometry | Sure |

**Sure · Short remarks.** {remarks}

**Sure.** Data are from NASA TESS and MAST. [TESS SPOC products](https://doi.org/10.17909/t9-wpz1-8s54) · [TESScut](https://mast.stsci.edu/tesscut/docs/) · [CDS VizieR](https://doi.org/10.26093/cds/vizier) · [Gaia](https://gea.esac.esa.int/archive/)
"""
    (folder/"Dossier.md").write_text(dossier)
    return {"TICID":tic, "name":names[0], "status":"dossier ready", "mode":mode, "n_sectors":len(stats),
            "weakest_pixel_margin":min(p["alternative_misfit_margin"] for p in good.values()),
            "largest_offset_pixels":max(r["target_offset_pixels"] for r in stats),
            "period":period, "amplitude":direct_amp, "remarks":remarks,
            "dossier": str(folder/"Dossier.md")}


def main():
    sample = list(map(json.loads, (ROOT/"sample.jsonl").read_text().splitlines()))
    originals = {r["TICID"]:r for r in sample}
    cases = (ROOT/"followup.jsonl").read_text().splitlines()
    records = []
    for row in map(json.loads, cases):
        for mode in row.get("passed_modes", []):
            try:
                result = create(row, mode, sample, originals[row["TICID"]])
            except (OSError, ValueError, KeyError) as error:
                result = {"TICID": row["TICID"], "status": "dossier check not passed",
                          "mode":mode, "reason":str(error)}
            print(result["TICID"], result["status"], result.get("reason",""), flush=True)
            records.append(result)
    (ROOT/"dossier_review.json").write_text(json.dumps(records,indent=2)+"\n")


if __name__ == "__main__":
    main()
