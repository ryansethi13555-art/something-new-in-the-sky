"""Check each detected target against public variability catalogues."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import re
from urllib.parse import urlencode
from urllib.request import urlopen

from catalogue_checks import GAIA, VIZIER
from phase2_search import FIELDS, ROOT, load_gao


PUBLIC_CATALOGUES = (
    "B/vsx/vsx", "II/366/catv2021", "J/ApJS/249/18/table2", "J/ApJS/249/18/table3",
    "J/ApJS/276/57/table5", "J/ApJS/268/4/table1", "J/ApJS/268/4/table2",
    "J/ApJS/268/4/table3", "J/AJ/156/241/table4", "J/ApJS/279/50",
)
UNVETTED = "J/ApJS/279/50/table2"
VSX_QUERY = "https://vsx.aavso.org/index.php"
SEC_QUERY = "https://mast.stsci.edu/tesscut/api/v0.1/sector"


def fetch(folder, name, endpoint, params, limit=750_000):
    url = f"{endpoint}?{urlencode(params)}"
    path = folder / name
    if not path.exists():
        for attempt in range(2):
            try:
                with urlopen(url, timeout=20) as response:
                    data = response.read(limit+1)
                if len(data) > limit:
                    raise ValueError("response was larger than expected")
                temporary = path.with_suffix(".part")
                temporary.write_bytes(data)
                temporary.replace(path)
                break
            except (OSError, ValueError):
                if attempt:
                    raise
    return {"url": url, "file": str(path)}


def read_tsv(path):
    table = None
    columns = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("#Name:"):
            table = line.split(":", 1)[1].strip()
            columns = []
        elif line.startswith("_r\t"):
            columns = line.split("\t")
        elif re.match(r"^\s*[0-9]+(?:\.[0-9]*)?\t", line) and columns:
            yield table, dict(zip(columns, (s.strip() for s in line.split("\t"))))


def lookup(row, known):
    tic = row["TICID"]
    record = {s: row[s] for s in ("TICID", "SECTOR", "ra", "dec")}
    record["smooth"] = row["smooth"]["status"] == "review"
    record["eclipse"] = row["eclipse"]["status"] == "review"
    if tic in known:
        return {**record, "status": "known", "source": known[tic]}
    folder = ROOT / "catalogues" / str(tic)
    folder.mkdir(parents=True, exist_ok=True)
    ra, dec = row["ra"], row["dec"]
    cone = {"-c": f"{ra:+.9f}{dec:+.9f}", "-c.rs": 120, "-out.max": 160,
            "-out.add": "_r", "-source": ",".join(PUBLIC_CATALOGUES)}
    sources = []
    try:
        viz = fetch(folder, "vizier.tsv", VIZIER, cone)
        sources.append(viz)
        content = Path(viz["file"]).read_text()
        if "B/vsx/vsx" not in content or "#ERROR" in content:
            raise ValueError("VizieR reply could not be validated")
        close = [{"table": table, **data} for table, data in read_tsv(viz["file"])
                 if table != UNVETTED and
                 (float(data["_r"]) < 2.5 or str(tic) in (data.get("TIC"), data.get("TICID")))]
        if close:
            return {**record, "status": "known", "source": close, "queries": sources}

        cone = f"CIRCLE('ICRS',{ra:.9f},{dec:.9f},0.034)"
        adql = (f"SELECT TOP 500 source_id,ra,dec,pmra,pmdec,ref_epoch,phot_g_mean_mag,phot_variable_flag,"
                f" DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{dec}))*3600 AS arcsec"
                f" FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),{cone}) ORDER BY arcsec")
        gaia = fetch(folder, "gaia.csv", GAIA, {"REQUEST": "doQuery", "LANG": "ADQL",
                                              "FORMAT": "csv", "QUERY": adql})
        sources.append(gaia)
        with open(gaia["file"]) as input_file:
            stars = list(csv.DictReader(input_file))
        if not stars or "arcsec" not in stars[0]:
            raise ValueError("Gaia response lacks a usable field")
        closest = stars[0]
        record["gaia"] = closest
        if float(closest["arcsec"]) > 2.5:
            return {**record, "status": "ambiguous target identity", "queries": sources}
        if closest["phot_variable_flag"] == "VARIABLE":
            return {**record, "status": "known", "source": "Gaia DR4 variable", "queries": sources}
        vsx = fetch(folder, "vsx.json", VSX_QUERY, {"view": "api.list", "ra": ra, "dec": dec,
                                                   "radius": .045, "format": "json"})
        sources.append(vsx)
        vsx_rows = json.loads(Path(vsx["file"]).read_text())["VSXObjects"]
        if isinstance(vsx_rows, dict):
            vsx_rows = vsx_rows.get("VSXObject", [])
        if isinstance(vsx_rows, dict):
            vsx_rows = [vsx_rows]
        record["live_vsx_neighbours"] = len(vsx_rows)
        if vsx_rows:
            from astropy.coordinates import SkyCoord
            aimed = SkyCoord(ra, dec, unit="deg")
            for star in vsx_rows:
                source = SkyCoord(float(star["RA2000"]), float(star["Declination2000"]), unit="deg")
                if aimed.separation(source).arcsec <= 2.5:
                    return {**record, "status": "known", "source": star, "queries": sources}
        return {**record, "status": "needs replication", "queries": sources}
    except (OSError, ValueError, KeyError) as error:
        return {**record, "status": "catalogue check incomplete", "reason": str(error),
                "queries": sources}


def known_targets():
    with Path("results/prsa_catalog.csv").open() as f:
        known = {int(r["tess_id"]): {"catalogue": "Prsa TESS eclipsing binaries",
                                   "period_days": r["period"]} for r in csv.DictReader(f)}
    for sector in FIELDS:
        for tic, period, var_class in load_gao(sector):
            known[tic] = {"catalogue": "Gao TESS periodic variables", "period_days": period,
                          "type": var_class}
    return known


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--retry", action="store_true")
    args = parser.parse_args()
    ledger = ROOT / "catalogue_review.jsonl"
    prior = {row["TICID"]: row for row in map(json.loads, ledger.read_text().splitlines())} if ledger.exists() else {}
    sample = list(map(json.loads, (ROOT / "sample.jsonl").read_text().splitlines()))
    leads = [r for r in sample if not r.get("error") and
             (r["smooth"]["status"] == "review" or r["eclipse"]["status"] == "review")]
    def needs_retry(result):
        if result["status"] == "catalogue check incomplete":
            return True
        hits = result.get("source")
        return (isinstance(hits, list) and any(r.get("table") == UNVETTED for r in hits))
    todo = [row for row in leads if row["TICID"] not in prior or
            (args.retry and needs_retry(prior[row["TICID"]]))]
    known = known_targets()
    with ThreadPoolExecutor(max_workers=4) as pool:
        for result in pool.map(lambda row: lookup(row, known), todo):
            prior[result["TICID"]] = result
            temp = ledger.with_suffix(".part")
            temp.write_text("".join(json.dumps(item)+"\n" for item in prior.values()))
            temp.replace(ledger)
            print(result["TICID"], result["status"], flush=True)


if __name__ == "__main__":
    main()
