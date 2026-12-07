"""Save the responses for positional searches around individual TESS targets."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import urlopen


VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"
CATALOGUES = {
    "vsx": "B/vsx/vsx",
    "asas_sn": "II/366/catv2021",
    "ztf_variables": "J/ApJS/249/18",
    "kostov": "J/ApJS/279/50",
}
LIMIT_BYTES = 800_000


def query(name, endpoint, params, directory):
    url = f"{endpoint}?{urlencode(params)}"
    record = {"source": name, "url": url}
    try:
        with urlopen(url, timeout=35) as response:
            content = response.read(LIMIT_BYTES + 1)
            if len(content) > LIMIT_BYTES:
                raise ValueError("response exceeded the size limit")
            record["http_status"] = response.status
        path = directory / f"{name}.txt"
        path.write_bytes(content)
        record["file"] = str(path)
    except (URLError, TimeoutError, ValueError) as error:
        record["error"] = str(error)
    return record


def fetch_catalogues(tic, ra, dec):
    directory = Path(f"results/catalogues/{tic}")
    directory.mkdir(parents=True, exist_ok=True)
    requests = [
        (name, VIZIER, {"-source": cat, "-c": f"{ra:+.8f}{dec:+.8f}",
                       "-c.rs": 120, "-out.max": 200, "-out.add": "_r"})
        for name, cat in CATALOGUES.items()
    ]
    cone = f"CIRCLE('ICRS',{ra:.8f},{dec:.8f},{120 / 3600:.9f})"
    for release in (3, 4):
        query_text = f"""
            SELECT TOP 1000 g.source_id,g.ra,g.dec,g.phot_g_mean_mag,
                g.pmra,g.pmdec,g.phot_variable_flag,
                DISTANCE(POINT('ICRS',g.ra,g.dec),POINT('ICRS',{ra},{dec}))*3600 AS arcsec
            FROM gaiadr{release}.gaia_source AS g
            WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),{cone})
            ORDER BY arcsec
        """
        requests.append((f"gaia_dr{release}", GAIA, {"REQUEST": "doQuery", "LANG": "ADQL",
                                                    "FORMAT": "csv", "QUERY": query_text}))
    requests.append(("villanova", f"https://tessebs.villanova.edu/{tic:010d}", {}))
    with ThreadPoolExecutor(max_workers=5) as pool:
        results = list(pool.map(lambda spec: query(*spec, directory), requests))
    (directory / "queries.json").write_text(json.dumps(results, indent=2) + "\n")
    for result in results:
        print(tic, result["source"], result.get("error", "response saved"), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tic", type=int)
    parser.add_argument("ra", type=float)
    parser.add_argument("dec", type=float)
    args = parser.parse_args()
    fetch_catalogues(args.tic, args.ra, args.dec)
