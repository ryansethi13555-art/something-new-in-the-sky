"""Fetch only the selected public TESS control light curves from MAST."""
import re
from pathlib import Path
from urllib.error import URLError
from urllib.request import urlopen


ARCHIVE = "https://archive.stsci.edu"
MANIFEST = ARCHIVE + "/missions/tess/download_scripts/sector/tesscurl_sector_{}_lc.sh"
TARGETS = [(309658221, 1), (53847727, 17)]
MAX_FILE_BYTES = 10_000_000


def read_small(url):
    with urlopen(url, timeout=25) as response:
        contents = response.read(MAX_FILE_BYTES + 1)
    if len(contents) > MAX_FILE_BYTES:
        raise ValueError(f"response exceeded {MAX_FILE_BYTES} bytes")
    return contents


def fetch(tic, sector):
    manifest = read_small(MANIFEST.format(sector)).decode("utf-8")
    filename = re.compile(
        rf"tess\d+-s{sector:04d}-{tic:016d}-\d+-s_lc\.fits"
    )
    names = set(filename.findall(manifest))
    if len(names) != 1:
        raise ValueError(f"expected one SPOC file, found {len(names)}")
    name = names.pop()
    groups = re.findall(".{4}", f"{tic:016d}")
    directory = "/".join(groups)
    url = f"{ARCHIVE}/missions/tess/tid/s{sector:04d}/{directory}/{name}"
    print(url, flush=True)
    fits = read_small(url)
    if not fits.startswith(b"SIMPLE  =") or len(fits) % 2880:
        raise ValueError("response does not have the expected FITS structure")
    output = Path(__file__).parent / "observations"
    output.mkdir(exist_ok=True)
    path = output / name
    path.write_bytes(fits)
    print(f"Saved {path} ({len(fits)} bytes)")


def main():
    failures = 0
    for tic, sector in TARGETS:
        try:
            fetch(tic, sector)
        except (OSError, URLError, ValueError) as error:
            print(f"TIC {tic}, sector {sector}: {error}", flush=True)
            failures += 1
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
