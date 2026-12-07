"""Read scalar columns from an uncompressed TESS light curve FITS file.

This offline reader handles the primary header and the LIGHTCURVE table.
It rejects an unexpected layout instead of inferring units or field types.
"""
import re

import numpy as np


BLOCK = 2880
CARD = 80
TYPES = {"B": "u1", "I": ">i2", "J": ">i4", "K": ">i8", "E": ">f4", "D": ">f8"}
FORM = re.compile(r"(\d*)([BIJKED])")


def read_header(source):
    header = {}
    while True:
        block = source.read(BLOCK)
        if len(block) != BLOCK:
            raise ValueError("incomplete FITS header")
        for start in range(0, BLOCK, CARD):
            card = block[start:start + CARD].decode("ascii")
            name = card[:8].strip()
            if name == "END":
                return header
            if card[8:10] != "= ":
                continue
            field = card[10:].lstrip()
            if field.startswith("'"):
                match = re.match(r"'((?:[^']|'')*)'", field)
                if not match:
                    raise ValueError(f"invalid FITS header string for {name}")
                value = match[1].replace("''", "'").rstrip()
            else:
                value = field.split("/", 1)[0].strip()
            header[name] = value


def read_lightcurve(path, flux_column):
    required = {"TIME": "D", flux_column: "E", "QUALITY": "J"}
    fields = {}
    with path.open("rb") as source:
        primary = read_header(source)
        if primary.get("SIMPLE") != "T" or primary.get("NAXIS") != "0":
            raise ValueError("expected a FITS primary header without image data")
        table = read_header(source)
        if table.get("XTENSION") != "BINTABLE" or table.get("EXTNAME") != "LIGHTCURVE":
            raise ValueError("expected LIGHTCURVE as the first extension")
        offset = 0
        for index in range(1, int(table["TFIELDS"]) + 1):
            name = table[f"TTYPE{index}"]
            match = FORM.fullmatch(table[f"TFORM{index}"])
            if not match:
                raise ValueError(f"unsupported light curve column layout for {name}")
            count, kind = match.groups()
            count = int(count or 1)
            dtype = np.dtype(TYPES[kind])
            if name in required:
                if (count != 1 or kind != required[name] or name in fields
                        or any(key + str(index) in table for key in ("TSCAL", "TZERO", "TNULL"))):
                    raise ValueError(f"unsupported type or scaling for {name}")
                fields[name] = (dtype, offset)
            offset += count * dtype.itemsize
        row_size = int(table["NAXIS1"])
        row_count = int(table["NAXIS2"])
        if offset != row_size or fields.keys() != required.keys() or row_count <= 0:
            raise ValueError("inconsistent FITS table dimensions or missing fields")
        table_size = row_size * row_count
        if table_size > path.stat().st_size - source.tell():
            raise ValueError("incomplete FITS light curve data")
        rows = np.frombuffer(source.read(table_size), dtype=np.dtype({
            "names": list(fields),
            "formats": [field[0] for field in fields.values()],
            "offsets": [field[1] for field in fields.values()],
            "itemsize": row_size,
        }))
    meta = {key: int(primary[key]) for key in ("TICID", "SECTOR", "CAMERA", "CCD")
            if key in primary}
    return rows["TIME"], rows[flux_column], rows["QUALITY"], meta
