"""Pack the stellar tables for the Rust generator (I5): data/stellar_tracks.bin.gz.

Format (little-endian): b"GXTRACK1"; u32 group count; per group: f64 [Fe/H], f64 log10(age/yr),
u32 rows, then per row f64 initial mass, six f32 (current mass, log Teff, log L, G, BP−RP, Ks) and an
i8 MIST phase. Then b"GXCOOL01"; u32 white-dwarf masses; per mass: f64 mass, u32 rows, per row
f64 cooling age (Gyr) and four f32 (log Teff, log L, G, BP−RP), sorted by age. Rows keep the CSV order.

    python3 -m prototype.galaxy_lab.pack_rust_data
"""
import csv
import gzip
from collections import defaultdict
from pathlib import Path
from struct import pack

DATA = Path(__file__).with_name("data")
OUTPUT = Path(__file__).parents[2] / "data" / "stellar_tracks.bin.gz"


def main():
    groups = {}
    with gzip.open(DATA / "mist.csv.gz", "rt", newline="") as table:
        rows = csv.reader(table)
        next(rows)
        for row in rows:
            feh, age, mass, current, log_t, log_l, g, color, ks, phase = map(float, row)
            groups.setdefault((feh, age), []).append((mass, current, log_t, log_l, g, color, ks, int(phase)))
    out = bytearray(b"GXTRACK1")
    out += pack("<I", len(groups))
    for (feh, age), rows in groups.items():
        out += pack("<ddI", feh, age, len(rows))
        for mass, *values, phase in rows:
            out += pack("<d6fb", mass, *values, phase)
    cooling = defaultdict(list)
    with gzip.open(DATA / "white_dwarfs.csv.gz", "rt", newline="") as table:
        rows = csv.reader(table)
        next(rows)
        for row in rows:
            mass, age, *values = map(float, row)
            cooling[mass].append((age, *values))
    out += b"GXCOOL01" + pack("<I", len(cooling))
    for mass in sorted(cooling):
        curve = sorted(cooling[mass])
        out += pack("<dI", mass, len(curve))
        for age, *values in curve:
            out += pack("<d4f", age, *values)
    OUTPUT.parent.mkdir(exist_ok=True)
    OUTPUT.write_bytes(gzip.compress(bytes(out), compresslevel=9, mtime=0))
    print(OUTPUT, len(out), OUTPUT.stat().st_size)


if __name__ == "__main__":
    main()
