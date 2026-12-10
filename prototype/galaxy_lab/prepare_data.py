"""Reduce the published source tables to the columns used by the simulator."""
import argparse
import csv
import gzip
import hashlib
import io
from itertools import groupby, islice
import json
from math import isfinite, log10
from pathlib import Path
import tarfile
from urllib.request import urlopen

from .photometry import catalogue_holdout

DATA = Path(__file__).with_name("data")
MIST_URL = "https://mist.science/data/tarballs_v1.2/MIST_v1.2_vvcrit0.0_UBVRIplus.txz"
CENSUS_URL = (
    "https://exoplanetarchive.ipac.caltech.edu/data/Contributed/20pcCensus/"
    "Kirkpatrick2024_20pcCensus_Table4_Parameters.csv"
)
WD_URL = "https://www.astro.umontreal.ca/~bergeron/CoolingModels/Tables/Table_Mass_"
# The -2.5 trace loses its upper mass range at log(age/yr) = 9.7.
TRACES = ("m3.00", "m2.00", "m1.50", "m1.00", "m0.50", "m0.25",
          "p0.00", "p0.25", "p0.50")
WD_MASSES = (0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.10, 1.20, 1.30, 1.334)


def compress(path, rows):
    with path.open("wb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as output:
                csv.writer(output, lineterminator="\n").writerows(rows)


def simplify_phase(points):
    """Keep source knots needed to reproduce the within-phase curve."""
    if len(points) < 3:
        return points
    tolerances = (0.001, 0.002, 0.008, 0.025, 0.018, 0.015)
    keep = {0, len(points) - 1}
    intervals = [(0, len(points) - 1)]
    while intervals:
        lo, hi = intervals.pop()
        first, last = points[lo], points[hi]
        span = last[2] - first[2]
        worst, split = 1.0, None
        for index in range(lo + 1, hi):
            point = points[index]
            weight = (point[2] - first[2]) / span if span else 0.0
            error = max(abs(point[c] - (first[c] + weight * (last[c] - first[c]))) / tolerance
                        for c, tolerance in enumerate(tolerances, 3))
            if error > worst:
                worst, split = error, index
        if split is not None:
            keep.add(split)
            intervals.extend(((lo, split), (split, hi)))
    return [points[index] for index in sorted(keep)]


def mist_file_rows(stream):
    for raw in stream:
        if raw.startswith(b"# EEP "):
            columns = raw.decode().split()[1:]
            indices = [columns.index(name) for name in (
                "[Fe/H]_init", "log10_isochrone_age_yr", "initial_mass", "star_mass",
                "log_Teff", "log_L", "Gaia_G_EDR3", "Gaia_BP_EDR3",
                "Gaia_RP_EDR3", "2MASS_Ks", "phase",
            )]
        elif raw.strip() and not raw.startswith(b"#"):
            entries = raw.split()
            fields = [float(entries[index]) for index in indices]
            yield (*fields[:7], round(fields[7] - fields[8], 6), fields[9], int(fields[10]))


def mist_rows(path):
    yield ("feh", "log_age_yr", "initial_mass", "current_mass", "log_teff",
           "log_luminosity", "g", "bp_rp", "ks", "phase")
    seen = set()
    with tarfile.open(path, "r|xz") as archive:
        for member in archive:
            if not member.isfile() or not member.name.endswith(".iso.cmd"):
                continue
            trace = member.name.split("_feh_")[1].split("_")[0]
            if trace not in TRACES:
                continue
            seen.add(trace)
            rows = mist_file_rows(archive.extractfile(member))
            for _, phase in groupby(rows, key=lambda row: (row[1], row[-1])):
                yield from simplify_phase(list(phase))
    if seen != set(TRACES):
        raise ValueError("MIST archive is missing requested metallicity grids")


def cooling_rows(sources):
    yield ("mass", "age_gyr", "log_teff", "log_luminosity", "g", "bp_rp")
    for mass, content in sources.items():
        lines = iter(content.decode().splitlines())
        count = int(next(lines).split()[0])
        columns = next(lines).replace("log g", "log_g").split()
        for line in islice(lines, count):
            values = list(map(float, line.split()))
            temperature, bolometric, g, bp, rp, age = (
                values[columns.index(name)] for name in
                ("Teff", "Mbol", "G3", "G3_BP", "G3_RP", "Age")
            )
            if age > 0:
                yield (mass, age / 1e9, log10(temperature), (4.74 - bolometric) / 2.5,
                       g, round(bp - rp, 6))


def observed_rows(path):
    yield ("bp_rp", "absolute_g", "distance_pc", "absolute_ks", "single_km", "holdout")
    with path.open(encoding="utf-8-sig", newline="") as input_file:
        for row in csv.DictReader(input_file):
            try:
                components, parallax, g, bp, rp = (float(row[name]) for name in (
                    "#CompsOnThisRow", "Parallax (mas)", "G (mag)", "G_BP (mag)", "G_RP (mag)",
                ))
            except ValueError:
                continue
            if components == 1 and parallax >= 50 and all(map(isfinite, (parallax, g, bp, rp))):
                distance = 1000 / parallax
                modulus = 5 * log10(distance) - 5
                ks = row["Ks (mag)"]
                ks_error = row["Kserr (mag)"]
                good_ks = (ks and ks_error and not row["2MASS_contam?"].strip()
                           and isfinite(float(ks)) and 0 < float(ks_error) <= 0.10)
                single_km = (row["#CompsInThisSystem"].strip() == "1"
                             and row["SpecTypeOpt"].strip().startswith(("K", "M")))
                holdout = catalogue_holdout(row)
                yield (round(bp - rp, 4), round(g - modulus, 4), round(distance, 4),
                       round(float(ks) - modulus, 4) if good_ks else "", int(single_km), int(holdout))


def sha256_file(path):
    with path.open("rb") as input_file:
        return hashlib.file_digest(input_file, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mist", type=Path, help="Downloaded MIST UBVRIplus tarball")
    parser.add_argument("census", type=Path, help="Downloaded Kirkpatrick 20-pc Table 4 CSV")
    args = parser.parse_args()
    sources = {}
    manifest = {MIST_URL: sha256_file(args.mist), CENSUS_URL: sha256_file(args.census)}
    for mass in WD_MASSES:
        filename = str(mass) if mass == 1.334 else f"{mass:.2f}"
        url = WD_URL + filename
        with urlopen(url, timeout=20) as reply:
            sources[mass] = reply.read()
        manifest[url] = hashlib.sha256(sources[mass]).hexdigest()
    DATA.mkdir(exist_ok=True)
    compress(DATA / "mist.csv.gz", mist_rows(args.mist))
    compress(DATA / "white_dwarfs.csv.gz", cooling_rows(sources))
    compress(DATA / "observed_cmd.csv.gz", observed_rows(args.census))
    (DATA / "sources.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    main()
