"""Pack the 20–40 pc white-dwarf shell from O'Brien et al. Table A1."""
from argparse import ArgumentParser
from collections import Counter
import csv
from hashlib import file_digest
import json
from math import cos, radians, sin
from pathlib import Path

from .expansion import (HOT_WHITE_DWARF_K, NORTH_CAP_SIN_LATITUDE, REMNANT_RANGE,
                        count_remnant, remnant_summary)
from .stellar import DATA

OBRIEN_URL = "https://cygnus.astro.warwick.ac.uk/phrtxn/TableA1_full_sample.csv"
KILIC_URL = "https://content.cld.iop.org/journals/0004-637X/979/2/157/revision1/apjad9bb3t2_mrt.txt"
ASTROMETRY_URL = "https://dc.g-vo.org/tableinfo/gaia.dr3lite"

# Lutsenko et al. (2025), Table 1, including their companion correction
# for stars above 0.2 solar masses. Propagate the dominant reported error.
MASS_DENSITY_100PC = {
    "living_above_0p2": {"estimate": 0.0284, "range": [0.0224, 0.0404]},
    "white_dwarfs": {"estimate": 0.00269, "range": [0.00260, 0.00278]},
}


def white_dwarf_shell(rows):
    lower, upper = REMNANT_RANGE
    confirmed = 0
    masses, uncorrected_masses = [], []
    for row in rows:
        if not 25 <= float(row["parallax"]) < 50:
            continue
        confirmed += 1
        mass = row["corrected_mass"].strip()
        if mass:
            masses.append(float(mass))
            uncorrected = row["gaia_mass"].strip()
            if uncorrected:
                uncorrected_masses.append(float(uncorrected))
    return {"radius_range_pc": [20, 40], "mass_range": [lower, upper],
            "census": {"confirmed": confirmed, "total": len(masses),
                       "in_range": sum(lower <= mass < upper for mass in masses),
                       "above_range": sum(mass >= upper for mass in masses)},
            "census_uncorrected": {"total": len(uncorrected_masses),
                                   "in_range": sum(lower <= mass < upper for mass in uncorrected_masses),
                                   "above_range": sum(mass >= upper for mass in uncorrected_masses)}}


def kilic_hot_white_dwarfs(parameters, astrometry):
    catalogue = {row["source_id"]: row for row in astrometry}
    counts = Counter()
    pole_ra, pole_dec = map(radians, (192.85948, 27.12825))
    for line in parameters:
        fields = line.split()
        if len(fields) != 12 or fields[2:4] != ["DA", "H"]:
            continue
        row = catalogue.get(fields[1])
        if row is None or not 10 <= float(row["parallax"] or 0) < 25:
            continue
        temperature, mass = float(fields[5]), float(fields[7])
        ra, dec = map(radians, (float(row["ra"]), float(row["dec"])))
        latitude_sine = sin(dec) * sin(pole_dec) + cos(dec) * cos(pole_dec) * cos(ra - pole_ra)
        if temperature >= HOT_WHITE_DWARF_K and latitude_sine > NORTH_CAP_SIN_LATITUDE:
            count_remnant(counts, mass)
    return {"radius_range_pc": [40, 100], "temperature_min_k": HOT_WHITE_DWARF_K,
            "galactic_latitude_min_deg": 30, "census": remnant_summary(counts)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", type=Path)
    parser.add_argument("--kilic", type=Path, nargs=2, metavar=("TABLE2", "GAIA_ASTROMETRY"))
    args = parser.parse_args()
    with args.catalogue.open(newline="", encoding="utf-8-sig") as table:
        shell = white_dwarf_shell(csv.DictReader(table))
    reference = {"white_dwarf_shell": shell, "mass_density_100pc": MASS_DENSITY_100PC}
    destination = DATA / "expanded_reference.json"
    inputs = [(OBRIEN_URL, args.catalogue)]
    if args.kilic:
        parameters, astrometry = args.kilic
        with (parameters.open(encoding="utf-8-sig") as table,
              astrometry.open(newline="", encoding="utf-8-sig") as stars):
            reference["hot_white_dwarfs_40_100pc"] = kilic_hot_white_dwarfs(table, csv.DictReader(stars))
        inputs.extend(((KILIC_URL, parameters), (ASTROMETRY_URL, astrometry)))
    elif destination.exists():
        previous = json.loads(destination.read_text(encoding="utf-8"))
        if "hot_white_dwarfs_40_100pc" in previous:
            reference["hot_white_dwarfs_40_100pc"] = previous["hot_white_dwarfs_40_100pc"]
    destination.write_text(json.dumps(reference, indent=2) + "\n", encoding="utf-8")
    manifest = DATA / "sources.json"
    sources = json.loads(manifest.read_text(encoding="utf-8"))
    for url, path in inputs:
        with path.open("rb") as source:
            sources[url] = file_digest(source, "sha256").hexdigest()
    manifest.write_text(json.dumps(sources, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
