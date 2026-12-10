"""Reduce CNS5 and Kirkpatrick tables to local magnitude and mass counts."""
from argparse import ArgumentParser
from collections import Counter
import csv
from hashlib import file_digest
import json
from math import isclose, log10
from pathlib import Path

from .photometry import DATA, catalogue_holdout
from .prepare_data import CENSUS_URL

CNS5_URL = "https://dc.g-vo.org/tableinfo/cns5.main"
KIRKPATRICK_MASS_URL = "https://content.cld.iop.org/journals/0067-0049/271/2/55/revision1/apjsad24e2t18_mrt.txt"
GAIA_EDGES = (10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 19.7)
KS_EDGES = (7.5, 8.5, 9.5, 10.5, 11.5, 12.5, 13.5)
COVERAGE_EDGES = (0.075, 0.1, 0.15, 0.2, 0.3, 0.45, 0.67)
HIGH_MASS_EDGES = (0.60, 0.80, 1.0, 1.5, 2.0, 4.0, 8.0)


def bin_counts(edges, magnitudes):
    return [sum(lower <= value < upper for value in magnitudes)
            for lower, upper in zip(edges, edges[1:])]


def cns5_luminosity(rows):
    g20, g25, ks20 = [], [], []
    for row in rows:
        parallax = float(row["parallax"] or 0)
        if parallax < 40:
            continue
        absolute_offset = 5 * log10(parallax) - 10
        g = float(row["g_mag_resulting"]) + absolute_offset if row["g_mag_resulting"] else None
        gr = float(row["g_rp_resulting"]) if row["g_rp_resulting"] else None
        # CNS5 Eq. 10, white dwarf cut.
        if g is not None and gr is not None and gr < 1 and g > 10 + 5 * gr:
            continue
        if g is not None:
            g25.append(g)
            if parallax >= 50:
                g20.append(g)
        if parallax >= 50 and row["k_mag"]:
            ks20.append(float(row["k_mag"]) + absolute_offset)
    return (bin_counts(GAIA_EDGES, g20), bin_counts(GAIA_EDGES, g25),
            bin_counts(KS_EDGES, ks20))


def kirkpatrick_luminosity(rows):
    ks20 = []
    masses, with_cmd = [], []
    living_masses = []
    missing_ks = Counter()
    for row in rows:
        parallax = float(row["Parallax (mas)"] or 0)
        spectral = (row["SpecTypeOpt"] or row["SpecTypeNIR"]).strip().upper()
        note = row["AdoptedInitialMassNote"].strip()
        if ((parallax < 50 and row["DefaultName"] != "Sun") or row["#CompsOnThisRow"] != "1"
                or spectral.startswith(("D", "WD")) or note.lower().startswith("wd")):
            continue
        mass = float(row["AdoptedInitialMass (Msun)"] or 0)
        living_masses.append(mass)
        if not parallax:
            continue
        good_ks = (row["Ks (mag)"] and 0 < float(row["Kserr (mag)"] or 0) <= 0.1
                   and not row["2MASS_contam?"].strip())
        if good_ks:
            absolute_ks = float(row["Ks (mag)"]) + 5 * log10(parallax) - 10
            ks20.append(absolute_ks)
        if 0.10 <= mass < 0.15 and not good_ks:
            missing_ks["estimated_mass"] += 1
            if note == "see GeneralNotes":
                missing_ks["see_general_notes"] += 1
        if not catalogue_holdout(row):
            masses.append(mass)
            if all(row[field] for field in ("G (mag)", "G_BP (mag)", "G_RP (mag)")):
                with_cmd.append(mass)
    totals = bin_counts(COVERAGE_EDGES, masses)
    measured = bin_counts(COVERAGE_EDGES, with_cmd)
    coverage = [[(lo + hi) / 2, n / total] for lo, hi, n, total in
                zip(COVERAGE_EDGES, COVERAGE_EDGES[1:], measured, totals)]
    return (bin_counts(KS_EDGES, ks20), coverage, dict(missing_ks),
            bin_counts(HIGH_MASS_EDGES, living_masses))


def kirkpatrick_mass_counts(lines):
    """Use non-overlapping Table 18 bins above its stated completeness floor."""
    tenth_counts = {}
    fine_counts = {}
    for line in lines:
        fields = line.split()
        if len(fields) != 6:
            continue
        try:
            lo, hi, count = map(float, fields[:3])
        except ValueError:
            continue
        if 0.10 <= lo and hi <= HIGH_MASS_EDGES[-1] and isclose(hi - lo, 0.10):
            tenth_counts[lo, hi] = count
        if 0.025 <= lo and hi <= 0.10 and isclose(hi - lo, 0.005):
            fine_counts[lo] = count
    if len(tenth_counts) != 79 or len(fine_counts) != 15:
        raise ValueError("Unexpected mass bins in Kirkpatrick Table 18")
    broad_counts = {band: count for band, count in tenth_counts.items()
                    if band[1] <= HIGH_MASS_EDGES[0]}
    for lo, hi in ((0.025, 0.05), (0.05, 0.075), (0.075, 0.10)):
        broad_counts[lo, hi] = round(sum(count for mass, count in fine_counts.items()
                                         if lo <= mass < hi), 1)
    for lo, hi in zip(HIGH_MASS_EDGES, HIGH_MASS_EDGES[1:]):
        broad_counts[lo, hi] = round(sum(count for (start, _), count in tenth_counts.items()
                                         if lo <= start < hi), 1)
    return [{"range": [lo, hi], "kirkpatrick": count}
            for (lo, hi), count in sorted(broad_counts.items())]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cns5", type=Path)
    parser.add_argument("kirkpatrick", type=Path)
    parser.add_argument("mass_table", type=Path)
    args = parser.parse_args()
    with args.cns5.open(newline="", encoding="utf-8-sig") as table:
        g20, g25, ks_cns5 = cns5_luminosity(csv.DictReader(table))
    with args.kirkpatrick.open(newline="", encoding="utf-8-sig") as table:
        ks_kirkpatrick, coverage, missing_ks, living = kirkpatrick_luminosity(csv.DictReader(table))
    with args.mass_table.open(encoding="utf-8") as table:
        mass_counts = kirkpatrick_mass_counts(table)
    for row, count in zip(mass_counts[-len(living):], living):
        row["kirkpatrick_living"] = count
    reference = {"g_bins": GAIA_EDGES, "ks_bins": KS_EDGES, "g_20pc_cns5": g20,
                 "g_25pc_cns5": g25, "ks_20pc_cns5": ks_cns5,
                 "ks_20pc_kirkpatrick": ks_kirkpatrick, "cmd_coverage": coverage,
                 "initial_mass_20pc": mass_counts,
                 "missing_ks_near_0p1_msun": missing_ks}
    (DATA / "luminosity_reference.json").write_text(json.dumps(reference, indent=2) + "\n",
                                                   encoding="utf-8")
    manifest = DATA / "sources.json"
    sources = json.loads(manifest.read_text(encoding="utf-8"))
    for url, path in ((CNS5_URL, args.cns5), (CENSUS_URL, args.kirkpatrick),
                      (KIRKPATRICK_MASS_URL, args.mass_table)):
        with path.open("rb") as source:
            sources[url] = file_digest(source, "sha256").hexdigest()
    manifest.write_text(json.dumps(sources, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
