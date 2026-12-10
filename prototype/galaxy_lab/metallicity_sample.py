"""Prepare and fit the spectroscopic metallicity cross-check for Gaia photometry."""
from argparse import ArgumentParser
import csv
from hashlib import sha256
from math import log10
from pathlib import Path
from statistics import mean, stdev
from urllib.request import urlopen

from .photometry import DATA, catalogue_holdout

CARMENES_URL = (
    "https://raw.githubusercontent.com/ccifuentesr/CARMENES-V/"
    "9c3badabaebab95f42cb27e99206af1fa4e36acc/cif20.Mother.v01.csv"
)
QUALITY_FLAGS = ("Bool_young", "Bool_dphot", "Bool_contam", "Bool_RUWE", "Bool_excess",
                 "Qf_Ks", "Qf_BP", "Qf_RP", "Qf_GG")


def reduce_catalogue(lines, training_ids):
    for row in csv.DictReader(lines):
        source = row["FeH_lit_ref"]
        if (source not in ("APOGEE", "Man15", "Man19") or row["Binarity"] in ("Known", "New")
                or not row["SpType"].strip().startswith("M")
                or any(row[key] != "false" for key in QUALITY_FLAGS)):
            continue
        try:
            feh, error, bp, rp, g, ks, distance = (float(row[key]) for key in (
                "FeH_lit", "eFeH_lit", "BP_mag", "RP_mag", "GG_mag", "Ks_mag", "d_pc"))
        except ValueError:
            continue
        if not (0 < distance <= 50 and -0.6 <= feh <= 0.4 and 0 < error <= 0.12):
            continue
        absolute_ks = ks + 5 - 5 * log10(distance)
        if 5.5 <= absolute_ks < 8.5:
            identifier = row["Karmn"].strip()
            fit = (source == "APOGEE"
                   and (distance > 20.5 or (distance <= 20 and identifier in training_ids)))
            yield (identifier, source, distance, absolute_ks, feh, g - ks, bp - rp, int(fit))


def orthogonal_residual(values, axis):
    scale = sum(a * v for a, v in zip(axis, values)) / sum(a * a for a in axis)
    return [v - scale * a for a, v in zip(axis, values)]


def response(rows, *, quadratic):
    """Fit G−Ks and BP−RP per dex after removing a smooth Ks trend."""
    ks, feh, g, color = (list(column) for column in zip(*rows))
    x = [v - mean(ks) for v in ks]
    metal = orthogonal_residual([v - mean(feh) for v in feh], x)
    if quadratic:
        square = [v**2 for v in x]
        square = orthogonal_residual([v - mean(square) for v in square], x)
        metal = orthogonal_residual(metal, square)
    return [sum(m * y for m, y in zip(metal, values)) / sum(m * m for m in metal)
            for values in (g, color)]


def observed_response():
    with (DATA / "metallicity_sample.csv").open(newline="", encoding="utf-8") as table:
        catalogue = list(csv.DictReader(table))
    result = {}
    for label in ("apogee_fit", "apogee_nearby_check", "mann_check"):
        rows = []
        for star in catalogue:
            distance = float(star["distance_pc"])
            if label == "apogee_fit":
                include = star["fit"] == "1"
            elif label == "apogee_nearby_check":
                include = star["source"] == "APOGEE" and distance <= 20 and star["fit"] == "0"
            else:
                include = star["source"] != "APOGEE"
            if include:
                rows.append(tuple(float(star[key]) for key in ("ks", "feh", "g_minus_ks", "bp_rp")))
        result[label] = {"count": len(rows), "feh_stdev": stdev(row[1] for row in rows),
                         "slopes": response(rows, quadratic=True)}
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("census", type=Path, help="Kirkpatrick 20-pc Table 4 CSV for the training split")
    parser.add_argument("--input", type=Path, help="Local copy of Cifuentes table")
    args = parser.parse_args()
    if args.input:
        content = args.input.read_bytes()
    else:
        with urlopen(CARMENES_URL, timeout=30) as source:
            content = source.read()
    with args.census.open(newline="", encoding="utf-8-sig") as table:
        training_ids = {row["Karmn"].strip().removeprefix("Karmn ") for row in csv.DictReader(table)
                        if row["Karmn"].strip() and row["#CompsInThisSystem"].strip() == "1"
                        and not catalogue_holdout(row)}
    with (DATA / "metallicity_sample.csv").open("w", newline="", encoding="utf-8") as table:
        writer = csv.writer(table, lineterminator="\n")
        writer.writerow(("id", "source", "distance_pc", "ks", "feh", "g_minus_ks", "bp_rp", "fit"))
        writer.writerows(reduce_catalogue(content.decode("utf-8-sig").splitlines(), training_ids))
    print(f"CARMENES source SHA-256 {sha256(content).hexdigest()}")


if __name__ == "__main__":
    main()
