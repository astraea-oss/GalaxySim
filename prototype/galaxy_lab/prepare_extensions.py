"""Pack published BHAC15 tracks and fit empirical extensions to Gaia photometry."""
from argparse import ArgumentParser
import csv
from hashlib import blake2b, file_digest
import json
from math import log10
from pathlib import Path
import re
from statistics import median, quantiles
import tarfile

from .cool_dwarfs import interpolate
from .photometry import DATA, catalogue_holdout
from .prepare_data import CENSUS_URL

BHAC15_URL = "https://perso.ens-lyon.fr/isabelle.baraffe/BHAC15dir/"
HEJAZI_URL = "https://content.cld.iop.org/journals/1538-3881/159/1/30/revision1/"
SONORA_URL = "https://zenodo.org/records/5063476/files/evolution_and_photometery.tar.gz"


def baraffe_table(path):
    age = None
    for line in path.read_text().splitlines():
        match = re.match(r"!\s+t \(Gyr\)\s+=\s+([\d.]+)", line)
        if match:
            age = float(match[1])
        elif age is not None and line.strip() and not line.lstrip().startswith("!"):
            row = list(map(float, line.split()))
            if row[0] <= 0.15:
                yield (age, row[0]), row


def pack_tracks(infrared, gaia):
    optical = dict(baraffe_table(gaia))
    rows = []
    for key, line in baraffe_table(infrared):
        g, bp, rp = optical[key][-3:]
        rows.append([*key, round(log10(line[1]), 7), line[2], line[-1], g, round(bp-rp, 4)])
    return rows


def pack_sonora(path):
    from collections import defaultdict
    import numpy as np
    with tarfile.open(path) as archive:
        photo = archive.extractfile("photometry_tables/mag_table+0.0")
        evolution = archive.extractfile("evolution_tables/evo_tables+0.0/nc+0.0_co1.0_age")
        by_gravity = defaultdict(list)
        for line in photo.read().decode().splitlines():
            fields = line.split()
            if len(fields) == 31 and fields[0].replace(".", "", 1).isdigit():
                t, gravity = map(float, fields[:2])
                radius = float(fields[3].rstrip("*"))
                by_gravity[gravity].append((t, float(fields[15]) + 5 * log10(radius)))
        curves = {key: tuple(zip(*sorted(rows))) for key, rows in sorted(by_gravity.items())}
        rows = []
        for line in evolution.read().decode().splitlines()[1:]:
            fields = line.split()
            if len(fields) != 6:
                continue
            age, mass, log_l, t, gravity, radius = map(float, fields)
            if not 0.009 <= mass <= 0.077:
                continue
            surface_ks = np.interp(gravity, list(curves),
                                   [np.interp(t, *curve) for curve in curves.values()])
            rows.append([age, mass, round(log10(t), 7), log_l,
                         round(float(surface_ks) - 5 * log10(radius), 5)])
    if not rows:
        raise ValueError("No usable Sonora tracks")
    return rows


def faint_sample(path):
    with path.open(newline="", encoding="utf-8-sig") as table:
        for row in csv.DictReader(table):
            spectral = (row["SpecTypeOpt"] or row["SpecTypeNIR"]).strip()
            if (row["#CompsOnThisRow"].strip() != "1" or row["2MASS_contam?"].strip()
                    or not spectral.startswith(("M", "L", "T", "Y"))):
                continue
            try:
                parallax, ks, uncertainty = (float(row[field]) for field in
                    ("Parallax (mas)", "Ks (mag)", "Kserr (mag)"))
            except ValueError:
                continue
            if parallax < 50 or not 0 < uncertainty <= 0.1:
                continue
            distance = 1000 / parallax
            absolute_ks = ks + 5 - 5 * log10(distance)
            if not 8.5 <= absolute_ks < 13.5:
                continue
            try:
                g, bp, rp = (float(row[field]) for field in ("G (mag)", "G_BP (mag)", "G_RP (mag)"))
                measured = (g - ks, bp - rp)
            except ValueError:
                measured = None
            yield absolute_ks, measured, catalogue_holdout(row), distance


def fit_faint(points):
    knots = []
    for i in range(9):
        lower = 8.5 + 0.5 * i
        band = [p for p in points if lower <= p[0] < lower + 0.5 and not p[2]]
        measured = [p[1] for p in band if p[1] is not None]
        if len(measured) < 5:
            continue
        # The narrow-window median describes the observed locus. The spread is
        # applied only to plotted colours through a separate observation model.
        g, color = map(median, zip(*measured))
        knots.append([lower + 0.25, g, color, len(measured)/len(band)])
    scatter = []
    for k, _, _, fraction in knots:
        residuals = [p[1][1] - sample_axis(p[0], knots, 2)
                     for p in points if abs(p[0]-k)<0.25 and p[1] is not None and not p[2]]
        lower, _, upper = quantiles(residuals, n=4, method="inclusive")
        scatter.append([k, (upper-lower)/1.349, fraction])
    return knots, scatter


def sample_axis(x, rows, column):
    axis = tuple(row[0] for row in rows)
    return interpolate(x, axis, [r[1:] for r in rows])[column - 1]


def fixed_rows(path):
    return [line for line in path.read_text().splitlines() if line.startswith("PM_")]


def subdwarf_sample(paths):
    args = [fixed_rows(path) for path in paths]
    parallaxes = {line[:16].strip(): line[86:93].strip() for line in args[0]}
    photos = {line[:16].strip(): line for line in args[1]}
    for line in args[2]:
        name = line[:16].strip()
        try:
            photo = photos[name]
            parallax = float(parallaxes[name])
            metal = float(line[29:34])
            g, bp, rp, ks = [float(photo[a:b]) for a,b in ((28,34),(35,41),(42,48),(61,66))]
        except (KeyError, ValueError):
            continue
        if not (parallax >= 0.01 and -2.45<=metal<=-0.45 and bp<20.5 and 1.2<bp-rp<4.5):
            continue
        K = ks + 5 + 5*log10(parallax)
        if 4.3 <= K <= 9:
            split = blake2b(name.encode(), digest_size=8).digest()[0]<85
            yield (K, metal, g-ks, bp-rp, split, parallax>=0.05)


def fit_subdwarf(data):
    import numpy as np
    # Polynomial in Ks, with a linear metallicity response that varies with Ks.
    def features(k, z):
        x=k-6.5
        f=z+1
        return (1,x,x*x,f,x*f)
    train=[row for row in data if not row[4] and not row[5]]
    x=np.array([features(*row[:2]) for row in train])
    y=np.array([row[2:4] for row in train])
    for _ in range(3):
        coeff=np.linalg.lstsq(x,y,rcond=None)[0]
        err=np.abs(y-x@coeff)
        keep=np.all(err<np.maximum(0.18,3.5*np.median(err,axis=0)),axis=1)
        if np.all(keep):
            break
        x,y=x[keep],y[keep]
    coeff=np.linalg.lstsq(x,y,rcond=None)[0]
    check=[row for row in data if row[4] and not row[5]]
    errors=np.array([features(*row[:2]) for row in check])@coeff-np.array([row[2:4] for row in check])
    return {"coefficients":coeff.T.tolist(), "train":len(x), "holdout":len(check),
            "median_absolute_error":np.median(np.abs(errors),axis=0).tolist()}


def main():
    parser=ArgumentParser(description=__doc__)
    for field in ("infrared","gaia","census","astrometry","photometry","spectroscopy","sonora"):
        parser.add_argument(field,type=Path)
    args=parser.parse_args()
    faint=list(faint_sample(args.census))
    faint_knots, scatter=fit_faint(faint)
    wing=list(subdwarf_sample((args.astrometry,args.photometry,args.spectroscopy)))
    result={"tracks":pack_tracks(args.infrared,args.gaia), "sonora":pack_sonora(args.sonora),
            "faint_knots":faint_knots,
            "faint_scatter":scatter, "subdwarf_fit":fit_subdwarf(wing)}
    (DATA/"cool_dwarfs.json").write_text(json.dumps(result,separators=(",",":"))+"\n")
    manifest_path = DATA / "sources.json"
    sources = json.loads(manifest_path.read_text(encoding="utf-8"))
    for url, path in (
        (BHAC15_URL + "BHAC15_iso.2mass", args.infrared),
        (BHAC15_URL + "BHAC15_iso.GAIA", args.gaia),
        (CENSUS_URL, args.census),
        (HEJAZI_URL + "ajab563ct3_mrt.txt", args.astrometry),
        (HEJAZI_URL + "ajab563ct4_mrt.txt", args.photometry),
        (HEJAZI_URL + "ajab563ct8_mrt.txt", args.spectroscopy),
        (SONORA_URL, args.sonora),
    ):
        with path.open("rb") as source:
            sources[url] = file_digest(source, "sha256").hexdigest()
    manifest_path.write_text(json.dumps(sources, indent=2) + "\n", encoding="utf-8")
    print(result["subdwarf_fit"])
    print(faint_knots)


if __name__=="__main__":
    main()
