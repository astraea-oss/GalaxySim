"""Extract the Herschel DEBRIS FGK photometry (Sibthorpe et al. 2018, Table A1).

Usage: python3 -m prototype.galaxy_lab.prepare_debris path/to/arXiv-1803.00072.pdf

The PDF is converted with ``pdftotext -layout``. Each value of the form ``x±y`` is assigned
to the nearest header column on its page. Rows give measured PACS 100 µm flux and its
uncertainty, the photosphere estimate S100, and the star's spectral class.
"""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

DATA = Path(__file__).with_name("data")
COLUMNS = ("MIPS24", "S24", "MIPS70", "PACS70", "S70", "PACS100", "S100", "PACS160", "S160")
# A few rows lose the ± glyph in extraction ("180 3.2"); accept a single space there too.
VALUE = re.compile(r"(-?[0-9]+(?:\.[0-9]+)?)(?:±| (?=[0-9]+\.[0-9]+(?:\s|$)))([0-9]+(?:\.[0-9]+)?)")


def parse(text):
    stars, header = [], None
    for line in text.splitlines():
        if line.lstrip().startswith("Target") and "PACS100" in line:
            header = {name: line.index(name + " /") + len(name + " / mJy") / 2 for name in COLUMNS}
            continue
        if header is None:
            continue
        match = re.match(r"^(\S+(?: [0-9A-Za-z+\-.]+)?[*∗]?)\s+([FGK])(\d{3})([A-Z])\s", line)
        if not match:
            continue
        values = {}
        for found in VALUE.finditer(line):
            centre = (found.start() + found.end()) / 2
            column = min(COLUMNS, key=lambda name: abs(header[name] - centre))
            values[column] = (float(found.group(1)), float(found.group(2)))
        if "PACS100" in values and "S100" in values:
            stars.append({"name": match.group(1).rstrip("*∗").strip(), "class": match.group(2),
                          "uns": match.group(2) + match.group(3) + match.group(4),
                          "extended": match.group(1).endswith(("*", "∗")),
                          "f100": values["PACS100"][0], "sigma_f100": values["PACS100"][1],
                          "s100": values["S100"][0], "sigma_s100": values["S100"][1]})
    return stars


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    args = parser.parse_args()
    text = subprocess.run(["pdftotext", "-layout", str(args.pdf), "-"], check=True, capture_output=True,
                          text=True).stdout
    stars = parse(text)
    result = {"source": "Sibthorpe et al. 2018, MNRAS 475, 3046, Table A1 (arXiv:1803.00072)",
              "pdf_sha256": sha256(args.pdf.read_bytes()).hexdigest(), "stars": stars}
    (DATA / "debris_reference.json").write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    counts = {c: sum(s["class"] == c for s in stars) for c in "FGK"}
    print(len(stars), counts)


if __name__ == "__main__":
    main()
