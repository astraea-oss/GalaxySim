"""Reduce the public Khanna red-clump catalogue and published selection grids."""
from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from pathlib import Path
import pickle

import numpy as np
from numpy._core.multiarray import _reconstruct, scalar

from .stellar import DATA

GRID_SHAPE = (80, 36, 16)
REFERENCE_URL = "https://arxiv.org/html/2410.22036v3"
CATALOGUE_URL = "https://doi.org/10.26093/cds/vizier/bc-nx/lcha"
GRID_URL = "https://github.com/shouryakhanna/RedClumpSF_fit-demo/tree/main/rcdemo/selfuncdir"
SELECTION_HASHES = (
    "d1f37d40ed15dd9e0b07bd5399bc704438f46e664f6943d0e1d3c38b60f0dd4c",
    "a2fa794cb113347fd2ce973f460ea4159b43029f8051ab9b1a212dfb9191899e",
)
SOLAR_RADIUS_KPC = 8.275
RADIUS_START = 7
RADIUS_STOP = 16


class NumericGridReader(pickle.Unpickler):
    """Read the array-only published grids without importing remote classes."""

    def find_class(self, module, name):
        allowed = {
            ("numpy", "ndarray"): np.ndarray,
            ("numpy", "dtype"): np.dtype,
            ("numpy.core.multiarray", "_reconstruct"): _reconstruct,
            ("numpy.core.multiarray", "scalar"): scalar,
        }
        if (module, name) not in allowed:
            raise pickle.UnpicklingError(f"Unexpected grid type {module}.{name}")
        return allowed[module, name]


def selection_grid(path, checksum):
    with path.open("rb") as stream:
        if sha256(stream.read()).hexdigest() != checksum:
            raise ValueError(f"Published grid checksum differs for {path}")
        stream.seek(0)
        grid = NumericGridReader(stream).load()
    completeness = (grid["sf"] * grid["globsf_avg"] * grid["subsf_avg"]).reshape(GRID_SHAPE)
    if np.any((completeness < 0) | (completeness > 1)):
        raise ValueError("Selection grid has invalid completeness")
    return np.where(np.isnan(completeness), -1.0, completeness)


def counts_grid(directory):
    counts = np.zeros(GRID_SHAPE, dtype=np.int64)
    errors = []
    edges = (np.linspace(0, 20, 81), np.linspace(0, 360, 37), np.linspace(-2, 2, 17))
    for lo in range(0, 360, 10):
        path = directory / f"catalog_{lo:03}.tsv"
        with path.open(encoding="utf-8") as stream:
            data = np.loadtxt((line for line in stream if line.lstrip()[:1].isdigit()), delimiter="\t", ndmin=2)
        lon, lat, g, distance, uncertainty = data.T
        if len(data) >= 1_000_000 or not np.all((lon >= lo) & (lon < lo + 10)):
            raise ValueError(f"Unexpected or truncated longitude slice {path}")
        if np.any(g >= 17.5):
            raise ValueError(f"G < 17.5 cut missing from {path}")
        lon, lat = np.radians(lon), np.radians(lat)
        plane = distance * np.cos(lat)
        x, y = plane * np.cos(lon) - SOLAR_RADIUS_KPC, plane * np.sin(lon)
        z = distance * np.sin(lat)
        radius = np.hypot(x, y)
        azimuth = np.degrees(np.arctan2(y, x)) % 360
        counts += np.histogramdd((radius, azimuth, z), bins=edges)[0].astype(np.int64)
        use = (radius >= 9) & (radius < 14) & (np.abs(z) < 2) & (distance > 0)
        errors.append((uncertainty / distance)[use])
    return counts, float(np.median(np.concatenate(errors)))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("catalogue_directory", type=Path)
    parser.add_argument("selection", type=Path)
    parser.add_argument("alternate_selection", type=Path)
    parser.add_argument("--output", type=Path, default=DATA / "outer_red_clump.json.gz")
    args = parser.parse_args()
    masks = [selection_grid(file, checksum) for file, checksum in zip(
        (args.selection, args.alternate_selection), SELECTION_HASHES, strict=True)]
    counts, error = counts_grid(args.catalogue_directory)
    cut = slice(RADIUS_START * 4, RADIUS_STOP * 4)
    data = {
        "publication": REFERENCE_URL, "catalogue": CATALOGUE_URL, "selection_source": GRID_URL,
        "fractional_distance_error": round(error, 5),
        "solar_radius_kpc": SOLAR_RADIUS_KPC, "radius_start_kpc": RADIUS_START,
        "shape": counts[cut].shape,
        "cells": list(zip(counts[cut].ravel().tolist(), *(np.round(grid[cut].ravel(), 5).tolist()
                            for grid in masks), strict=True)),
    }
    with gzip.open(args.output, "wt", encoding="utf-8") as stream:
        json.dump(data, stream, separators=(",", ":"))
    print(f"{args.output} · {counts[cut].sum():,} catalogue stars")


if __name__ == "__main__":
    main()
