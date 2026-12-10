"""Aggregate MPAS default WPS geogrid classes directly onto the RLL cells."""
import json
from pathlib import Path
import re
import tarfile

import numpy as np

from .regrid import angular_area, overlap
from .sources import sha256
from .surface_params import ALBEDO, GVF, LAI
from .tiling import CLASSES, Grid

TILE = re.compile(r"(\d{5})-(\d{5})\.(\d{5})-(\d{5})")
DX = 1 / 120


def votes(path, grid, nclasses, water):
    result = np.zeros((nclasses + 1, *grid.shape), dtype="f8")
    pixels = 0
    metadata = None
    seen = set()
    with tarfile.open(path, "r|bz2") as archive:
        for member in archive:
            filename = Path(member.name).name
            if filename == "index":
                with archive.extractfile(member) as entry:
                    metadata = dict(line.split("=", 1) for line in entry.read().decode().splitlines() if "=" in line)
            match = TILE.fullmatch(filename)
            if not match or not member.isfile():
                continue
            if filename in seen:
                raise ValueError(f"Duplicate WPS tile {filename}")
            seen.add(filename)
            x0, x1, y0, y1 = map(int, match.groups())
            x = -180 + np.arange(x0 - 1, x1 + 1) * DX
            y = -90 + np.arange(y0 - 1, y1 + 1) * DX
            if x[-1] <= grid.x[0] or x[0] >= grid.x[-1] or y[-1] <= grid.y[0] or y[0] >= grid.y[-1]:
                continue
            a, b = np.searchsorted(grid.x, (x[0], x[-1]), side="right")
            c, d = np.searchsorted(grid.y, (y[0], y[-1]), side="right")
            cols = slice(max(0, a - 1), min(grid.shape[1], b))
            rows = slice(max(0, c - 1), min(grid.shape[0], d))
            with archive.extractfile(member) as entry:
                values = np.frombuffer(entry.read(), dtype="u1").reshape(y1 - y0 + 1, x1 - x0 + 1)
            if values.max() > nclasses:
                raise ValueError(f"Invalid WPS category in {filename}")
            wx = overlap(x, grid.x[cols.start:cols.stop + 1])
            wy = overlap(y, grid.y[rows.start:rows.stop + 1], latitude=True)
            for category in np.unique(values):
                result[category, rows, cols] += (wx @ (wy @ (values == category)).T).T
            pixels += values.size
    expected = {"projection": "regular_ll", "type": "categorical", "wordsize": "1",
                "tile_x": "1200", "tile_y": "1200", "tile_z": "1",
                "category_min": "1", "category_max": str(nclasses)}
    if not metadata or any(metadata.get(key) != val for key, val in expected.items()):
        raise ValueError(f"Unexpected WPS index in {path}")
    np.testing.assert_allclose(
        [float(metadata[k]) for k in ("known_lat", "known_lon", "dx", "dy")],
        [-90 + DX / 2, -180 + DX / 2, DX, DX], atol=1e-5, rtol=0)
    if not pixels:
        raise ValueError(f"No WPS data overlap {path}")
    area = angular_area(grid)
    tiled = result.sum(axis=0) / area
    if tiled.max() > 1 + 1e-7:
        raise ValueError(f"WPS tile overlap in {path}")
    coverage = result[1:].sum(axis=0) / area
    result[water] += result[0] + np.maximum(area - result.sum(axis=0), 0)
    result[0] = 0
    return result, coverage.clip(0, 1)


def compare(cache, grid, cci_veg, original_soil):
    manifest = json.loads((cache / "manifest.json").read_text())
    for source in manifest.values():
        if sha256(source["path"]) != source["sha256"]:
            raise ValueError(f"Unverified MPAS source {source['path']}")
    soil, soil_coverage = votes(manifest["soiltype"]["path"], grid, 16, 14)
    cover, veg_coverage = votes(manifest["landtype"]["path"], grid, 20, 17)
    mpas_veg = cover[1:].argmax(axis=0) + 1
    mpas_soil = soil[1:].argmax(axis=0) + 1
    mpas_soil[mpas_veg == 15] = 16
    # MPAS reconciles a water classification in either input as water.
    mpas_water = (mpas_veg == 17) | (mpas_soil == 14)
    mpas_veg[mpas_water], mpas_soil[mpas_water] = 17, 14

    land = cci_veg != 17
    ice = cci_veg == 15
    soil[0] = soil[14] = soil[16] = 0
    has_soil = soil.max(axis=0) > 0
    matched_soil = np.where(has_soil, soil.argmax(axis=0), original_soil).astype("i4")
    matched_soil[ice] = 16
    matched_soil[~land] = 14

    cci_and_mpas_land = land & ~mpas_water
    area = angular_area(grid)
    def agreement(match, domain):
        return {"cells_compared": int(domain.sum()), "cells_agree": int((match & domain).sum()),
                "area_agreement_percent": float(np.sum(area[match & domain]) / np.sum(area[domain]) * 100)}

    matrix = np.bincount((cci_veg[cci_and_mpas_land] * 21 + mpas_veg[cci_and_mpas_land]).ravel(),
                         minlength=21**2).reshape(21, 21)
    forest = cci_and_mpas_land & ((cci_veg <= 5) | (mpas_veg <= 5))
    forest_north = forest & (grid.lat[:, None] >= 50)
    forest_presence_match = (cci_veg <= 5) == (mpas_veg <= 5)
    report = {
        "land_water_agreement": agreement(land == ~mpas_water, np.ones(grid.shape, dtype=bool)),
        "land_cover_agreement_joint_land": agreement(cci_veg == mpas_veg, cci_and_mpas_land),
        "forest_agreement_joint_land": agreement(cci_veg == mpas_veg, forest),
        "forest_agreement_north_of_50N": agreement(cci_veg == mpas_veg, forest_north),
        "forest_presence_agreement_where_either_has_forest": agreement(forest_presence_match, forest),
        "soil_category_agreement_joint_land": agreement(matched_soil == mpas_soil, cci_and_mpas_land),
        "soil_cells_without_local_wps_nonwater_nonice_donor": int((land & ~ice & ~has_soil).sum()),
        "remapping": "Spherical area voting on RLL; absent or unknown WPS source treated as water for comparison",
        "cci_mpas_joint_land_confusion_rows_cci_columns_mpas": matrix.tolist(),
        "mpas_source_urls": {field: source["url"] for field, source in manifest.items()},
    }
    # Reuse the project's documented parameter groups for the MPAS-cover
    # sensitivity file. Its vegetation version uses WPS fractions as weights.
    groups = np.array([10,10,10,10,10,20,20,20,30,30,90,40,50,40,70,60,80,100,100,60])
    indices = np.searchsorted(CLASSES, groups)
    fractions = cover[1:] / area
    prototypes = {name: np.einsum("c,cij->ij", table[indices], fractions)
                  for name, table in (("albedo", ALBEDO), ("gvf", GVF), ("lai", LAI))}
    return matched_soil, {
        "vegtype_mpas": mpas_veg, "soiltype_mpas": mpas_soil,
        "mpas_soil_tile_coverage": soil_coverage, "mpas_veg_tile_coverage": veg_coverage,
    }, report, prototypes
