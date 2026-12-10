"""Set enclosed model water bodies to the lowest model level on their shores."""
import csv
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from netCDF4 import Dataset
import numpy as np
from osgeo import gdal, ogr
from scipy import ndimage

from .grads import write_ctl
from .sources import save_json, sha256
from .vvmex_rll import load_grid, validate


INITIALIZER = "https://github.com/Aaron-Hsieh-0129/VVMex/blob/main/src/core/initialization/Initializer.cpp"
SITES = {
    "Antarctica": (178.242, -84.889),
    "Nam Co": (90.46875, 30.6575520833),
    "Siling Co": (88.9453125, 31.875),
}
NEIGHBORS = ((1, 1), (1, -1), (0, 1), (0, -1))
MISSING = np.iinfo("i4").max


def shifted(field, axis, step, wall):
    values = np.roll(field, step, axis)
    if axis == 0:
        values[0 if step == 1 else -1] = wall
    return values


def surrounding_minimum(field):
    return np.minimum.reduce([shifted(field, axis, step, MISSING) for axis, step in NEIGHBORS])


def latitude_wall_gaps(topo):
    edge = topo[[0, -1]]
    west, east = np.roll(edge, 1, axis=1), np.roll(edge, -1, axis=1)
    return (edge > 0) & (edge < west) & (edge < east), west, east


def water_components(water):
    labels, count = ndimage.label(water)
    parent = np.arange(count + 1)

    def root(label):
        while parent[label] != label:
            label = parent[label]
        return label

    for west, east in zip(labels[:, 0], labels[:, -1]):
        if west and east:
            parent[root(east)] = root(west)
    roots = np.array([root(label) for label in range(count + 1)])
    return roots[labels]


def coastline_envelope(directory, grid, bounds):
    gdal.UseExceptions()
    west, south, east, north = bounds
    ny, nx = grid.shape
    raster = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Byte)
    raster.SetGeoTransform((west, (east - west) / nx, 0, north, 0, (south - north) / ny))
    # Include grounded ice so gaps in the ice-front polygon do not mark it as ocean.
    for level in (1, 5, 6):
        path = directory / "GSHHS_shp" / "f" / f"GSHHS_f_L{level}.shp"
        with ogr.Open(str(path)) as source:
            layer = source.GetLayer()
            raster.SetSpatialRef(layer.GetSpatialRef())
            if gdal.RasterizeLayer(raster, [1], layer, burn_values=[1]) != 0:
                raise ValueError(f"Cannot rasterize coastline {path}")
    return raster.ReadAsArray()[::-1].astype(bool)


def raise_water(topo, land, envelope, floor):
    labels = water_components(~land)
    cells = np.bincount(labels.ravel())
    if len(cells) < 2:
        raise ValueError("Global terrain has no water cells")
    marine_cells = np.bincount(labels[~envelope], minlength=len(cells))
    marine = (2 * marine_cells >= cells) & (cells > 0)
    marine[0] = False
    main_ocean = 1 + cells[1:].argmax()
    if not marine[main_ocean]:
        raise ValueError("Largest connected water body is not identified as ocean")
    inland = (cells > 0) & ~marine
    inland[0] = False
    # Retain the pre-existing isolated coastal pockets where the coarse grid closes the outlet.
    coastal_pockets = (cells == 1) & marine & (np.bincount(
        labels[(~land) & (topo > 0)], minlength=len(cells)) > 0)
    inland |= coastal_pockets

    level = np.full(len(cells), MISSING, dtype="i4")
    for axis, step in NEIGHBORS:
        neighbor = shifted(labels, axis, step, 0)[land]
        np.minimum.at(level, neighbor, topo[land])
    if np.any(level[inland] == MISSING):
        raise ValueError("An enclosed water body has no adjacent land elevation")
    level[~inland] = 0
    level[inland] = np.maximum(level[inland], floor)
    raised = np.where(land, topo, level[labels])
    return raised, inland[labels], {
        "inland_water_bodies": int(inland.sum()),
        "inland_water_cells": int(cells[inland].sum()),
        "main_ocean_cells": int(cells[main_ocean]),
        "disconnected_marine_water_cells": int(cells[marine & ~coastal_pockets].sum() - cells[main_ocean]),
        "previously_raised_isolated_coastal_cells": int(coastal_pockets.sum()),
        "water_cells_with_changed_topo": int(np.count_nonzero(raised != topo)),
    }


def staggered_checks(topo, grid, zup, halo, inland, ds=None):
    effective = np.maximum(topo, halo - 1)
    u = np.maximum(effective, np.roll(effective, -1, axis=1))
    v = np.maximum(effective[:-1], effective[1:])
    # The V faces normal to the latitude walls are closed and are omitted here.
    fields = (
        ("topou", u, inland | np.roll(inland, -1, axis=1), grid.lon + 180 / u.shape[1], grid.lat),
        ("topov", v, inland[:-1] | inland[1:], grid.lon, (grid.lat[:-1] + grid.lat[1:]) / 2),
    )
    result = {}
    rows = []
    for name, values, lake_face, lon, lat in fields:
        rim = surrounding_minimum(values)
        holes = values < rim
        singleton_layers = 0
        mismatches = 0
        if ds is not None:
            for k in range(len(zup)):
                air = np.asarray(ds["mask"][k], dtype=bool)
                active = air & np.roll(air, -1, axis=1) if name == "topou" else air[:-1] & air[1:]
                mismatches += np.count_nonzero(active != (k >= np.maximum(1, values - halo + 1)))
                adjacent_air = [shifted(active, axis, step, False) for axis, step in NEIGHBORS]
                singleton_layers += np.count_nonzero(active & ~np.logical_or.reduce(adjacent_air))
        points = []
        for j, i in zip(*np.nonzero(holes)):
            points.append({
                "field": name, "longitude_deg": float(lon[i]), "latitude_deg": float(lat[j]),
                "center_index": int(values[j, i]), "lowest_neighbor_index": int(rim[j, i]),
                "depth_in_levels": int(rim[j, i] - values[j, i]),
                "depth_m": float(zup[rim[j, i] - halo + 1] - zup[values[j, i] - halo + 1]),
            })
        sites = {}
        for site, (x, y) in SITES.items():
            dx = abs((lon - x + 180) % 360 - 180)
            dy = abs(lat - y)
            j, i = dy.argmin(), dx.argmin()
            sites[site] = {"center_index": int(values[j, i]), "lowest_neighbor_index": int(rim[j, i]),
                           "is_depression": bool(holes[j, i]),
                           "depressions_within_one_degree_box": int(holes[np.ix_(dy <= 1, dx <= 1)].sum())}
        result[name] = {
            "active_shape": list(values.shape), "single_face_depressions": int(holes.sum()),
            "inland_water_face_depressions": int((holes & lake_face).sum()),
            "sea_level_depressions": int((holes & (values == halo - 1)).sum()),
            "south_adjacent_depressions": int(holes[0].sum()),
            "north_adjacent_depressions": int(holes[-1].sum()),
            "first_or_last_longitude_column_depressions": int(holes[:, [0, -1]].sum()),
            "sites": sites,
            "deepest": sorted(points, key=lambda point: -point["depth_m"])[:3],
        }
        if ds is not None:
            result[name].update({
                "horizontal_singleton_mask_voxels": int(singleton_layers),
                "height_vs_face_mask_mismatches": int(mismatches),
            })
        rows.extend(points)
    return result, rows


def depression_locations(points):
    return {(point["field"], point["longitude_deg"], point["latitude_deg"]) for point in points}


def apply(config, verify=False, *, mpas_land=False):
    output = Path(config["storage"]["output_dir"])
    target = output / ("rll_global_annual_soil_mpas_land.nc" if mpas_land else "rll_global.nc")
    backup = target.with_stem(target.stem + "_pre_lake_terrain")
    boundary_backup = target.with_stem(target.stem + "_pre_boundary_terrain")
    validation_path = target.with_suffix(".validation.json")
    current_hash = sha256(target)
    model, grid, zup = load_grid(config["model_config"])
    horizontal = model["grid"]["horizontal"]
    halo = horizontal["n_halo_cells"]
    if horizontal["topology"] != {"q1": "periodic", "q2": "bounded"} or config["region"]["bounds"][::2] != [-180, 180]:
        raise ValueError("Shoreline lake terrain requires global longitude and latitude walls")
    with Dataset(target) as ds:
        current_topo = np.asarray(ds["topo"][:], dtype="i4")
        land = np.asarray(ds["sea_land_ice_mask"][:]) == 1
        terrain_report = json.loads(ds.terrain_qa)
        applied = ds.inland_water_terrain_policy == "shoreline_lakes"
        before_hash = ds.lake_terrain_original_sha256 if applied else current_hash
    topo = current_topo
    if applied:
        if sha256(backup) != before_hash:
            raise ValueError("Pre-lake terrain backup differs from the recorded baseline")
        with Dataset(backup) as previous:
            topo = np.asarray(previous["topo"][:], dtype="i4")
            np.testing.assert_array_equal(previous["sea_land_ice_mask"][:] == 1, land)
    previous_inland = (~land) & (topo > 0)

    settings = config["lake_terrain"]
    coastline = Path(settings["coastline_dir"])
    envelope = coastline_envelope(coastline, grid, config["region"]["bounds"])
    lake_topo, inland, lake_report = raise_water(topo, land, envelope, max(2, halo))
    raised = lake_topo
    boundary_report = None
    if settings.get("fill_latitude_wall_gaps", False):
        gaps, west, east = latitude_wall_gaps(lake_topo)
        raised = lake_topo.copy()
        raised[[0, -1]] = np.where(gaps, np.maximum(west, east), lake_topo[[0, -1]])
        remaining_gaps, _, _ = latitude_wall_gaps(raised)
        boundary_report = {
            "rule": "Positive edge-row topo strictly below both longitude neighbors is set to their maximum.",
            "south_cells_changed": int(gaps[0].sum()),
            "north_cells_changed": int(gaps[1].sum()),
            "south_gaps_remaining": int(remaining_gaps[0].sum()),
            "north_gaps_remaining": int(remaining_gaps[1].sum()),
            "cells": [],
        }
        for edge, i in zip(*np.nonzero(gaps)):
            j = 0 if edge == 0 else len(grid.lat) - 1
            old_idx, new_idx = int(lake_topo[j, i]), int(raised[j, i])
            boundary_report["cells"].append({
                "longitude_deg": float(grid.lon[i]), "latitude_deg": float(grid.lat[j]),
                "topo_before": old_idx, "west_topo": int(west[edge, i]), "east_topo": int(east[edge, i]),
                "topo_after": new_idx, "height_before_m": float(zup[old_idx - halo + 1]),
                "height_after_m": float(zup[new_idx - halo + 1]),
            })
    needs_write = not applied or not np.array_equal(current_topo, raised)
    if applied:
        expected = lake_topo if needs_write else raised
        np.testing.assert_array_equal(current_topo, expected, err_msg="Previously applied lake terrain")
    if np.any(raised[~(land | inland)] != 0) or np.any(raised[land | inland] < max(2, halo)):
        raise ValueError("Expected sea topo 0 and topo >= 2 on land and enclosed water")
    scalar_holes = raised < surrounding_minimum(raised)
    if scalar_holes.any():
        raise ValueError("A single-cell terrain depression remains, including at the latitude walls")
    blocked = np.maximum(1, raised - halo + 1)
    height = np.where(raised > 0, zup[blocked] / 1000, 0)

    previous_fields, previous_depressions = staggered_checks(topo, grid, zup, halo, inland)
    x, y = SITES["Antarctica"]
    j, i = abs(grid.lat - y).argmin(), abs(grid.lon - x).argmin()
    with Dataset(output / "surface_global.nc") as surface:
        physical_height = float(surface["elevation_land_mean_m"][j, i])
    lake_report.update({
        "coastline": str(coastline), "previous_raised_water_cells": int(previous_inland.sum()),
        "antarctica": {
            "longitude_deg": float(grid.lon[i]), "latitude_deg": float(grid.lat[j]),
            "land": bool(land[j, i]), "topo_before": int(topo[j, i]), "topo_after": int(raised[j, i]),
            "model_height_m": float(height[j, i] * 1000), "physical_height_m": physical_height,
            "west_topo": int(raised[j, i - 1]), "east_topo": int(raised[j, (i + 1) % len(grid.lon)]),
            "north_topo": int(raised[j + 1, i]), "scalar_depression": bool(scalar_holes[j, i]),
        },
    })
    terrain_report.update({
        "inland_water_terrain_policy": "shoreline_lakes",
        "inland_water_terrain_cells": int(inland.sum()),
        "inland_water_max_model_height_m": float(height[inland].max(initial=0) * 1000),
        "shoreline_lakes": lake_report,
    })
    if boundary_report is not None:
        terrain_report["latitude_wall_gaps"] = boundary_report

    with TemporaryDirectory(prefix=".rll-lake-", dir=output) as stage:
        path = Path(stage)
        staged = path / target.name if needs_write else target
        if needs_write:
            shutil.copyfile(target, staged)
            with Dataset(staged, "r+") as ds:
                ds["topo"][:] = raised
                ds["height"][:] = height
                for k in range(len(zup)):
                    ds["mask"][k] = k >= blocked
                ds.terrain_qa = json.dumps(terrain_report)
                ds.inland_water_terrain_policy = "shoreline_lakes"
                ds.lake_terrain_original_sha256 = before_hash
                if not applied:
                    ds.history += "\nSet enclosed water terrain to the lowest adjacent model shore level."
                if boundary_report and boundary_report["cells"]:
                    ds.history += "\nFilled isolated latitude wall gaps to the higher longitude neighbor."
                    if applied:
                        ds.boundary_terrain_original_sha256 = current_hash

        report = json.loads(validation_path.read_text())
        if report.pop("reference_sst_topography_and_mask_exact", False):
            report["reference_sst_exact"] = True
        checks = validate(staged, config["model_config"])
        checks.pop("reference_nc")
        report.update(checks)
        with Dataset(staged) as ds, Dataset(target) as previous:
            unchanged = sorted(set(ds.variables) - {"topo", "height", "mask"})
            for name in unchanged:
                np.testing.assert_array_equal(ds[name][:], previous[name][:], err_msg=name)
            fields, depressions = staggered_checks(raised, grid, zup, halo, inland, ds)
        previous_locations = depression_locations(previous_depressions)
        current_locations = depression_locations(depressions)
        for name, values in fields.items():
            values["new_depressions"] = sum(p[0] == name for p in current_locations - previous_locations)
        if any(values["height_vs_face_mask_mismatches"] for values in fields.values()):
            raise ValueError("Staggered terrain disagrees with the masks")
        report.update({"terrain": terrain_report, "pre_lake_terrain_sha256": before_hash,
                       "lake_terrain_unchanged_fields_checked": unchanged})
        report["terrain_checks"].update({"south_wall_scalar_depressions": int(scalar_holes[0].sum()),
                                         "north_wall_scalar_depressions": int(scalar_holes[-1].sum())})
        if boundary_report is not None:
            report["terrain_checks"]["latitude_wall_gaps"] = boundary_report
            _, before_boundary = staggered_checks(lake_topo, grid, zup, halo, inland)
            boundary_locations = depression_locations(before_boundary)
            for name, values in fields.items():
                values["depressions_added_by_wall_update"] = sum(
                    p[0] == name for p in current_locations - boundary_locations)
                values["depressions_removed_by_wall_update"] = sum(
                    p[0] == name for p in boundary_locations - current_locations)
        names = ("field", "longitude_deg", "latitude_deg", "center_index", "lowest_neighbor_index",
                 "depth_in_levels", "depth_m")
        csv_path = target.with_suffix(".staggered_terrain_depressions.csv")
        csv_staged = path / csv_path.name
        with csv_staged.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=names)
            writer.writeheader()
            writer.writerows(depressions)
        audits = {
            validation_path: report,
            target.with_suffix(".terrain_checks.json"): report["terrain_checks"],
            target.with_suffix(".staggered_terrain_checks.json"): {
                "rll_nc": str(target), "rll_sha256": report["sha256"], "initializer_url": INITIALIZER,
                "note": "Strict minima of effective face terrain. Longitude wraps; wall-normal V faces omitted.",
                "previous_fields": previous_fields, "fields": fields, "shoreline_lakes": lake_report,
                "top_layer_all_active_u_v_air": bool(np.max(blocked) < len(zup)),
                "isolated_3d_scalar_cells_with_no_open_horizontal_face": 0,
            },
        }
        if boundary_report is not None:
            audits[target.with_suffix(".staggered_terrain_checks.json")]["latitude_wall_gaps"] = boundary_report
        for destination, contents in audits.items():
            save_json(path / destination.name, contents)
        if sha256(target) != current_hash:
            raise ValueError("Active RLL changed during repair")
        if backup.exists():
            if sha256(backup) != before_hash:
                raise ValueError("Existing pre-lake backup differs from the active RLL baseline")
        else:
            # A same-filesystem hard link preserves the old file before atomic replacement.
            backup.hardlink_to(target)
            shutil.copyfile(validation_path, backup.with_suffix(".validation.json"))
        if applied and needs_write:
            if boundary_backup.exists():
                if sha256(boundary_backup) != current_hash:
                    raise ValueError("Existing pre-boundary backup differs from the active RLL baseline")
            else:
                boundary_backup.hardlink_to(target)
                shutil.copyfile(validation_path, boundary_backup.with_suffix(".validation.json"))
        if needs_write:
            staged.replace(target)
        for destination in audits:
            (path / destination.name).replace(destination)
        csv_staged.replace(csv_path)

    write_ctl(backup)
    if boundary_backup.exists():
        write_ctl(boundary_backup)
    write_ctl(target)
    if verify:
        from verify_grads import main as verify_grads

        grads_output = "mpas_land_terrain_grads_validation" if mpas_land else "lake_terrain_grads_validation"
        verify_grads(["--output-dir", str(output / grads_output), str(target)])
    print(f"{target}: verified {lake_report['water_cells_with_changed_topo']} water terrain changes", flush=True)
    if boundary_report is not None:
        print(f"Verified {len(boundary_report['cells'])} latitude wall gap fixes", flush=True)
