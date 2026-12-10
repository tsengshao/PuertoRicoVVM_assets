"""Aggregate global native rasters directly onto the reference RLL grid."""
import json
import os
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from functools import lru_cache
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

from .grads import write_ctl
from .regrid import angular_area, overlap
from .sources import manifest_path, save_json, sha256
from .surface_params import parameters
from .tiling import CLASSES, Grid, RADIUS
from .vvmex_rll import export, load_grid

# CCI LCCS -> modified MODIS IGBP (Noah). Mixed/flooded physiognomies and
# moss/lichen have approximate Noah equivalents. The 0 code denotes unknown.
LCCS_GROUPS = {
    1: (70, 71, 72), 2: (50,), 3: (80, 81, 82), 4: (60, 61, 62),
    5: (90,), 7: (120, 121, 122), 8: (100,), 9: (110,), 10: (130,),
    11: (160, 170, 180), 12: (10, 11, 12, 20), 13: (190,), 14: (30, 40),
    15: (220,), 16: (150, 151, 152, 153, 200, 201, 202), 17: (210,), 19: (140,),
}
NOAH_NAMES = {
    1: "evergreen_needleleaf_forest", 2: "evergreen_broadleaf_forest",
    3: "deciduous_needleleaf_forest", 4: "deciduous_broadleaf_forest",
    5: "mixed_forest", 7: "open_shrubland", 8: "woody_savanna", 9: "savanna",
    10: "grassland", 11: "permanent_wetland", 12: "cropland", 13: "urban",
    14: "crop_natural_vegetation_mosaic", 15: "permanent_snow_and_ice",
    16: "barren_sparse_vegetation", 17: "water", 19: "mixed_tundra",
}
NOAH_CLASSES = np.array(list(LCCS_GROUPS), dtype="u1")
LCCS_LOOKUP = np.zeros(256, dtype="u1")
for noah, lccs in LCCS_GROUPS.items():
    LCCS_LOOKUP[list(lccs)] = noah

# Project's existing prototype parameter group for each Noah class. The model
# vegtype itself uses the full crosswalk above, including five forest types.
PROTOTYPE_GROUPS = (10, 10, 10, 10, 10, 20, 20, 30, 30, 90, 40, 50, 40, 70, 60, 80, 100)


def raster_grid(dataset):
    west, dx, rx, north, ry, dy = dataset.GetGeoTransform()
    crs = dataset.GetSpatialRef()
    if rx or ry or dx <= 0 or dy >= 0 or crs is None or not crs.IsGeographic():
        raise ValueError("Expected a north-up geographic raster")
    nx, ny = dataset.RasterXSize, dataset.RasterYSize
    grid = Grid.bounds([west, max(-90, north + dy * ny), west + dx * nx, min(90, north)], nx=nx, ny=ny)
    np.testing.assert_allclose([west, north + dy * ny, west + dx * nx, north],
                               [-180, -90, 180, 90], atol=1e-7, rtol=0)
    return grid


def read_rows(band, grid, start, stop):
    return band.ReadAsArray(0, grid.shape[0] - stop, grid.shape[1], stop - start)[::-1]


@lru_cache(maxsize=1)
def open_sources(dem_path, lc_path, target_x):
    from osgeo import gdal

    gdal.UseExceptions()
    gdal.SetCacheMax(96 * 1024**2)
    dem_ds, lc_ds = gdal.Open(dem_path), gdal.Open(lc_path)
    dem_grid, lc_grid = raster_grid(dem_ds), raster_grid(lc_ds)
    ratio = lc_grid.shape[1] // dem_grid.shape[1]
    if ratio < 1:
        raise ValueError("DEM is finer than the land-cover grid")
    np.testing.assert_allclose(lc_grid.x[::ratio], dem_grid.x, atol=1e-8, rtol=0)
    np.testing.assert_allclose(lc_grid.y[::ratio], dem_grid.y, atol=1e-8, rtol=0)
    wx = overlap(lc_grid.x, target_x).multiply(
        1 / np.deg2rad(np.diff(target_x))[:, None]).tocsr()
    # Keep datasets alive for their bands and native tile caches.
    return dem_ds, lc_ds, dem_grid, lc_grid, ratio, wx


def aggregate_band(task):
    """Return native-class fractions and DEM moments for a short target band."""
    dem_path, lc_path, target, start = task
    dem_ds, lc_ds, dem_grid, lc_grid, ratio, wx = open_sources(dem_path, lc_path, tuple(target.x))
    dem_band, lc_band = dem_ds.GetRasterBand(1), lc_ds.GetRasterBand(1)
    d0 = max(0, np.searchsorted(dem_grid.y, target.y[0], side="right") - 1)
    d1 = min(dem_grid.shape[0], np.searchsorted(dem_grid.y, target.y[-1], side="left"))
    y = lc_grid.y[d0 * ratio:d1 * ratio + 1]
    # Construct overlap matrices on the exact spherical cell boundaries.
    # Normalize before matrix multiplication to produce whole-cell fractions.
    wy = overlap(y, target.y, latitude=True).multiply(
        1 / np.diff(np.sin(np.deg2rad(target.y)))[:, None]).tocsr()

    def remap(values):
        return (wx @ (wy @ values).T).T

    codes = LCCS_LOOKUP[read_rows(lc_band, lc_grid, d0 * ratio, d1 * ratio)]
    land = (codes > 0) & (codes != 17)
    present = np.unique(codes)
    fractions = np.zeros((len(NOAH_CLASSES), *target.shape), dtype="f4")
    for i, category in enumerate(NOAH_CLASSES):
        if category in present:
            fractions[i] = remap(codes == category)
    if 0 in present:
        unknown = remap(codes == 0)
        if np.any(unknown > 1e-7):
            raise ValueError(f"LCCS has unknown area in band starting at {target.y[0]:.6f}°")
    del codes
    elevation = np.zeros(target.shape, dtype="f4")
    slope = np.zeros_like(elevation)
    if land.any():
        halo_start = max(0, d0 - 1)
        halo_end = min(dem_grid.shape[0], d1 + 1)
        interior = slice(d0 - halo_start, d1 - halo_start)
        dem = read_rows(dem_band, dem_grid, halo_start, halo_end).astype("f4")
        if not np.isfinite(dem).all() or np.any(dem == dem_band.GetNoDataValue()):
            raise ValueError(f"Missing ETOPO samples in band starting at {target.y[0]:.6f}°")
        center = dem[interior]
        dy = RADIUS * np.deg2rad(dem_grid.y[1] - dem_grid.y[0])
        dx = RADIUS * np.deg2rad(dem_grid.x[1] - dem_grid.x[0]) * np.cos(
            np.deg2rad(dem_grid.lat[d0:d1]))
        dzdx = (np.roll(center, -1, axis=1) - np.roll(center, 1, axis=1)) / (2 * dx[:, None])
        dzdy = np.gradient(dem, dy, axis=0)[interior]
        slope_native = (100 * np.hypot(dzdx, dzdy)).astype("f4")

        def land_weighted(values):
            # Each classified land sample uses its matching native DEM pixel.
            weights = land.reshape(d1 - d0, ratio, dem_grid.shape[1], ratio)
            weighted = values[:, None, :, None] * weights
            return remap(weighted.reshape(land.shape))

        support = remap(land)
        np.divide(land_weighted(center), support, out=elevation, where=support > 0)
        np.divide(land_weighted(slope_native), support, out=slope, where=support > 0)
    return start, fractions, elevation, slope


def reference_grid(config):
    reference = config["reference_nc"]
    _, grid, zup = load_grid(config["model_config"])
    mid = np.r_[(zup[:-1] + zup[1:]) / 2, zup[-1] + (zup[-1] - zup[-2]) / 2]
    with Dataset(reference) as ref:
        for name, axis in (("nx", grid.lon), ("ny", grid.lat), ("nz", mid)):
            np.testing.assert_allclose(ref[name][:], axis, atol=1e-12, rtol=0)
    if grid.x[0] < -180 or grid.x[-1] > 180:
        raise ValueError("Global source ingestion requires longitude edges within -180..180")
    return grid


def write_physical(path, grid, reference, fields, fractions, attributes):
    temporary = path.with_suffix(".nc.part")
    with Dataset(temporary, "w") as ds, Dataset(reference) as ref:
        ds.setncatts({"Conventions": "CF-1.8", "title": "Global physical surface on the VVMex RLL grid",
                      **attributes})
        ds.createDimension("bounds", 2)
        for name, axis, edges in (("lon", "nx", grid.x), ("lat", "ny", grid.y)):
            ds.createDimension(name, len(edges) - 1)
            coordinate = ds.createVariable(name, "f8", (name,))
            coordinate[:] = ref[axis][:]
            coordinate.setncatts({**ref[axis].__dict__, "bounds": f"{name}_bounds"})
            ds.createVariable(f"{name}_bounds", "f8", (name, "bounds"))[:] = np.column_stack(
                (edges[:-1], edges[1:]))
        ds.createDimension("noah_class", len(NOAH_CLASSES))
        classes = ds.createVariable("noah_class", "u1", ("noah_class",))
        classes[:] = NOAH_CLASSES
        classes.flag_values = NOAH_CLASSES
        classes.flag_meanings = " ".join(NOAH_NAMES.values())
        fraction = ds.createVariable("land_cover_fraction", "f4", ("noah_class", "lat", "lon"),
                                     zlib=True, chunksizes=(1, min(64, grid.shape[0]), min(512, grid.shape[1])))
        fraction.units = "1"
        fraction.long_name = "Fraction of total spherical grid-cell area by Noah class"
        fraction[:] = fractions
        for name, (array, dtype, units) in fields.items():
            var = ds.createVariable(name, dtype, ("lat", "lon"), zlib=True)
            var[:] = array
            var.units = units
            if name == "vegtype":
                var.flag_values = NOAH_CLASSES
                var.flag_meanings = classes.flag_meanings
    temporary.replace(path)
    write_ctl(path)


def build_global(config, config_path):
    output = Path(config["storage"]["output_dir"])
    manifest = manifest_path(config)
    sources = {item["kind"]: item for item in json.loads(manifest.read_text())["sources"]}
    for source in sources.values():
        if source["status"] not in ("verified", "cached") or sha256(source["path"]) != source["sha256"]:
            raise ValueError(f"Fetch and verify source first: {source['path']}")
    grid = reference_grid(config)
    reference = config["reference_nc"]
    threshold = config["surface"]["land_threshold"]
    if not 0 < threshold <= 1:
        raise ValueError("land_threshold must be in (0, 1]")
    ny, nx = grid.shape
    fractions = np.zeros((len(NOAH_CLASSES), ny, nx), dtype="f4")
    elevation, slope = np.zeros((2, ny, nx), dtype="f4")
    # Keep native raster buffers bounded for coarser grids as well.
    band_rows = max(1, min(16, int(.9 / (grid.y[1] - grid.y[0]))))
    tasks = ((sources["dem"]["path"], sources["land_cover"]["path"],
              Grid(grid.x, grid.y[start:start + band_rows + 1]), start)
             for start in range(0, ny, band_rows))
    workers = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    executor = ProcessPoolExecutor(max_workers=workers) if workers > 1 else nullcontext()
    with executor as pool:
        results = pool.map(aggregate_band, tasks) if pool else map(aggregate_band, tasks)
        for start, categories, height, gradient in results:
            rows = slice(start, start + height.shape[0])
            fractions[:, rows] = categories
            elevation[rows], slope[rows] = height, gradient
            if start % 64 == 0:
                print(f"Aggregated {rows.stop}/{ny} latitude rows", flush=True)

    np.testing.assert_allclose(fractions.sum(axis=0), 1, atol=2e-6, rtol=0)
    water_fraction = fractions[NOAH_CLASSES == 17][0]
    land_indices = NOAH_CLASSES != 17
    land_fraction = fractions[land_indices].sum(axis=0).clip(0, 1)
    land = land_fraction >= threshold
    vegtype = np.where(land, NOAH_CLASSES[land_indices][fractions[land_indices].argmax(axis=0)], 17)
    wc = np.zeros((len(CLASSES), ny, nx), dtype="f4")
    for layer, prototype in zip(fractions, PROTOTYPE_GROUPS):
        wc[np.searchsorted(CLASSES, prototype)] += layer
    surface = {"land_fraction": land_fraction, "elevation_land_mean_m": elevation,
               "slope_land_mean_percent": slope, "worldcover_fraction": wc}
    parameters_out = parameters(surface, threshold)
    parameters_out["vegtype"] = vegtype.astype("i4")
    temperature_field = config["surface"]["temperature_field"]
    with Dataset(reference) as ref:
        if ref[temperature_field].dimensions != ("ny", "nx"):
            raise ValueError("Expected a 2-D SST field on the reference RLL grid")
        temperature = ref[temperature_field][:]
        if np.ma.getmaskarray(temperature).any() or not np.isfinite(temperature).all():
            raise ValueError("Reference temperature must have complete coverage")
        parameters_out["Tg"] = np.asarray(temperature)

    attributes = {
        "source": "; ".join(source["name"] for source in sources.values()),
        "source_manifest_sha256": sha256(manifest),
        "global_config_sha256": sha256(config_path),
        "reference_nc_sha256": sha256(reference),
        "land_threshold": threshold,
        "land_cover_method": "Spherical overlap of CCI LCCS mapped to modified MODIS IGBP Noah",
        "physical_height_method": "Spherical land-only mean of ETOPO ice-surface elevation, assigned on the native LCCS lattice",
        "water_definition": "CCI LCCS class 210 includes ocean and inland water",
        "temperature_source": f"Reference {temperature_field} copied unchanged for both ocean and land",
        "prototype_surface_params": "Soil, albedo, GVF, LAI, shade and moisture use project prototype values; Tg copied from reference",
    }
    physical_path = output / "surface_global.nc"
    model_nc = output / "rll_global.nc"
    write_physical(physical_path, grid, reference, {
        "land_fraction": (land_fraction, "f4", "1"),
        "water_fraction": (water_fraction, "f4", "1"),
        "elevation_land_mean_m": (elevation, "f4", "m"),
        "slope_land_mean_percent": (slope, "f4", "%"),
        "vegtype": (vegtype, "i4", "category"),
    }, fractions, attributes)
    report = export(model_nc, config["model_config"], surface, threshold, reference,
                    water_policy=config["surface"]["inland_water_terrain"], attributes=attributes,
                    surface_fields=parameters_out, copy_reference_grid=True)
    with Dataset(model_nc) as result, Dataset(reference) as ref:
        for field in ("nx", "ny", "nz", "lon", "lat", "time"):
            np.testing.assert_array_equal(result[field][:], ref[field][:])
        np.testing.assert_array_equal(result["Tg"][:], temperature)
        np.testing.assert_array_equal(result["vegtype"][:], vegtype)
        np.testing.assert_array_equal(result["sea_land_ice_mask"][:], land)
    area = angular_area(grid)
    report.update({
        "reference_coordinates_exact": True,
        "reference_temperature_exact": True,
        "land_cells": int(land.sum()),
        "land_area_fraction": float(np.sum(area * land_fraction) / area.sum()),
        "land_km2_below_binary_threshold": float(np.sum(area[~land] * land_fraction[~land]) * (RADIUS / 1000)**2),
        "physical_land_elevation_max_m": float(elevation.max()),
        "vegtype_cells": {NOAH_NAMES[i]: int((vegtype == i).sum()) for i in NOAH_NAMES},
        "vegtype_cells_north_of_50N": {NOAH_NAMES[i]: int((vegtype[grid.lat >= 50] == i).sum()) for i in NOAH_NAMES},
        "lccs_to_noah_crosswalk": LCCS_GROUPS,
    })
    save_json(model_nc.with_suffix(".validation.json"), report)
    print(json.dumps(report, indent=2), flush=True)
