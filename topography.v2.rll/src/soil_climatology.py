"""Remap day-weighted CFSR soil states and MPAS soil classes to VVMex."""
from calendar import monthrange
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
import json
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from netCDF4 import Dataset
import numpy as np
from scipy.spatial import cKDTree

from global_rll import load_config
from global_soil import DEPTHS, FIELDS, STATIC, TEMPERATURES, months
from .cfsr_grib import Decoder, native_grid
from .global_surface import reference_grid
from .grads import write_ctl
from .mpas_categories import compare
from .regrid import angular_area, integrate
from .sources import save_json, sha256
from .vvmex_rll import validate
from verify_grads import main as verify_grads

TEMPERATURE_FIELDS = tuple(TEMPERATURES.values())
ALL_FIELDS = FIELDS + TEMPERATURE_FIELDS


def baseline_model(output):
    current = output / "rll_global.nc"
    with Dataset(current) as ds:
        original_hash = getattr(ds, "soil_overlay_original_sha256", None)
    if original_hash is None:
        return current
    original = output / "rll_global_pre_soil.nc"
    if sha256(original) != original_hash:
        raise ValueError("Preserved pre-soil RLL baseline does not match the active file")
    return original


def apply_to_global(config):
    """Replace only the soil state in the existing global RLL file."""
    model = load_config(config["global_config"])
    output = Path(model["storage"]["output_dir"])
    target = output / "rll_global.nc"
    original = baseline_model(output)
    annual = output / "rll_global_annual_soil.nc"
    annual_qa = json.loads(annual.with_suffix(".validation.json").read_text())
    annual_hash = sha256(annual)
    original_hash = sha256(original)
    if annual_hash != annual_qa["sha256"] or original_hash != annual_qa["baseline_nc_sha256"]:
        raise ValueError("CFSR product and original RLL do not match the recorded provenance")
    with Dataset(target) as ds, Dataset(annual) as soil:
        if (getattr(ds, "soil_overlay_source_sha256", None) == annual_hash
                and all(name in ds.variables and np.ma.allequal(ds[name][:], soil[name][:])
                        for name in ALL_FIELDS)):
            print(f"{target} already contains the requested CFSR soil climatology", flush=True)
            return

    with TemporaryDirectory(prefix=".rll-soil-", dir=output) as stage:
        staged = Path(stage) / target.name
        shutil.copyfile(target, staged)
        with Dataset(staged, "r+") as ds, Dataset(annual) as soil:
            for name in ("nx", "ny", "nz", "lon", "lat", "time", "sea_land_ice_mask", "vegtype", "Tg"):
                np.testing.assert_array_equal(ds[name][:], soil[name][:], err_msg=name)
            for name in ALL_FIELDS:
                source = soil[name]
                if source.dimensions != ("ny", "nx") or source.dtype != np.dtype("f8"):
                    raise ValueError(f"Unexpected CFSR field schema: {name}")
                if name not in ds.variables:
                    ds.createVariable(name, source.dtype, source.dimensions, zlib=True,
                                      chunksizes=source.chunking())
                ds[name][:] = source[:]
                ds[name].setncatts({k: v for k, v in source.__dict__.items() if k != "_FillValue"})
            provenance = ("soil_state_", "soil_moisture_manifest_", "soil_temperature_manifest_",
                          "soil_static_manifest_", "soil_climatology_regridding")
            ds.setncatts({k: v for k, v in soil.__dict__.items() if k.startswith(provenance)})
            ds.soil_overlay_original_sha256 = original_hash
            ds.prototype_surface_params = "Soil type, albedo, GVF, LAI and shade use prototype values; Tg copied from reference"
            if getattr(ds, "soil_overlay_source_sha256", None) != annual_hash:
                ds.history += "\nApplied CFSR annual soil temperature and moisture from the CCI-cover climatology."
            ds.soil_overlay_source_sha256 = annual_hash

        report = json.loads(target.with_suffix(".validation.json").read_text())
        terrain_checks = report.get("terrain_checks", {})
        report.update(validate(staged, model["model_config"]))
        report["terrain_checks"] = {**terrain_checks, **report["terrain_checks"]}
        with Dataset(staged) as ds, Dataset(target) as old, Dataset(annual) as soil:
            report["terrain"] = json.loads(ds.terrain_qa)
            unchanged = sorted(set(old.variables) - set(ALL_FIELDS))
            for name in unchanged:
                np.testing.assert_array_equal(ds[name][:], old[name][:], err_msg=name)
            for name in ALL_FIELDS:
                np.testing.assert_array_equal(ds[name][:], soil[name][:], err_msg=name)

        backup = output / "rll_global_pre_soil.nc"
        if not backup.exists():
            shutil.copyfile(original, backup)
            shutil.copyfile(target.with_suffix(".validation.json"), backup.with_suffix(".validation.json"))
            write_ctl(backup)
        elif sha256(backup) != original_hash:
            raise ValueError("Existing pre-soil backup differs from this RLL baseline")
        staged.replace(target)
    write_ctl(target)
    report.update({
        "reference_nc": model["reference_nc"],
        "soil_state_source_nc": str(annual),
        "soil_state_source_sha256": annual_hash,
        "original_nc": str(backup),
        "original_nc_sha256": original_hash,
        "soil_state_fields_checked": list(ALL_FIELDS),
        "unchanged_fields_checked": unchanged,
        **{name: annual_qa[name] for name in ("year_range", "months", "days",
                                             "soil_moisture_counts", "soil_temperature_counts",
                                             "method_count_labels")},
    })
    save_json(target.with_suffix(".validation.json"), report)
    staggered_path = target.with_suffix(".staggered_terrain_checks.json")
    if staggered_path.exists():
        staggered = json.loads(staggered_path.read_text())
        staggered["rll_sha256"] = report["sha256"]
        save_json(staggered_path, staggered)
    verify_grads(["--output-dir", str(output / "soil_overlay_grads_validation"), str(target)])
    print(f"Updated {target} with CFSR {report['year_range']} soil climatology", flush=True)


def manifest_records(path, expected_months):
    data = json.loads(path.read_text())
    records = data["months"]
    if data["failed"] or [record["month"] for record in records] != expected_months:
        raise ValueError(f"Incomplete monthly coverage in {path}")
    return records


def annual_sums(task):
    library, records = task
    decoder = Decoder(library)
    totals = np.zeros((len(ALL_FIELDS), 576, 1152))
    counts = np.zeros_like(totals, dtype="u2")
    num_days = 0
    for soil, temp in records:
        month = soil["month"]
        for record in (soil, temp):
            if sha256(record["path"]) != record["sha256"]:
                raise ValueError(f"Invalid source checksum for {record['path']}")
        source = decoder.read(Path(soil["path"]), month, FIELDS + ("land",))
        source.update(decoder.read(Path(temp["path"]), month, TEMPERATURE_FIELDS))
        land = source["land"] > .5
        days = monthrange(int(month[:4]), int(month[4:]))[1]
        num_days += days
        for i, field in enumerate(ALL_FIELDS):
            values = source[field]
            valid = land & np.isfinite(values)
            if field.startswith("st"):
                if np.any(valid & ((values < 150) | (values > 350))):
                    raise ValueError(f"Implausible CFSR temperature: {field} {month}")
            elif np.any(valid & ((values < -0.001) | (values > 1.001))):
                raise ValueError(f"Implausible CFSR water fraction: {field} {month}")
            counts[i] += valid.astype("u2") * days
            totals[i] += np.where(valid, values * days, 0)
    return totals, counts, num_days


def average(config):
    expected = months(config)
    cache = config["cache_dir"]
    moisture = manifest_records(cache / "manifest.json", expected)
    temperature = manifest_records(cache / "temperature_manifest.json", expected)
    pairs = list(zip(moisture, temperature))
    tasks = [(config["grib_library"], pairs[start:start + 12]) for start in range(0, len(pairs), 12)]
    total = np.zeros((len(ALL_FIELDS), 576, 1152))
    count = np.zeros_like(total, dtype="u4")
    period_days = 0
    workers = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
    executor = ProcessPoolExecutor(max_workers=workers) if workers > 1 else nullcontext()
    with executor as pool:
        results = pool.map(annual_sums, tasks) if pool else map(annual_sums, tasks)
        for i, (subtotal, coverage, days) in enumerate(results, 1):
            total += subtotal
            count += coverage
            period_days += days
            if i % 5 == 0 or i == len(tasks):
                print(f"Decoded {i}/{len(tasks)} years", flush=True)
    # Require a complete record before using a source pixel in the climatology.
    valid = count == period_days
    return total / period_days, valid, period_days


def sphere_xyz(lon, lat):
    lon, lat = np.deg2rad(lon), np.deg2rad(lat)
    cos_lat = np.cos(lat)
    return np.column_stack((cos_lat * np.cos(lon), cos_lat * np.sin(lon), np.sin(lat)))


def remap(values, valid, grid, eligible, distance_limit):
    source, lon, lat = native_grid()
    support = integrate(valid, source, grid)
    direct = eligible & (support > 1e-16)
    remaining = eligible & ~direct
    means = np.zeros((len(values), *grid.shape))
    for k, value in enumerate(values):
        integral = integrate(np.where(valid, value, 0), source, grid)
        np.divide(integral, support, out=means[k], where=direct)

    nearest = np.zeros_like(eligible)
    if remaining.any():
        j, i = np.nonzero(valid)
        jj, ii = np.nonzero(remaining)
        tree = cKDTree(sphere_xyz(lon[i], lat[j]))
        distance, index = tree.query(sphere_xyz(grid.lon[ii], grid.lat[jj]))
        close = distance <= 2 * np.sin(np.deg2rad(distance_limit) / 2)
        nearest[jj[close], ii[close]] = True
        source_rows, source_cols = j[index[close]], i[index[close]]
        means[:, jj[close], ii[close]] = values[:, source_rows, source_cols]
    method = np.zeros(eligible.shape, dtype="u1")
    method[direct], method[nearest] = 1, 2
    method[eligible & ~(direct | nearest)] = 3
    return means, method, (support / angular_area(grid)).clip(0, 1)


def write_comparison(path, grid, fields, method, temp_method, soil_coverage, temp_coverage, dataset):
    temporary = path.with_suffix(".nc.part")
    with Dataset(temporary, "w") as ds:
        ds.title = "MPAS and CCI categories and CFSR soil initialization coverage on the VVMex grid"
        ds.createDimension("lat", grid.shape[0])
        ds.createDimension("lon", grid.shape[1])
        for name, axis, units in (("lon", "nx", "degrees_east"), ("lat", "ny", "degrees_north")):
            coordinate = ds.createVariable(name, "f8", (name,))
            coordinate.units = units
            coordinate[:] = dataset[axis][:]
        data = {
            **fields, "vegtype_cci": dataset["vegtype"][:],
            "soiltype_applied": dataset["soiltype"][:],
            "soil_moisture_method": method, "soil_temperature_method": temp_method,
            "soil_moisture_source_fraction": soil_coverage,
            "soil_temperature_source_fraction": temp_coverage,
        }
        for name, value in data.items():
            variable = ds.createVariable(name, "u1" if value.dtype.kind in "iu" else "f4", ("lat", "lon"), zlib=True)
            variable[:] = value
            if name.endswith("_method"):
                variable.flag_values = np.arange(4, dtype="u1")
                variable.flag_meanings = "not_applicable overlap_mean nearest_land retained_baseline"
    temporary.replace(path)


def build(config, config_path):
    global_config = load_config(config["global_config"])
    target = reference_grid(global_config)
    output = Path(global_config["storage"]["output_dir"])
    baseline = baseline_model(output)
    product = output / "rll_global_annual_soil.nc"
    diagnostic = output / "mpas_category_comparison.nc"

    with Dataset(baseline) as ds:
        cci_veg = np.asarray(ds["vegtype"][:])
        land = np.asarray(ds["sea_land_ice_mask"][:]) == 1
        prior_soil = np.asarray(ds["soiltype"][:])
        np.testing.assert_array_equal(land, cci_veg != 17)
    print("Remapping MPAS default surface categories", flush=True)
    applied_soil, comparisons, comparison_stats, prototypes = compare(
        config["cache_dir"].parent / "mpas", target, cci_veg, prior_soil)
    mpas_land = land & (comparisons["vegtype_mpas"] != 17)
    mpas_veg = np.where(mpas_land, comparisons["vegtype_mpas"], cci_veg)
    mpas_soil = np.where(mpas_land, comparisons["soiltype_mpas"], applied_soil)
    comparisons.update(vegtype_mpas_on_cci_land=mpas_veg, soiltype_mpas_on_cci_land=mpas_soil)
    comparison_stats["mpas_cover_variant_fallback_land_cells"] = int((land & ~mpas_land).sum())
    print("Computing annual CFSR soil states", flush=True)
    values, valid, days = average(config)
    nmoisture = len(FIELDS)
    moisture_values, moisture_valid = values[:nmoisture], valid[:nmoisture].all(axis=0)
    temperature_values, temperature_valid = values[nmoisture:], valid[nmoisture:].all(axis=0)
    static_record = json.loads((config["cache_dir"] / "static_manifest.json").read_text())
    if sha256(static_record["path"]) != static_record["sha256"]:
        raise ValueError("Unverified CFSR static classifications")
    static = Decoder(config["grib_library"]).read(
        Path(static_record["path"]), static_record["month"], STATIC.values())
    # CFSR Zobler soil classes 1–8 are soil-bearing, 9 is land ice.
    # SiB vegetation class 13 independently marks glacial cells.
    source_mineral_or_organic = (static["source_soiltype"] >= 1) & (static["source_soiltype"] <= 8)
    source_glacial = static["source_vegtype"] == 13
    source_soil = source_mineral_or_organic & ~source_glacial & np.isfinite(static["source_vegtype"])
    excluded_native = int((moisture_valid & ~source_soil).sum())
    moisture_valid &= source_soil
    distance = config["nearest_fallback_max_deg"]
    moisture, moisture_method, moisture_support = remap(
        moisture_values, moisture_valid, target, land & ((cci_veg != 15) | (mpas_veg != 15)), distance)
    temperature, temp_method, temp_support = remap(
        temperature_values, temperature_valid, target, land, distance)
    assigned_temp = (temp_method == 1) | (temp_method == 2)
    moisture = moisture.clip(0, 1)
    liquid_excess = int(np.sum(moisture[1::2] > moisture[::2]))
    moisture[1::2] = np.minimum(moisture[1::2], moisture[::2])

    base_hash = sha256(baseline)
    year_range = f"{config['first_year']}-{config['last_year']}"
    product_mpas = output / "rll_global_annual_soil_mpas_land.nc"
    for path, vegtype, soiltype in ((product, cci_veg, applied_soil), (product_mpas, mpas_veg, mpas_soil)):
        use_mpas = path == product_mpas
        method = np.where(vegtype == 15, 0, moisture_method).astype("u1")
        assigned_moisture = (method == 1) | (method == 2)
        temporary = path.with_suffix(".nc.part")
        shutil.copyfile(baseline, temporary)
        allowed_changes = {*FIELDS, "soiltype"}
        with Dataset(temporary, "r+") as ds:
            ds.setncatts({
                "soil_state_source": "NOAA NCEP CFSR flxf01 global Gaussian T382 monthly means",
                "soil_state_period": year_range,
                "soil_state_days": days,
                "soil_state_config_sha256": sha256(config_path),
                "soil_moisture_manifest_sha256": sha256(config["cache_dir"] / "manifest.json"),
                "soil_temperature_manifest_sha256": sha256(config["cache_dir"] / "temperature_manifest.json"),
                "soil_static_manifest_sha256": sha256(config["cache_dir"] / "static_manifest.json"),
                "mpas_category_manifest_sha256": sha256(config["cache_dir"].parent / "mpas" / "manifest.json"),
                "soiltype_source": "MPAS WPS STATSGO soiltype_top_30s; code 16 on permanent snow and ice",
                "vegtype_source": "MPAS WPS MODIFIED_IGBP_MODIS_NOAH within joint land; CCI at other cells"
                    if use_mpas else "Baseline CCI LCCS mapped to MODIFIED_IGBP_MODIS_NOAH",
                "soil_climatology_regridding": f"Spherical area over valid land; nearest valid land up to {distance:g} degree for uncovered land cells",
                "baseline_rll_sha256": base_hash,
                "prototype_surface_params": "Albedo, GVF, LAI and shade use prototype values; Tg copied from reference",
            })
            ds["soiltype"][:] = soiltype
            if use_mpas:
                ds["vegtype"][:] = vegtype
                ds["vegtype"].source = ds.vegtype_source
                for name, values in {**prototypes, "shdmax": prototypes["gvf"], "shdmin": prototypes["gvf"]}.items():
                    ds[name][:] = np.where(mpas_land, values, ds[name][:])
                    ds[name].source = "Area-weighted WPS land cover prototype on joint land; CCI baseline elsewhere"
                    allowed_changes.add(name)
                allowed_changes.add("vegtype")
            for name, state in zip(FIELDS, moisture):
                variable = ds[name]
                variable[:] = np.where(assigned_moisture, state, variable[:])
                variable.source = f"CFSR {year_range} day-weighted climatology on soil-bearing land; other cells use baseline"
                variable.soil_depth_m = np.array(DEPTHS[int(name[-1]) - 1].split("-"), dtype="f8")
            for name, state in zip(TEMPERATURE_FIELDS, temperature):
                variable = ds.createVariable(name, "f8", ("ny", "nx"), zlib=True, chunksizes=ds["Tg"].chunking())
                variable[:] = np.where(assigned_temp, state, ds["Tg"][:])
                variable.units = "K"
                variable.long_name = f"Noah layer {name[-1]} soil temperature"
                variable.source = f"CFSR {year_range} day-weighted climatology on land; other cells use Tg"
                variable.soil_depth_m = np.array(DEPTHS[int(name[-1]) - 1].split("-"), dtype="f8")
            if not use_mpas:
                write_comparison(diagnostic, target, comparisons, method, temp_method,
                                 moisture_support, temp_support, ds)

        report = validate(temporary, global_config["model_config"])
        with Dataset(temporary) as ds, Dataset(baseline) as ref:
            for name in set(ref.variables) - allowed_changes:
                np.testing.assert_array_equal(ds[name][:], ref[name][:])
            np.testing.assert_array_equal(ds["soiltype"][:], soiltype)
            np.testing.assert_array_equal(ds["vegtype"][:], vegtype)
            for layer in range(1, 5):
                sm, sl, st = (ds[f"{prefix}{layer}"][:] for prefix in ("sm", "sl", "st"))
                if np.any((sl < 0) | (sm < sl) | (sm > 1) | (st < 150) | (st > 350)):
                    raise ValueError(f"Invalid final soil layer {layer}")
            report["field_ranges_on_assigned_land"] = {
                name: [float(ds[name][:][selected].min()), float(ds[name][:][selected].max())]
                for names, selected in ((FIELDS, assigned_moisture), (TEMPERATURE_FIELDS, assigned_temp))
                for name in names
            }
        report.update({
            "year_range": year_range, "months": len(months(config)), "days": days,
            "baseline_nc": str(baseline), "baseline_nc_sha256": base_hash,
            "reference_sst_topography_and_mask_exact": True, "liquid_above_total_values_clipped": liquid_excess,
            "category_comparison": comparison_stats,
            "native_land_samples_excluded_using_cfsr_ice_and_soil_classes": excluded_native,
            "soil_moisture_counts": np.bincount(method.ravel(), minlength=4).tolist(),
            "soil_temperature_counts": np.bincount(temp_method.ravel(), minlength=4).tolist(),
            "method_count_labels": ["not_applicable", "overlap_mean", "nearest_land", "retained_baseline"],
            "soil_type_codes_present": np.unique(soiltype).tolist(),
        })
        temporary.replace(path)
        write_ctl(path)
        save_json(path.with_suffix(".validation.json"), report)
        print(f"Built and validated {path}", flush=True)
    save_json(diagnostic.with_suffix(".json"), comparison_stats)
    verify_grads(["--output-dir", str(output / "annual_soil_grads_validation"), str(product), str(product_mpas)])
