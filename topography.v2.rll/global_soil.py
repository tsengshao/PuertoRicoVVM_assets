#!/usr/bin/env python3
"""Initialize VVMex soil moisture from the four native NOAA CFSR Noah layers."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path

from src.sources import download, request, save_json, sha256

DEPTHS = ("0-0.1", "0.1-0.4", "0.4-1", "1-2")
RECORDS = {("LAND", "surface"): "land"}
for index, depth in enumerate(DEPTHS, 1):
    RECORDS["SOILW", f"{depth} m below ground"] = f"sm{index}"
    RECORDS["SOILL", f"{depth} m below ground"] = f"sl{index}"
FIELDS = tuple(name for name in RECORDS.values() if name != "land")
TEMPERATURES = {("TMP", f"{depth} m below ground"): f"st{index}"
                for index, depth in enumerate(DEPTHS, 1)}
STATIC = {("VGTYP", "surface"): "source_vegtype", ("SOTYP", "surface"): "source_soiltype"}
PRODUCTS = {"soil": RECORDS, "temperature": TEMPERATURES, "static": STATIC}


def months(config):
    return [f"{year:04d}{month:02d}" for year in range(config["first_year"], config["last_year"] + 1)
            for month in range(1, 13)]


def fetch_month(root, cache, month, library, product):
    fields = PRODUCTS[product]
    path = cache / f"cfsr_{product}_{month}.grb2"
    sidecar = path.with_suffix(".json")
    url = f"{root}/{month}/flxf01.gdas.{month}.grb2"
    if path.is_file() and sidecar.is_file():
        record = json.loads(sidecar.read_text())
        if record["url"] == url and path.stat().st_size == record["bytes"] and sha256(path) == record["sha256"]:
            return record

    with request(url + ".inv") as response:
        inventory = [line.split(":") for line in response.read().decode().splitlines() if line.strip()]
    selected = {}
    for row, next_row in zip(inventory, inventory[1:]):
        name = fields.get(tuple(row[3:5]))
        if name is None:
            continue
        if name in selected or row[2] != f"d={month}0100":
            raise ValueError(f"Unexpected monthly GRIB inventory entry: {row}")
        selected[name] = (int(row[1]), int(next_row[1]) - 1)
    if set(selected) != set(fields.values()):
        raise ValueError(f"Missing fields in {url}: {set(fields.values()) - selected.keys()}")

    # Combine adjacent GRIB messages into a single range request.
    ranges = []
    for name, (start, end) in sorted(selected.items(), key=lambda item: item[1][0]):
        if ranges and start == ranges[-1][1] + 1:
            ranges[-1] = (ranges[-1][0], end, ranges[-1][2] + [name])
        else:
            ranges.append((start, end, [name]))
    temporary = path.with_suffix(".part")
    try:
        with temporary.open("wb") as target:
            for start, end, names in ranges:
                with request(url, {"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"}) as response:
                    content_range = response.headers.get("Content-Range", "")
                    if response.status != 206 or not content_range.startswith(f"bytes {start}-{end}/"):
                        raise ValueError(f"Server did not return the expected range in {url}")
                    raw = response.read(end - start + 2)
                rest = raw
                for name in names:
                    length = selected[name][1] - selected[name][0] + 1
                    if not rest.startswith(b"GRIB") or rest[length - 4:length] != b"7777":
                        raise ValueError(f"Invalid indexed GRIB message {name}")
                    target.write(rest[:length])
                    rest = rest[length:]
                if rest or len(raw) != end - start + 1:
                    raise ValueError(f"Incomplete range in {url}")
        band_names = [name for _, _, names in ranges for name in names]
    except ValueError:
        from src.cfsr_grib import Decoder

        # Some archived inventories refer to a differently packed copy.
        print(f"{month}: retrieving full GRIB to verify records without the inventory", flush=True)
        full = cache / f"cfsr_full_{month}.grb2"
        download({"url": url, "path": str(full)})
        messages = Decoder(library).read(full, month, fields.values(), decode=False)
        temporary.write_bytes(b"".join(messages.values()))
        band_names = list(messages)
    record = {"month": month, "url": url, "path": str(path), "bytes": temporary.stat().st_size,
              "sha256": sha256(temporary), "bands": band_names}
    temporary.replace(path)
    save_json(sidecar, record)
    return record


def fetch(config, temperature=False):
    cache = config["cache_dir"]
    cache.mkdir(parents=True, exist_ok=True)
    pending = months(config)
    workers = min(config["parallel_downloads"], int(os.environ.get("SLURM_CPUS_PER_TASK", "5")))
    records, errors = [], []
    print(f"Fetching {len(pending)} CFSR months with {workers} workers", flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(fetch_month, config["source_root"], cache, month,
                            config["grib_library"], "temperature" if temperature else "soil"): month
                for month in pending}
        for job in as_completed(jobs):
            try:
                records.append(job.result())
            except Exception as error:
                print(f"{jobs[job]}: {error}", flush=True)
                errors.append(jobs[job])
            completed = len(records) + len(errors)
            if completed % 12 == 0 or completed == len(pending):
                print(f"{completed}/{len(pending)} months processed, {len(errors)} failed", flush=True)
    manifest = "temperature_manifest.json" if temperature else "manifest.json"
    save_json(cache / manifest, {"months": sorted(records, key=lambda item: item["month"]), "failed": errors})
    if errors:
        raise RuntimeError(f"{len(errors)} incomplete CFSR months; rerun fetch to retry")

def fetch_mpas(config):
    cache = config["cache_dir"].parent / "mpas"
    manifest = {}
    for field, source in config["mpas_sources"].items():
        path = cache / source["url"].rsplit("/", 1)[1]
        manifest[field] = {"path": str(path), **download({**source, "path": str(path)})}
        print(f"Verified MPAS {field}: {path.name}", flush=True)
    save_json(cache / "manifest.json", manifest)

def fetch_static(config):
    cache = config["cache_dir"]
    cache.mkdir(parents=True, exist_ok=True)
    record = fetch_month(config["source_root"], cache, months(config)[0],
                         config["grib_library"], "static")
    save_json(cache / "static_manifest.json", record)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("fetch", "fetch-temperature", "fetch-mpas", "fetch-all", "build", "apply"))
    parser.add_argument("--config", type=Path, default=Path("configs/global_soil.json"))
    args = parser.parse_args()
    base = args.config.resolve().parent
    config = json.loads(args.config.read_text())
    for name in ("global_config", "cache_dir"):
        config[name] = (base / config[name]).resolve()
    if args.command in ("fetch", "fetch-temperature"):
        fetch(config, temperature=args.command == "fetch-temperature")
    elif args.command == "fetch-mpas":
        fetch_mpas(config)
    elif args.command == "fetch-all":
        fetch_static(config)
        fetch_mpas(config)
        fetch(config)
        fetch(config, temperature=True)
    elif args.command == "apply":
        from src.soil_climatology import apply_to_global

        apply_to_global(config)
    else:
        from src.soil_climatology import build

        manifest = config["cache_dir"] / "static_manifest.json"
        if not manifest.exists():
            fetch_static(config)
        build(config, args.config)


if __name__ == "__main__":
    main()
