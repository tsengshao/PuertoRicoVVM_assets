#!/usr/bin/env python3
"""Download global inputs and build the surface on the supplied VVMex grid."""
import argparse
import json
from pathlib import Path

from src.sources import fetch, plan


def load_config(path):
    base = path.resolve().parent
    config = json.loads(path.read_text())
    for name in ("reference_nc", "model_config"):
        config[name] = str((base / config[name]).resolve())
    model = json.loads(Path(config["model_config"]).read_text())
    geometry = model["grid"]["horizontal"]["geometry"]
    west, east = geometry["longitude_bounds_deg"]
    south, north = geometry["latitude_bounds_deg"]
    config["region"] = {"name": "global", "bounds": [west, south, east, north]}
    for name in ("cache_dir", "output_dir"):
        config["storage"][name] = str((base / config["storage"][name]).resolve())
    if "lake_terrain" in config:
        lake = config["lake_terrain"]
        lake["coastline_dir"] = str((base / lake["coastline_dir"]).resolve())
    Path(config["storage"]["cache_dir"]).mkdir(parents=True, exist_ok=True)
    return config


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("plan", "fetch", "build", "raise-lakes"))
    parser.add_argument("--config", type=Path, default=Path(__file__).parent / "configs/global.json")
    parser.add_argument("--verify-grads", action="store_true", help="Check both built files in OpenGrADS")
    parser.add_argument("--mpas-land", action="store_true", help="Apply raise-lakes to the annual soil MPAS land variant")
    args = parser.parse_args()
    if args.mpas_land and args.command != "raise-lakes":
        parser.error("--mpas-land requires raise-lakes")
    config = load_config(args.config)
    if args.command == "plan":
        print(json.dumps(plan(config), indent=2))
    elif args.command == "fetch":
        fetch(config)
    elif args.command == "raise-lakes":
        from src.lake_terrain import apply

        apply(config, verify=args.verify_grads, mpas_land=args.mpas_land)
    else:
        from src.global_surface import build_global

        build_global(config, args.config)
        if args.verify_grads:
            from verify_grads import main as verify_grads

            output = Path(config["storage"]["output_dir"])
            verify_grads(["--output-dir", str(output / "grads_validation"),
                          str(output / "rll_global.nc"), str(output / "surface_global.nc")])


if __name__ == "__main__":
    main()
