# Topography v2 — Reusable RLL Surface Database and VVMex Exporter

**Target repository:** https://github.com/tsengshao/PuertoRicoVVM_assets (branch: `master` unless the working tree says otherwise)  
**New working directory:** `topography.v2.rll/` at the repository root  
**Legacy reference (read-only):** `topography.v1.puertorico/`  
**VVMex reference:** https://github.com/Aaron-Hsieh-0129/VVMex/blob/main/tools/generate_init_nc.py  
**Status:** Implementation specification, not a claim that any v2 code or Maritime Continent data already exists.  
**Date:** 2026-10-14

## 0. Instructions to the coding agent

Implement a **new, reusable geographic surface-data pipeline** inside `PuertoRicoVVM_assets/topography.v2.rll/`. It must:

1. **Start with Puerto Rico**, reusing local USGS 3DEP DEM and ESA WorldCover data where available, and generate/test a geographic **0.005° master** plus arbitrary cropped/coarsened surface products.
2. **Extend the same implementation to the Maritime Continent (MC)**, with a downloadable Copernicus DEM GLO-90 and ESA WorldCover 2021 v200 pipeline. Download/process selected MC tiles once the Puerto Rico pipeline and resource checks pass; do not stop after a PR-only prototype.
3. **Support a canonical potential coverage** of all longitudes, `0°–360°`, latitudes `60°S–60°N`, at `0.005°`, **without allocating or downloading that entire global master in advance**. Populate tiled geographic data only where requested; permit additional tiles in the future.
4. **Export a NetCDF accepted by the user's current VVMex RLL configuration** after the user supplies that configuration. Do not guess or freeze `NX`, `NY`, `NZ`, `HALO`, longitude/latitude bounds, vertical coordinate, or boundary topology before then. Meanwhile, implement and test the generic RLL adapter with a small synthetic config.
5. Keep `topography.v1.puertorico/` unchanged. Reuse its algorithms, mappings and known limitations by referencing or carefully extracting them into v2 modules; do not silently alter its results or require users to replace v1.

Work from the **repository root**, not from a checkout of `topography.v1.puertorico/` alone. Review the actual files and available data on the target machine before coding. Record any missing dependencies, untracked local inputs or inaccessible external datasets rather than inventing their existence. Avoid automatically changing the VVMex repository.

### Definition of success

The v2 workflow, with one reusable source/master schema, can produce:

- PR high-resolution master and cropped/coarse products at e.g. `0.01°`, `0.025°`, `0.05°`, `0.1°` and `0.25°` where supported;
- a **complete selected MC region** master, with all intended MC islands and an auditable DEM/WorldCover tile manifest;
- experiment variants `native_land`, `mc_only`, and `all_ocean`, plus future options, **without re-downloading or rebuilding source data**;
- a config-driven, schema-validated RLL VVMex NetCDF once the actual user config is provided.

Do not report model compatibility as proven without a NetCDF schema check **and** an actual VVMex read/smoke test against the supplied configuration.

## 1. Existing code and scientific continuity

Inspect these files first:

- `topography.v1.puertorico/README.md`
- `topography.v1.puertorico/build_puerto_rico_topography.py`
- `topography.v1.puertorico/SURFACE_PARAMETER_METHODS.md`
- `topography.v1.puertorico/topo_strategy.md`, if present
- the **actual checkout** of VVMex `tools/generate_init_nc.py` and user-supplied RLL JSON, when available

The existing v1 program uses a **local equidistant cylindrical metre grid**, one large master, integer-multiple block aggregation, WorldCover class fractions, categorical mappings, topographic indexing, cave correction and VVM/VVMex NetCDF exports. **v2 changes the master coordinate system to WGS84 geographic regular lat/lon and the storage model to streamed tiles.** It must not simply change input TIFF filenames in the old program.

V1 defaults such as `main_island_only`, Puerto Rico-centered placement, 44/45 levels, and two-direction periodic cave correction are **not** v2 global defaults. In particular, current VVMex `generate_init_nc.py` interprets `geometry.longitude_bounds_deg` and `latitude_bounds_deg` as **cell edges** and generates **cell-center** coordinates. It uses `grid.horizontal.n_halo_cells`, `grid.vertical`, and additional conventions for `topo`, `height`, and `mask`.

**Scope of v2:** first target VVMex RLL and model-independent surface data. Do not prioritize the legacy Fortran VVM exporter unless it becomes trivial to reuse or the user requests it.

## 2. High-level architecture

```text
Local PR sources (USGS 3DEP + WorldCover)     Public MC sources (GLO-90 + WorldCover)
                   \                               /
                    --> source discovery / manifest
                                  |
                        streamed source windows
                                  |
                    geographic 0.005-degree tiles
                        (model-independent master)
                                  |
               region crop + scenario geometry mask
                                  |
                  conservative area aggregation
                                  |
              derived surface products / QA / caches
                                  |
                 VVMex RLL exporter (later config)
                                  |
              NetCDF with exactly required grid fields
```

**Separation of concerns:**

- **Source acquisition:** discover tiles, URL, license, checksums/ETag, download or access as COG, verify coverage.
- **Master construction:** create stable geographic, analysis-ready, model-independent tile(s); never use a model's vertical levels here.
- **Scenario transformation:** select geographic land regions and/or alter land/height without mutating the master.
- **Aggregation:** crop, regrid and coarsen surface properties into requested cell-edge grid.
- **Model export:** map fields/categories into current VVMex schema and derive `topo` and three-dimensional `mask` using the actual config.

## 3. Geographic grid specification

Canonical potential grid:

```yaml
coordinate_reference_system: EPSG:4326
longitude_convention: 0_to_360
longitude_edges_deg: [0.0, 360.0]
latitude_edges_deg: [-60.0, 60.0]
master_spacing_deg: 0.005
logical_tile_size_deg: 3.0
array_order: [lat, lon]  # ascending latitude, ascending longitude
```

- Every canonical 3° x 3° tile is `600 x 600` cells, defined by edges (not centers).
- A cell center equals `edge_min + (index + 0.5) * 0.005°`.
- Store explicit coordinate units/axis/CRS, tile bounds, version and resampling conventions.
- Support longitudes supplied in `[-180,180]` or `[0,360)` and correctly wrap the antimeridian and the `0°/360°` seam. Never duplicate a longitude endpoint.
- For VVMex RLL target grids, use **exactly** the configuration's edge bounds and `nx,ny`; do not infer spacing from a metre `DX` or snap the simulation grid to the master.
- `0.005°` is angular resolution: ~556 m at the equator in both directions, while east-west distance decreases with `cos(latitude)`. Do not label it as uniform 500 m resolution.

A full `0–360°`, `±60°` master would contain `72,000 x 24,000 = 1,728,000,000` cells (a single float32 array = **6.912 GB**, before other fields). **Never materialize this as one in-memory array or one required global file.** Keep sparse/on-demand tiles and metadata that explicitly distinguish `not built`, `source missing`, and `verified ocean`.

The master must support multiple geographical AOIs; initial testing uses Puerto Rico, subsequent full production uses a versioned MC mask/polygon. Suggested MC **download search bounding box only**: approximately `90°E–160°E, 15°S–25°N`. This box is **not the definition of MC land**; a curated polygon/selected-island rule is required for `mc_only`.

## 4. Data sources and acquisition policy

| Region | Elevation | Land cover | Coastline / selected land | Comments |
|---|---|---|---|---|
| Puerto Rico (first) | Existing local USGS 3DEP 10 m DEM | Existing local ESA WorldCover 2021 v200 | GSHHG or existing coastline / PR island geometry | Reuse local v1 raster inputs when available. Do not download duplicates unnecessarily. |
| Maritime Continent (final) | **Copernicus DEM GLO-90** to start | **ESA WorldCover 2021 v200 (10 m)** | **GSHHG** L1–L4 coastline polygons and a versioned MC selection mask | Prefer GLO-90 for complete initial coverage; GLO-30 can be an optional later resolution experiment. |

Official source endpoints:

- GLO-90/GLO-30 open AWS registry: <https://registry.opendata.aws/copernicus-dem/>
- ESA WorldCover downloads: <https://esa-worldcover.org/en/data-access>
- WorldCover AWS prefix: `s3://esa-worldcover/v200/2021/map/`
- GSHHG: <https://www.ngdc.noaa.gov/mgg/shorelines/shorelines.html>

**Caveats:** Copernicus DEM is a digital **surface** model, not necessarily bare-earth topography. Its GLO-30 Public dataset does not have every 30 m tile; GLO-90 is more suitable as the first wide-area source. WorldCover `80` means *permanent water*, including inland water; it is not by itself an ocean mask. A coastline polygon with hierarchy and proper inland-water handling is therefore needed. NoData from a DEM must **never** automatically be interpreted as ocean.

### Downloader requirements

- Provide `plan` / `--dry-run` first: enumerate the actual tiles intersecting the requested region, expected files, availability, total size estimate when measurable, cache/output locations and missing sources.
- Download only required source tiles or stream read-only COG windows; do **not** sync entire world-cover buckets or download all ±60° data.
- Support anonymous public access where supported (`--no-sign-request`), configurable endpoint, retry/backoff, resumable cache, verification (size/checksum/ETag where possible) and `--force` for explicit replacement.
- Write a `source_manifest.json` / CSV with source/version/date/URL/bounds/status/checksum or ETag, plus a license/acknowledgment file.
- Handle missing/blocked remote data by clean nonzero exit and an actionable missing-tile report. Do not mark downloads as complete based on filenames alone.
- Track required disk space; never start a very large MC transfer without reporting its estimate and confirming configured safety limits.
- Never add DEM/WorldCover tiles or massive generated NetCDFs to Git. Update `.gitignore` for `topography.v2.rll/data/`, `cache/`, `outputs/`, `*.tif`, `*.vrt`, temporary files, logs as appropriate without breaking existing patterns.

## 5. Master schema: model-independent 0.005° tiles

Use **chunked compressed NetCDF4**, or another clearly justified chunked format with a stable NetCDF export. Prefer NetCDF4 for continuity with v1; a Zarr backend can be optional, not required.

Required coordinates/dimensions:

```text
lat(lat), lon(lon)            # ascending centers, degrees_north/east
worldcover_class(11)          # original WorldCover class IDs: 10,20,30,40,50,60,70,80,90,95,100
```

Required physical and quality variables (suggested stable names; document exact units and dimensions):

| Variable | Units / meaning |
|---|---|
| `land_fraction` | [0,1] physical non-water land fraction of complete cell, coastline/WorldCover-informed |
| `ocean_fraction` | [0,1] open ocean fraction (separate from rivers/lakes) |
| `inland_water_fraction` | [0,1] permanent inland-water fraction if coastline data support it |
| `worldcover_fraction(worldcover_class,lat,lon)` | [0,1] 11 original categorical fractions of total cell area; document normalization and unknown fraction |
| `worldcover_dominant(lat,lon)` | original WorldCover class ID, not arithmetic mean of class IDs |
| `elevation_land_mean_m(lat,lon)` | physical DEM elevation averaged over **valid land only**, not diluted with ocean zeros |
| `elevation_land_max_m`, `elevation_land_std_m` | retain subgrid variability for later diagnostics; optional if costly in an initial smoke test, required before MC production |
| `slope_land_mean_percent` | area-weighted slope over valid land (with documented geodesic metric) |
| `source_valid_fraction`, `dem_valid_fraction` | explicit fractions of valid source support; missing is never silently mapped to zero/ocean |
| `land_source` / provenance attributes | source dataset, year/version, source tile IDs, resampling and datum caveats |

Store master height in **metres**. Do not quantize into model `topo` levels or write any 3D `mask` here. Keep source-level DEM/WorldCover data cached separately for later 100 m / 500 m Cartesian LES needs; the 0.005° master **cannot reconstruct** that fine detail.

For incomplete tiles, choose an explicit validity/missing-data representation. Fractions must be defined relative to a documented denominator (prefer entire cell area, with a separate unknown area fraction); do not renormalize partial observations to 100% and silently hide missing coverage.

## 6. Geographical masks and experiment scenarios

**Critical rule:** preserve the full geographic land master; make scenario masks reusable downstream transformations. Do not build the MC-only experiment into the raw/master source data.

Required scenarios:

- `native_land`: keep all real geography **inside areas with verified source coverage**.
- `mc_only`: keep land belonging to the **explicit MC land selection**, turn every other terrestrial surface within the requested model domain into model ocean. Keep selected islands, not only the largest connected component.
- `all_ocean`: ocean surface everywhere in the requested experiment domain, with zero model orography.

Useful future scenarios (design extensible, not compulsory MVP): `pr_main_island_only`, `mc_flat_land`, `mc_topography_only`, selected island subsets, `full_tropical_land`.

Implementation rules:

1. Represent MC eligibility with a **version-controlled GeoPackage/GeoJSON or explicit curated island geometry**, not a rectangular bounding box alone. Clearly record treatment of Sumatra, Java, Borneo, Sulawesi, Lesser Sunda Islands, Philippines, New Guinea, nearby small islands, Malay Peninsula, Australia and continental Asia. Start from documented candidate polygon data; flag disputed/ambiguous edge cases for review instead of silently including/excluding them.
2. **Apply the mask before or within area aggregation**, allowing subcell area fractions (`M_mc in [0,1]`). A mask imposed only after coarse majority classification can lose small islands.
3. Separate coastline/open-ocean classification from WorldCover permanent water. Preserve lakes and rivers as water surface inside a selected island when supported; do not turn them into mountains merely to fill cave depressions.
4. A location excluded by the scenario becomes **ocean in every relevant output field** (land cover, `vegtype`, `soiltype`, slope, height, albedo/GVF/LAI as applicable, sea-land mask and topo). `topo=0` by itself is insufficient.
5. **Unavailable source coverage is not sea.** `all_ocean` and verified outside-MC regions may be ocean by design, but `native_land` must reject incomplete source coverage instead of inventing land/ocean.

Do not use `v1 --all-islands` as a substitute for geographical MC selection. Keep threshold for model-grid binary land (`land_fraction >= threshold`, default can be 0.5 for comparisons) configurable, while preserving the fractional surface product. Report how much small-island area disappears after binary thresholding.

## 7. Crop, aggregation and regridding

Provide separate operations for:

1. Building source-resolution (`0.005°`) master tiles;
2. cropping by arbitrary lon/lat bounds (including dateline-crossing bounds);
3. aggregating **directly from the master** to `0.01°`, `0.025°`, `0.05°`, `0.1°`, `0.25°`, etc.;
4. regridding to a VVMex RLL grid with **arbitrary cell-edge bounds and `NX, NY`**, even if its cell edges do not align with the 0.005° master;
5. creating reproducible scenario-specific caches and QA images.

For grid cells with lon/lat edges, use spherical area weights, not equal physical area per lat/lon cell:

```text
A = R^2 * Delta_lambda * (sin(phi_north) - sin(phi_south))
```

For a target cell `T` and overlapping source cells `i`, compute:

```text
fraction_T(class c) = sum_i(overlap_area_iT * fraction_i(c) * scenario_fraction_i) / area_T
land_fraction_T    = sum_i(overlap_area_iT * retained_land_fraction_i) / area_T
mean_land_height_T = sum_i(overlap_area_iT * retained_land_fraction_i * land_height_i)
                     / sum_i(overlap_area_iT * retained_land_fraction_i)
```

The land-height average is valid only when the denominator is positive, otherwise define an explicit ocean/unknown policy. If sub-master mask detail exists (e.g. narrow-island polygons), use precise polygon/cell overlap where feasible rather than only a binary center test. **Categorical IDs must never be averaged.** Determine target dominant classes from class-area fractions, optionally combining classes mapped to the same model category before selecting the dominant model type (as in v1).

Fast block aggregation is acceptable only for precisely aligned integer-factor edges, after confirming identical origins and area handling; otherwise use conservative overlap-weighted regridding. Do not use nearest-neighbor or bilinear interpolation to estimate class fractions. Ensure adjacent output crops align exactly and have no duplicated/omitted row or column.

## 8. VVMex RLL export: deferred actual config, immediate generic interface

### Input contract

Accept:

```text
--vvmex-config /path/to/the/user/supplied/rll_config.json
--vvmex-repo /path/to/VVMex   # optional for version/schema checks or golden comparison
--scenario mc_only|native_land|all_ocean
--output /path/to/initial_surface.nc
```

Read the **actual configuration** rather than making a copy or synthesizing a production config. Support the nested VVMex fields when present:

- `grid.horizontal.nx`, `.ny`, `.n_halo_cells`, `.geometry.kind`, `.geometry.longitude_bounds_deg`, `.geometry.latitude_bounds_deg`, `.topology`;
- `grid.vertical.nz`, coordinate type, `dz`, `dz1`, optional RCEMIP vertical grid data path, and any additional parameters used by the checked-out generator;
- `netcdf_reader.source_file`, `.variables_to_read`, and relevant enabled tracer fields or other requested variables.

**Do not assume `NZ=80`, `HALO=2`, `topo(min land)=2`, a ±20° tropical band, or bottom-layer dropping.** Those are examples or legacy behavior, not universal invariants. Detect unsupported config/schema features early and fail with a specific explanation.

### Output contract

Match the currently used VVMex `generate_init_nc.py` output schema and units exactly, subject to any differences in the eventual user checkout. The current public generator writes:

```text
Dimensions: nx, ny, nz, time
Coordinates: nx, ny, nz, time
2D: lon(ny,nx), lat(ny,nx), topo(ny,nx), height(ny,nx),
    sea_land_ice_mask(ny,nx), vegtype, soiltype, slopetype,
    Tg, albedo, gvf, lai, shdmax, shdmin,
    sm1..sm4, sl1..sl4
3D: mask(nz,ny,nx)
Additional: any configured tracer fields / sources or other required variables
```

- Generator output `height` is in **kilometres**, while the model-independent master height is in **metres**. Confirm whether export `height` is **quantized model terrain height** (as in the current generator) rather than raw average elevation; do not mix meanings.
- Current `topo` is an index tied to vertical `z_up`, `NZ` and `HALO`; ocean `topo=0`, but positive land index depends on HALO. Derive it from the exact generator logic, with tests against the supplied version.
- `mask`: zero in blocked levels, one in free atmosphere; shape `(NZ,NY,NX)`. Current generator's first bottom level is blocked even over ocean. Reproduce actual convention rather than guessing.
- Current public ocean defaults include `vegtype=17`, `soiltype=14`, `sea_land_ice_mask=0`. Check ocean defaults for **every** supported field and any user-configured variant.
- `lon`/`lat` are 2D variables and the `nx`/`ny` coordinate variables contain 1D longitude/latitude centers. Preserve order and units.
- Respect `netcdf_reader.variables_to_read`; do not accidentally drop tracers that `generate_init_nc.py` would create. If generic v2 export cannot create user-defined tracer initialization, either integrate with the user's generator or explicitly block with an actionable message; never silently omit requested variables.
- Honor longitude periodicity and latitude boundary conditions from the actual model `topology`. In a typical global tropical RLL grid only zonal longitude is periodic; do not always wrap latitude like v1.
- Do not silently override the user's VVMex `source_file`: output to the explicitly requested path, log which config field to update if necessary, and verify the final loader reads that path.

### Terrain safety checks

Build model `topo` from target-grid, scenario-specific physical terrain (after optional documented smoothing), then generate `mask`; **never coarsen a previously quantized `topo` index**. Allow a bounded cave-correction step only where physically appropriate; do not fill coastal seawater, close straits, change the scenario's ocean mask or wrap through bounded latitude edges. Log pre/post topology changes, corrected cell counts, maximum physical change and land/sea changes (which should be zero unless explicitly requested). Validate terrain stays below the usable model top and no invalid/NaN land heights are inserted.

## 9. CLI and configuration proposal

Use a small explicit Python package/CLI; keep configuration in JSON for continuity with v1/VVMex. These are **proposed interfaces for the agent to implement**, not currently existing commands.

```bash
# Run from PuertoRicoVVM_assets repository root.
python topography.v2.rll/cli.py plan \
  --config topography.v2.rll/configs/pr.json --region puerto_rico

python topography.v2.rll/cli.py build-master \
  --config topography.v2.rll/configs/pr.json --region puerto_rico

python topography.v2.rll/cli.py derive \
  --config topography.v2.rll/configs/pr.json --region puerto_rico \
  --resolution 0.01 0.05 0.1 --scenario native_land

# MC: first list downloads and disk requirements, then fetch and build.
python topography.v2.rll/cli.py plan \
  --config topography.v2.rll/configs/mc.json --region maritime_continent
python topography.v2.rll/cli.py fetch \
  --config topography.v2.rll/configs/mc.json --region maritime_continent
python topography.v2.rll/cli.py build-master \
  --config topography.v2.rll/configs/mc.json --region maritime_continent

# Once the user supplies the actual VVMex RLL config:
python topography.v2.rll/cli.py export-vvmex \
  --config topography.v2.rll/configs/mc.json \
  --vvmex-config /path/to/ACTUAL_RLL_CONFIG.json \
  --scenario mc_only --output /path/to/mc_only_surface.nc
```

A v2 JSON config should provide only the data/source/cache/mask/QA conventions, such as:

```json
{
  "master": {
    "crs": "EPSG:4326",
    "lon_bounds_deg": [0.0, 360.0],
    "lat_bounds_deg": [-60.0, 60.0],
    "resolution_deg": 0.005,
    "tile_size_deg": 3.0
  },
  "storage": {
    "cache_dir": "data/cache",
    "master_dir": "data/master_0p005",
    "output_dir": "outputs",
    "max_working_memory_gb": 8,
    "max_download_gb": 100
  },
  "surface": {
    "land_threshold": 0.5,
    "preserve_fractional_land": true
  }
}
```

This fragment is not a complete runnable config; the agent must supply validated `sources`, `regions`, optional `mask_file` and defaults. Resolve file paths relative to the config location. Treat resource thresholds as configurable safeguards, not fixed requirements or claims of available machine resources.

## 10. Proposed repository layout

```text
PuertoRicoVVM_assets/
├── topography.v0.puertorico/         # existing, unchanged
├── topography.v1.puertorico/         # existing, unchanged
└── topography.v2.rll/                # NEW
    ├── IMPLEMENTATION_SPEC.md
    ├── README.md
    ├── requirements.txt             # or environment.yml, aligned with existing GDAL env
    ├── cli.py
    ├── configs/
    │   ├── pr.json
    │   └── mc.json
    ├── masks/
    │   └── maritime_continent.geojson  # curated, verified, small tracked geometry
    ├── src/
    │   ├── sources.py
    │   ├── tiling.py
    │   ├── master.py
    │   ├── regions.py
    │   ├── regrid.py
    │   ├── surface_params.py
    │   ├── vvmex_rll.py
    │   └── qa.py
    ├── tests/
    │   ├── test_grid_edges.py
    │   ├── test_tile_seams.py
    │   ├── test_fractions.py
    │   ├── test_scenario_masks.py
    │   ├── test_conservative_regrid.py
    │   └── test_vvmex_schema.py
    ├── data/                      # gitignored; downloaded original files & master
    └── outputs/                   # gitignored; derived NetCDF/figures/logs
```

Use the smallest maintainable architecture; the specific Python module names may change if justified. Avoid building a complicated framework or adding numerous dependencies where GDAL, NumPy, netCDF4, SciPy, pyproj and a minimal geometry library suffice. Preserve deterministic output and useful provenance.

## 11. Development milestones and required acceptance tests

### Phase A — Audit & Puerto Rico master (implement first)

- [ ] Inspect repository tree, v1 source, source raster metadata and local environment; document the v1 assumptions being replaced.
- [ ] Add new `topography.v2.rll/`; do not change or remove v1 files.
- [ ] Implement tile manifest and 0.005° EPSG:4326 master construction using existing PR DEM/WorldCover data.
- [ ] Build PR tiled master **with all island data retained**, plus optional scenario-specific PR main-island selection; no irreversible masking in the master.
- [ ] Derive PR 0.01° / 0.05° / 0.1° and 0.025° / 0.25° surfaces when requested; all directly from 0.005°, not chained coarsening.
- [ ] Produce PR QA maps, cell-fraction and area statistics, log and JSON summary; compare coastline, DEM peaks, areas and land-cover patterns with v1 (allow real differences from projection and aggregation; explain them).

**Gate A:** PR tiles build reproducibly, outputs have correct geographic centers/bounds, class fractions and valid-data flags; a repeat run reuses cached downloads/master without changing results.

### Phase B — Generic RLL exporter (build now; actual compatibility gate later)

- [ ] Implement parsing of VVMex nested RLL config fields and a small synthetic RLL fixture including nontrivial `HALO`, vertical-grid options, longitude seam tests.
- [ ] Implement proper area-weighted resampling, scenario application, land surface mapping and NetCDF export.
- [ ] Compare sample output against current public `generate_init_nc.py` as a **reference**, including units, dims, topo indexing, masks, oceans and any configured tracer fields.
- [ ] Add dry-run showing expected target dimensions, fields and output memory/disk estimate.
- [ ] **Pending user-provided actual RLL config:** rerun schema comparison and actual VVMex read/simulation smoke test. Do not claim this gate passed until then.

**Gate B:** all generic/synthetic tests pass, no invented production grid assumptions; real VVMex integration is clearly marked pending until config supplied.

### Phase C — Download/build the actual Maritime Continent data (mandatory final scope)

- [ ] Create and version the geographic MC **land selection** and explain island inclusion/exclusion. Independently validate that no Australian mainland, African or South American land leaks into the `mc_only` scenario. Malay Peninsula / continental Asia border is an explicit review item.
- [ ] Enumerate **all** required WorldCover v200 and Copernicus GLO-90 source tiles intersecting the agreed MC geographic extent, including coast/island buffers. Generate manifest, availability and disk plan; perform only bounded/resumable download/COG fetch.
- [ ] Fetch/process full selected MC region (not merely a toy sample) and build 0.005° tiles with explicit ocean and valid-data bookkeeping. Report inaccessible tiles rather than falsely marking completion.
- [ ] Create MC 0.025° / 0.05° / 0.1° / 0.25° derived products (or other user-requested grids), `native_land`, `mc_only`, and `all_ocean` scenarios.
- [ ] Produce large-scale maps and targeted zooms for Sumatra, Java, Borneo, Sulawesi, the Philippines, New Guinea and major narrow straits. Verify that selected islands survive master and coarse products as fractions, and document any loss in binary model mask.
- [ ] Once the user supplies actual config, generate tropical-band MC-only RLL NetCDF and perform VVMex loader/short-run test, subject to available compute resources.

**Gate C:** complete selected-region source manifest, source coverage report, MC 0.005° master, derived products, QA images and no accidental extra tropical land. If offline/unavailable, give exact blockers and executable resume commands, and report Phase C as incomplete.

### Synthetic/unit tests required from the beginning

1. Half-open grid edges/centers; no ±180°/0° duplicate cells; dateline crossing.
2. Conservation of constant fields and total fractional land area during coarsening, including latitudinal spherical weights.
3. One-cell island, narrow strait, complex coast, lake inside land, mixed class and missing DEM/WorldCover fixtures.
4. Numeric class IDs remain discrete; WorldCover class fractions have valid ranges and sum consistently with valid-coverage fraction.
5. Explicit discrimination between source missing, verified open ocean, and scenario-forced ocean.
6. Tile boundary exact-match; mosaic/seam continuity; deterministic results after cache reload.
7. Scenario masking of **all** model surface variables, with zero changed physical land outside selected area.
8. RLL `lon/lat` and `nx/ny` centers match VVMex config; `topo`, `height`, `mask` and ocean defaults match generator for synthetic fixture.
9. Bounded vs periodic cave logic; no filling selected open-ocean grid cells or plugging straits.
10. Big-domain `plan` mode uses bounded memory and reports storage before allocations/downloads.

### QA deliverables

For each built region/resolution, save:

```text
outputs/<region>/<scenario>/<resolution>/
  surface.nc
  qa_summary.json
  source_manifest.json
  map_elevation.png
  map_land_fraction.png
  map_worldcover.png
  map_missing_coverage.png
```

When an actual RLL model file is produced, include `vvmex_init.nc` and schema/smoke test results. Exact filenames may vary; record mapping in README. Use automated checks with clear failures, not only visual inspection.

## 12. Resource usage and scientific limitations

- Do not keep the 11 WorldCover layers for an entire global 0.005° grid in RAM. Chunk one source window / one 3° tile at a time; streaming reads from compressed COG are preferred.
- Record compression/chunk sizes, peak memory estimate, wall time, file counts and disk usage. Support partial failures and restarts.
- Do not confuse master 0.005° (`~0.56 km` at equator) with source 10–90 m resolution; retain original source data for future LES.
- Source DEM can include built structures/tree canopy. Record its vertical datum and conversion assumptions, especially when comparing to PR 3DEP; do not assume USGS and Copernicus heights have the same vertical datum without checking.
- V1 land-surface `soiltype` from vegetation, `Tg=300K`, fixed soil moisture and `shdmax/shdmin≈GVF` are **explicit prototype defaults**, not independent observations. Expose a `prototype_surface_params` choice, document it in NetCDF attributes/logs, and do not call its results production-quality Noah LSM initial conditions without validation. SoilGrids provides soil properties, not directly ready-made VVMex STATSGO categories; any future mapping needs scientific validation.
- Track coast/bathymetry separately. This project creates **land terrain and surface fields**; it does not by itself create a physically consistent ocean bathymetry or SST initialization.
- Store scenario mask polygons and the mapping tables under version control; do not put raw high-volume copyrighted/third-party tiles into Git. Respect provider attribution.

## 13. Expected hand-off from agent

At each phase return a concise report with:

1. Files newly added/changed and explicit statement that v1 remained unchanged;
2. exact commands run and passed/failed tests, including inputs/config versions;
3. paths, dimensions, geographic bounds, checksums, disk size and QA images for generated outputs;
4. discrepancies or unresolved conventions in VVMex `generate_init_nc.py`;
5. stage status: **PR tested / generic RLL tested / MC downloaded / MC built / actual VVMex integrated** (distinct items, not a single vague “done”);
6. any blockers, especially the **not-yet-supplied user RLL configuration**, network/storage restrictions, and the MC land-selection review.

**Do not push or merge to the remote repository without explicit authorization.** Implement locally in the repository, make minimal atomic commits only if that is already the user's working convention, and do not delete or rewrite cached original satellite data.

## 14. Primary references

- Repository root: <https://github.com/tsengshao/PuertoRicoVVM_assets>
- Legacy builder README: <https://github.com/tsengshao/PuertoRicoVVM_assets/blob/master/topography.v1.puertorico/README.md>
- Legacy builder: <https://github.com/tsengshao/PuertoRicoVVM_assets/blob/master/topography.v1.puertorico/build_puerto_rico_topography.py>
- V1 surface parameters: <https://github.com/tsengshao/PuertoRicoVVM_assets/blob/master/topography.v1.puertorico/SURFACE_PARAMETER_METHODS.md>
- VVMex generator: <https://github.com/Aaron-Hsieh-0129/VVMex/blob/main/tools/generate_init_nc.py>
- Copernicus DEM registry: <https://registry.opendata.aws/copernicus-dem/>
- ESA WorldCover: <https://esa-worldcover.org/en/data-access>
- GSHHG: <https://www.ngdc.noaa.gov/mgg/shorelines/shorelines.html>

---

**First actionable instruction:** inspect the current repository and local PR inputs, create `topography.v2.rll/` without touching v1, and get the Puerto Rico `0.005°` tiled master plus at least one correctly area-aggregated output and QA report working. Then implement the generic RLL exporter. The final geographical dataset is Maritime Continent; do not stop at Puerto Rico. Ask for the actual VVMex RLL JSON only when the exporter reaches its real-model integration gate.
