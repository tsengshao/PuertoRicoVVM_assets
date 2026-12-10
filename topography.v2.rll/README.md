# Geographic surface database and VVMex RLL export

Completed 2026-10-14: PR masters/coarse products, full-band PR test, native
~500 m PR crop, 336 MC masters with complete selected-region coverage, MC
0.025/0.05/0.1/0.25° products, and full-band `rll_mc_only.nc/.ctl`.
Thirty tests pass. OpenGrADS opened all 364 NC/CTL pairs and compared 8,372
field values with the NetCDF source. Model terrain uses the requested v1
internal-water rule: minimum terrain index 2, zero remaining four-neighbour
caves. VVMex execution was waived by the user.
`outputs/run_status.json` records stages, limitations and model file hashes;
`outputs/artifact_manifest.json` records all NC/CTL paths, sizes and hashes.

Run from the repository root. v1 is unchanged. This pipeline uses sparse
WGS84 geographic tiles: 3° × 3°, 600 × 600 cells, 0.005° spacing, ascending
latitude and longitude. Canonical longitude is 0–360°; crops and model grids
can use negative or unwrapped longitudes. All bounds describe cell edges.
The potential coverage is 0–360°, 60°S–60°N; it is never allocated globally.

Use the existing GDAL environment for raster construction:

```bash
RLL_PY=/home/C.shaoyu/miniforge3/envs/gdal/bin/python
```

`mamba activate py311` works for acquisition, aggregation, export and tests.
The installed py311 environment has no GDAL; `build-master` therefore uses
the existing `gdal` environment. Requirements are listed in requirements.txt.
No system environment was modified.

## Outputs and direct OpenGrADS access

Every NC written by v2 also has a same-name CTL with `DTYPE netcdf`, a
relative `DSET`, explicit dimension lists, geographic centers and a numeric
`UNDEF` value. Use **open**, for example:

```text
open topography.v2.rll/outputs/rll_mc_only.ctl
set gxout shaded
d height
```

Model CTLs expose `topo`, `height`, `landmask`, `vegtype`, `soiltype`,
`slopetype`, `tg`, `albedo`, `gvf`, `lai`, `shdmax`, `shdmin`, `sm1..sm4`,
`sl1..sl4` and the 3-D `mask`. Model height is in **km**. `nz` and CTL ZDEF
are atmospheric cell-center heights in **m**.

Surface/master CTLs expose `elevmean`, `elevmax`, `elevstd` in metres,
`landfrac`, `oceanfrac`, `lakefrac`, `srcvalid`, `demvalid`, `demlandvalid`,
`demmissing`, `slopepct`, `worldcover`, and eleven class planes:
`treefrac`, `shrubfrac`, `grassfrac`, `cropfrac`, `urbanfrac`, `barefrac`,
`snowfrac`, `waterfrac`, `wetlandfrac`, `mangrovefrac`, `mossfrac`.
The numeric class-plane indices follow the official WorldCover IDs
10,20,30,40,50,60,70,80,90,95,100. They are not averaged category IDs.

The available OpenGrADS installation is:
`/opt/opengrads-2.2.1.oga.1/Contents/opengrads`.
`verify_grads.py` actually opens descriptors and reads every exposed field at
a peak land cell, comparing its printed value with the NetCDF source;
results are in `outputs/grads_validation/result.json` and `grads.log`.
Descriptor syntax follows the [GrADS SDF documentation](https://sources.debian.org/data/main/g/grads/3:2.2.1-1/doc/SDFdescriptorfile.html).

Output locations:

| Location | Contents |
|---|---|
| `data/cache/dem/`, `data/cache/worldcover/` | Original MC sources; verified size/ETag/SHA256 sidecars |
| `data/cache/gshhg/` | GSHHG 2.3.7 full-resolution L1–L4 |
| `data/master/` | Canonical `E<longitude>_<N/S><latitude>.nc/.ctl` tiles and tile manifest |
| `outputs/pr/native_land/<resolution>deg/` | PR surface NC/CTL, four QA maps, summary and source manifest |
| `outputs/mc/<scenario>/<resolution>deg/` | MC surface NC/CTL and QA |
| `outputs/rll_all_ocean.nc/.ctl` | Full supplied RLL grid, all ocean |
| `outputs/rll_mc_only.nc/.ctl` | Full supplied RLL grid, selected MC geography |
| `outputs/rll_pr_only.nc/.ctl` | Full supplied tropical band with PR-only geography |
| `outputs/pr_500m/` | Direct native-source ~500 m PR crop, NC/CTL/config/QA |
| `outputs/*.validation.json` | Schema, coordinate, terrain/mask and reference-file verification |
| `outputs/golden/` | Small synthetic config and actual-generator comparison |

Generated and downloaded data are gitignored. Only code, configurations,
selection geometry and documentation are intended for version control.

## Global RLL surface

`configs/global.json` refers to the 300-day global VVMex JSON and its
reference NetCDF. The current grid is 1536 × 768 × 47, with edges at
180°W–180°E and 85°S–85°N and horizontal spacing of 0.234375° ×
0.2213541667°. The output copies the reference coordinates and its
`Tg` field exactly. The VVMex JSON selects `Tg_source: netcdf`.

```bash
$RLL_PY global_rll.py plan
fetch_job=$(sbatch --parsable global_rll.sbatch fetch)
sbatch --dependency="afterok:$fetch_job" --kill-on-invalid-dep=yes global_rll.sbatch build
```

Both stages request five CPUs. The fetch uses two whole-file transfers,
resumes partial downloads, and retains the original global rasters in
`data/cache/global/`. Files and checksums are recorded in
`outputs/global/source_manifest.json`:

- NOAA ETOPO 2022 v1 ice-surface elevation at 60 arc-seconds
  ([NCEI](https://www.ncei.noaa.gov/products/etopo-global-relief-model)).
- C3S/ESA CCI LCCS 2020 v2.1.1 at 300 m
  ([NatCap GeoTIFF](https://data.naturalcapitalalliance.stanford.edu/dataset/sts-1fbca90a60162980aa8b3c4fb9881f47b5281f40ddf1277cc2293ae1e64d9068)).

Both source rasters span 90°S–90°N. For a finer or regional run, point
`model_config` and `reference_nc` to matching VVMex grid and temperature
files and choose a new `output_dir`. A regional VVMex grid should have
longitude edges within 180°W–180°E. The global workflow integrates the
original rasters on the target grid. Terrain detail is limited by
ETOPO's 60-arc-second samples and cover detail by CCI's 300 m samples.
Pass the alternate JSON as the second script argument to both Slurm stages
(for example, `sbatch global_rll.sbatch fetch configs/finer.json`). The
fetch stage verifies an existing cache before adding it to the run manifest.

`surface_global.nc/.ctl` holds physical land-mean elevation in metres,
land and water area fractions, slope, and land cover fractions on the
VVMex grid. Water includes oceans and inland water. Each native land
sample uses its enclosing ETOPO elevation. Snow and ice keep the ice
surface height. The CCI-to-Noah crosswalk votes by spherical area and
keeps evergreen and deciduous needleleaf, evergreen and deciduous
broadleaf, and mixed forest distinct at all latitudes. CCI mosaics and
moss/lichen use documented approximate Noah classes in `src/global_surface.py`.

`rll_global.nc/.ctl` holds the VVMex fields, including quantised model
terrain and `vegtype`. Cells at or above 50% land use the land class
with the largest area. The global default fixes four-neighbour terrain
holes and raises only single water cells surrounded by four land
neighbours. This avoids promoting whole bodies of water behind narrow
straits. Review the QA for physical land area in cells below the binary
land threshold and for terrain modified by these corrections. The
prescribed `Tg` is inherited over
the whole grid, including new land cells. Soil, moisture, albedo and
vegetation parameters use project prototypes. The supplied model
configuration has `land_scheme: none`; a Noah experiment needs its
own land initialization.

### Inland water terrain

Run `$RLL_PY global_rll.py raise-lakes --verify-grads` on the global RLL
output to set each enclosed water body's terrain to the lowest adjacent
land index with a floor of `topo=2`. The water mask uses four-neighbour
connectivity and wraps across the dateline. GSHHG land and Antarctic ice
polygons identify disconnected marine water bodies such as the Black
Sea. Previously raised single-cell coastal pockets keep their treatment
when the gridded mask has no outlet. The update regenerates `topo`,
`height` and `mask`, and saves the previous file as
`rll_global_pre_lake_terrain.nc`. The staggered terrain report and CSV
list the remaining U and V face depressions.

### Terrain checks at latitude walls

On the first and last latitude rows, check for one-cell gaps along the wall
in addition to the two-dimensional terrain check. A drop to lower terrain
on the inward side can hide a gap between two higher east–west neighbors.
With `lake_terrain.fill_latitude_wall_gaps` enabled, `raise-lakes` raises
each positive `topo` that is strictly below both neighbors to the higher
of the two. Longitude wraps at the dateline and ocean stays at `topo=0`.
Recompute `height` and `mask` and check the U and V faces before using the
file. The terrain report records the changed coordinates and the
remaining gaps on each wall.

### Annual soil states and MPAS categories

`configs/global_soil.json` adds CFSR monthly mean soil data and the WPS
static data used by default in MPAS-Atmosphere. With the global RLL output
already built:

```bash
soil_fetch=$(sbatch --parsable global_soil.sbatch fetch-all)
sbatch --dependency="afterok:$soil_fetch" --kill-on-invalid-dep=yes global_soil.sbatch build
```

`rll_global_annual_soil.nc/.ctl` contains 1981–2010 day-weighted CFSR values
for 0–10, 10–40, 40–100 and 100–200 cm: `sm1..sm4` total volumetric
moisture, `sl1..sl4` liquid volumetric moisture and `st1..st4`
temperature in K. CFSR samples are remapped with spherical overlap over
complete land records. Soil moisture excludes source cells classified as
glacial by CFSR soil or vegetation maps. Uncovered land may use a nearest valid CFSR sample
within 1°. Water and permanent snow/ice keep reference moisture
placeholders. Soil temperature is filled over land including ice, with
reference `Tg` where a CFSR value is unavailable.

The model's soil categories use the MPAS default WPS STATSGO
`soiltype_top_30s` and keep the CCI land mask and CCI-derived Noah
`vegtype`. The companion `rll_global_annual_soil_mpas_land.nc/.ctl` uses
the MPAS soil and MODIS land classes where both products classify a
cell as land. It retains the CCI land mask, with CCI land fields where
MPAS assigns water. Its prototype albedo, GVF, LAI and shade fields are
recomputed with WPS class fractions on jointly classified land.
After building the MPAS land variant, run
`$RLL_PY global_rll.py raise-lakes --mpas-land --verify-grads` to apply
the same inland water and latitude wall corrections to its terrain.
The independent RLL comparison in
`mpas_category_comparison.nc/.json` uses the same MPAS defaults for soil
and MODIS `MODIFIED_IGBP_MODIS_NOAH` cover. The comparison includes a
category confusion matrix and coverage fields. MPAS meshes produce
different spatial averages because their cell boundaries differ.

Run `$RLL_PY global_soil.py apply` to update `rll_global.nc` with only the
12 CFSR soil state fields. This keeps the original CCI land and prototype
soil classes, checks all other fields against the active output, and
preserves a pre-update copy at `rll_global_pre_soil.nc`.

The 300-day model JSON is unchanged. Its current Noah initializer
broadcasts `Tg` into all four soil temperature layers. Reading
`st1..st4` from the file requires updating that initializer before a Noah
run. Moisture fields also need to be listed in the model's NetCDF reader
when land physics is enabled.

## Source acquisition and master construction

Paths in JSON are relative to the JSON file, independent of shell cwd.
The current MC download search region is 90–162°E, 15°S–27°N. The search
rectangle includes neighbouring continental land; it is **not** the MC land
selection. The initial core had 1,222 GLO-90 DEM TIFFs and 198 WorldCover
maps. The final plan includes 70 adjacent DEM halo files (1,292 DEM + 198 WC),
totalling approximately 8.698 decimal GB. `sources.dem_buffer_deg=0.01`
covers half-pixel DEM footprint offsets and native slope neighbours at the
search boundary; WC fractions use native samples inside the requested cells.
Auxiliary DEM masks, error layers and preview TIFFs are excluded explicitly.

```bash
$RLL_PY topography.v2.rll/cli.py plan --config topography.v2.rll/configs/pr.json
$RLL_PY topography.v2.rll/cli.py build-master --config topography.v2.rll/configs/pr.json
$RLL_PY topography.v2.rll/cli.py derive --config topography.v2.rll/configs/pr.json \
  --resolution 0.01 0.025 0.05 0.1 0.25 --scenario native_land

python topography.v2.rll/cli.py plan --config topography.v2.rll/configs/mc.json
python topography.v2.rll/cli.py fetch-coastline --config topography.v2.rll/configs/mc.json
python topography.v2.rll/cli.py fetch --config topography.v2.rll/configs/mc.json
$RLL_PY topography.v2.rll/prepare_mc_mask.py
$RLL_PY topography.v2.rll/cli.py build-master --config topography.v2.rll/configs/mc.json
$RLL_PY topography.v2.rll/cli.py derive --config topography.v2.rll/configs/mc.json \
  --resolution 0.025 0.05 0.1 0.25 --scenario mc_only
```

Acquisition can be split with `--datasets dem` and `--datasets worldcover`.
`--ready-only` builds tiles whose planned source files are already fetched.
Transfers are bounded by `max_download_gb` and free disk checks, use anonymous
HTTP, retry connection errors, resume `.part` files, and verify size, ETag
where present and SHA256. A filename alone is not considered a valid cache.
Use `--force` only to replace a verified source/master intentionally.

The source manifest records availability, URL, bounds, version by endpoint,
size, ETag, SHA256 and transfer failures. Re-run `plan` after split acquisition
to produce a consolidated manifest. A failed fetch exits nonzero and can be
resumed. No entire public bucket is synchronised.

Master construction uses bounded source stripes. WorldCover fractions use
all native 1/12000° samples, weighted by spherical latitude strips. An aligned
60 × 60 block path is used only after checking exact common edges. DEM reads
retain native-aligned geographic pixels. Each original 10 m WC land sample
uses the nearest native DEM value and its validity; this preserves land support
for islands narrower than a 90 m DEM pixel, unlike testing land only at DEM
centres. This adds no height detail to GLO-90, and a coarse DEM ocean-level
zero can remain the observed height of a small coastal footprint. Land-only
mean/max/variance use these supported samples; metric slopes are computed on
the native DEM with halo pixels. Pixel distances use Earth radius and latitude,
not degrees interpreted as metres. Ocean stripes verified by GSHHG need no
raster reads. MC construction uses three separate workers; PR defaults to one.
A measured full-land worker consumed about 0.8–0.9 GB RSS, so the guard reserves
1 GB per worker plus 0.3 GB for the coordinator. An earlier eight-worker run
exceeded the initial scratch-memory estimate; its observed 6–7 GB aggregate
RSS is recorded in the run report. The delivered four-GB config uses three workers.

## Scientific schema and missing coverage

Master/derived coordinates are `lat`, `lon`, their two-column bounds and
`worldcover_class`. Physical fields are:

```text
land_fraction, ocean_fraction, inland_water_fraction
worldcover_fraction(worldcover_class,lat,lon), worldcover_dominant
elevation_land_mean_m, elevation_land_max_m, elevation_land_std_m
slope_land_mean_percent
source_valid_fraction, dem_valid_fraction, dem_land_valid_fraction
dem_missing_land_fraction
```

Fractions are relative to entire spherical cell area, not renormalised valid
observations. `1-source_valid_fraction` is unknown area. Valid support for DEM
land moments is stored separately because DEM pixels and WC pixels have
different geographic support. `dem_missing_land_fraction` is observed
terrestrial support with missing DEM. An isolated WC island with zero DEM
support is also rejected during derivation/export.

GSHHG L1 identifies the ocean boundary; L2–L4 distinguish lakes and islands
inside lakes. WorldCover class 80 is permanent water, including lakes and
rivers. Open ocean is verified geometrically, not inferred from DEM NoData.
Where WorldCover and coastline disagree, the coastline excludes sea from land;
class-80 water inside L1 is classified as inland water. Physical source/master
water remains unchanged; model terrain follows the user's v1 override below.

Tile states distinguish `verified_ocean_GSHHG`, `observed`, and `source_missing`;
absent manifest entries mean **not built**. Partial masters preserve unknown
fractions and are inspectable. `native_land` derivation/export rejects unknown
support. `mc_only` only permits missing support outside the explicit scenario
selection, where the scenario deliberately sets model ocean. `all_ocean`
requires no terrain sources.

GSHHG contains small islands in 18 search-region WC tile locations absent from
the WorldCover catalog. They include several oceanic Pacific atolls and
Australian offshore territories. Their masters retain missing-source flags.
This is why a full search-rectangle `native_land` product may be unavailable
even when a complete selected MC product is possible. Never fill such gaps with
invented land cover or unreported ocean. Source/mask coverage QA records the
actual status of each run.

## MC selection and experiment scenarios

`masks/maritime_continent.geojson` is a versioned eligibility geometry derived
from actual GSHHG island components. `maritime_continent_selection.json`
records component IDs, bounds, exclusions and review items. The generator is
`prepare_mc_mask.py`.

Included: Sumatra, Java, Borneo, Sulawesi, Lesser Sunda Islands, Philippines,
New Guinea and nearby islands; Malay Peninsula south of 8°N. Excluded:
Australian mainland and Tiwi/Cocos/Christmas islands, Taiwan, Hainan,
Andaman/Nicobar west of 95°E, Micronesia/Marianas east of 129°E north of 2°N
or east of 133°E north of the equator,
and continental Asia north of the peninsula cutoff. Cape York-facing Torres
Strait islands use the explicitly recorded geographic boundary. The 8°N
peninsula cutoff and Torres Strait membership remain reviewable policies.

Selected component geometry is simplified by 0.0002° and buffered by 0.008°
for cell eligibility. This preserves complete 0.005° cells touching selected
islands, preventing tiny-island fractions from being multiplied by their own
land fraction a second time. Physical coastline and land fractions remain
unbuffered in the master. Scenario overlap is applied before aggregation;
polygon/cell overlap uses the spherical latitude integral. Mask weights are
cached separately by geometry checksum and complete grid-edge fingerprint.
Eligibility is clipped back to the candidate polygon, so its buffer cannot
extend beyond policy cuts such as 162°E.

`native_land` retains physical observations with verified support.
`mc_only` consistently converts excluded geography to ocean in every model
surface field. `pr_only` selects PR island components and excludes Savana and
western St Thomas cays using the -65.15° eastern cutoff. `all_ocean` is entirely
water, with zero orography. All scenarios
reuse sources/masters. Binary model land uses configurable `land_threshold`
(0.5 initially); QA reports fractional land lost below this threshold.

## RLL model export

```bash
python topography.v2.rll/cli.py export-vvmex \
  --config topography.v2.rll/configs/mc.json \
  --vvmex-config /data3/Aaron/rll_tropical/code_snapshot_422218/rll_tropical.json \
  --vvmex-repo /data3/Aaron/rll_tropical/code_snapshot_422218 \
  --reference-nc /data3/Aaron/rll_tropical/code_snapshot_422218/tcvvm.nc \
  --scenario mc_only --output topography.v2.rll/outputs/rll_mc_only.nc
```

Add `--dry-run` to inspect dimensions and working/file size estimates without
building fields. The supplied configuration is read directly: nx=6144,
ny=1536, nz=44, halo=2, longitude edges -180..180°, latitude edges -45..45°,
longitude periodic and latitude bounded. These are reported observations,
not defaults baked into the adapter.

Export has the same dimensions, variable names, order, numerical types and
units as the supplied `tcvvm.nc`: double surface/coordinate fields, int32
categories and int8 `mask(nz,ny,nx)`. Output is compressed NetCDF4 with modest
chunks. `nx`/`ny` are configured geographic centers; `lon`/`lat` are 2-D.
`height` is quantised terrain in km, while physical surface height stays in m.

Default/taiwanvvm/RCEMIP vertical coordinates reproduce the supplied generator.
The generator's stretching-domain constant is 15,000 m. Unknown vertical types,
the singular taiwanvvm dz=dz1 case, unsupported configured variables and
user-defined tracers without initialization are rejected explicitly. RCEMIP
text paths resolve relative to the supplied model config.

Positive terrain indices include the configured halo offset; exterior ocean topo is 0.
The bottom atmosphere mask level is 0 over both water and terrain, matching
the generator. Half-level ties round upward. Cave correction respects q1/q2
topology. Following the user's later 2026-10-14 instruction, PR and MC configs
select `surface.inland_water_terrain="v1"`: v1's four-neighbour erosion,
boundary flood-fill and shoreline dilation include enclosed lakes and narrow
inland waterways in **model terrain**, with the configured minimum terrain
index. Water surface categories stay unchanged; only topo, quantised height
and 3-D mask change. Physical masters are unchanged. The rule is tested against
the actual v1 function, with directional periodicity added for RLL grids.
Correction applies to land plus internal water terrain, and validation requires
zero remaining four-neighbour caves across the grid. The adapter's original
`preserve` option remains available, but the delivered configs use v1.
`.terrain_checks.json` records terrain minimum, external-ocean topo, internal
water counts and residual caves. This user instruction supersedes the original
specification's restriction against promoting internal water to model terrain.

Negative physical land elevations are
retained in the master and clamped to zero only for model terrain. Terrain
must stay below the usable model top. QA records correction counts and physical
height changes, with no sea/land changes from cave correction.

Prototype parameters must be explicitly enabled in config. Soil categories
come from WC; Tg=300 K, soil moisture=0.3054033, and shdmax/shdmin=GVF. Slope
categories use land-mean DEM slope as a documented prototype approximation,
rather than retaining the full v1 slope-bin distributions. These fields are
not validated Noah LSM climatological initial conditions. See ACKNOWLEDGMENTS.md
for source licensing and vertical/datum caveats.

The output path is explicit. The model JSON and VVMex checkout are never edited.
Per the user's 2026-10-14 instruction, the requested completion gate is NetCDF
generation/schema/data checks and direct OpenGrADS reading; running VVMex is
outside this task. No claim of a model simulation smoke test is made.

### PR test products

The full tropical-band PR test is `outputs/rll_pr_only.nc/.ctl`, retaining the
supplied 6144 × 1536 × 44 dimensions. It is independent of MC downloads.

The approximately 500 m PR test is a 5° longitude crop, -69..-64°, latitude
17..19°, 1058 × 445 × 44. It is aggregated directly from original 10 m
WorldCover and native 3DEP pixels using spherical overlap on arbitrary edges,
not by interpolating the 0.005° master. At 18°N dx=499.79 m and dy=499.77 m;
zonal spacing ranges 496.88–502.55 m across the crop. The original RLL JSON is
unchanged; a matching cropped config with both axes bounded accompanies the NC.

```bash
$RLL_PY topography.v2.rll/prepare_pr_mask.py
$RLL_PY topography.v2.rll/build_pr_500m.py \
  --vvmex-config /data3/Aaron/rll_tropical/code_snapshot_422218/rll_tropical.json \
  --reference-nc /data3/Aaron/rll_tropical/code_snapshot_422218/tcvvm.nc
```

With v1 terrain, the 500 m crop includes 246 internal water cells in terrain,
keeps water categories unchanged, has minimum terrain topo=2 and zero residual
single-cell caves. Physical surface coverage is complete and its native maximum
is 1335.94 m. Schema, terrain and OpenGrADS reports accompany the products.

## Validation and restart

```bash
$RLL_PY -m unittest discover -s topography.v2.rll/tests -v
python topography.v2.rll/verify_grads.py
python topography.v2.rll/verify_masters.py --config topography.v2.rll/configs/mc.json
python topography.v2.rll/verify_selection.py --config topography.v2.rll/configs/mc.json
python topography.v2.rll/cli.py validate --config topography.v2.rll/configs/mc.json \
  --vvmex-config /data3/Aaron/rll_tropical/code_snapshot_422218/rll_tropical.json \
  --reference-nc /data3/Aaron/rll_tropical/code_snapshot_422218/tcvvm.nc \
  --output topography.v2.rll/outputs/rll_mc_only.nc
```

Tests cover edge centers/seams, spherical conservation at arbitrary bounds,
one-cell islands, lakes/straits, missing source and DEM support, complete
scenario transformations, deterministic source/scenario cache reloads,
categorical voting, topology, halo/vertical/mask conventions, CTL class-plane
dimensions and global plan memory. A synthetic halo=3 grid has also been
generated by the actual snapshot generator; every NC variable matches v2's
all-ocean output exactly. The supplied full-size all-ocean file passes the
actual tcvvm.nc schema comparison.

PR coarse products conserve about 8,842.51 km² fractional land and retain a
native DEM maximum of about 1,335.94 m. v1's existing 1,600 m product reports
8,660.48 km² binary main-island land and a maximum **coarse mean** of 1,190.48 m.
The differences are expected: v2 retains all islands, separate inland water,
fractional areas and native maxima; v1 removed disconnected islands, thresholded
the mask and diluted coastal heights with water zeros. They are not directly
the same diagnostic. PR elevation/coastline maps are available in its QA folders.

After interruption, re-run fetch and build-master; completed verified sources
and manifested tiles are reused. Changed sources or processing conventions
require an explicit master rebuild with `--force`. Generated QA and validation
reports, not this README, are the authoritative record of completed artifacts.

The broad search rectangle contains unsupported offshore islands, so its full
`native_land` derivation must reject source gaps. A verified native-geography
crop can be generated with `--bounds 119 12 125 20` (Luzon and neighbouring
Philippine geography). Bounds are always stored in the product and QA summary.
MC QA includes nine named island/strait zooms configured in `configs/mc.json`.

One unsupported WVS sandbar, GSHHG id 134807 near 121.556°E, 10.704°N,
has about 0.045 km² area, no WorldCover 2021 class and all-zero GLO-90 values.
The user explicitly approved excluding it from `mc_only` on 2026-10-14.
`prepare_mc_mask.py` reproduces this choice, and the selection manifest records
its bounds and evidence. Its physical master retains unknown support.
