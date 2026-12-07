# Source acknowledgments and conventions

Local Puerto Rico elevation: USGS 3DEP 1/3 arc-second DEM, reused unchanged
from v1. The raster is NAD83; PROJ network operations are disabled and the
locally available NAD83/WGS84 transform can have metre-scale uncertainty.
Elevation vertical datum is inherited from the local source; no conversion
between USGS and Copernicus height datums is claimed.

Maritime Continent elevation: Copernicus DEM GLO-90, 2021 AWS release,
accessed 2026-10-14. This is a digital surface model, including canopy and
buildings, with EGM2008 height convention. License and registry:
https://registry.opendata.aws/copernicus-dem/ and
https://dataspace.copernicus.eu/explore-data/data-collections/copernicus-contributing-missions/collections-description/COP-DEM

Land cover: ESA WorldCover 10 m 2021 v200, Zanaga et al. (2022),
https://doi.org/10.5281/zenodo.7254221, CC BY 4.0.
© ESA WorldCover project 2021 / Contains modified Copernicus Sentinel data
(2021) processed by ESA WorldCover consortium.
https://esa-worldcover.org/en/data-access

Coastline and inland-water hierarchy: GSHHG 2.3.7, full resolution L1–L4,
Wessel and Smith (1996), LGPL. Download and documentation:
https://www.soest.hawaii.edu/pwessel/gshhg/
https://doi.org/10.1029/96JB00104

Prototype soil, albedo, GVF and LAI mappings are explicitly copied from the
v1 mapping tables. Ground temperature, seasonal vegetation and soil moisture
are fixed prototype initial conditions, not observations. No bathymetry or
spatial SST reconstruction is provided.
