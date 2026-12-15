# UAV LiDAR terrain and vegetation models pipeline (DTM, DSM, CHM)

**Version:** 1.0.1 (GitHub). Latest archived release: 1.0.0 (Zenodo); see [Changes](#changes).<br>
**Author:** Beatriz da Rosa Cargnin ([ORCID 0009-0008-1675-839X](https://orcid.org/0009-0008-1675-839X)), Federal University of Rio Grande do Sul (UFRGS)<br>
**Contact:** beatriz.cargnin@ufrgs.br · **Code:** https://github.com/BeatrizRCargnin/uav-lidar-dtm-chm

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24663326.svg)](https://doi.org/10.5281/zenodo.24663326)

## About

This repository provides an R script that generates terrain and vegetation models from UAV LiDAR point
clouds. From one or more LAS/LAZ files, it produces:

- a **digital terrain model (DTM)**, the bare-ground surface, from the ground points classified by the script;
- a **digital surface model (DSM)**, the surface of the highest objects (vegetation canopy and, unless they are
  removed, buildings; by default wires, roofs and vehicles are removed, see [Method summary](#method-summary), step 2);
- a **canopy height model (CHM)**, the height of the vegetation above the ground, without pits.

Besides the three models, the script provides:

- **vegetation metrics**: CHM statistics (mean, standard deviation, percentiles and maximum height) and the
  percentage of the area in each height stratum (< 0.2, 0.2–0.5, 0.5–2, 2–5, 5–10, 10–15 and > 15 m), at
  each CHM resolution;
- **terrain and vegetation profiles**: cross-sections of the point cloud with the ground points, the
  vegetation, the DTM and the top of the CHM, drawn automatically across the study area (for landslide
  scars: along and across the main scarp, across the scar edge and across areas with more and less
  vegetation) or along lines drawn by the user;
- **quality control** without reference data: point and ground density, gaps, DTM cross-validation, a map
  of the DTM interpolation uncertainty, and consistency checks of the CHM;
- a **processing report** with the software versions, the input files and all the parameters used.

The script was developed and tuned for **steep slopes**: UAV LiDAR surveys of landslide scars on forested
hillslopes in southern Brazil, with scarps, bare banks and dense native vegetation where few pulses reach the
ground beneath the canopy. The ground classification (slope-dependent refinements), the DTM smoothing and the
automatic profiles (along and across the main scarp) were designed for this terrain. It can be applied to other
UAV LiDAR surveys, but on flat, urban or agricultural areas some defaults may need adjusting (see [Limitations](#limitations)). Power lines, roofs and vehicles can be detected and removed before the models
are built: they are always removed from the DTM (terrain) and, by default (`REMOVE_OBJECTS_DSM_CHM = TRUE`),
also from the DSM and the CHM, so that the CHM represents vegetation only. Set `REMOVE_OBJECTS_DSM_CHM = FALSE`
to keep them in the DSM and the CHM.
Several areas can be processed in a single run, and each area can be clipped to a study-area
polygon to save time.

---

## Quick start

1. Install R (version 4.3 or later) and, optionally, RStudio.
2. Download `pipeline_lidar_models.R`.
3. Open it and, in STEP 0, fill in `INPUTS` (point cloud, optional polygon and orthophoto), `OUTPUT_DIR` and
   `RAM_GB`. Save the file.
4. Run it (`Source` in RStudio). Missing R packages are installed automatically the first time.
5. Open `Models_<area>/quality/REPORT_<area>.txt` and the figures in `quality/` and `figures/`.

The [step-by-step guide](GUIDE.md) explains each step, how to fill in STEP 0 and what to do in common situations.

## How to cite

If you use this code, please cite this software record:

> Cargnin, B. da R. (2026). *UAV LiDAR terrain and vegetation models pipeline (DTM, DSM, CHM)* (Version 1.0.0)
> [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24663326

Version 1.0.1 is not archived in Zenodo; cite the 1.0.0 record and state the version used.

A machine-readable citation is provided in `CITATION.cff`.

---

## Files

| File | Content |
|---|---|
| `pipeline_lidar_models.R` | The pipeline (single R script; all inputs are set at the top, in STEP 0) |
| `README.md` | This file |
| `GUIDE.md` | Step-by-step guide: installing, filling in STEP 0, running and checking the results |
| `CITATION.cff` | Citation metadata |
| `LICENSE` | License terms |
| `docs/img/` | Example figures shown in this README |

## Requirements

- R ≥ 4.3 (tested with R 4.6.1 on Windows 11)
- R packages: `lidR` ≥ 4.0.0 (tested with 4.3.3; the script stops with an older version), `terra` (tested 1.9.50),
  `sf` (1.1.3), `RCSF` (1.0.2), `data.table`, `geometry`
  and `rlas` (installed with `lidR`; used to write the `.lax` spatial index). Missing packages are
  installed automatically from CRAN at the start of the run (internet access needed); if the installation
  fails, the script stops and prints the command to install them. `rstudioapi` may be called when
  the script is run from RStudio with more than one area or with blocks, to find the path of the script
  (alternatively, set `SCRIPT_PIPELINE`).
- Memory: set `RAM_GB` in STEP 0 to the RAM of your computer (Windows: Settings > System > About; default 32)
  and, if you want, `RAM_RESERVE_GB` to the GB kept for the operating system and other programs (safety margin;
  default `NULL`: 12% of `RAM_GB`, at least 2 GB). The pipeline processes the whole cloud (or the whole
  clip) in one piece and splits it into blocks only if it has more points than fit in the remaining memory:
  (`RAM_GB` − reserve) × 10⁹ / `MEM_BYTES_PER_POINT` (250 bytes, the estimated peak per point; the count is in
  the script). A site with 107 million points ran whole on a 32 GB Windows laptop. If `RAM_GB` − reserve is not
  positive, the script stops.

  | `RAM_GB` | Reserve (auto) | Points at once |
  |---|---|---|
  | 8 | 2 GB | ~24 million |
  | 16 | 2 GB | ~56 million |
  | 32 | 3.84 GB | ~112 million |
  | 64 | 7.68 GB | ~225 million |

  A numeric `POINTS_MAX` overrides this limit (`Inf` = no limit). When an area has a polygon and `clip = TRUE`, the points in the clip are estimated
  before reading from a systematic sample of the file (about 2 million points). If the estimate exceeds the
  limit, the area is split into blocks (`BLOCKS_AUTO = TRUE`) or, with `BLOCKS_AUTO = FALSE`, the reading is
  randomly thinned. Without a clip (`clip = FALSE`), a cloud above the limit is split the same way over the
  footprint of the data (5 m cells with points in a systematic sample, plus 10 m); with `BLOCKS_AUTO = FALSE` it
  is read whole, with a warning. The log and the report give one line with the RAM set in `RAM_GB`, the points at once,
  the estimated points and the decision (one piece or blocks). Close other programs before a large run.
- Blocks are **experimental**. Inside a block the CSF can fail near the edge of the data: in one development
  site, one block lost the ground of a plateau at the edge of the data, on top of a ~45 m scarp, and its DTM lay
  about 30–45 m too low there, while in the whole run the plateau kept its ground except for a strip at its rim
  (a wider block edge, 50 m, did not avoid it).
  Process the cloud whole whenever possible. Each block reads the same area as the whole run (polygon +
  `CLIP_BUFFER`, or the footprint of the data without a clip), limited to its core plus an edge of `BLOCK_EDGE` m (default 20 m), and the mosaic keeps only the
  cores. The division uses the density map of the systematic sample (5 m cells), so each block, with its edge,
  stays under `BLOCK_TARGET` (0.8) of the limit even where flight lines overlap. After the mosaic, an automatic
  check lists areas with CHM > `BLOCK_CHECK_CHM_MAX` (40 m) or with the DTM
  more than `BLOCK_CHECK_DTM_DROP` (10 m) below the median of the surrounding `BLOCK_CHECK_WIN_M` (41 m), in the
  report and in `quality/BLOCKS_suspect_cells.csv`; check any area listed. With `Rscript`, the exit code is 1 when
  a block failed (its core is a hole in the mosaic).

## Sensors and input requirements

The script reads standard LAS/LAZ files and does not depend on the drone or sensor brand. It was developed
and tested with a DJI Matrice 400 RTK with a Zenmuse L3 LiDAR, but point clouds from other UAV LiDAR
sensors can be used if the file has:

- projected coordinates in metres (e.g. UTM); if the header has no CRS, set `EPSG`;
- the return fields `ReturnNumber` and `NumberOfReturns` (used for the pulse density, the canopy cover
  checks and the object detection; the ground classification does not use them);
- RGB colour (optional): if missing, colour is taken from the orthophoto; without either, the colour
  criteria are switched off.

A previous ground classification is not needed (if present, it is only used for comparison).
The default thresholds were set for dense UAV LiDAR (hundreds of points/m²); with much sparser clouds,
some parameters (e.g. the resolution `RES`) may need adjusting, and the quality-control report helps to
check this. Photogrammetric (SfM) point clouds are not supported or tested: they have no returns beneath
the canopy and only one "return" per point.

## Input data

Each row of the `INPUTS` table (top of the script) is one area, processed independently:

| Column | Required | Description |
|---|---|---|
| `area` | yes | Area name, used for the output folder and file names (letters, numbers, `_` or `-`) |
| `las` | yes | Path to the LAS/LAZ file. A cloud exported in parts can be given as several paths separated by `;` (they are read together) |
| `polygon` | no | Study-area polygon (`.shp` or `.gpkg`). Needed for the scarp and edge profiles (without it, only vegetation cross-sections are drawn) and, if `clip = TRUE`, for clipping |
| `clip` | no | `TRUE`: process only the polygon plus a buffer of `CLIP_BUFFER` m (faster); `FALSE`: process the whole cloud |
| `orthophoto` | no | RGB orthophoto (`.tif`), used for the visual checks and to colour the points if the LAS has no RGB |

Example:

```r
INPUTS <- data.frame(
  area       = c("Site1", "Site2"),
  las        = c("C:/data/site1/cloud.las",
                 "C:/data/site2/cloud0.las; C:/data/site2/cloud1.las"),
  polygon    = c("C:/data/site1/scar.shp", NA),
  clip       = c(TRUE, FALSE),
  orthophoto = c("C:/data/site1/ortho.tif", NA),
  stringsAsFactors = FALSE)
OUTPUT_DIR <- "C:/results"
```

The point cloud must be in a projected coordinate system in metres (e.g. UTM). If the LAS header has no CRS,
`EPSG` is used (default 31982, SIRGAS 2000 / UTM zone 22S). Ground classification in the LAS file is **not**
used for processing (it is only compared with the pipeline's own classification in the quality-control report).

Elevations are kept in the vertical reference of the input file; the script does not transform heights.
In the development data, Z values are ellipsoidal heights (SIRGAS 2000). Apply any position correction
(e.g. PPP) to the point cloud before running the script, and convert the DTM and DSM to orthometric heights
before comparing them with sources in another vertical reference. Optional control points
(`CONTROL_POINTS`: CSV with columns `x`, `y`, `z` and, optionally, `class` = `open` / `vegetated`) must be in
the same CRS and vertical reference as the LAS.

## How to run

1. Open `pipeline_lidar_models.R` in RStudio (or any R session).
2. Fill in `INPUTS`, `OUTPUT_DIR` and `RAM_GB` (the RAM of your computer; default 32 GB) in STEP 0, and `EPSG`
   if the LAS has no CRS. **Save the file**.
3. Run the whole script (`Source`, Ctrl+Shift+S in RStudio), or from a terminal: `Rscript pipeline_lidar_models.R`.

With more than one area, each area runs in a separate R process (clean memory; an error in one area does not
stop the others). The log of each area is written to `OUTPUT_DIR/LOG_<area>.txt` and a summary to
`OUTPUT_DIR/SUMMARY_areas.csv`. The other parameters (resolutions, filters, profiles, quality control) have
default values documented in the script and normally do not need to be changed.

`PRODUCTS` (STEP 0) selects the rasters to produce: any of `"DTM"`, `"DSM"` and `"CHM"` (default: the three).
Steps that no requested product needs are skipped: with `"DSM"` only, the ground classification, DTM, CHM and
profiles are skipped. The object detection still runs when `REMOVE_OBJECTS_DSM_CHM = TRUE` (the default), because
the DSM then excludes the wire and vehicle points (under roofs and vehicles the DSM is not replaced by the DTM, which is not
computed); with `REMOVE_OBJECTS_DSM_CHM = FALSE` it is skipped too and a DSM-only run
is much faster. In both cases the DSM is not raised to the DTM (step 5 of the Method summary), so cells whose
highest point lies below the terrain (e.g. low noise at the edge of the data) are kept as measured. With `"DTM"`
only, the CHM, its metrics and the profiles are skipped. The CHM always needs the ground classification. In
blocks, the profiles are drawn from the DTM and CHM mosaics, so they are skipped (with a warning) unless both
are requested. The report lists what was written and what was skipped.

## Outputs

For each area, a folder `OUTPUT_DIR/Models_<area>/` with:

| Subfolder | Files |
|---|---|
| `products/` | DTM, DSM and CHM (GeoTIFF; default 0.20 m grid; CHM also at 0.10 and 1.00 m, DTM also at 1.00 m); masks of removed objects and of sparse-ground areas; optionally the cleaned, classified point cloud (LAZ, ground = class 2; with blocks, one LAZ per block core, `CLOUD_classified_b<n>_<area>.laz`, without overlap) |
| `quality/` | Processing report (`REPORT_<area>.txt`); vegetation metrics and height strata by resolution (CSV); quality-control table (OK / WARNING / FAIL); DTM cross-validation (CSV) and DTM interpolation uncertainty map (`UNCERTAINTY_DTM`, GeoTIFF); comparison with the ground class of the input file |
| `figures/` | Terrain and vegetation profiles (PNG), map of the profile lines (PNG), profile lines (GeoPackage) and profile table (CSV) |
| `checks/` | Figures and tables to check the detected and removed wires, roofs and vehicles |

With blocks, `quality/` also holds `BLOCKS_division.csv`, `BLOCKS_quality.csv` and, when the mosaic check finds
something, `BLOCKS_suspect_cells.csv`.

The CHM is pit-free (gaps in the canopy are filled from the higher layers), whereas the DSM is not; in addition,
CHM heights are normalised by the ground TIN, not by the smoothed DTM. In canopy gaps (about 1% of the cells in the
development sites) the CHM is therefore not equal to DSM − DTM and can lie up to several metres above it.

## Example outputs

Results for landslide scar 12 (Veranópolis, RS, Brazil), from the cloud `H80C.laz` of the dataset
https://doi.org/10.5281/zenodo.24693072 (DJI Matrice 400 RTK with Zenmuse L3, cross flight planned at 80 m),
clipped by the scar polygon plus 20 m (4.12 ha processed, 95.2 million points, about 2,300 points/m²). The run took about 36 min on a Windows
laptop with 32 GB of RAM. Quality control: 17 OK, 2 WARNING, 0 FAIL.

**Products.** DTM, DSM (hillshade) and CHM at 0.20 m. Red line: scar polygon; white: no data.

![DTM, DSM and CHM of the example](docs/img/products.png)

**Profiles.** Automatic profile lines: Y (down the scar, through the scarp) and X (across the scar, below the
scarp), cross-sections through the most, medium and least vegetated parts of the scar, and profiles across the
edge (forest | scar). Vegetation and edge profiles do not cross other profiles and stay at least
`PROFILES_SEP_M` / 2 (12.5 m) from them; the Y and X profiles cross by design. Without a polygon, only the
vegetation cross-sections are drawn, over the footprint of the data.

<img src="docs/img/profiles_map.png" alt="Map of the profile lines" width="600">

Profile Y, down the scarp: ground and vegetation points in a 1 m strip, DTM and top of the CHM. Grey: outside
the scar.

![Profile down the scarp](docs/img/profile_scarp.png)

Profile 12, across the edge (here spanning the whole width of the scar): forest outside the scar on both sides
(grey), tall edge trees and low regrowth on the scar floor.

![Profile across the edge of the scar](docs/img/profile_edge.png)

**Quality control.** DTM cross-validation error (LE95) by distance to the measured ground and slope class
(left; dotted lines at 0.3 and 0.5 m) and DTM interpolation uncertainty (LE95, right).

![DTM cross-validation and interpolation uncertainty](docs/img/quality.png)

## Method summary

1. Noise removal with a statistical outlier filter: for each point, the mean distance to its 15 nearest
   neighbours is computed, and points exceeding the mean plus four standard deviations of this distance are
   labelled as noise. Because a few isolated returns far from the cloud (e.g. birds) inflate the mean and the
   standard deviation, points whose mean distance exceeds 50 times the median (`SOR_GROSS_FACTOR`) are labelled
   as noise beforehand and left out of the threshold estimate; the filter therefore removes at least the points
   removed by the standard formulation (`SOR_GROSS_FACTOR = Inf` gives the standard filter). The cloud is always
   indexed as airborne data (`sensor = "als"` in `lidR`): otherwise `lidR` may take a dense cloud on a steep
   slope as terrestrial and use a 3D index, which in one development site returned inexact neighbour distances
   for isolated points and was much slower. Points removed as noise that lie at ground level and are confirmed
   by neighbouring ground points are returned to the ground class later (`GROUND_RESCUE_NOISE`), as are points
   removed as objects that lie within 0.05 m of the DTM (`GROUND_RESCUE_OBJECTS`).
2. Detection of power lines, roofs and vehicles on a thinned cloud (geometric and colour rules). These points
   are excluded from the ground classification (DTM). By default (`REMOVE_OBJECTS_DSM_CHM = TRUE`) the wire
   points are left out of the DSM and the CHM, and the DSM takes the DTM value under roofs and vehicles (masks
   widened by `ROOF_BUFFER_DSM_CHM` = 1.5 m and `VEH_BUFFER_DSM` = 0.5 m; not with `PRODUCTS = "DSM"` only, which
   has no DTM). In the CHM, roofs (mask widened by 1.5 m) have no data (`ROOF_AS_NA = TRUE`; or are filled from
   the neighbours with `FALSE`) and vehicles have height 0. With `REMOVE_OBJECTS_DSM_CHM = FALSE` everything stays
   in the DSM and the CHM (wires then appear in the CHM as thin strips several metres high). The removed areas,
   including the cells where wire points were removed, are in `mask_removed`. Objects that the automatic rules
   miss (e.g. a single pole) can be removed with a polygon in `POLYGONS_REMOVE` (whole column removed, treated
   as a roof); `POLYGONS_VEHICLES` does the same for vehicles.
3. Ground classification with the Cloth Simulation Filter (Zhang et al., 2016; `RCSF`) with slope
   post-processing (threshold 0.15 m, cloth resolution 0.30 m, rigidness 1, 500 iterations), plus slope-adaptive
   local refinements of the ground points, following the idea of slope-based filters (Vosselman, 2000) and of the
   improved CSF of Cai et al. (2023); the morphological operations of that method are not implemented.
4. DTM by TIN interpolation of ground points, then smoothed with a 2D Savitzky-Golay filter
   (2nd-degree polynomial) at three scales: over the whole DTM, a 0.4 m radius with the change limited to
   ±0.03 m (`SG_FINE`); where measured ground is missing, a 1.4 m radius with a weight growing from 0 at
   0.15 m to 1 at 0.5 m from the nearest ground point; and from 1.5 m away from measured ground (full weight
   at 3 m), a 3.0 m radius. The two wider filters can round sharp breaks, such as scarp edges, where ground
   points are missing. Under removed roofs the DTM is also smoothed by a moving average.
5. DSM from the highest point per cell, gaps filled by TIN; where the DTM lies above the DSM, the DSM is
   raised to the DTM (default, `DSM_RISES_TO_DTM = TRUE`).
6. Height normalisation, point by point, by the TIN of the ground points (not by the published, smoothed DTM
   raster; with `USE_DTM_SMOOTH = TRUE` or `DTM_EXTERNAL` the normalisation uses that raster instead), and
   pit-free CHM (Khosravipour et al., 2014; `lidR::pitfree`). Points more than 0.5 m below the ground or 60 m
   or more above it are discarded as noise. Because of the smoothing of the DTM and the
   adjustment of the DSM, the published CHM is not exactly DSM − DTM.
7. Quality control without reference data: point density and distribution, ground density, DTM
   cross-validation with robust statistics (Höhle and Höhle, 2009), spurious depressions after depression
   filling (Planchon and Darboux, 2001), CHM consistency checks, and comparison with the ground class of the
   input file. The source of each threshold is given per indicator in the report: pulse density uses the
   quality-level thresholds of the USGS Lidar Base Specification (U.S. Geological Survey, 2025) as published;
   smooth-surface precision and the difference between overlapping swaths use the USGS thresholds in tests
   adapted by the author; point distribution and data voids at the product resolution are the author's own
   criteria. Optional control points are reported as non-vegetated and vegetated vertical accuracy (NVA, VVA;
   terms of ASPRS, 2023), with the NVA thresholds of the USGS quality levels.

Several steps draw random samples: the voxel thinning used for object detection, the subsample of points
plotted in each profile, the DTM cross-validation and, when they are active, the density homogenisation
(`DENSITY_TARGET`) and the random thinning at reading (`POINTS_MAX` exceeded with `BLOCKS_AUTO = FALSE`).
R's generator is seeded with `SEED` at the start and with `QA_SEED` before the cross-validation, and the
thinning at reading uses the internal seed of LASlib, so a rerun with the same input, parameters and package
versions is expected to give the same result.

## Limitations

- Ground classification combines the CSF with slope-adaptive refinement rules (downward refinement, lower
  envelope on slopes, bare-bank recovery, pit filter) whose parameters were tuned on the development sites.
  They have not been evaluated against independent ground truth, and their sensitivity has not been quantified.
  These rules and the factor of 50 of the noise filter (`SOR_GROSS_FACTOR`) were set on five areas surveyed with
  a single sensor (DJI Zenmuse L3).
- Where dense ground-level vegetation is not penetrated by the pulses, the DTM approximates the top of that
  layer. Vegetation lower than a few tens of centimetres (of the order of the CSF threshold, 0.15 m, and of
  the envelope tolerance, 0.25 m) cannot be separated from the ground, so the lowest CHM strata (< 0.5 m)
  should be interpreted with caution. Points between −0.5 and 0 m after normalisation are set to 0.
- The DTM cross-validation and the `UNCERTAINTY_DTM` map describe the interpolation error of the ground TIN
  only. They do not include classification errors, systematic bias or positioning error. The published DTM is
  additionally smoothed (see Method summary, step 4), so the CHM is not exactly DSM − DTM. The CHM is also
  pit-free and the DSM is not: in about 1% of the cells, in canopy gaps, the CHM lies above DSM − DTM, by up to
  several metres (see Outputs).
- The block mode is experimental. The ground classification of each block depends on its own extent: in one
  development site the CSF did not reach a plateau at the edge of the data, on top of a ~45 m scarp, in one
  block, but did in the whole run. The mosaic check flags such areas; it does not correct them. Process the
  cloud whole whenever the memory allows (the default).
- The check of ground lying above the 2nd lowest point of a cell (T12 in the report) detects vegetation taken
  as ground only where a lower point exists in the cell; under vegetation that the pulses do not penetrate,
  it cannot detect it.
- Most pass/fail thresholds in the quality-control report are criteria defined by the author for UAV LiDAR;
  the report states, for each indicator, whether the threshold is the author's own or taken from the USGS
  Lidar Base Specification. The USGS thresholds were designed for airborne lidar assessed per swath; for dense
  UAV data over steep slopes some of them are only reported.
- Elevations are given in the vertical reference of the input file (ellipsoidal heights in the development
  data); convert them before comparing with orthometric sources.
- Default parameters assume dense UAV LiDAR with low ranging noise. Other sensors may require re-tuning,
  particularly the ground threshold and the multiple-return criteria used in object detection.
- The rules to detect wires, roofs and vehicles are heuristics tuned on the study areas (rural slopes in
  southern Brazil). In other settings, check the figures in `checks/` and adjust or switch the detection
  off (`REMOVE_WIRES`, `REMOVE_ROOFS`, `REMOVE_VEHICLES`). Small or light-coloured roofs can be missed, and
  flat, rigid ground (a road cut into a slope) can look like a roof; a roof patch whose surface climbs more
  than `ROOF_ZRANGE_MAX` (4 m) is not removed. Use `POLYGONS_REMOVE` / `POLYGONS_PROTECT` for what the rules
  miss or take by mistake.
- The pit-free CHM closes small canopy gaps, so the cover above 2 m from the CHM tends to be higher than the
  fraction of first returns above 2 m (both are given in the report). For gap or cover analyses, compare the two.
- The defaults remove buildings, wires and vehicles from the DSM and the CHM. For urban areas, use
  `REMOVE_OBJECTS_DSM_CHM = FALSE` (large roofs can also exceed `ROOF_ZRANGE_MAX`); in agricultural areas
  (sheds, greenhouses, machines), check the figures in `checks/`. On flat terrain the slope-dependent ground
  rules have little effect, and the automatic profiles look for a scarp that may not exist.
- The quality control measures internal consistency, not absolute accuracy. Absolute accuracy requires
  independent ground control (optional inputs `CONTROL_POINTS` and `FIELD_HEIGHTS`).

## Changes

- **1.0.1** (GitHub only, 14 December 2026): missing R packages are installed automatically from CRAN at the
  start of the run, and a package that is installed but cannot be loaded is reported with the error from R.
  Profiles: without a study-area polygon they follow the footprint of the data and only the vegetation
  cross-sections are drawn; vegetation and edge profiles no longer cross, or run closer than `PROFILES_SEP_M` / 2
  to, another profile, and no longer fall over gaps in the data. Report lines say "area read" instead of "clip".
  Step-by-step guide (`GUIDE.md`) and example figures added. The DTM, DSM and CHM are the same as in 1.0.0.
- **1.0.0** (30 November 2026): first release, archived in Zenodo (https://doi.org/10.5281/zenodo.24663326).

## References

- ASPRS, 2023. ASPRS Positional Accuracy Standards for Digital Geospatial Data, Edition 2, Version 1.0.
  American Society for Photogrammetry and Remote Sensing. https://publicdocuments.asprs.org/PositionalAccuracyStd-Ed2-V1
- Cai, S., Yu, S., Hui, Z., Tang, Z., 2023. ICSF: an improved cloth simulation filtering algorithm for airborne
  LiDAR data based on morphological operations. Forests 14, 1520. https://doi.org/10.3390/f14081520
- Hijmans, R.J., Brown, A., Barbosa, A.M., Cordano, E., Dyba, K., 2026. terra: Spatial Data Analysis. R package version 1.9.50.
  https://doi.org/10.32614/CRAN.package.terra
- Höhle, J., Höhle, M., 2009. Accuracy assessment of digital elevation models by means of robust statistical
  methods. ISPRS J. Photogramm. Remote Sens. 64, 398–406. https://doi.org/10.1016/j.isprsjprs.2009.02.003
- Khosravipour, A., Skidmore, A.K., Isenburg, M., Wang, T., Hussin, Y.A., 2014. Generating pit-free canopy
  height models from airborne lidar. Photogramm. Eng. Remote Sens. 80, 863–872.
  https://doi.org/10.14358/PERS.80.9.863
- Planchon, O., Darboux, F., 2001. A fast, simple and versatile algorithm to fill the depressions of digital
  elevation models. Catena 46, 159–176.
- R Core Team, 2026. R: A Language and Environment for Statistical Computing. R Foundation for Statistical
  Computing, Vienna, Austria. https://www.R-project.org/
- Roussel, J.-R., Auty, D., Coops, N.C., Tompalski, P., Goodbody, T.R.H., Sánchez Meador, A., Bourdon, J.-F.,
  de Boissieu, F., Achim, A., 2020. lidR: an R package for analysis of airborne laser scanning (ALS) data.
  Remote Sens. Environ. 251, 112061. https://doi.org/10.1016/j.rse.2020.112061
- Roussel, J.-R., Qi, J., 2020. RCSF: Airborne LiDAR Filtering Method Based on Cloth Simulation. R package
  version 1.0.2. https://doi.org/10.32614/CRAN.package.RCSF
- U.S. Geological Survey, 2025. Lidar Base Specification 2025 rev. A. U.S. Geological Survey National
  Geospatial Program. https://www.usgs.gov/ngp-standards-and-specifications/lidar-base-specification-online
- Vosselman, G., 2000. Slope based filtering of laser altimetry data. Int. Arch. Photogramm. Remote Sens. 33
  (B3/2), 935–942.
- Zhang, W., Qi, J., Wan, P., Wang, H., Xie, D., Wang, X., Yan, G., 2016. An easy-to-use airborne LiDAR data
  filtering method based on cloth simulation. Remote Sens. 8, 501. https://doi.org/10.3390/rs8060501

## Acknowledgements

The author thanks Prof. Clódis de Oliveira Andrades-Filho (UFRGS) for the supervision of the doctoral research
in which this code was developed.

## Funding

This work was financed in part by the Coordenação de Aperfeiçoamento de Pessoal de Nível Superior – Brasil
(CAPES), Finance Code 001 (doctoral scholarship), and by the Fundação de Amparo à Pesquisa do Estado do Rio
Grande do Sul (FAPERGS), Grant No. 25/2551-0002522-2.

## License

MIT License: you may use, copy, modify and distribute the code, provided that the copyright notice and the
license are kept. If you use it in research, please cite it (see "How to cite"). See `LICENSE`.
