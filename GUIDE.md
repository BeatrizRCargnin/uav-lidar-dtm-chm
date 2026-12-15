# Step-by-step guide

This guide shows how to run the pipeline on your own UAV LiDAR data, from installing R to checking the
results. The [README](README.md) has the full description of the method, the parameters and the outputs.

## 1. Install R and RStudio

1. Install **R** (version 4.3 or later): https://cran.r-project.org
2. Install **RStudio** (optional, but it makes the next steps easier): https://posit.co/download/rstudio-desktop/

You do not need to install the R packages yourself: the first time the script runs, it installs the missing
ones from CRAN (internet access needed).

## 2. Download the script

On the GitHub page, click **Code → Download ZIP** and extract it, or download only
`pipeline_lidar_models.R`. Keep one copy of the script for each project: the settings are saved in the
script itself.

## 3. Prepare your data

| File | Required | What it must be |
|---|---|---|
| Point cloud | yes | LAS or LAZ, in a projected coordinate system in metres (e.g. UTM). A cloud exported in parts (`cloud0.las`, `cloud1.las`…) can be used as it is |
| Study-area polygon | no | `.shp` or `.gpkg` (reprojected to the coordinate system of the cloud if needed; keep the `.prj` of a shapefile). Needed for the scarp and edge profiles (without it, only vegetation cross-sections are drawn) and to clip the cloud |
| Orthophoto | no | RGB GeoTIFF of the same flight. Used in the check figures and to colour the points if the LAS has no RGB |

Before running:

- Apply any **position correction** (for example, PPP) to the point cloud first. The script keeps the
  coordinates and heights exactly as they are in the file.
- Heights stay in the **vertical reference of the file** (for example, ellipsoidal). Convert the DTM and DSM
  afterwards if you need orthometric heights.
- The ground class already in the LAS file is **not** used: the pipeline classifies the ground itself and only
  compares its result with the file's class in the report.

## 4. Fill in STEP 0 of the script

Open `pipeline_lidar_models.R` in RStudio. Everything you need to change is at the top, in
**STEP 0 — CONFIGURATION**. Use `/` in the paths (not `\`).

### 4.1 The `INPUTS` table: one row per area

One area, clipped by the polygon:

```r
INPUTS <- data.frame(
  area       = c("Scar1"),
  las        = c("C:/data/scar1/cloud.las"),
  polygon    = c("C:/data/scar1/scar1.shp"),
  clip       = c(TRUE),
  orthophoto = c("C:/data/scar1/orthophoto.tif"),
  stringsAsFactors = FALSE)
```

Two areas, the second exported in two parts, processed whole, without polygon or orthophoto:

```r
INPUTS <- data.frame(
  area       = c("Scar1", "Scar2"),
  las        = c("C:/data/scar1/cloud.las",
                 "C:/data/scar2/cloud0.las;C:/data/scar2/cloud1.las"),
  polygon    = c("C:/data/scar1/scar1.shp", NA),
  clip       = c(TRUE, FALSE),
  orthophoto = c("C:/data/scar1/orthophoto.tif", NA),
  stringsAsFactors = FALSE)
```

| Column | What to put |
|---|---|
| `area` | A short name (letters, numbers, `_` or `-`). It names the output folder `Models_<area>` |
| `las` | Path to the LAS/LAZ file. Several files of the same cloud: one cell, paths separated by `;` |
| `polygon` | Path to the polygon, or `NA` |
| `clip` | `TRUE` = process only the polygon plus `CLIP_BUFFER` m (20 m by default): faster. `FALSE` = the whole cloud |
| `orthophoto` | Path to the orthophoto, or `NA` |

### 4.2 The other settings of STEP 0

| Setting | What to put |
|---|---|
| `OUTPUT_DIR` | Folder where the results are written |
| `RAM_GB` | RAM of your computer in GB (Windows: Settings > System > About). It decides how many points are processed at once |
| `EPSG` | Only used if the LAS has no coordinate system (default 31982, SIRGAS 2000 / UTM zone 22S) |
| `SURVEY_INFO` | Optional: platform, sensor, flight height, date… Written in the report |
| `PRODUCTS` | Which rasters to write: `c("DTM", "DSM", "CHM")` (default) or only some of them |
| `OUTPUTS` | `"essential"` (default) or `"complete"` (also the diagnostic files) |

The other parameters have tested default values and normally do not need to be changed.

**Save the file** (Ctrl+S). With more than one area, or with a large cloud, the script runs the saved file
in separate R processes, so unsaved changes would be ignored.

## 5. Run

Click **Source** in RStudio (Ctrl+Shift+S), or run in the console:

```r
source("C:/path/to/pipeline_lidar_models.R")
```

The console shows each step (`[0] Checking inputs`, `[1] Reading point cloud`… `[8] CHM`) and its time. As a
reference, a clip of 95 million points (4.1 ha, scar polygon plus 20 m, about 2,300 points/m²) took 36 minutes on a Windows laptop
with 32 GB of RAM.

- **Large clouds** are split into blocks automatically, at full density (experimental; see the README); each block runs in a separate R
  process, with its own log in `Models_<area>/blocks/`.
- **Several areas** run one after the other, each in its own R process; the log of each one is written to
  `OUTPUT_DIR/LOG_<area>.txt` and a summary to `OUTPUT_DIR/SUMMARY_areas.csv`.
- The run clears the R session at the start (on purpose), so save anything you need before running it.

## 6. Check the results

Each area gets the folder `OUTPUT_DIR/Models_<area>/`. A good order to look at them:

1. `quality/REPORT_<area>.txt`: the processing report. The quality-control summary at the end lists each test
   as OK, WARNING or FAIL. WARNING means "look at it", not "wrong".
2. `quality/CHECK_quality_<area>.png`: DTM cross-validation and the map of DTM interpolation uncertainty
   (where the DTM is less reliable, usually far from measured ground under dense canopy).
3. `quality/CHECK_CHM_<area>.png`: the canopy height model.
4. `figures/PROFILES_map_<area>.png` and `figures/PROFILE_<nn>_<type>_<area>.png`: terrain and vegetation profiles,
   with the ground and vegetation points, the DTM and the top of the CHM.
5. `checks/`: figures of the wires, roofs and vehicles that were detected and removed. Check them on the
   orthophoto.
6. `products/`: the DTM, DSM and CHM (GeoTIFF) to open in QGIS or ArcGIS.

## 7. Common situations

| Situation | What to do |
|---|---|
| The script stops with a message that a package could not be installed | Install it by hand with the command it prints, in an R session with internet access |
| "Permission denied" while installing a package | Restart R (RStudio: Session > Restart R) and run the script again |
| The script stops saying a package is installed but could not be loaded | Read the R error it prints. Common causes (a Windows security policy blocking a package file, a package updated while loaded, an outdated dependency) and their fixes are listed in the message |
| R runs out of memory or closes | Close other programs or increase `RAM_RESERVE_GB`. Lowering `RAM_GB` splits the cloud into blocks, which are experimental (see the README) |
| The LAS has no coordinate system | Set `EPSG` to the code of your projection |
| You only want to redo the profiles | Set `PROFILES_ONLY <- TRUE`: the script reads the DTM and CHM already written and redoes only the profiles (minutes) |
| You want to see what would be removed, without removing it | Set `MODE_AUDIT <- TRUE` |
| You want the DSM and CHM with houses, vehicles and wires | Set `REMOVE_OBJECTS_DSM_CHM <- FALSE` |

## 8. Questions and problems

If something does not work, or a result looks strange, open an issue on GitHub (**Issues → New issue**) with
the last lines of the console and, if possible, the `REPORT_<area>.txt` file.
