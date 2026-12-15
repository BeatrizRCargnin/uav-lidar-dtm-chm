# ==============================================================================
# UAV LiDAR PIPELINE 1.0.1 — DTM, DSM and CHM, with removal of wires, roofs and vehicles,
#                            processing report, orthophoto checks and quality control
#
# HOW TO USE: edit ONLY "STEP 0 — CONFIGURATION". Each row of INPUTS is one area; all outputs of an area
# go to OUTPUT_DIR/Models_<area>, with files DTM_<res>_<area>.tif, DSM_<res>_<area>.tif, CHM_<res>_<area>.tif etc.
# At the start of each run, only the folders Models_<area> and Comparison_<area> of THAT area are deleted.
#
# Author: Beatriz da Rosa Cargnin (UFRGS). License: MIT.
# Please cite as described in README.md.
#
# ------------------------------------------------------------------------------
# METHOD DESCRIPTION (for reproducibility)
# ------------------------------------------------------------------------------
# Software: R + lidR (Roussel et al., 2020, Remote Sens. Environ. 251:112061), terra, sf and
# RCSF (Cloth Simulation Filter; Zhang et al., 2016, Remote Sens. 8(6):501). The versions used,
# the MD5 of the LAS file and ALL parameters are written to REPORT_<AREA>.txt.
# random steps (voxel thinning, profile subsamples, cross-validation and, if active, density
# homogenization and thinning at reading) use fixed seeds (SEED, QA_SEED, LASlib internal seed):
# same input + same parameters + same package versions = same result.
#
# 1. READING AND NOISE
#    Reads X, Y, Z, classification, return number and number of returns, intensity and RGB.
#    Noise removed by Statistical Outlier Removal (k = 15 neighbours, m = 4 SD; same formula as lidR::sor,
#    with gross outliers > SOR_GROSS_FACTOR x the median left out of the mean/SD).
#
# 2. THINNED CLOUD AND APPROXIMATE HEIGHTS (used ONLY for object detection)
#    Random thinning to 1 point per voxel of THIN_RES (0.20 m).
#    Two CSF runs on the thinned cloud:
#     - fine (threshold 0.15 m, cloth 0.30 m, rigidness 1) -> 1 m DTM -> slope;
#     - coarse (threshold 0.5 m, cloth 1 m, rigidness 3) -> 1 m DTM by TIN. The rigid cloth does not
#       drape over vehicles and roofs, so it is the base for the detection heights.
#
# 3. VEHICLE DETECTION (grid of OBJ_RES = 0.25 m)
#    a) Per cell: max. height above the coarse DTM; height above the LOCAL ground (cell top minus
#       the lowest point in a window of VEH_WIN_LOCAL m); the LOWER of the two is used
#       (prevents roads/cut slopes, poorly represented by the coarse DTM, from looking like objects).
#       Also: fraction of multiple returns (3x3 mean), greenness GCC = G/(R+G+B),
#       brightness = mean(R,G,B) and saturation = (max - min)/max of RGB.
#    b) Candidate cell: VEH_H_MIN <= height <= VEH_H_MAX; multiple returns <= VEH_MULTI_CELL
#       (rigid surface); GCC <= VEH_GCC_MAX (not green); if VEH_COLOR_NEUTRAL, saturation
#       <= VEH_SAT_MAX and brightness >= VEH_BRIGHT_MIN (white/silver) or <= VEH_DARK_MAX (black).
#    c) Mathematical morphology: 3x3 majority filter and 3x3 closing (fill gaps at glass/edges),
#       followed by an OPENING with a window of VEH_OPENING_M (detaches the vehicle from walls,
#       fences, people and branches thinner than the window).
#    d) Patches (8-neighbourhood) with area between VEH_AREA_MIN and VEH_AREA_MAX. For each patch:
#       minimum rotated rectangle (length L, width W and rectangularity = area / rectangle area);
#       step = 75th percentile of height in the patch minus the lower quartile of height in a ring
#       of VEH_RING m around it; multiple returns; GCC; mean saturation.
#    e) Accepted if: L and W within limits; rectangularity >= VEH_RECT_MIN; surrounding terrain with
#       median slope <= VEH_SLOPE_MAX (vehicles do not park on steep slopes);
#       step >= VEH_STEP_MIN; multiple returns <= VEH_MULTI_MAX; mean saturation
#       <= VEH_SAT_MAX_PATCH; >= ORTHO_COVER_MIN of the patch over valid orthophoto.
#    f) Mask = accepted patches + VEH_BUFFER m + manual polygons (POLYGONS_VEHICLES).
#       Points removed: those between OBJ_DZ above the coarse DTM and the vehicle top
#       (90th percentile of height, capped at VEH_H_MAX, + VEH_MARGIN_TOP). Canopy above is kept.
#    Limitation: heuristic rule tuned visually with 3 vehicles (all white) in one area;
#    coloured vehicles require VEH_COLOR_NEUTRAL = FALSE or manual polygons.
#
# 4. WIRE DETECTION (thinned points with height >= Z_OBJ)
#    Per-point linearity from the eigenvalues of the covariance of the K_NB neighbours
#    (lidR::point_metrics + .stdshapemetrics), computed in N_BLOCKS strips along X with
#    overlap BUF_BLOCK. Points with linearity > LIN_TH and height >= WIRE_Z_MIN are
#    rasterized (CELL m) and grouped into patches; a patch is accepted with diagonal
#    >= WIRE_MIN_LEN, compactness (area/diagonal²) <= WIRE_MAX_COMPACT and slenderness (square root
#    of the ratio of the PCA eigenvalues of the cells) <= WIRE_MAX_SLENDER. In the full cloud, the
#    points of these cells with Z between the wire min. and max. ± Z_TOL are removed.
#    Corridor (WIRE_CORRIDOR): each accepted wire is extended WIRE_EXT_M m along its main direction
#    (PCA) with a half-width of WIRE_CORR_M m. Inside the corridor, every point >= WIRE_H_MIN_CORR m
#    above the coarse DTM that is "suspended" is removed: voxels of WIRE_VOXEL m empty from 2 voxels
#    down to WIRE_GAP_M m below it and at most WIRE_NB_MAX of the 26 neighbouring voxels occupied.
#    Ground protection: neither in wire cells nor in the corridor is a point removed if it is less than
#    WIRE_FLOOR_MIN m above the local floor (lowest point of the WIRE_VOXEL m columns around, 3x3
#    window): below a wire there are returns many metres lower; below the ground there is nothing.
#    Wires in the whole cloud (WIRE_GLOBAL): a voxel with >= WIRE_GAP_GLOBAL m of empty space below in its
#    own column and in the 8 neighbouring columns, <= WIRE_NB_MAX occupied neighbours, >= WIRE_H_MIN_GLOBAL m
#    above the coarse DTM and in an elongated patch (>= WIRE_GLOBAL_MIN_LEN m, area/length² <=
#    WIRE_GLOBAL_COMPACT) is removed as wire.
#
# 5. ROOF DETECTION (grid CELL = 0.5 m)
#    Cells with >= ROOF_MIN_PTS points, multiple returns < ROOF_MULTI, SD of Z < ROOF_ZSD,
#    mean height between ROOF_Z_MIN and ROOF_Z_MAX, terrain slope < ROOF_MAX_SLOPE and
#    GCC <= GCC_MAX_ROOF. Patches >= ROOF_MIN_AREA, solidity (area/convex hull)
#    >= ROOF_SOLIDITY_MIN, over valid orthophoto and with a step (top minus the 5th percentile of the
#    surroundings within ROOF_RING_EXT m, slope discounted) >= ROOF_STEP_MIN, and a top that is nearly level:
#    elevation range (P95 - P5 of the surface) <= ROOF_ZRANGE_MAX m (a road cut into a slope is flat and rigid
#    too, but climbs along its length). Accepted patches
#    grow ROOF_GROW_ITER passes over rigid cells of similar elevation (± ROOF_GROW_TOL) and
#    receive a buffer of ROOF_BUFFER m. The whole column of points is removed.
#
# 6. MEASURED AREA
#    Cells with points (+ 1 edge cell); internal holes without points of up to
#    HOLE_MAX_AREA m² are included.
#
# 7. DSM
#    Highest point per cell of RES m (lidR::p2r), gaps filled by TIN. With REMOVE_OBJECTS_DSM_CHM = TRUE (default)
#    it excludes the wire points and takes the DTM value under roofs and vehicles (masks widened by
#    ROOF_BUFFER_DSM_CHM / VEH_BUFFER_DSM; not with PRODUCTS = DSM only, which has no DTM); with FALSE it keeps
#    everything measured.
#    The DSM is not pit-free: in canopy gaps the pit-free CHM can lie above DSM - DTM (see 9).
#
# 8. DTM
#    Lower envelope: only the lowest point of each cell of GROUND_MIN_CELL m enters the CSF.
#    Then up to GROUND_REFINE_ITER downward refinement passes: the lowest point of a cell that lies
#    more than GROUND_REFINE_TOL m below the current DTM (TIN), and less than
#    min(GROUND_REFINE_MAX x (1 + tan β), GROUND_REFINE_MAX_LIM), becomes ground if confirmed by the
#    2nd lowest point of the cell (up to GROUND_REFINE_CORR) or by the lowest point of one of the 8
#    neighbouring cells (up to GROUND_REFINE_CORR + distance x tan β; β = slope of the 1 m DTM).
#    A candidate without a close neighbour is still confirmed if >= GROUND_PLANE_MIN other candidates
#    within GROUND_PLANE_RADIUS m lie on the same surface (Δz predicted by the DTM slope; tolerance
#    CORR + 0.1·d): sparse ground under dense low vegetation.
#    Points removed as noise by SOR (GROUND_RESCUE_NOISE, up to GROUND_REFINE_CORR above the DTM) and
#    points removed as wire/roof/vehicle (GROUND_RESCUE_OBJECTS, up to GROUND_OBJ_DZ_MAX above the DTM)
#    go through the same test and, if accepted, return as ground.
#    Pit filter: a ground point whose ring of radius GROUND_PIT_RADIUS (on the TIN) lies entirely more
#    than GROUND_PIT_DZ above it is in a small closed depression (noise/multipath) and returns to
#    non-ground; channels are not affected, because the ring crosses them downstream.
#    Bare bank (GROUND_BANK): at the edge of steep banks the CSF cuts off the ground; the lowest point
#    of 0.1 m cells without vegetation, above the DTM where slope >= BANK_SLOPE, becomes ground again if
#    connected to accepted ground (region growing). It complements the envelope: one acts where there
#    is vegetation, the other where there is none.
#    Lower envelope on slopes (GROUND_ENVELOPE; before the pit filter): in cells of GROUND_ENV_CELL m,
#    the lowest ground point of each cell within GROUND_ENV_RADIUS m is projected to the cell along the
#    slope of the DTM aggregated to GROUND_ENV_SCALE m; a ground point above >= GROUND_ENV_MIN projections
#    by more than GROUND_ENV_DZ + GROUND_ENV_TOL_D x distance returns to non-ground. With
#    GROUND_ENV_TWO_SIDES (slope >= GROUND_ENV_TWO_SLOPE), the point must lie above supports both upslope
#    AND downslope: a shrub has ground on both sides; the shoulder of a cut slope only has ground below
#    and is kept. Only in vegetated cells (green in the LAS RGB, G/(R+G+B) >= GROUND_ENV_GCC, or with a
#    point >= GROUND_ENV_VEG_H m above the ground): corrects the DTM that "rises" over dense low
#    vegetation (CSF type II error on slopes) without flattening steps in bare soil.
#    Same idea as slope-based filters (Vosselman, 2000) and the slope-adapted thresholds of ICSF
#    (Cai et al., 2023, Forests 14:1520).
#    Fine CSF on the cloud without wires, roofs and vehicles (slope post-processing CSF_SLOOP_SMOOTH,
#    threshold CSF_THR_FINE, cloth CSF_CLOTH_FINE, rigidness CSF_RIGIDNESS_FINE, CSF_ITER iterations)
#    and TIN interpolation (lidR::tin) at RES m. If USE_DTM_SMOOTH, where the nearest measured ground is
#    more than D_SPARSE m away the TIN is smoothed by a moving average of SMOOTH_DTM_WIN_M m
#    (SMOOTH_DTM_ITER passes). Under removed roofs the DTM is always smoothed. Where measured ground is
#    missing (DTM_SMOOTH_SPARSE), the TIN facets are smoothed by a 2D Savitzky-Golay filter (2nd-degree
#    polynomial, radius SG_RADIUS_M), with a weight growing from 0 at SG_DIST_START m to 1 at
#    SG_DIST_END m from measured ground; in large gaps (SG_LARGE_START to SG_LARGE_END m) a second
#    polynomial of radius SG_LARGE_RADIUS_M. Where there is measured ground (SG_FINE), a polynomial of
#    radius SG_FINE_RADIUS_M with change limited to +-SG_FINE_LIM m (removes TIN noise without rounding
#    steps). Before the final DTM, small, compact, steep-edged bumps on flat, smooth terrain (BUMP_*:
#    a car/motorbike that entered the ground class) leave the ground and join the vehicle mask.
#    Where the DTM lies above the DSM, the DSM is raised to the DTM.
#    Check (T12): % of RES m cells in which the DTM, interpolated at the position of the 2nd lowest
#    return of the cell, lies more than TOL_DTM_POINT above it (ground "floating" over a measured point).
#
# 9. CHM
#    heights normalized point by point by the TIN of the ground points (lidR::normalize_height,
#    not by the smoothed DTM raster; so CHM != DSM - DTM exactly); points with -0.5 < Z < 60 m are kept and
#    negative values set to 0. Pit-free CHM (Khosravipour et al., 2014, PE&RS 80(9):863-872;
#    lidR::pitfree with layers 0/0.5/2/5/10/15 m and max_edge 0/1.5 m) at each resolution of RES_LIST.
#    With REMOVE_OBJECTS_DSM_CHM = FALSE the CHM keeps everything measured (wires, roofs and vehicles return
#    to the cloud after the DTM). With REMOVE_OBJECTS_DSM_CHM = TRUE (default; vegetation only):
#    roofs: NA if ROOF_AS_NA (default), otherwise filled by a moving average of SMOOTH_WIN_M m;
#    vehicles: CHM = 0 up to the vehicle top (they stand on ground/road; canopy above is kept);
#    wires: removed (measured ground lies below the wire), and wire residue (WIRE_RESIDUAL; normalized
#    cloud, 0.10 m grid) is removed: a point in a cell whose top lies > WIRE_RES_DZ m above the
#    morphological opening of WIRE_RES_WIDTH m, with opening <= WIRE_RES_FLOOR m (ground or low vegetation
#    below), with no non-ground point below WIRE_RES_HMIN m within 0.15 m, more than WIRE_RES_DIST m from
#    canopy and in a line (long thin patch, or cells aligned by PCA within WIRE_RES_RADIUS m).
#    Final crop to the measured area. Metrics per resolution (mean, SD, percentiles, max.) and % of
#    area per physiognomic stratum: <0.2; 0.2-0.5; 0.5-2; 2-5; 5-10; 10-15; >15 m (intervals [a, b)).
#
# 10. QUALITY CONTROL
#    Check figures over the orthophoto and list of detected vehicles. There is no field validation:
#    the checks measure internal consistency, not absolute accuracy.
#    Quality control without reference data (QA_ON; QUALITY_<AREA>.csv and section 12 of the report):
#     A. data: pulse density, distribution (cells of 2 x ANPS with >= 1 first return) and gaps
#        (cells of 4 x ANPS without first return), as in the USGS Lidar Base Specification;
#        ground density and spacing vs. DTM resolution;
#     B. relative precision: SD of ground points around a plane in flat open cells of QA_CELL_PLANE m
#        ("smooth surface") and, if the LAS has PointSourceID per strip, difference between strips (RMSDz);
#     C. DTM: cross-validation (ground points withheld at random and in blocks of QA_BLOCKS_M m; TIN rebuilt
#        without them; bias, RMSE, NMAD and LE95 following Höhle & Höhle, 2009) by distance to measured
#        ground and slope; UNCERTAINTY_DTM map (interpolation uncertainty, LE95 per cell); T12;
#        isolated spikes; spurious depressions at 1 m after depression filling (Planchon & Darboux, 2001);
#     D. CHM: CHM - highest point of the cell (median and P05), pits in the canopy, CHM cover > 2 m vs.
#        fraction of first returns > 2 m (5 m cells) and stability of cover across resolutions;
#     E. optional: CONTROL_POINTS (NVA/VVA, ASPRS 2023) and FIELD_HEIGHTS (CHM vs. measured height).
#     F. if the LAS comes with classified ground (e.g. DJI Terra), DTM from that ground with the SAME
#        interpolation (TIN) vs. the pipeline DTM: difference by slope and vegetation height and
#        "floating ground" of each (isolates the ground classification; the file classification is not
#        used in the processing).
# ==============================================================================
# Running this script clears the R session (global environment) on purpose. A few steps test objects with exists() and several results are
# assigned inside tryCatch(); an object left over from an earlier run could be reused silently. In a child
# process (Rscript) the session is already empty. To keep your own objects, run the script with Rscript.
if (interactive() && length(ls(globalenv(), all.names = TRUE)) > 0)
  cat(sprintf(">>> Clearing the R session (%d objects) before the run (see the note in the script).\n",
              length(ls(globalenv(), all.names = TRUE))))
rm(list = ls(all.names = TRUE)); invisible(gc())

# ##############################################################################
# STEP 0 — CONFIGURATION  (this is WHERE you enter/change everything)
# ##############################################################################

# ---- 0.1 INPUTS: ONE ROW PER AREA ----------------------------------------------------------------
# Each row of INPUTS is an area processed separately; each one creates the folder OUTPUT_DIR/Models_<area>.
#   area       : area name (output folder and file suffix). Letters, numbers, "_" or "-" only.
#   las        : path to the LAS/LAZ file (use / and not \). Cloud exported in parts (cloud0.las, cloud1.las ...):
#                put the paths in the same cell separated by ";" (they are read together, as a single cloud).
#   polygon    : study-area polygon (.shp or .gpkg). Optional (NA). Used for the profiles and for clipping.
#   clip       : TRUE  = process only the polygon + CLIP_BUFFER m around it (much faster and lighter);
#                FALSE = process the whole cloud.
#   orthophoto : RGB orthophoto (.tif). Optional (NA). Check figures and point colours if the LAS has no RGB.
# With more than one row, each area runs in a separate R process (clean memory; an error in one area does
# not stop the others) and the log of each one is written to OUTPUT_DIR/LOG_<area>.txt.
# Example with two areas (replace with your own paths; remove the rows you do not need):
#   Site_A: one LAS file, clipped by the polygon, with orthophoto
#   Site_B: cloud exported in two parts, whole cloud processed, no polygon and no orthophoto
INPUTS <- data.frame(
  area       = c("Site_A",
                 "Site_B"),
  las        = c("C:/data/site_A/cloud.las",
                 "C:/data/site_B/cloud0.las;C:/data/site_B/cloud1.las"),
  polygon    = c("C:/data/site_A/study_area.shp",
                 NA),
  clip       = c(TRUE,
                 FALSE),
  orthophoto = c("C:/data/site_A/orthophoto.tif",
                 NA),
  stringsAsFactors = FALSE)
OUTPUT_DIR  <- "C:/data/results"   # output: OUTPUT_DIR/Models_<area>
CLIP_BUFFER <- 20        # m around the polygon when clip = TRUE (context for the CSF and the filters)
EPSG        <- 31982     # CRS used only if the LAS header has no CRS (31982 = SIRGAS 2000 / UTM 22S; change to yours)
# OUTPUTS: "essential" = only the products and what is needed to check them; "complete" = everything (diagnostics)
OUTPUTS         <- "essential"
# Optional (apply to all areas; NULL = not used)
DTM_EXTERNAL        <- NULL  # ready-made DTM to normalize heights. NULL = uses the DTM computed here
POLYGONS_REMOVE  <- NULL  # polygons ALWAYS removed (whole column, treated as roof)
POLYGONS_PROTECT <- NULL  # polygons where NOTHING is removed
POLYGONS_VEHICLES <- NULL  # vehicle polygons digitized on the orthophoto (.gpkg/.shp)
PROFILES_EXTRA       <- NULL  # profile lines drawn in a GIS (.shp/.gpkg), in addition to the automatic ones
# EQUAL DENSITY ACROSS AREAS (optional): thins each cloud by PULSE down to DENSITY_TARGET pulses/m² in
# 5 m cells, to compare areas without the effect of point density. NULL = whole cloud.
DENSITY_TARGET <- NULL
# MEMORY: the whole cloud (or the whole clip) is processed in one piece whenever it fits in memory; it is split
# into BLOCKS only when it does not (BLOCKS_AUTO = TRUE; with FALSE the reading is randomly thinned instead).
# Points processed at once: POINTS_MAX = NULL (default) -> (RAM_GB - reserve) x 1e9 / MEM_BYTES_PER_POINT, with
#   reserve = RAM_RESERVE_GB or, if NULL, max(2, 0.12 x RAM_GB): 8 GB -> ~24 million points; 32 GB -> ~112 million
#   (one site with 107 million points ran whole on a 32 GB Windows laptop).
#   A number in POINTS_MAX is used as given and has priority; Inf = no limit.
# MEM_BYTES_PER_POINT (peak R memory per point read), estimated from the code:
#   columns read (xyzcnriRGBp): X, Y, Z 3 x 8 B + Classification, ReturnNumber, NumberOfReturns, Intensity,
#   R, G, B, PointSourceID 8 x 4 B = 56 B; columns added (drop_w/r/o/v, i_pt, sel_baixo, Zref) ~32 B -> ~88 B
#   per point in the main cloud. filter_poi/clip_roi/normalize_height build a full copy while the original is
#   still alive (2 x 88 = 176 B), plus index vectors, logical masks and the lower-envelope table (~30 B):
#   ~205 B; with ~20% margin = 250 B.
# When there is a clip, the points in it are estimated BEFORE reading from a systematic sample of the file
# (1 point in ~n/2 million, inside the clip rectangle, counted inside polygon + CLIP_BUFFER).
RAM_GB <- 32                   # RAM of your computer in GB (Windows: Settings > System > About). Sets how many points
#                                are processed at once; clouds larger than that are split into blocks.
RAM_RESERVE_GB <- NULL         # GB kept for the operating system and other programs (safety margin). NULL = 12% of RAM_GB, at least 2 GB.
POINTS_MAX <- NULL             # NULL = computed from RAM_GB (see above); a number = used as given; Inf = no limit
MEM_BYTES_PER_POINT <- 250     # bytes per point at the peak of the run (see the count above)
# BLOCKS (experimental: see the README): runs the COMPLETE pipeline on each block (up to BLOCK_TARGET x
# POINTS_MAX points + an edge of BLOCK_EDGE m), at full density, one Rscript per block, and merges the
# products into a mosaic without the edges. Inside a block the CSF can fail near the edge of the data
# (a plateau at the edge of one site lost its ground in a block); the mosaic check below lists such areas.
BLOCKS_AUTO    <- TRUE
BLOCK_EDGE    <- 20        # m of overlap (context for the CSF and the filters): cut off in the mosaic.
#                            A 50 m edge did not avoid it on that site and took twice as long.
# automatic check of the mosaic (blocks only): cells listed in the report and in BLOCKS_suspect_cells.csv
BLOCK_CHECK_CHM_MAX  <- 40   # m: CHM above this is suspect (ground lost in a block)
BLOCK_CHECK_DTM_DROP <- 10   # m: DTM more than this below the median of its neighbourhood (2 m DTM) is suspect
BLOCK_CHECK_WIN_M    <- 41   # m: side of that neighbourhood (wide enough to see a ~30 x 30 m area without ground)
BLOCK_TARGET     <- 0.8       # fraction of POINTS_MAX per block (margin for the error of the point estimate, which follows the density map of the sample)
BLOCKS_KEEP  <- FALSE     # TRUE = keeps the rasters of each block (FALSE deletes them after the mosaic: disk space)
SCRIPT_PIPELINE <- NULL     # path of this file (found automatically; fill it in if the script says it could not find it)
# IMPORTANT: with more than one area, or with blocks, R runs the SAVED file of this script: save before running.
# LARGE CLOUDS: spatial index .lax next to the LAS (a few MB, created once): reading the clip does not
# scan the whole file. Requires write permission in the LAS folder.
CREATE_LAX   <- TRUE
MD5_MAX_GB  <- 2            # MD5 of the LAS in the report only up to this size (MD5 reads the whole file)
SAVE_LAZ  <- FALSE        # TRUE = writes the clipped, cleaned and classified cloud (ground = 2) as LAZ
# (allows reprocessing without the original cloud; ~1-3 GB per area)

# ---- 0.2 SURVEY INFORMATION (written to the report) ----------------------------
SURVEY_INFO <- c(
  "Platform"                  = "(fill in)",
  "Sensor"                      = "(fill in)",
  "Positioning"              = "(fill in)",
  "Flight height"               = "(fill in)",
  "Flight pattern"               = "(fill in)",
  "Site"                       = "(fill in)",
  "Flight date"                 = "(fill in)"
)
HAS_FIELD_VALIDATION <- FALSE   # TRUE = field validation done OUTSIDE this script (reported separately).
# if CONTROL_POINTS or FIELD_HEIGHTS (QUALITY CONTROL section, below) point to existing files, the report recognises them automatically.

# ---- 0.3 WHAT TO GENERATE --------------------------------------------------------
# PRODUCTS = rasters written (any of "DTM", "DSM", "CHM"; default = the three).
# What a product needs is computed even when it is not written:
#   DTM: ground classification (CSF + refinements), which needs the object detection (wires, roofs, vehicles).
#   CHM: needs the same ground classification (heights are normalized by the TIN of the ground points), so
#        asking for the CHM alone saves only the writing of the DTM rasters (the DTM is still computed inside).
#   DSM: with REMOVE_OBJECTS_DSM_CHM = TRUE (default) it needs the object detection (thinning, coarse CSF,
#        wires and vehicles), so asking for the DSM alone skips only the fine CSF, the DTM, the CHM, the
#        profiles and quality groups B-F. With REMOVE_OBJECTS_DSM_CHM = FALSE it needs only the noise filter
#        and the detection is skipped too (much faster). Either way the DSM is NOT raised to the DTM
#        (DSM_RISES_TO_DTM needs the DTM): it can differ in the few cells where the DTM lay above the DSM.
#   Without the CHM: no normalization, pit-free CHM, CHM metrics/strata, group D of the quality control,
#        CHECK_CHM, profiles or tree-height check (FIELD_HEIGHTS).
PRODUCTS <- c("DTM", "DSM", "CHM")
RES      <- 0.20
RES_LIST <- c(0.10, 0.20, 1.00)   # CHM. 0.10 = seedlings/shrubs; 0.20 = DTM grid; 1 = plots and maps
# (comparison with DJI products: 0.05 can be added)
DTM_RES_EXTRA <- c(1.00)           # DTM also at these resolutions (mean of the RES DTM): slope, curvature, TWI
PROFILES_ONLY     <- FALSE             # TRUE = does NOT reprocess: reads the DTM and CHM already in Models_<AREA>/products and redoes
#   only the profiles (deletes the old PROFILE_* files). Takes minutes
PROFILES_FIG    <- TRUE              # profiles of the cleaned cloud (ground, vegetation, DTM and CHM top) for presentations
# STRAIGHT profiles ("slices"): Y and X across the scarp of each head + PROFILES_PER_CLASS cross-sections in
# each vegetation tercile (most vegetated, medium, least vegetated). See linhas_fatias() for details.
PROFILES_PER_CLASS <- 3             # short cross-sections per vegetation class (inside the polygon)
PROFILES_INSIDE_MIN <- 0.7           # minimum fraction of each vegetation profile inside the polygon (narrow scar: takes the edge)
PROFILES_N_EDGE    <- 4             # profiles across the edge: PROFILES_OUT_M m in the unaffected forest + the rest inside the scar
PROFILES_SCARP_MAX   <- 2             # heads (a "Y"-shaped scar has two)
PROFILES_HEAD_RADIUS   <- 40            # m: head = highest point of the scar within this radius
PROFILES_LONG_M     <- 60            # m: length of the Y profile (PROFILES_OUT_M outside + the rest down the scarp)
PROFILES_X_DIST     <- 15            # m: the X profile crosses the scar this far below the edge of the head
PROFILES_OUT_M     <- 10            # m of unaffected terrain before the edge (Y) and on each side (X)
PROFILES_SHORT_M    <- 60            # m: length of the vegetation cross-sections (default: vegetation detail)
PROFILES_TRANSV_MIN <- 60            # m: minimum total length of X (a narrow scar gets a larger margin)
PROFILES_X_MAX      <- 120           # m: X across the scarp, edge to edge (width and volume of soil lost): special case,
#    the only long profile. The outer margin shrinks down to 5 m to fit; if it still does not fit, it is skipped
PROFILES_GRID_M    <- 10            # m: spacing of the candidate cross-sections
PROFILES_SEP_M      <- 25            # m: minimum distance between profile centres (and lines at least half of it apart)
PROFILES_EDGE_M    <- 8             # m: the longitudinal line avoids this strip along the polygon edge...
PROFILES_EDGE_WEIGHT <- 0.4           #   ...where the terrain is "raised" by 0.4 m per m of proximity (only for tracing)
PROFILES_WIDTH_M <- 1.0               # m: width of the strip of points of each profile
MODE_AUDIT   <- FALSE   # TRUE = only detects and writes candidates; removes nothing
REMOVE_WIRES     <- TRUE
REMOVE_ROOFS <- TRUE
REMOVE_VEHICLES <- TRUE    # vehicles / small rigid structures
REMOVE_OBJECTS  <- FALSE   # cars/people by a simpler heuristic (superseded by the vehicle rules): kept OFF
# OBJECTS IN THE DSM AND CHM: detected wires, roofs and vehicles are ALWAYS removed from the DTM (terrain).
# Here you choose whether they are also removed from the DSM and the CHM:
#   FALSE          = DSM and CHM with everything that was measured (real surface, with houses, vehicles, wires);
#   TRUE (default) = DSM without wires, roofs and vehicles (DSM = DTM there) and CHM without wires, without roofs (NA, see
#                    ROOF_AS_NA) and with vehicles at 0 (see VEH_CHM_ZERO): vegetation only.
# TRUE by default: with FALSE the wires stay in the CHM as an 8-10 m strip of "vegetation"
REMOVE_OBJECTS_DSM_CHM <- TRUE
# With TRUE, the DSM takes the DTM value under roofs and vehicles (masks widened by these distances) and the CHM
# roof mask is widened too: the roof mask can be offset ~1 m from the eaves, and a vehicle whose points lie
# near the coarse ground surface may have no points removed.
ROOF_BUFFER_DSM_CHM <- 1.5   # m
VEH_BUFFER_DSM      <- 0.5   # m
USE_COLOR         <- TRUE
COLOR_FROM_ORTHO_IF_MISSING <- TRUE
THUMBS_ORTHO  <- TRUE
MAX_THUMBS   <- 24
SEED          <- 1


# ---- 0.5 FINE TUNING (normally no need to change) --------------------------------
# Detection (thinned cloud)
THIN_RES <- 0.20
Z_OBJ    <- 2.0
CELL     <- 0.5
CHUNK    <- 5e6

# Wires
K_NB            <- 10
LIN_TH           <- 0.90
WIRE_Z_MIN       <- 4.0
WIRE_MIN_LEN     <- 8
WIRE_MAX_COMPACT <- 0.15
WIRE_MAX_SLENDER     <- 0.20
Z_TOL            <- 0.30
N_BLOCKS         <- 20
BUF_BLOCK        <- 2
# Wire corridor: patches accepted as wire are extended along their own direction (the line is straight
# between poles) and, inside this corridor, every "suspended" point is removed: nothing measured right below it
# and few neighbours in 3D (a wire is 1D; canopy is a volume). Catches wire stretches missed by linearity.
WIRE_CORRIDOR    <- TRUE
WIRE_EXT_M       <- 30      # m: extension of each wire patch on both sides
WIRE_CORR_M      <- 1.5     # m: half-width of the corridor (bundle of 3-5 parallel wires)
WIRE_H_MIN_CORR  <- 2.0     # m: only points above this (over the coarse DTM) can be wire
WIRE_VOXEL       <- 0.25    # m: voxel of the test
WIRE_GAP_M       <- 1.5     # m: below the point, from 2 voxels down to this distance, it must be empty
WIRE_NB_MAX     <- 8       # max. number of occupied neighbouring voxels (of 26); canopy has more
# Wires in the WHOLE cloud (not only near detected wires): removes the "suspended" voxel (nothing below it for
# WIRE_GAP_GLOBAL m in its column and in the 8 neighbouring columns), with few neighbours (a wire is thin),
# more than WIRE_H_MIN_GLOBAL m above the ground and part of a line (elongated patch >= WIRE_GLOBAL_MIN_LEN m).
WIRE_GLOBAL         <- TRUE
WIRE_GAP_GLOBAL     <- 3.0  # m of empty space below (under a wire the ground appears; under canopy, branches and understorey)
WIRE_H_MIN_GLOBAL   <- 3.0  # m above the coarse DTM
WIRE_GLOBAL_MIN_LEN <- 5.0  # m: minimum length of the line of suspended voxels
WIRE_GLOBAL_COMPACT <- 0.15 # max. area / length² (thin line; a tuft of branches is compact)
# A wire with few returns becomes scattered dots (1-cell patches, too "short" for the test above).
# WIRE_LIN: a suspended voxel is also removed as wire if, within WIRE_LIN_RADIUS m, the suspended voxels
# form a line (PCA: length >= WIRE_LIN_LEN m and width <= WIRE_LIN_WIDTH m, >= WIRE_LIN_N cells).
WIRE_LIN        <- TRUE
WIRE_LIN_RADIUS   <- 8.0   # m
WIRE_LIN_N      <- 3     # minimum number of 0.5 m cells with a suspended voxel in the window
WIRE_LIN_LEN  <- 6.0   # m: equivalent length (sqrt(12 x variance along the line))
WIRE_LIN_WIDTH   <- 0.6   # m: maximum standard deviation perpendicular to the line (a bundle of parallel wires fits)
WIRE_LIN_GAP    <- 2.0   # m of empty space below (looser than WIRE_GAP_GLOBAL: low wire over a shrub)
WIRE_LIN_H      <- 2.0   # m above the coarse DTM (house service wires are low)
# Wire residue in the CHM (after normalization): high, thin points over open ground, with nothing below,
# aligned in a line. On a 0.10 m grid: (top - morphological opening of WIRE_RES_WIDTH m) > WIRE_RES_DZ,
# opening <= WIRE_RES_FLOOR (ground/low vegetation below), lowest non-ground point within 0.15 m
# >= WIRE_RES_HMIN (a shrub has leaves from bottom to top; a wire does not) and a line (long patch or aligned points).
WIRE_RESIDUAL   <- TRUE
WIRE_RES_WIDTH   <- 0.7    # m: width of the opening (canopy/shrub wider than this is kept)
WIRE_RES_DZ     <- 0.5    # m above the opening
WIRE_RES_FLOOR   <- 1.0    # m: maximum height of the opening below the residue
WIRE_RES_HMIN   <- 1.5    # m: nothing (non-ground) below this within 0.15 m
WIRE_RES_RADIUS   <- 8.0    # m: window of the alignment test
WIRE_RES_N      <- 3      # minimum number of aligned 0.5 m cells in the window
WIRE_RES_LEN  <- 4.0    # m: minimum length of the line
WIRE_RES_LINEWIDTH  <- 0.6    # m: maximum width (perpendicular standard deviation) of the line
WIRE_RES_GAP    <- 2.0    # m: OR vertical gap >= this between the top and the highest point below it (0.3 m window):
# wire over shrub/grass at the roadside (the floor rule <= WIRE_RES_FLOOR did not catch it).
WIRE_RES_GAP_DIST <- 3.0  # m: ...only within this distance of a detected wire. Without this limit the rule removes
# branch tips with a gap below (test area: 398 m² and 126 thousand points, against 105 m² of wire)
POLE_ON    <- TRUE   # pole: thin object (< POLE_WIDTH m in all directions), tall (>= POLE_H_MIN m) and
POLE_WIDTH     <- 1.5    #   >= POLE_DZ m above the surroundings, within POLE_DIST_WIRE m of a detected wire. Removed from the CHM
POLE_H_MIN    <- 6.0    #   (points above the surroundings + 0.3 m). A cross-arm (2 m x 0.1 m) is also thinner than the window
POLE_DZ       <- 3.0
POLE_AREA_MAX <- 2.0    # m² (top + cross-arm + remaining piece of wire)
POLE_DIST_WIRE <- 2.0    # m (the pole holds the wire: it lies practically under it)
WIRE_RES_DIST  <- 1.0    # m: minimum distance from canopy (opening > 2 m): a branch tip at the canopy edge is kept

# Roofs
ROOF_Z_MIN       <- 3.0
ROOF_Z_MAX       <- 12.0
ROOF_MAX_SLOPE   <- 25
ROOF_MULTI       <- 0.05
ROOF_ZSD         <- 0.15
ROOF_MIN_PTS     <- 4
ROOF_MIN_AREA    <- 10
ROOF_BUFFER      <- 1.0
GCC_MAX_ROOF  <- 0.38
ROOF_EMPTY_MAX   <- 1.0
ROOF_SOLIDITY_MIN <- 0.5
ORTHO_COVER_MIN <- 0.8
ROOF_STEP_MIN  <- 1.5
ROOF_ZRANGE_MAX <- 4.0     # m; P95 - P5 of the surface of a roof patch (roads on slopes: 6-9 m)
ROOF_RING_EXT    <- 2.5
ROOF_GROW_ITER  <- 4
ROOF_GROW_TOL   <- 0.6

# Vehicles. Detection grid = OBJ_RES (0.25 m). Heights measured above the coarse-CSF DTM.
VEH_H_MIN       <- 0.8      # minimum cell height (m). An open pickup bed is ~0.9 m
VEH_H_MAX       <- 4.8      # maximum height (m). A box truck reached 4.4 m above the coarse DTM (4.2 cut its roof)
VEH_MULTI_CELL   <- 0.35     # max. multiple returns (3x3 cell mean): separates vehicles from grass/dry shrubs
VEH_GCC_MAX     <- 0.38     # the cell cannot be green
VEH_COLOR_NEUTRAL  <- TRUE     # requires a NEUTRAL colour (white, silver, light grey or black), like most vehicles.
# Separates the pickup from stones/wall/bare soil of the yard. FALSE = off (e.g. red car)
VEH_SAT_MAX     <- 0.20     # max. saturation (0 = pure grey). Red soil and grass lie above
VEH_BRIGHT_MIN   <- 0.55     # min. brightness for a light vehicle (white/silver)
VEH_DARK_MAX  <- 0.15     # max. brightness for a dark vehicle (black). Stone/medium grey lies between the two
VEH_WIN_LOCAL <- 3.5    # m: height also measured above the LOCAL ground (minimum in a 3.5 m window).
# The lower of the two heights is used: a bright road, which the coarse DTM left
# 1.3-1.5 m "above the ground", is not a candidate and does not stick to the vehicle
VEH_ROUGH_MAX     <- Inf      # m: max. roughness (SD of the 3x3 top, patch median). OFF (Inf): in the test,
# stones/dry grass gave 0.21-0.25, but the pickup (bed + person) gave 0.48 and the SUV
# (branch on top) 3.7. Kept only as information in the candidate table
VEH_SLOPE_MAX    <- 15       # degrees: slope (lower quartile of the ring) of the terrain (1 m coarse DTM) around the patch. Vehicles
# park on roads, yards or road shoulders; piles of dry branches and bright stones lie
# on the scar slope (in a test area they were accepted as "vehicles")
VEH_ROUGH_RING_MAX <- 0.025   # m: roughness of the GROUND around the patch (ring of VEH_RING m; median of |zmin - 5x5 median
# | on the 0.25 m grid; test: pickup 0.01, stones 0.03-0.04). Vehicles park on smooth road/yard/lawn;
# a pile of stones lies in the middle of a rough boulder deposit. Inf = off
VEH_SAT_MAX_PATCH <- 0.12  # max. mean saturation of the PATCH. In the test: vehicles 0.06-0.10; stones/dry grass of the
# scar 0.15-0.16. It is the criterion that separates the two
VEH_OPENING_M  <- 1.25    # morphological opening: removes everything thinner than this (low wall, fence, person).
# with 0.75 m, a pickup stayed attached to a low wall next to it
VEH_AREA_MIN    <- 3        # m² (after the opening)
VEH_AREA_MAX    <- 40       # m² (truck ~8 x 2.5 m)
VEH_L_MIN       <- 2.8      # length of the minimum rotated rectangle (m)
VEH_L_MAX       <- 10.5
VEH_W_MIN       <- 1.3      # width (m)
VEH_W_MAX       <- 3.3
VEH_RECT_MIN  <- 0.55     # patch area / area of the minimum rectangle
VEH_STEP_MIN  <- 0.5      # 75th percentile of height in the patch - lower quartile of the surrounding ring (m)
VEH_RING        <- 2.0      # width of the surrounding ring (m)
VEH_MULTI_MAX   <- 0.30     # max. multiple returns (patch mean): a vehicle is a rigid surface
VEH_BUFFER      <- 0.5      # margin around the patch (mirror, edge, shadow) (m)
VEH_MARGIN_TOP  <- 0.3      # removes points up to the vehicle hmax + margin; canopy above this is kept
VEH_TOP_MANUAL <- 4.5      # top (m) used for the manual polygons
VEH_CHM_ZERO    <- TRUE     # TRUE = CHM 0 under the vehicle (recommended)

# Low objects (simpler heuristic, only used if REMOVE_OBJECTS = TRUE)
OBJ_RES       <- 0.25
OBJ_Z_MIN     <- 1.0
OBJ_Z_MAX     <- 2.2
OBJ_AREA_MIN  <- 0.15
OBJ_AREA_MAX  <- 20
OBJ_DIAG_MAX  <- 9
OBJ_RING      <- 1.5
OBJ_RING_FRAC <- 0.35
OBJ_MULTI     <- 0.25
OBJ_MULTI_CELL <- 0.50
OBJ_GCC_MAX   <- 0.38
OBJ_BRIGHT_MIN <- 0.55
OBJ_BUFFER    <- 0.4
OBJ_DZ        <- 0.2        # only removes points >= 0.2 m above the ground (applies to objects and vehicles)
# DTM bumps on SMOOTH terrain: an object that entered the ground class (car/motorbike on a road).
# Provisional DTM - opening of BUMP_WIN_M m > BUMP_DZ, small and compact patch, steep edges, flat surrounding
# terrain (<= BUMP_SLOPE_MAX) and SMOOTH (ring roughness <= BUMP_ROUGH_MAX: road, yard, lawn).
# Stones and boulders in the scar deposit are kept: there the ring is rough. The points leave the ground
# class and the cell joins the vehicle mask (CHM 0 up to the object top).
BUMP_ON     <- TRUE
BUMP_WIN_M  <- 3.0        # m: width of the morphological opening (object narrower than this)
BUMP_DZ        <- 0.3        # m above the opening
BUMP_H_MIN     <- 0.5        # m: maximum patch height above the opening (curbs/roots are kept)
BUMP_AREA_MIN  <- 0.5        # m²
BUMP_AREA_MAX  <- 25         # m²
BUMP_DIAG_MAX  <- 9          # m
BUMP_COMPACT  <- 0.12       # minimum area / diagonal² (long thin turf/curb is kept)
BUMP_EDGE_MIN <- 50         # degrees: P90 of the DTM slope in the patch (mound of earth ~30-40°; car ~75°)
BUMP_SLOPE_MAX  <- 15         # degrees: median slope of the opening in the ring
BUMP_ROUGH_MAX   <- 0.04       # m: ring roughness (median of |DTM - 5x5 median|)
BUMP_RING      <- 2.0        # m

# Ground, DTM and filling — fine CSF (Zhang et al., 2016), used for the final DTM
CSF_SLOOP_SMOOTH  <- TRUE   # steep-slope post-processing. With FALSE the DTM lay
# above measured returns in ~19% of the cells in a test site (43% of the area > 30°)
CSF_THR_FINE      <- 0.15   # m: max. distance to the cloth to be ground
CSF_CLOTH_FINE    <- 0.30   # m: cloth resolution
CSF_RIGIDNESS_FINE  <- 1      # 1 = flexible cloth (steep relief); 2 or 3 = more rigid (gentle relief)
CSF_ITER          <- 500    # simulation iterations
GROUND_MIN_CELL   <- 0.10   # m: the CSF runs only on the lowest point of each cell of this size (lower
# envelope). NULL = whole cloud (then the TIN goes through understorey/litter
# points within the threshold; in a test site the DTM "floated" in ~19% of the cells)
GROUND_REFINE_ITER <- 4      # downward ground-refinement passes (0 = off; stops by itself when it converges)
GROUND_REFINE_TOL  <- 0.05   # m: the lowest point of a cell lying this far BELOW the DTM becomes ground...
GROUND_REFINE_MAX  <- 1.0    # m: ...as long as it is not more than GROUND_REFINE_MAX x (1 + tan slope) below...
GROUND_REFINE_MAX_LIM <- 3.0 # m: ...nor more than this (noise/multipath)
GROUND_REFINE_CORR <- 0.15   # m: ...and another point confirms it: 2nd lowest of the same cell (up to CORR) or
GROUND_REFINE_NB  <- TRUE   #    the lowest of a neighbouring cell (up to CORR + distance x tan slope).
#    FALSE = same cell only (loses ground on steep slopes)
GROUND_PLANE_LOCAL  <- TRUE   # an isolated candidate (no neighbour within 10-20 cm) still becomes ground if >= GROUND_PLANE_MIN other
GROUND_PLANE_RADIUS   <- 1.5    #   candidates within GROUND_PLANE_RADIUS m form the same inclined surface with it
GROUND_PLANE_MIN    <- 2      #   (DTM slope; tolerance CORR + 0.1 x distance). Catches sparse ground under
#   dense low vegetation (ferns, grass, bamboo), where there is only 1 return here and there
GROUND_REFINE_NB_RADIUS <- 1  # cells: neighbourhood for confirmation (1 = 3x3 = 10 cm; 2 = 5x5 = 20 cm: marginal gain in the test)
GROUND_RESCUE_OBJECTS <- TRUE  # points removed as wire/roof/vehicle return as ground if they lie
GROUND_OBJ_DZ_MAX   <- 0.05   # m: at most this far ABOVE the DTM (and confirmed by neighbours). The top of a car/
#    roof lies metres above and never returns
WIRE_FLOOR_MIN      <- 1.0    # m: a point closer than this to the lowest point of the surrounding columns (local floor)
#    is not removed as wire (0 = off; then cut-slope ground can be removed as wire)
GROUND_RESCUE_NOISE <- TRUE # points removed as noise by SOR return as ground if they lie at ground
# level and are confirmed by neighbours (isolated noise stays out)
SOR_GROSS_FACTOR <- 50      # points whose mean distance to the 15 neighbours exceeds 50 x the median (isolated
                            # points far from the cloud, e.g. birds) are noise and are left out of the mean/SD
                            # that set the SOR threshold. Inf = standard SOR (mean + 4 SD of all points). In the test
                            # sites no point passed 25 x the median; in one site 11 points at 30-38 m above the canopy
                            # (out of 107 million) moved the threshold from 0.275 to 0.281 m. Factors 30-100 gave the same result.
                            # Must be >= 10 or Inf (a small factor would mark a large part of the cloud as noise).
GROUND_PIT_ITER   <- 2      # passes of the pit filter (0 = off)
GROUND_PIT_RADIUS   <- c(0.6, 1.0)  # m: radii of the rings; a closed depression smaller than ~2 x radius is treated as noise
# Lower envelope (slopes with dense low vegetation): the CSF sometimes accepts the top of low vegetation
# as ground and the DTM "rises" over it. For each cell of GROUND_ENV_CELL m, the lowest ground points
# within GROUND_ENV_RADIUS m are projected to the cell along the DTM slope at GROUND_ENV_SCALE m; a ground
# point lying more than GROUND_ENV_DZ + GROUND_ENV_TOL_D x distance above >= GROUND_ENV_MIN of these
# projections returns to non-ground. Only where there is vegetation (green cell in the LAS colour or with
# points >= GROUND_ENV_VEG_H m above): erosion steps, scar edges and road cuts in bare soil are protected.
GROUND_ENVELOPE     <- TRUE
GROUND_ENV_ITER     <- 2      # passes
GROUND_ENV_CELL      <- 0.5    # m: analysis cell (1 lowest point per cell as support)
GROUND_ENV_RADIUS     <- 2.0    # m: search radius for the supports
GROUND_ENV_SCALE   <- 3.0    # m: scale of the slope used for the projection (aggregated DTM)
GROUND_ENV_DZ       <- 0.25   # m: fixed tolerance above the projection
GROUND_ENV_TOL_D    <- 0.30   # m per m of distance: allowance for real terrain curvature (convexity)
GROUND_ENV_TWO_SIDES <- TRUE  # only removes if the point lies above supports UPSLOPE and DOWNSLOPE
#    (shrub: ground on both sides; shoulder of a cut slope: ground only below -> kept)
GROUND_ENV_TWO_SLOPE <- 10    # degrees: below this slope (scale GROUND_ENV_SCALE) the two-sided test does not apply
# Bare bank: at the top of steep banks/cut slopes the CSF cuts off the ground (the "cloth" does not follow the
# edge) and the CHM gains the height of the bank. The lowest point of a 0.1 m cell WITHOUT vegetation (nothing
# > GROUND_ENV_VEG_H m above it in the cell and colour not green), above the DTM (BANK_DZ_MIN to BANK_DZ_MAX m)
# where the 1 m DTM slope is >= BANK_SLOPE, becomes ground again if connected to already accepted ground
# (region growing, up to BANK_ITER steps of BANK_NB cells). It does not undo the envelope.
GROUND_BANK     <- TRUE
BANK_SLOPE         <- 40     # degrees
BANK_DZ_MIN       <- 0.10   # m above the DTM
BANK_DZ_MAX       <- 3.0    # m above the DTM (maximum cut that can be recovered per pass)
BANK_NB          <- 2      # 0.1 m cells (growing neighbourhood)
BANK_ITER         <- 40     # growing steps (~4 m from accepted ground)
BANK_MIN_PTS      <- 3      # minimum points in the 0.1 m cell: a bare bank is a dense surface; a loose branch
#    inside the canopy has 1-2 points and cannot become "ground"
GROUND_ENV_NEAR    <- Inf    # m: the point must also lie above a support within this distance (Inf = off).
#    Tested with 1.0 m: protects cut-slope shoulders, but brings back bumps of low
#    vegetation without measured ground nearby (floating, spikes and depressions got worse).
GROUND_ENV_MIN      <- 2      # minimum number of supports below (1 low noise point is not enough)
GROUND_ENV_VEG_H    <- 0.5    # m: a cell with a point >= this above the ground counts as vegetated
GROUND_ENV_GCC      <- 0.36   # greenness (G/(R+G+B)) from which the cell counts as vegetated
GROUND_PIT_DZ     <- 0.15   # m: minimum depth for the point to leave the ground class (0.10 flattens real microrelief; marginal gain)
DSM_RISES_TO_DTM   <- TRUE   # where the DTM lies above the DSM, the DSM is raised to the DTM (FALSE = cuts the DTM, creates pits)
DTM_005           <- FALSE  # TRUE = also writes DTM_0_05m_<AREA>.tif (only to compare with DJI products)

# ---- QUALITY CONTROL (runs in any area, without reference data) ------------------------------
# Writes QUALITY_<AREA>.csv (OK / WARNING / FAIL table), CROSS_VALIDATION_DTM_<AREA>.csv,
# UNCERTAINTY_DTM_<AREA>.tif (DTM interpolation uncertainty, P95, by distance to measured ground and slope)
# and CHECK_quality_<AREA>.png. Thresholds taken from the USGS Lidar Base Specification: pulse density
# (literal), smooth-surface precision and strip overlap (USGS thresholds, test adapted) and NVA of control
# points (USGS QL0/QL1); ASPRS (2023) gives only the terms NVA/VVA. Distribution, gaps and the others are the
# authors' own criteria (see the report).
QA_ON        <- TRUE
CHM_BLOCK_PTS   <- 4e7          # points per block in the CHM (a larger cloud is split into blocks; fewer = less memory)
COMPARE_GROUND_LAS <- TRUE      # if the LAS comes with classified ground (e.g. DJI Terra), compares it with the pipeline classification
QA_SEED      <- 42
QA_HOLDOUT_PTS  <- 0.02           # fraction of ground points withheld at random (point cross-validation)
QA_BLOCKS_M     <- c(1, 2, 4)     # m: sides of the withheld blocks (spatial cross-validation)
QA_BLOCKS_FRAC  <- 0.03           # fraction of the cells of each size withheld
QA_CELL_PLANE    <- 1.0            # m: cell of the smooth-surface test
QA_PLANE_SLOPE   <- 5              # degrees: "flat" cell
QA_OPEN_H     <- 0.3            # m: open cell = no point above this over the cell ground
QA_VEG_H        <- 2.0            # m: vegetated cell = some point above this over the cell ground
QA_DIST_CLASSES <- c(0, 0.25, 0.5, 1, 2, 4, Inf)   # m: distance to measured ground
QA_SLOPE_CLASSES <- c(0, 15, 30, 45, 90)            # degrees
QA_MIN_N        <- 30             # minimum number of points per class to use the statistic
CONTROL_POINTS <- NULL           # optional: CSV with columns x, y, z (and optionally 'class' = open/vegetated), same CRS and datum as the LAS
# 'classe' = aberto/vegetado is also accepted. Without a recognised
# 'class' column, each point is classed by the CHM (> 0.5 m = vegetated).
FIELD_HEIGHTS   <- NULL           # optional: CSV with columns x, y, h (total height measured in the field, m)
FIELD_HEIGHTS_RADIUS    <- 1.5            # m: search radius of the crown top in the CHM around each tree
DTM_SMOOTH_SPARSE <- TRUE   # where measured ground is missing, the TIN becomes triangular facets: smooth with a local
SG_RADIUS_M         <- 1.4    #   2nd-degree polynomial (2D Savitzky-Golay, radius in m), which preserves curvature
SG_DIST_START       <- 0.15   #   (does not "raise" valley bottoms like a moving average). Weight 0 up to SG_DIST_START m from the
SG_DIST_END       <- 0.5    #   nearest measured ground, growing to 1 at SG_DIST_END m. The CHM does not change
#   (normalization is point by point on the TIN). Development: 0.3/1.0 -> 0.15/0.5 (facets
#   of 1-2 m triangles still appeared in the hillshade)
SG_LARGE_RADIUS_M  <- 3.0    # large gaps (under canopy): 2nd, wider polynomial, between SG_LARGE_START and SG_LARGE_END m
SG_LARGE_START     <- 1.5    #   from measured ground (the 1.4 m one still leaves the edges of 3-6 m triangles)
SG_LARGE_END     <- 3.0
SG_FINE           <- TRUE   # where there IS measured ground: a small polynomial (SG_FINE_RADIUS_M) removes the 1-3 cm noise of the
SG_FINE_RADIUS_M    <- 0.4    #   TIN ("crumpled" texture and noise in curvatures), but the change is limited to
SG_FINE_LIM       <- 0.03   #   +-SG_FINE_LIM m: measured steps, curbs and bank edges are not rounded
SG05_RADIUS_M       <- 0.25   # 0.05 m DTM: the same polynomial at 0.05 m (limited to +-SG_FINE_LIM where there is ground)
USE_DTM_SMOOTH    <- FALSE  # TRUE = moving average on the DTM where ground is missing (early development). The average raises the DTM
# in valley bottoms/concavities; FALSE = pure TIN of the ground points
TOL_DTM_POINT     <- 0.10   # m: test T12 (DTM above the 2nd lowest return of the cell)
T12_MAX_PCT       <- 5      # %: WARNING threshold of test T12 (OK <= 2%; above T12_MAX_PCT = FAIL)
D_SPARSE         <- 0.75
SMOOTH_DTM_WIN_M <- 3.0
SMOOTH_DTM_ITER     <- 3
HOLE_MAX_AREA     <- 150
SMOOTH_WIN_M     <- 2.0
SMOOTH_ITER         <- 3
ROOF_AS_NA      <- TRUE   # TRUE = CHM under roofs is NA (not measured). FALSE = filled from neighbours (maps only)
METRICS_WITHOUT_REMOVED <- TRUE   # CHM metrics and strata exclude removed roofs, vehicles and objects
# (wires do not: the vegetation under a wire was measured)
SMOOTH_WIRES     <- FALSE

# ##############################################################################
# END OF CONFIGURATION — nothing needs to be changed below this line
# ##############################################################################

# ==============================================================================
# AREAS: with more than one row in INPUTS, this process only distributes the work (one Rscript per area)
# ==============================================================================
`%||%` <- function(a, b) if (is.null(a)) b else a
este_script <- function() {                     # path of this file (to run areas and blocks with Rscript)
  esse <- SCRIPT_PIPELINE
  if (is.null(esse)) esse <- tryCatch({
    a_ <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
    if (length(a_)) a_[1] else {
      of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
      if (!is.null(of)) of else rstudioapi::getSourceEditorContext()$path
    }
  }, error = function(e) NULL)
  if (is.null(esse) || !nzchar(esse) || !file.exists(esse))
    stop("Could not find the path of this script: fill in SCRIPT_PIPELINE in STEP 0.", call. = FALSE)
  normalizePath(path.expand(esse), winslash = "/")
}
rscript_bin <- function() file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
vazio <- function(x) is.null(x) || length(x) == 0 || is.na(x) || !nzchar(trimws(as.character(x)))
# CSV outputs: column names translated to English (the code works internally with short Portuguese names)
COL_EN <- c(media = "mean", dp = "sd", celulas = "cells", celula = "cell", grupo = "group", indicador = "indicator",
            valor = "value", unidade = "unit", criterio = "criterion", referencia = "reference", fator = "factor",
            classe = "class", dif = "diff", mediana = "median", terra = "file_ground", perfil = "profile", arquivo = "file",
            tipo = "type", largura = "width", prof = "depth", minutos = "minutes", retang = "rectangularity",
            degrau = "step", rug = "rough", anel = "ring", decl = "slope", declividade = "slope", graus = "deg",
            brilho = "brightness", forma = "shape", rigido = "rigid", cor = "colour", plano = "flat", pontos = "points",
            no = "at", chao = "ground", abaixo = "below", acima = "above", mdt = "dtm", mds = "dsm", origem = "origin",
            flutua = "floating", vies = "bias", vazio = "empty", solidez = "solidity", cob = "cover", orto = "ortho",
            resgatados = "rescued", chave = "key", bloco = "block", comprimento = "length", altura = "height",
            cobertura = "cover", medio = "mean", solo = "ground", dist = "dist", est = "est", topo = "top",
            nucleo = "core", status = "status", pipeline = "pipeline", cdecl = "slope_class", cd = "dist_class",
            centro = "centre", fora = "outside", dentro = "inside", veg = "veg", n = "n", m = "m", pct = "pct",
            borda = "edge", falhou = "failed", exposto = "exposed", produto = "product", validas = "valid", valida = "valid",
            resultado = "result", teste = "test", larg = "width", multi3 = "multi3")
en_cols <- function(nm) vapply(strsplit(nm, "_", fixed = TRUE), function(p) {
  p2 <- ifelse(tolower(p) %in% names(COL_EN), COL_EN[tolower(p)], p); paste(p2, collapse = "_") }, "")
# Same translation for tables printed on the console and in the report
en_df <- function(x) {
  if (inherits(x, "table")) return(x)
  if (inherits(x, "data.table")) x <- as.data.frame(x)
  if (!is.null(colnames(x))) colnames(x) <- en_cols(colnames(x))
  x
}
write_csv_en <- function(x, file, ...) {
  x <- as.data.frame(x); names(x) <- en_cols(names(x)); utils::write.csv(x, file, ...)
}
# Check of the INPUTS table
falt_ <- setdiff(c("area", "las"), names(INPUTS))
if (length(falt_)) stop("INPUTS needs the columns: ", paste(falt_, collapse = ", "), call. = FALSE)
for (col_ in c("polygon", "orthophoto")) if (!col_ %in% names(INPUTS)) INPUTS[[col_]] <- NA_character_
if (!"clip" %in% names(INPUTS)) INPUTS$clip <- FALSE
if (nrow(INPUTS) < 1) stop("INPUTS is empty.", call. = FALSE)
INPUTS$area <- gsub("[^A-Za-z0-9_-]", "_", trimws(INPUTS$area))
if (any(!nzchar(INPUTS$area))) stop("Every row of INPUTS needs a name in 'area'.", call. = FALSE)
if (anyDuplicated(INPUTS$area)) stop("Repeated names in INPUTS$area: ",
                                       paste(unique(INPUTS$area[duplicated(INPUTS$area)]), collapse = ", "), call. = FALSE)
# Packages: the missing ones are installed from CRAN here, in the main R session (internet access needed),
# before the areas and blocks are distributed, so that the child processes find them installed (the child
# processes only check). If the installation fails (no internet, no permission), the script stops and prints
# the command to install them by hand.
PKG_NEEDED <- c("terra", "lidR", "RCSF", "sf", "data.table", "geometry", "rlas")   # geometry: lidR TIN on large clouds
PKG_TESTED <- c("R 4.6.1", "lidR 4.3.3", "terra 1.9.50", "sf 1.1.4", "RCSF 1.0.2")
pkg_falta_ <- function() {   # not installed in the library (a package removed while loaded still answers requireNamespace)
  PKG_NEEDED[!(PKG_NEEDED %in% rownames(utils::installed.packages()))]
}
falta_pkg_ <- pkg_falta_()
filho_pkg_ <- !interactive() && (nzchar(Sys.getenv("LIDAR_ROW")) || nzchar(Sys.getenv("LIDAR_BLOCK")))   # child process: check only
if (length(falta_pkg_) && !filho_pkg_) {
  repos_ <- getOption("repos")
  if (is.null(repos_) || !length(repos_) || anyNA(repos_) || any(repos_ %in% c("@CRAN@", "")))
    repos_ <- c(CRAN = "https://cloud.r-project.org")
  message(">>> Installing missing R package(s): ", paste(falta_pkg_, collapse = ", "), " (from ", repos_[[1]], ")")
  try(utils::install.packages(falta_pkg_, repos = repos_), silent = FALSE)
  falta_pkg_ <- pkg_falta_()
}
if (length(falta_pkg_))
  stop("Missing R package(s) that could not be installed automatically: ", paste(falta_pkg_, collapse = ", "),
       "\n   Install them once, in an R session with internet access:",
       "\n   install.packages(c(", paste0("\"", falta_pkg_, "\"", collapse = ", "), "))",
       "\n   If R reports 'Permission denied', restart R (RStudio: Session > Restart R) and run the script again.",
       "\n   Linux: install the GDAL, GEOS, PROJ and udunits system libraries first",
       "\n   (e.g. sudo apt install libgdal-dev libgeos-dev libproj-dev libudunits2-dev).",
       if (filho_pkg_) paste0("\n   (child process; R library paths: ", paste(.libPaths(), collapse = "; "), ")"),
       "\n   Versions tested: ", paste(PKG_TESTED, collapse = ", "), call. = FALSE)
# installed but not loadable: show what R says (e.g. a DLL blocked by Windows, a dependency out of date)
erro_pkg_ <- Filter(Negate(is.null), sapply(PKG_NEEDED, function(p)
  tryCatch({ loadNamespace(p); NULL }, error = function(e) conditionMessage(e)), simplify = FALSE))
if (length(erro_pkg_))
  stop("R package(s) installed but they could not be loaded: ", paste(names(erro_pkg_), collapse = ", "),
       "\n   R says (", names(erro_pkg_)[1], "): ", gsub("\\s+", " ", erro_pkg_[[1]]),
       "\n   Common causes:",
       "\n   - 'Application Control policy has blocked this file' (Windows): Windows security (Smart App Control) or an",
       "\n     IT policy is blocking a file of an R package. See Windows Security > App & browser control, or ask your IT.",
       "\n   - a package was updated while loaded: restart R (RStudio: Session > Restart R) and run the script again.",
       "\n   - a dependency is out of date: update.packages(ask = FALSE), restart R and run the script again.",
       "\n   Versions tested: ", paste(PKG_TESTED, collapse = ", "), call. = FALSE)
# the child processes (areas, blocks) look for the packages in the same libraries as this session
if (!filho_pkg_) Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
# minimum lidR version: knn_distance(), sensor() and sensor<- are used directly
LIDR_MIN <- "4.0.0"
if (utils::packageVersion("lidR") < LIDR_MIN)
  stop("lidR ", as.character(utils::packageVersion("lidR")), " is installed; the pipeline needs lidR >= ", LIDR_MIN,
       " (tested with 4.3.3). Update it with install.packages(\"lidR\").", call. = FALSE)
# SOR_GROSS_FACTOR: Inf (standard SOR) or >= 10
if (!is.numeric(SOR_GROSS_FACTOR) || length(SOR_GROSS_FACTOR) != 1 || is.na(SOR_GROSS_FACTOR) ||
    SOR_GROSS_FACTOR < 10)
  stop("SOR_GROSS_FACTOR must be Inf (standard SOR) or a number >= 10 (default 50); it is ",
       paste(format(SOR_GROSS_FACTOR), collapse = " "), call. = FALSE)
# memory: POINTS_MAX = NULL (computed from RAM_GB), a positive number or Inf; RAM_GB > 0
if (!is.null(POINTS_MAX) && !(is.numeric(POINTS_MAX) && length(POINTS_MAX) == 1 && !is.na(POINTS_MAX) && POINTS_MAX > 0))
  stop("POINTS_MAX must be NULL (computed from RAM_GB), a positive number (e.g. 1.2e8) or Inf (no limit)", call. = FALSE)
if (!(is.numeric(RAM_GB) && length(RAM_GB) == 1 && is.finite(RAM_GB) && RAM_GB > 0) ||
    !(is.numeric(MEM_BYTES_PER_POINT) && length(MEM_BYTES_PER_POINT) == 1 && is.finite(MEM_BYTES_PER_POINT) && MEM_BYTES_PER_POINT > 0))
  stop("RAM_GB and MEM_BYTES_PER_POINT must be positive numbers", call. = FALSE)
if (!is.null(RAM_RESERVE_GB) && !(is.numeric(RAM_RESERVE_GB) && length(RAM_RESERVE_GB) == 1 && is.finite(RAM_RESERVE_GB) && RAM_RESERVE_GB >= 0))
  stop("RAM_RESERVE_GB must be NULL (12% of RAM_GB, at least 2 GB) or a number >= 0", call. = FALSE)
RAM_RESERVE_USED <- if (is.null(RAM_RESERVE_GB)) max(2, 0.12 * RAM_GB) else RAM_RESERVE_GB
if (is.null(POINTS_MAX) && RAM_GB - RAM_RESERVE_USED <= 0)
  stop("RAM_GB (", RAM_GB, ") minus the reserve (", RAM_RESERVE_USED, " GB) leaves no memory for the points: ",
       "check RAM_GB (the RAM of your computer, in GB) and RAM_RESERVE_GB.", call. = FALSE)
# PRODUCTS: validated here (before the areas are distributed); flags of what to write and to compute
PRODUCTS <- unique(toupper(trimws(as.character(PRODUCTS))))
prod_desc_ <- setdiff(PRODUCTS, c("DTM", "DSM", "CHM"))
if (!length(PRODUCTS) || anyNA(PRODUCTS) || length(prod_desc_))
  stop("PRODUCTS must contain one or more of \"DTM\", \"DSM\", \"CHM\"",
       if (length(prod_desc_)) paste0(" (unknown: ", paste(prod_desc_, collapse = ", "), ")") else "", call. = FALSE)
WANT_DTM <- "DTM" %in% PRODUCTS; WANT_DSM <- "DSM" %in% PRODUCTS; WANT_CHM <- "CHM" %in% PRODUCTS
NEED_GROUND <- WANT_DTM || WANT_CHM                                     # ground classification + DTM (internal)
NEED_DETECT <- NEED_GROUND || (WANT_DSM && isTRUE(REMOVE_OBJECTS_DSM_CHM))   # coarse CSF + wires/roofs/vehicles
PROD_PULADO <- c(if (!NEED_DETECT) "thinning, fine and coarse CSF, detection of wires/roofs/vehicles",
                 if (!NEED_GROUND) "ground classification and DTM (DSM not raised to the DTM)",
                 if (NEED_GROUND && !WANT_DTM) "writing of the DTM rasters (DTM computed internally for the CHM)",
                 if (!WANT_CHM) "normalization, CHM, CHM metrics and strata, CHM quality control, profiles",
                 if (!WANT_DSM) "writing of the DSM raster (DSM computed internally: checks against the DTM)")
PROD_TXT <- sprintf("written: %s | skipped: %s", paste(PRODUCTS, collapse = ", "),
                    if (length(PROD_PULADO)) paste(PROD_PULADO, collapse = "; ") else "nothing")
# Child process (Rscript launched by this script): the row comes in LIDAR_ROW
ROW <- if (!interactive() && nzchar(Sys.getenv("LIDAR_ROW"))) as.integer(Sys.getenv("LIDAR_ROW")) else NA_integer_
if (is.na(ROW) && nrow(INPUTS) == 1) ROW <- 1L
if (is.na(ROW)) {
  esse_ <- este_script(); rs_ <- rscript_bin()
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  cat(sprintf(">>> %d areas in INPUTS: each one runs in a separate R process.\n    Script: %s\n    Output: %s\n",
              nrow(INPUTS), esse_, OUTPUT_DIR))
  res_ <- data.frame(area = INPUTS$area, status = NA_character_, minutos = NA_real_, log = NA_character_)
  env0_ <- Sys.getenv("LIDAR_ROW", unset = NA)
  for (i_ in seq_len(nrow(INPUTS))) {
    lg_ <- file.path(OUTPUT_DIR, paste0("LOG_", INPUTS$area[i_], ".txt"))
    t0_ <- Sys.time()
    cat(sprintf("    [%s] area %d of %d: %s ...\n", format(t0_, "%d/%m %H:%M"), i_, nrow(INPUTS), INPUTS$area[i_]))
    Sys.setenv(LIDAR_ROW = i_)
    st_ <- tryCatch(system2(rs_, shQuote(esse_), stdout = lg_, stderr = lg_), error = function(e) -1)
    res_$status[i_]  <- if (identical(as.integer(st_), 0L)) "ok" else paste("FAILED", st_)
    res_$minutos[i_] <- round(as.numeric(difftime(Sys.time(), t0_, units = "mins")), 1)
    res_$log[i_]     <- lg_
    cat(sprintf("        %s in %.0f min%s\n", res_$status[i_], res_$minutos[i_], if (res_$status[i_] == "ok") "" else
      paste0(" | last lines of the log:\n          ", paste(tail(readLines(lg_, warn = FALSE), 8), collapse = "\n          "))))
  }
  if (is.na(env0_)) Sys.unsetenv("LIDAR_ROW") else Sys.setenv(LIDAR_ROW = env0_)
  write_csv_en(res_, file.path(OUTPUT_DIR, "SUMMARY_areas.csv"), row.names = FALSE)
  cat("\n>>> Summary (also in", file.path(OUTPUT_DIR, "SUMMARY_areas.csv"), "):\n"); print(res_[, 1:3], row.names = FALSE)
  # end of the main process: the work was done by the child processes
  # with Rscript, exit code 0 when all areas are ok, 1 otherwise
  if (interactive()) invokeRestart("abort") else quit(save = "no", status = if (all(res_$status == "ok")) 0 else 1)
}
# Area of this run
IN_ <- INPUTS[ROW, , drop = FALSE]
AREA     <- IN_$area
las_file <- trimws(strsplit(as.character(IN_$las), ";", fixed = TRUE)[[1]]); las_file <- las_file[nzchar(las_file)]
orthophoto <- if (vazio(IN_$orthophoto)) NULL else trimws(IN_$orthophoto)
POLYGON_FILE <- if (vazio(IN_$polygon)) NULL else trimws(IN_$polygon)
CLIP_TO_POLYGON <- isTRUE(as.logical(IN_$clip))
if (CLIP_TO_POLYGON && is.null(POLYGON_FILE))
  stop("Area ", AREA, ": clip = TRUE but no polygon.", call. = FALSE)
if (!length(las_file)) stop("Area ", AREA, ": column 'las' is empty.", call. = FALSE)
cat(sprintf(">>> Area %d of %d: %s\n", ROW, nrow(INPUTS), AREA))
# Block of a large cloud (passed by the script itself when it splits): "i;xmin;xmax;ymin;ymax"
BLOCK <- NULL
if (!interactive() && nzchar(Sys.getenv("LIDAR_OUTPUT"))) OUTPUT_DIR <- Sys.getenv("LIDAR_OUTPUT")
if (!interactive() && nzchar(Sys.getenv("LIDAR_BLOCK"))) {
  b_ <- as.numeric(strsplit(Sys.getenv("LIDAR_BLOCK"), ";")[[1]])
  BLOCK <- list(i = b_[1], e = b_[2:5])
  AREA <- sprintf("%s_b%02d", AREA, BLOCK$i)
  PROFILES_FIG <- FALSE; DTM_RES_EXTRA <- numeric(0)              # the mosaic makes the profiles and the 1 m DTM
}

set.seed(SEED)
t_ini  <- Sys.time()
VERSION <- "1.0.1"
AREA <- gsub("[^A-Za-z0-9_-]", "_", trimws(AREA))
if (!nzchar(AREA)) stop("The column 'area' of INPUTS is empty: give each area a name (e.g. \"Site1\").", call. = FALSE)
AREA_NAME <- AREA
RES_LIST <- sort(unique(c(RES, RES_LIST)))
TAG      <- gsub("\\.", "_", sprintf("%.2f", RES))
RES_TXT  <- sprintf("%.2f", RES)
out_dir  <- file.path(OUTPUT_DIR, paste0("Models_", AREA))

# Name of each output file: <base>_<AREA>.<ext>, with the resolution in the name:
# "CHM_0_20m.tif" -> CHM_0_20m_Site1.tif; "DTM_1_00m.tif" -> DTM_1_00m_Site1.tif.
# At the end the files go to the subfolders products/, quality/, checks/ and figures/.
saida <- function(nome) {
  ext  <- sub("^.*(\\.[^.]+)$", "\\1", nome)
  base <- sub("\\.[^.]+$", "", nome)
  file.path(out_dir, paste0(base, "_", AREA, ext))
}
tag_r <- function(r) gsub("\\.", "_", sprintf("%.2f", r))
# Organizes the folder into subfolders: products (rasters and cloud), quality (report, uncertainty),
# checks (removal checks) and figures (profiles). The rest (OUTPUTS = "complete") goes to other/.
categoria <- function(f) {
  if (grepl("^(DTM|DSM|CHM)_.*\\.tif$|^CLOUD_.*\\.laz$|^mask_", f)) "products"
  else if (grepl("^PROFILE", f)) "figures"
  else if (grepl("^(CHECK_removal|CHECK_candidates|CHECK_test|candidates_|vehicles_|bumps_)", f)) "checks"
  else if (grepl("^(REPORT|SESSION_INFO|TESTS|QUALITY|CROSS_VALIDATION|UNCERTAINTY|CHECK_|GROUND_LAS|DIFF_GROUND|CHM_metrics|CHM_strata|BLOCKS_)", f)) "quality"   # SESSION_INFO
  else "other"
}
organizar_saida <- function() {
  for (f_ in list.files(out_dir)) {
    if (dir.exists(file.path(out_dir, f_))) next
    d_ <- file.path(out_dir, categoria(f_)); dir.create(d_, showWarnings = FALSE)
    if (!file.rename(file.path(out_dir, f_), file.path(d_, f_)))
      cat("    [WARNING] could not move", f_, "to", basename(d_), "\n")
  }
}

# ==============================================================================
# CLEANING OF THE OUTPUT FOLDER (only Models_<AREA> and Comparison_<AREA> of this area)
# ==============================================================================
if (PROFILES_ONLY) cat(">>> PROFILES_ONLY = TRUE: nothing is deleted; only the profiles of", out_dir, "are redone\n") else
  cat(">>> Cleaning", paste0("Models_", AREA, " and Comparison_", AREA, " in"), OUTPUT_DIR, "...\n")
if (!PROFILES_ONLY && dir.exists(OUTPUT_DIR)) {
  # only the folders of THIS area: those of other areas are left untouched
  alvos <- file.path(OUTPUT_DIR, paste0(c("Models_", "Comparison_"), AREA))
  alvos <- alvos[file.exists(alvos)]
  if (length(alvos) == 0) {
    cat("    It was already empty.\n")
  } else {
    for (a in alvos) cat("    deleting:", basename(a), "\n")
    unlink(alvos, recursive = TRUE, force = TRUE)
    sobrou <- alvos[file.exists(alvos)]
    presos <- list.files(sobrou, recursive = TRUE, full.names = TRUE)
    if (length(presos) > 0)
      stop("\n   Could not delete ", length(presos), " file(s) from the previous run, for example:\n   ",
           paste(head(basename(presos), 5), collapse = "\n   "),
           "\n   They are open in another program (QGIS, ArcGIS, image viewer, Excel).",
           "\n   Remove these layers / close the program and run again.", call. = FALSE)
  }
}
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cat("    Output of this run:", out_dir, "\n")

PARAMS <- c("AREA", "PRODUCTS", "las_file", "orthophoto", "CLIP_TO_POLYGON", "CLIP_BUFFER", "POLYGON_FILE",    # PRODUCTS added
            "DENSITY_TARGET", "POINTS_MAX", "POINTS_MAX_CFG", "RAM_GB", "RAM_RESERVE_GB", "RAM_RESERVE_USED", "MEM_BYTES_PER_POINT",
            "BLOCK_CHECK_CHM_MAX", "BLOCK_CHECK_DTM_DROP", "BLOCK_CHECK_WIN_M", "SOR_GROSS_FACTOR", "CREATE_LAX", "SAVE_LAZ", "DTM_RES_EXTRA", "PROFILES_ONLY", "PROFILES_FIG", "PROFILES_WIDTH_M", "PROFILES_PER_CLASS", "PROFILES_N_EDGE", "PROFILES_INSIDE_MIN", "PROFILES_SCARP_MAX", "PROFILES_HEAD_RADIUS", "PROFILES_LONG_M", "PROFILES_X_DIST", "PROFILES_OUT_M", "PROFILES_TRANSV_MIN", "PROFILES_X_MAX", "PROFILES_SHORT_M", "PROFILES_GRID_M", "PROFILES_SEP_M", "PROFILES_EXTRA", "PROFILES_EDGE_M", "PROFILES_EDGE_WEIGHT",
            "BLOCKS_AUTO", "BLOCK_EDGE", "BLOCK_TARGET", "BLOCKS_KEEP", "DTM_EXTERNAL", "EPSG", "RES", "RES_LIST",
            "MODE_AUDIT", "REMOVE_WIRES", "REMOVE_ROOFS", "REMOVE_VEHICLES",
            "REMOVE_OBJECTS", "REMOVE_OBJECTS_DSM_CHM", "USE_COLOR", "COLOR_FROM_ORTHO_IF_MISSING", "SEED", "THIN_RES", "Z_OBJ",
            "CELL", "CHUNK", "K_NB", "LIN_TH", "WIRE_Z_MIN", "WIRE_MIN_LEN", "WIRE_MAX_COMPACT",
            "WIRE_MAX_SLENDER", "Z_TOL", "N_BLOCKS", "BUF_BLOCK", "ROOF_Z_MIN", "ROOF_Z_MAX",
            "ROOF_MAX_SLOPE", "ROOF_MULTI", "ROOF_ZSD", "ROOF_MIN_PTS", "ROOF_MIN_AREA", "ROOF_BUFFER",
            "GCC_MAX_ROOF", "ROOF_EMPTY_MAX", "ROOF_SOLIDITY_MIN", "ORTHO_COVER_MIN",
            "ROOF_STEP_MIN", "ROOF_ZRANGE_MAX", "ROOF_RING_EXT", "ROOF_GROW_ITER", "ROOF_GROW_TOL",
            "VEH_H_MIN", "VEH_H_MAX", "VEH_MULTI_CELL", "VEH_GCC_MAX", "VEH_OPENING_M",
            "VEH_AREA_MIN", "VEH_AREA_MAX", "VEH_L_MIN", "VEH_L_MAX", "VEH_W_MIN", "VEH_W_MAX",
            "VEH_RECT_MIN", "VEH_STEP_MIN", "VEH_WIN_LOCAL", "VEH_ROUGH_MAX", "VEH_SLOPE_MAX", "VEH_SAT_MAX_PATCH", "VEH_COLOR_NEUTRAL", "VEH_SAT_MAX", "VEH_BRIGHT_MIN", "VEH_DARK_MAX", "VEH_RING", "VEH_MULTI_MAX", "VEH_BUFFER",
            "VEH_MARGIN_TOP", "VEH_TOP_MANUAL", "VEH_CHM_ZERO", "OUTPUTS", "POLYGONS_VEHICLES",
            "OBJ_RES", "OBJ_Z_MIN", "OBJ_Z_MAX", "OBJ_AREA_MIN", "OBJ_AREA_MAX", "OBJ_DIAG_MAX",
            "OBJ_RING", "OBJ_RING_FRAC", "OBJ_MULTI", "OBJ_MULTI_CELL", "OBJ_GCC_MAX", "OBJ_BRIGHT_MIN",
            "OBJ_BUFFER", "OBJ_DZ", "CSF_SLOOP_SMOOTH", "CSF_THR_FINE", "CSF_CLOTH_FINE", "CSF_RIGIDNESS_FINE", "CSF_ITER",
            "GROUND_MIN_CELL", "GROUND_REFINE_ITER", "GROUND_REFINE_TOL", "GROUND_REFINE_MAX", "GROUND_REFINE_MAX_LIM", "GROUND_REFINE_CORR",
            "WIRE_GLOBAL", "WIRE_GAP_GLOBAL", "WIRE_H_MIN_GLOBAL", "WIRE_GLOBAL_MIN_LEN", "WIRE_GLOBAL_COMPACT",
            "WIRE_LIN", "WIRE_LIN_RADIUS", "WIRE_LIN_N", "WIRE_LIN_LEN", "WIRE_LIN_WIDTH", "WIRE_LIN_GAP", "WIRE_LIN_H", "QA_ON", "QA_SEED", "QA_HOLDOUT_PTS", "QA_BLOCKS_M", "QA_BLOCKS_FRAC", "QA_CELL_PLANE", "QA_PLANE_SLOPE", "QA_OPEN_H", "QA_VEG_H", "QA_MIN_N", "CONTROL_POINTS", "FIELD_HEIGHTS", "FIELD_HEIGHTS_RADIUS", "WIRE_RESIDUAL", "WIRE_RES_WIDTH", "WIRE_RES_DZ", "WIRE_RES_FLOOR", "WIRE_RES_HMIN", "WIRE_RES_RADIUS", "WIRE_RES_N", "WIRE_RES_LEN", "WIRE_RES_LINEWIDTH", "WIRE_RES_DIST", "DTM_005",
            "DTM_SMOOTH_SPARSE", "SG_RADIUS_M", "SG_DIST_START", "SG_DIST_END", "SG_LARGE_RADIUS_M", "SG_LARGE_START", "SG_LARGE_END", "SG_FINE", "SG_FINE_RADIUS_M", "SG_FINE_LIM", "SG05_RADIUS_M", "BUMP_ON", "BUMP_WIN_M", "BUMP_DZ", "BUMP_H_MIN", "BUMP_AREA_MIN", "BUMP_AREA_MAX", "BUMP_DIAG_MAX", "BUMP_COMPACT", "BUMP_EDGE_MIN", "BUMP_SLOPE_MAX", "BUMP_ROUGH_MAX", "BUMP_RING", "VEH_ROUGH_RING_MAX", "WIRE_RES_GAP", "WIRE_RES_GAP_DIST", "POLE_ON", "POLE_WIDTH", "POLE_H_MIN", "POLE_DZ", "POLE_AREA_MAX", "POLE_DIST_WIRE", "GROUND_REFINE_NB", "GROUND_REFINE_NB_RADIUS", "GROUND_PLANE_LOCAL", "GROUND_PLANE_RADIUS", "GROUND_PLANE_MIN", "GROUND_RESCUE_NOISE", "GROUND_RESCUE_OBJECTS", "GROUND_OBJ_DZ_MAX", "WIRE_FLOOR_MIN", "GROUND_PIT_ITER", "GROUND_PIT_RADIUS", "GROUND_PIT_DZ", "GROUND_ENVELOPE", "GROUND_ENV_ITER", "GROUND_ENV_CELL", "GROUND_ENV_RADIUS", "GROUND_ENV_SCALE", "GROUND_ENV_DZ", "GROUND_ENV_TOL_D", "GROUND_ENV_TWO_SIDES", "GROUND_ENV_TWO_SLOPE", "CHM_BLOCK_PTS", "GROUND_ENV_NEAR", "GROUND_ENV_MIN", "GROUND_ENV_VEG_H", "GROUND_ENV_GCC", "GROUND_BANK", "BANK_SLOPE", "BANK_DZ_MIN", "BANK_DZ_MAX", "BANK_NB", "BANK_ITER", "BANK_MIN_PTS", "DSM_RISES_TO_DTM",
            "WIRE_CORRIDOR", "WIRE_EXT_M", "WIRE_CORR_M", "WIRE_H_MIN_CORR", "WIRE_VOXEL", "WIRE_GAP_M", "WIRE_NB_MAX",
            "USE_DTM_SMOOTH", "TOL_DTM_POINT", "T12_MAX_PCT", "D_SPARSE",
            "SMOOTH_DTM_WIN_M", "SMOOTH_DTM_ITER", "HOLE_MAX_AREA", "SMOOTH_WIN_M", "SMOOTH_ITER",
            "ROOF_AS_NA", "METRICS_WITHOUT_REMOVED", "SMOOTH_WIRES", "POLYGONS_REMOVE", "POLYGONS_PROTECT")

# ==============================================================================
# PACKAGES AND HELPER FUNCTIONS
# ==============================================================================
# the packages were checked (and installed if missing) before the areas were distributed (PKG_NEEDED); nothing is installed here.
suppressPackageStartupMessages({
  library(data.table)
  library(terra); library(lidR); library(RCSF); library(sf)
})
set_lidr_threads(0)
if (!interactive()) options(lidR.progress = FALSE, lidR.verbose = FALSE)   # no progress bars in the log

fmt_n <- function(x, d = 0) {
  if (length(x) == 0 || all(is.na(x))) return("NA")
  format(round(x, d), big.mark = ",", decimal.mark = ".", nsmall = d, scientific = FALSE, trim = TRUE)
}
tick  <- function(nome) cat(sprintf("    [%s | %.1f min]\n", nome,
                                    as.numeric(difftime(Sys.time(), t_ini, units = "mins"))))
ok_   <- function(x) !is.na(x) & x                     # TRUE only where the condition is TRUE (NA -> FALSE)
n_cel <- function(r) if (is.null(r)) 0 else global(!is.na(r), "sum")[[1]]
# voxel key built from the REAL index ranges (a fixed key such as (a*4000+b)*4000+c is only unique for < 4000
# voxels in Y and Z, i.e. ~1000 m with 0.25 m voxels). Valid for queries shifted by -1..+1 in X/Y and -pad_z..+1
# in Z. Exact in double precision up to ~9e15 voxels.
fab_chave <- function(ix, iy, iz, pad_z = 1) {
  x0 <- min(ix) - 1; y0 <- min(iy) - 1; z0 <- min(iz) - pad_z - 1
  ny <- max(iy) - y0 + 2; nz <- max(iz) - z0 + 2
  function(a, b, c) ((as.numeric(a) - x0) * ny + (as.numeric(b) - y0)) * nz + (as.numeric(c) - z0)
}
# full session (R, packages, GDAL/GEOS/PROJ) written to quality/SESSION_INFO_<AREA>.txt
grava_sessao <- function() tryCatch({
  lin_ <- c(sprintf("UAV LiDAR pipeline %s | area: %s | %s", VERSION, AREA, format(Sys.time(), "%Y-%m-%d %H:%M:%S")), "",
            "== sf::sf_extSoftVersion() (libraries used by sf) ==",
            capture.output(print(sf::sf_extSoftVersion())), "",
            "== terra::gdal(lib = \"all\") (libraries used by terra) ==",
            tryCatch(capture.output(print(terra::gdal(lib = "all"))), error = function(e) "not available"), "",
            "== sessionInfo() ==", capture.output(print(sessionInfo())))
  writeLines(lin_, saida("SESSION_INFO.txt"))
}, error = function(e) cat("    [WARNING] could not write SESSION_INFO:", conditionMessage(e), "\n"))

# ---- Quality control: functions --------------------------------------------------------------
QA <- list(); QA_VC <- NULL; QA_UNC <- NULL; QA_CURVE <- NULL
qa_add <- function(grupo, indicador, valor, unidade = "", criterio = "", status = "INFO", ref = "") {
  v <- if (is.null(valor) || length(valor) == 0) NA else valor
  vt <- if (is.numeric(v)) (if (is.na(v)) "NA" else format(signif(v, 4), big.mark = ",", decimal.mark = ".", scientific = FALSE)) else as.character(v)
  QA[[length(QA) + 1]] <<- data.frame(grupo = grupo, indicador = indicador, valor = vt, unidade = unidade,
                                      criterio = criterio, status = status, referencia = ref,
                                      stringsAsFactors = FALSE)
}
qa_st <- function(x, ok, at, maior = FALSE) {           # OK / WARNING / FAIL
  if (is.null(x) || length(x) == 0 || is.na(x)) return("NOT ASSESSED")
  if (maior) { if (x >= ok) "OK" else if (x >= at) "WARNING" else "FAIL" }
  else       { if (x <= ok) "OK" else if (x <= at) "WARNING" else "FAIL" }
}
qa_est <- function(e) {                                  # robust error statistics (Höhle & Höhle, 2009)
  e <- e[is.finite(e)]
  if (length(e) == 0) return(c(n = 0, vies = NA, rmse = NA, nmad = NA, le95 = NA))
  md <- median(e)
  c(n = length(e), vies = mean(e), rmse = sqrt(mean(e^2)), nmad = 1.4826 * median(abs(e - md)),
    le95 = unname(quantile(abs(e), 0.95)))
}
qa_sh <- function(M, dr, dc) {                           # out[r, c] = M[r + dr, c + dc]
  nr <- nrow(M); nc <- ncol(M); out <- matrix(NA_real_, nr, nc)
  r <- max(1, 1 - dr):min(nr, nr - dr); cc <- max(1, 1 - dc):min(nc, nc - dc)
  out[r, cc] <- M[r + dr, cc + dc]; out
}
qa_preencher <- function(Z, eps = 1e-4, max_iter = 20000) {   # Planchon & Darboux (2001)
  D8 <- list(c(-1, -1), c(-1, 0), c(-1, 1), c(0, -1), c(0, 1), c(1, -1), c(1, 0), c(1, 1))
  valido <- !is.na(Z)
  viz_na <- matrix(FALSE, nrow(Z), ncol(Z))
  for (d in D8) viz_na <- viz_na | is.na(qa_sh(Z, d[1], d[2]))
  borda <- valido & viz_na
  W <- Z; W[valido & !borda] <- Inf
  it <- 0
  repeat {
    it <- it + 1
    nmin <- matrix(Inf, nrow(Z), ncol(Z))
    for (d in D8) { s <- qa_sh(W, d[1], d[2]); s[is.na(s)] <- Inf; nmin <- pmin(nmin, s) }
    Wn <- pmax(Z, pmin(W, nmin + eps))
    Wn[borda] <- Z[borda]; Wn[!valido] <- NA
    mud <- sum(Wn != W, na.rm = TRUE)
    W <- Wn
    if (mud == 0 || it >= max_iter) break
  }
  W
}
# Fit of the plane z = a + b x + c y per cell, from the sums (least squares, Cramer's rule)
qa_plano <- function(S) {
  with(S, {
    d   <- n * (sxx * syy - sxy^2) - sx * (sx * syy - sxy * sy) + sy * (sx * sxy - sxx * sy)
    da  <- sz * (sxx * syy - sxy^2) - sx * (sxz * syy - sxy * syz) + sy * (sxz * sxy - sxx * syz)
    db  <- n * (sxz * syy - syz * sxy) - sz * (sx * syy - sxy * sy) + sy * (sx * syz - sxz * sy)
    dc  <- n * (sxx * syz - sxy * sxz) - sx * (sx * syz - sxz * sy) + sz * (sx * sxy - sxx * sy)
    a <- da / d; b <- db / d; c <- dc / d
    rss <- szz - (a * sz + b * sxz + c * syz)
    data.frame(a = a, b = b, c = c, sigma = sqrt(pmax(rss, 0) / pmax(n - 3, 1)),
               decl = atan(sqrt(b^2 + c^2)) * 180 / pi)
  })
}

rel_file <- saida("REPORT.txt")
if (!PROFILES_ONLY) cat("", file = rel_file)
rl     <- function(...) cat(..., "\n", sep = "", file = rel_file, append = TRUE)
rlf    <- function(fmt, ...) rl(sprintf(fmt, ...))
sec    <- function(t) { rl(""); rl(strrep("=", 78)); rl(t); rl(strrep("=", 78)) }
rl_tab <- function(x) for (l in capture.output(print(en_df(x)))) rl(l)

# Moving window (mean) applied ONLY inside a mask. NA values of the mask are filled first.
# ---- Profiles: helpers for polylines -----------------------------------------------------------------
# the description of the removed linhas_perfis() (lines of steepest descent) was taken out with it.
amostra_linha <- function(P, passo = 0.1) {               # points every 'passo' m along the polyline
  d  <- c(0, cumsum(sqrt(rowSums(diff(P)^2))))
  tt <- seq(0, max(d), by = passo)
  cbind(t = tt, x = approx(d, P[, 1], tt)$y, y = approx(d, P[, 2], tt)$y)
}
proj_linha <- function(x, y, P) {                         # distance along the polyline to the foot of the perpendicular
  d <- c(0, cumsum(sqrt(rowSums(diff(P)^2))))
  melhor <- rep(Inf, length(x)); tb <- rep(NA_real_, length(x)); db <- rep(NA_real_, length(x))
  for (j in seq_len(nrow(P) - 1)) {
    ax <- P[j, 1]; ay <- P[j, 2]; bx <- P[j + 1, 1] - ax; by <- P[j + 1, 2] - ay; L2 <- bx^2 + by^2
    if (L2 <= 0) next
    u  <- pmin(pmax(((x - ax) * bx + (y - ay) * by) / L2, 0), 1)
    dd <- (x - ax - u * bx)^2 + (y - ay - u * by)^2
    k  <- dd < melhor; melhor[k] <- dd[k]; tb[k] <- d[j] + u[k] * sqrt(L2)
  }
  attr(tb, "dist") <- sqrt(melhor)
  tb
}
reamostra <- function(P, passo) {                          # polyline with vertices every 'passo' m
  Q <- unname(amostra_linha(P, passo)[, c("x", "y"), drop = FALSE])
  if (sum((Q[nrow(Q), ] - P[nrow(P), ])^2) > 1e-6) Q <- rbind(Q, unname(P[nrow(P), ]))
  Q
}
# linhas_perfis() removed (never called; the profiles use linhas_fatias() below).
# ---- STRAIGHT profiles (slices) --------------------------------------------------------------------
# 1) Scarp, per head (highest point of the scar within PROFILES_HEAD_RADIUS m; a "Y"-shaped scar has two):
#    "Y" = straight line along the scar (from the head point to the lowest point PROFILES_HEAD_RADIUS m from it),
#          starting PROFILES_OUT_M m above the edge (unaffected terrain), crossing the scarp and descending,
#          with PROFILES_LONG_M m in total;
#    "X" = straight line from side to side, PROFILES_X_DIST m below the edge, from PROFILES_OUT_M m outside one
#          edge to PROFILES_OUT_M m outside the other: width and depth of the scarp.
# 2) Vegetation: SHORT profiles (PROFILES_SHORT_M m) inside the scar, every PROFILES_GRID_M m, perpendicular to
#    the slope (DTM smoothed at ~30 m). The mean CHM height splits the candidates into terciles: PROFILES_PER_CLASS
#    of each (most vegetated, medium, least vegetated), at least PROFILES_SEP_M m from each other.
#    Edges: PROFILES_N_EDGE profiles of PROFILES_SHORT_M m crossing the outline (PROFILES_OUT_M m outside, the rest
#    inside), perpendicular to the edge, spread along it. X across the scarp: the only long profile (up to
#    PROFILES_X_MAX m).
# 3) Profiles drawn in a GIS (PROFILES_EXTRA, .shp/.gpkg of lines): also included.
# In the cross-sections, the grey dashed line joins the terrain of the two edges (approximate surface before the
# failure); "depth" = largest distance from this line to the DTM inside the scar.
# Footprint of the data, used instead of a study-area polygon when there is none: cells with DTM (2 m), holes filled
contorno_dados <- function(mdt) {
  f <- max(1, round(2 / res(mdt)[1]))
  m <- !is.na(mdt); if (f > 1) m <- aggregate(m, f, fun = "max", na.rm = TRUE)
  p <- as.polygons(classify(m, cbind(0, NA)))
  p <- fillHoles(terra::aggregate(p, dissolve = TRUE)); values(p) <- NULL
  p
}
# cicatriz = FALSE (no study-area polygon; pol = footprint of the data): only the vegetation cross-sections
# (and the lines of PROFILES_EXTRA); the scarp (Y, X) and edge profiles need a delimited scar and are skipped.
linhas_fatias <- function(mdt, chm, pol, cicatriz = TRUE) {
  crs_ <- crs(pol)
  f  <- max(1, round(2 / res(mdt)[1]))
  m2 <- mask(if (f > 1) aggregate(mdt, f, fun = "mean", na.rm = TRUE) else mdt, pol)
  r2 <- res(m2)[1]
  ms <- mask(focal(m2, w = 2 * round(15 / r2) + 1, fun = "mean", na.rm = TRUE), pol)
  asp <- terrain(ms, "aspect", unit = "radians")             # downslope direction: (sin a, cos a)
  sl  <- terrain(m2, "slope", unit = "degrees")
  um  <- function(v) v / sqrt(sum(v^2))
  dentro <- function(xy) is.related(vect(matrix(xy, ncol = 2), crs = crs_), pol, "intersects")
  corta <- function(p0, v, ext_m) {                          # line through p0 in direction v: stretch of the polygon containing p0
    lv <- vect(rbind(p0 - 2000 * v, p0 + 2000 * v), type = "lines", crs = crs_)
    ix <- tryCatch(disagg(intersect(lv, pol)), error = function(e) NULL)
    if (is.null(ix) || !nrow(ix)) return(NULL)
    cq <- crds(ix[which.min(as.vector(distance(vect(matrix(p0, 1), crs = crs_), ix)))])
    tq <- (cq[, 1] - p0[1]) * v[1] + (cq[, 2] - p0[2]) * v[2]
    list(P = rbind(p0 + (min(tq) - ext_m) * v, p0 + (max(tq) + ext_m) * v),
         borda = c(ext_m, ext_m + max(tq) - min(tq)), larg = max(tq) - min(tq))
  }
  # outer margin adjusted so that the total lies between PROFILES_TRANSV_MIN and the maximum (shrinks down to
  # 5 m; a narrow scar gets a larger margin, until the minimum is reached)
  cabe <- function(L, maxi) {
    if (is.null(L)) return(NULL)
    larg <- L$larg; ext <- PROFILES_OUT_M
    if (larg + 2 * ext > maxi) ext <- max(5, (maxi - larg) / 2)
    if (larg + 2 * ext > maxi + 1e-6) return(NULL)
    if (larg + 2 * ext < PROFILES_TRANSV_MIN) ext <- (PROFILES_TRANSV_MIN - larg) / 2
    v <- um(L$P[2, ] - L$P[1, ]); a <- L$P[1, ] + PROFILES_OUT_M * v
    list(P = rbind(a - ext * v, a + (larg + ext) * v), borda = c(ext, ext + larg), larg = larg)
  }
  resumo <- function(P, borda) {                             # metrics in the stretch inside the scar
    S <- amostra_linha(P, 0.5); k <- S[, "t"] >= borda[1] & S[, "t"] <= borda[2]
    if (sum(k) < 3) return(NULL)
    xy <- S[k, c("x", "y"), drop = FALSE]; tt <- S[k, "t"]
    h <- terra::extract(chm, xy)[[1]]; z <- terra::extract(mdt, xy, method = "bilinear")[[1]]
    d <- terra::extract(sl, xy)[[1]]
    ok_ <- suppressWarnings(range(which(!is.na(z))))         # ends may fall where the DTM has no data (water)
    if (!is.finite(ok_[1]) || ok_[1] == ok_[2]) return(NULL)
    corda <- approx(tt[ok_], z[ok_], tt, rule = 2)$y
    data.frame(chm_medio = mean(h, na.rm = TRUE), cob_2m_pct = 100 * mean(h > 2, na.rm = TRUE),
               regen_0_5_5m_pct = 100 * mean(h >= 0.5 & h <= 5, na.rm = TRUE),
               solo_exposto_pct = 100 * mean(h < 0.5, na.rm = TRUE), decl_media = mean(d, na.rm = TRUE),
               largura_m = diff(range(tt)), prof_max_m = max(corda - z, na.rm = TRUE))
  }
  lin <- list()
  novo <- function(L, tipo, slug, cor, centro) {
    r <- resumo(L$P, L$borda); if (is.null(r)) return(invisible())
    if (!cicatriz || !grepl("^(X|user)", slug)) r$largura_m <- r$prof_max_m <- NA   # width and depth only across the scar (X) or on user lines
    lin[[length(lin) + 1]] <<- list(P = L$P, borda = L$borda, tipo = tipo, slug = slug, cor = cor, centro = centro, info = r)
  }
  # 1) heads and scarp
  if (cicatriz) {
  wc <- focalMat(m2, PROFILES_HEAD_RADIUS, "circle"); wc[wc > 0] <- 1; wc[wc == 0] <- NA
  mx <- focal(m2, w = wc, fun = "max", na.rm = TRUE)
  vz <- values(m2, mat = FALSE); cab <- which(!is.na(vz) & vz >= values(mx, mat = FALSE) - 1e-6)
  cab <- cab[order(-vz[cab])]; esc <- integer()
  for (i in cab) {
    if (length(esc) >= PROFILES_SCARP_MAX) break
    p <- xyFromCell(m2, i)
    if (length(esc) && min(sqrt(colSums((t(xyFromCell(m2, esc)) - as.vector(p))^2))) < 1.5 * PROFILES_HEAD_RADIUS) next
    esc <- c(esc, i)
  }
  for (j in seq_along(esc)) {
    h0 <- as.vector(xyFromCell(m2, esc[j]))
    viz <- cells(m2, buffer(vect(matrix(h0, 1), crs = crs_), PROFILES_HEAD_RADIUS))[, "cell"]
    viz <- viz[!is.na(vz[viz])]; if (!length(viz)) next
    d <- um(as.vector(xyFromCell(m2, viz[which.min(vz[viz])])) - h0)
    cr <- h0; for (s in seq(0.5, 60, by = 0.5)) { q <- h0 - s * d; if (!dentro(q)) { cr <- q; break } }
    ini <- cr - PROFILES_OUT_M * d
    rot <- if (length(esc) > 1) sprintf(" (head %d)", j) else ""
    novo(list(P = rbind(ini, ini + PROFILES_LONG_M * d), borda = c(PROFILES_OUT_M, PROFILES_LONG_M)),
         paste0("Y, scarp", rot), sprintf("Y_scarp%s", if (length(esc) > 1) j else ""), "blue", cr + 10 * d)
    p0 <- cr + PROFILES_X_DIST * d
    Lx <- cabe(corta(p0, c(-d[2], d[1]), PROFILES_OUT_M), PROFILES_X_MAX)
    if (!is.null(Lx))
      novo(Lx, paste0("X, width and depth of the scarp", rot), sprintf("X_scarp%s", if (length(esc) > 1) j else ""), "red", p0)
  }
  }
  # 2) SHORT cross-sections through the vegetation (PROFILES_SHORT_M m, inside the scar, perpendicular to the slope)
  ag  <- aggregate(m2, fact = max(1, round(PROFILES_GRID_M / r2)), fun = "mean", na.rm = TRUE)
  cc  <- which(!is.na(values(ag, mat = FALSE))); xy <- xyFromCell(ag, cc)
  ok  <- is.related(vect(xy, crs = crs_), buffer(pol, -3), "intersects"); xy <- xy[ok, , drop = FALSE]
  a_  <- terra::extract(asp, xy)[[1]]
  C <- list(); hc <- PROFILES_SHORT_M / 2
  for (i in which(is.finite(a_))) {
    d <- c(sin(a_[i]), cos(a_[i])); v <- c(-d[2], d[1]); P <- rbind(xy[i, ] - hc * v, xy[i, ] + hc * v)
    S <- amostra_linha(P, 1); din <- dentro(S[, c("x", "y")])
    if (mean(din) < (if (cicatriz) PROFILES_INSIDE_MIN else 0.95)) next   # most of it inside the scar (no polygon: inside the data)
    if (mean(!is.na(terra::extract(mdt, S[, c("x", "y"), drop = FALSE])[[1]])) < 0.9) next   # over a gap in the data (water, no points)
    r <- resumo(P, c(0, 2 * hc)); if (is.null(r) || !is.finite(r$chm_medio)) next
    r$largura_m <- r$prof_max_m <- NA
    C[[length(C) + 1]] <- list(L = list(P = P, borda = c(0, 2 * hc)), r = r, centro = xy[i, ])
  }
  cen <- function() if (length(lin)) do.call(rbind, lapply(lin, `[[`, "centro")) else NULL
  longe <- function(p) { E <- cen(); is.null(E) || min(sqrt(colSums((t(E) - p)^2))) >= PROFILES_SEP_M }
  cruza <- function(P) {                                     # the new line would cross, or run closer than
    if (!length(lin)) return(FALSE)                          # PROFILES_SEP_M / 2 to, a profile already chosen
    lv <- vect(P, type = "lines", crs = crs_)
    any(vapply(lin, function(L) min(terra::distance(lv, vect(L$P, type = "lines", crs = crs_))) < PROFILES_SEP_M / 2,
               logical(1)))
  }
  if (length(C)) {
    hm <- sapply(C, function(z) z$r$chm_medio); q <- quantile(hm, c(1 / 3, 2 / 3))
    escolhe <- function(idx, rot, slug, cor) {
      n <- 0
      for (i in idx) {
        if (n >= PROFILES_PER_CLASS) break
        if (!longe(C[[i]]$centro) || cruza(C[[i]]$L$P)) next
        n <- n + 1; novo(C[[i]]$L, sprintf(if (cicatriz) "inside the scar, %s %d" else "%s %d", rot, n), sprintf("%s_%d", slug, n), cor, C[[i]]$centro)
      }
    }
    escolhe(order(-hm)[hm[order(-hm)] >= q[2]], "most vegetated", "veg_high", "darkgreen")
    im <- which(hm > q[1] & hm < q[2]); escolhe(im[order(abs(hm[im] - median(hm)))], "medium vegetation", "veg_medium", "goldenrod3")
    escolhe(order(hm)[hm[order(hm)] <= q[1]], "least vegetated", "veg_low", "chocolate4")
  }
  # 2b) EDGES: short profiles crossing the edge (part in the unaffected forest, part in the scar),
  #     perpendicular to the edge, spread along the outline (both sides), away from the heads
  if (cicatriz) tryCatch({
    bl <- crds(densify(as.lines(pol), 1)); bl <- bl[!duplicated(round(bl, 2)), , drop = FALSE]
    nb <- nrow(bl); ix <- seq(1, nb, by = max(1, round(PROFILES_GRID_M)))
    B <- list()
    for (i in ix) {
      a <- bl[((i - 6) %% nb) + 1, ]; b <- bl[((i + 4) %% nb) + 1, ]; tg <- b - a
      if (sum(tg^2) == 0) next
      nv <- um(c(-tg[2], tg[1])); p0 <- bl[i, ]
      if (!dentro(p0 + 3 * nv)) nv <- -nv                     # nv points into the scar
      if (!dentro(p0 + 3 * nv) || dentro(p0 - 3 * nv)) next
      P <- rbind(p0 - PROFILES_OUT_M * nv, p0 + (PROFILES_SHORT_M - PROFILES_OUT_M) * nv)   # 10 m outside + 50 m inside
      r <- tryCatch(resumo(P, c(PROFILES_OUT_M, PROFILES_SHORT_M)), error = function(e) NULL)   # outside the cloud (e.g. clipped area): skipped
      if (is.null(r)) next
      r$largura_m <- r$prof_max_m <- NA
      B[[length(B) + 1]] <- list(L = list(P = P, borda = c(PROFILES_OUT_M, PROFILES_SHORT_M)), r = r, centro = p0 + 10 * nv)
    }
    if (length(B)) {
      CB <- do.call(rbind, lapply(B, `[[`, "centro")); usados <- integer()
      n <- 0L
      while (n < PROFILES_N_EDGE) {                             # the farthest from the profiles already chosen
        E <- cen(); d <- if (is.null(E)) rep(1e12, nrow(CB)) else
          apply(CB, 1, function(p) min(sqrt(colSums((t(E) - p)^2))))
        d[usados] <- -Inf
        k <- which.max(d); if (!is.finite(d[k]) || d[k] < PROFILES_SEP_M) break
        usados <- c(usados, k)
        if (cruza(B[[k]]$L$P)) next                             # crosses a profile already chosen
        n <- n + 1L
        novo(B[[k]]$L, sprintf("edge %d (forest | scar)", n), sprintf("edge_%d", n), "purple3", B[[k]]$centro)
      }
    }
  }, error = function(e) cat("    [WARNING] edge profiles failed:", conditionMessage(e), "\n"))
  # 3) profiles drawn by the user
  if (!is.null(PROFILES_EXTRA) && file.exists(PROFILES_EXTRA)) tryCatch({
    ex <- project(vect(PROFILES_EXTRA), crs_)
    for (i in seq_len(nrow(ex))) {
      P <- crds(ex[i]); P <- P[c(1, nrow(P)), 1:2, drop = FALSE]
      S <- amostra_linha(P, 0.5); din <- dentro(S[, c("x", "y")])
      b <- if (any(din)) range(S[din, "t"]) else c(0, max(S[, "t"]))
      novo(list(P = P, borda = b), sprintf("drawn in GIS %d", i), sprintf("user_%d", i), "purple", colMeans(P))
    }
  }, error = function(e) cat("    [WARNING] PROFILES_EXTRA not read:", conditionMessage(e), "\n"))
  lin
}
# Draws the profiles (points of the strip + DTM + CHM top) and the map. pontos_faixa(P) returns
# data.frame(x, y, z, solo) with the points within PROFILES_WIDTH_M/2 of the polyline P.
desenhar_perfis <- function(lin, mdt, chm, pol, pontos_faixa, rot_solo = "ground (points)", rot_veg = "vegetation (points)",
                            cicatriz = TRUE) {
  if (!length(lin)) { cat("    No profile line could be placed\n"); return(0L) }
  um_perfil <- function(k) {
    P <- lin[[k]]$P
    S <- amostra_linha(P, 0.1); xy <- S[, c("x", "y")]; tt <- S[, "t"]; comp <- max(tt)
    pts <- pontos_faixa(P)
    if (is.null(pts) || !nrow(pts)) return(FALSE)
    tp <- proj_linha(pts$x, pts$y, P); dpt <- attr(tp, "dist")
    sel <- is.finite(tp) & dpt <= PROFILES_WIDTH_M / 2 & is.finite(pts$z)
    tp <- tp[sel]; zp <- pts$z[sel]; gp <- pts$solo[sel]; gp[is.na(gp)] <- FALSE
    if (length(tp) > 80000) { i_ <- sort(sample.int(length(tp), 80000)); tp <- tp[i_]; zp <- zp[i_]; gp <- gp[i_] }
    zm <- terra::extract(mdt, xy, method = "bilinear")[[1]]
    zc <- zm + terra::extract(chm, xy)[[1]]
    dentro <- is.related(vect(xy, crs = crs(mdt)), pol, "intersects")
    yl <- range(c(zm, zc, zp), na.rm = TRUE); yl <- yl + c(-1, 1) * 0.03 * diff(yl)
    L_ <- lin[[k]]; I_ <- L_$info
    png(saida(sprintf("PROFILE_%02d_%s.png", k, if (is.null(L_$slug)) "profile" else L_$slug)), width = 2400, height = 1100, res = 200)
    par(mar = c(6.5, 4.5, 3.8, 1))
    sub_ <- if (!is.null(I_)) paste0(if (is.finite(I_$largura_m %||% NA)) sprintf("width %.0f m | max. depth %.1f m | ", I_$largura_m, I_$prof_max_m) else "",
                                     sprintf("mean CHM %.1f m | cover > 2 m %.0f%% | mean slope %.0f°", I_$chm_medio, I_$cob_2m_pct, I_$decl_media)) else ""
    plot(NA, xlim = c(0, comp), ylim = yl, xlab = "distance along the profile (m)", ylab = "elevation (m)",
         main = sprintf("%s | profile %d: %s | strip of %s m\n%s", AREA_NAME, k, L_$tipo, PROFILES_WIDTH_M, sub_), cex.main = 0.9)
    fora <- rle(!dentro); ini <- cumsum(c(1, head(fora$lengths, -1)))
    if (cicatriz) for (j in which(fora$values)) rect(tt[ini[j]], yl[1] - 10, tt[ini[j] + fora$lengths[j] - 1], yl[2] + 10,
                                       col = "grey93", border = NA)
    points(tp[!gp], zp[!gp], pch = 16, cex = 0.22, col = rgb(0.13, 0.55, 0.13, 0.45))
    points(tp[gp], zp[gp], pch = 16, cex = 0.25, col = rgb(0.55, 0.35, 0.17, 0.8))
    lines(tt, zc, col = "darkgreen", lwd = 1.3, lty = 2)
    lines(tt, zm, col = "black", lwd = 1.6)
    tem_corda <- cicatriz && !is.null(L_$borda) && grepl("^(X|user)", L_$slug %||% "") && sum(!is.na(zm)) >= 2
    if (tem_corda) {                                         # approximate surface before the failure (edge to edge)
      zb <- approx(tt, zm, L_$borda)$y
      segments(L_$borda[1], zb[1], L_$borda[2], zb[2], col = "grey40", lwd = 1.3, lty = 3)
    }
    lab_ <- c(rot_solo, rot_veg, "DTM", "CHM top", if (tem_corda) "edge to edge", if (cicatriz) "outside the scar")
    legend("bottom", inset = c(0, -0.30), xpd = TRUE, horiz = TRUE, text.width = 1.3 * max(strwidth(lab_, cex = 0.7)),
           lab_,
           col = c(rgb(0.55, 0.35, 0.17), rgb(0.13, 0.55, 0.13), "black", "darkgreen", if (tem_corda) "grey40", if (cicatriz) "grey80"),
           pch = c(16, 16, NA, NA, if (tem_corda) NA, if (cicatriz) 15), lty = c(NA, NA, 1, 2, if (tem_corda) 3, if (cicatriz) NA),
           lwd = c(NA, NA, 1.6, 1.3, if (tem_corda) 1.3, if (cicatriz) NA), pt.cex = c(1, 1, NA, NA, if (tem_corda) NA, if (cicatriz) 2),
           bty = "n", cex = 0.7)
    box(); dev.off()
    TRUE
  }
  n_ok <- 0L
  for (k in seq_along(lin)) n_ok <- n_ok + isTRUE(tryCatch(um_perfil(k), error = function(e) {
    try(dev.off(), silent = TRUE); cat("    [WARNING] profile", k, "failed:", conditionMessage(e), "\n"); FALSE }))
  tryCatch({
    hs <- shade(terrain(mdt, "slope", unit = "radians"), terrain(mdt, "aspect", unit = "radians"), 40, 315)
    png(saida("PROFILES_map.png"), width = 1800, height = 1800, res = 200)
    plot(hs, col = grey.colors(100, 0, 1), legend = FALSE, axes = FALSE, main = sprintf("%s | profiles", AREA_NAME), mar = c(1, 1, 2, 1))
    plot(ifel(chm > 2, 1, NA), col = rgb(0.1, 0.5, 0.1, 0.25), add = TRUE, legend = FALSE)
    lines(pol, col = if (cicatriz) "red" else "grey50", lwd = 1.5)   # no polygon: footprint of the data
    for (k in seq_along(lin)) {
      P <- lin[[k]]$P
      lg <- grepl("^(Y|longitudinal)", lin[[k]]$tipo); cl <- if (!is.null(lin[[k]]$cor)) lin[[k]]$cor else if (lg) "blue" else "darkorange2"
      lines(P, col = cl, lwd = 2)
      if (lg) arrows(P[nrow(P) - 1, 1], P[nrow(P) - 1, 2], P[nrow(P), 1], P[nrow(P), 2], length = 0.08, col = cl, lwd = 2)
      text(P[1, 1], P[1, 2], k, col = cl, font = 2, cex = 1.1, pos = 3)
    }
    e_ <- ext(mdt); w_ <- 0.38 * (e_$xmax - e_$xmin); h_ <- 0.30 * (e_$ymax - e_$ymin)
    cant_ <- list(bottomleft = c(e_$xmin, e_$xmin + w_, e_$ymin, e_$ymin + h_), bottomright = c(e_$xmax - w_, e_$xmax, e_$ymin, e_$ymin + h_),
                  topleft = c(e_$xmin, e_$xmin + w_, e_$ymax - h_, e_$ymax), topright = c(e_$xmax - w_, e_$xmax, e_$ymax - h_, e_$ymax))
    occ_ <- sapply(cant_, function(b) sum(!is.na(values(crop(mdt, ext(b))))))   # emptiest corner gets the legend
    lg_ <- if (cicatriz) 1:6 else 3:5                         # no polygon: vegetation cross-sections only
    legend(names(cant_)[which.min(occ_)], c("Y across the scarp", "X across the scarp", "most vegetated", "medium vegetation", "least vegetated", "edge")[lg_],
           col = c("blue", "red", "darkgreen", "goldenrod3", "chocolate4", "purple3")[lg_], lwd = 2, bty = "n", cex = 0.8, ncol = 1,
           inset = c(0.01, 0.03), xpd = NA)
    dev.off(); rm(hs)
  }, error = function(e) { try(dev.off(), silent = TRUE); cat("    [WARNING] profile map failed:", conditionMessage(e), "\n") })
  # table and lines (for GIS)
  tryCatch({
    tb <- do.call(rbind, lapply(seq_along(lin), function(k) { L <- lin[[k]]
    cbind(data.frame(perfil = k, arquivo = sprintf("PROFILE_%02d_%s", k, L$slug %||% "profile"), tipo = L$tipo,
                     x1 = round(L$P[1, 1], 1), y1 = round(L$P[1, 2], 1), x2 = round(L$P[nrow(L$P), 1], 1), y2 = round(L$P[nrow(L$P), 2], 1),
                     comprimento_m = round(sum(sqrt(rowSums(diff(L$P)^2))), 1)),
          if (!is.null(L$info)) round(L$info, 2) else NULL) }))
    write_csv_en(tb, saida("PROFILES_table.csv"), row.names = FALSE)
    lv <- vect(lapply(lin, function(L) L$P), type = "lines", crs = crs(mdt)); values(lv) <- tb
    writeVector(lv, saida("PROFILES_lines.gpkg"), overwrite = TRUE)
  }, error = function(e) cat("    [WARNING] profile table/lines failed:", conditionMessage(e), "\n"))
  n_ok
}

# ---- Blocks (large clouds) ---------------------------------------------------------------------
# Splits the clipped area into rectangles (k-d: cuts the longer side) until each block + BLOCK_EDGE m has at most
# 'alvo' estimated points. With the density map of the sample (dr, points per 5 m cell) the estimate follows the
# real density (flight-line overlap, water) and the cut falls where it halves the points; without it, uniform
# density and the cut in the middle. The core of each block shrinks to the box of the polygon inside it
# (no empty blocks). Edges at whole metres: the 0.10/0.20/1 m grids of the blocks fit together.
dividir_blocos <- function(pol, dens, alvo, borda, dr = NULL) {
  e0 <- ext(pol)
  out <- list()
  est <- function(e) {                                       # estimated points of the block + edge, inside the clip
    ee <- ext(e[1] - borda, e[2] + borda, e[3] - borda, e[4] + borda)
    if (is.null(dr)) return(dens * sum(expanse(crop(pol, ee))))
    v <- tryCatch(global(crop(dr, ee), "sum", na.rm = TRUE)[[1]], error = function(x) 0)
    if (is.na(v)) 0 else v
  }
  corte <- function(e, eixo) {                               # eixo 1 = x, 2 = y
    i0 <- 2 * eixo - 1; meio <- round((e[i0] + e[i0 + 1]) / 2)
    lo <- e[i0] + 2 * borda; hi <- e[i0 + 1] - 2 * borda      # no slivers
    if (is.null(dr) || lo >= hi) return(meio)
    r <- tryCatch(crop(dr, ext(e[1], e[2], e[3], e[4])), error = function(x) NULL)
    if (is.null(r)) return(meio)
    m <- as.matrix(r, wide = TRUE); m[is.na(m)] <- 0
    p <- if (eixo == 1) colSums(m) else rev(rowSums(m))     # rows run from north to south
    if (sum(p) <= 0) return(meio)
    k <- which(cumsum(p) >= sum(p) / 2)[1]
    pos <- if (eixo == 1) xmin(r) + k * res(r)[1] else ymin(r) + k * res(r)[2]
    round(min(max(pos, lo), hi))
  }
  rec <- function(e) {
    pc <- tryCatch(crop(pol, ext(e[1], e[2], e[3], e[4])), error = function(x) NULL)
    if (is.null(pc) || !nrow(pc) || sum(expanse(pc)) <= 0) return(invisible())
    ec <- ext(pc)
    e  <- c(max(e[1], floor(xmin(ec))), min(e[2], ceiling(xmax(ec))), max(e[3], floor(ymin(ec))), min(e[4], ceiling(ymax(ec))))
    n  <- est(e)
    lx <- e[2] - e[1]; ly <- e[4] - e[3]
    if (!is.null(dr) && n <= 0) return(invisible())         # no point of the sample here: no block
    if (n <= alvo || max(lx, ly) < 4 * borda) { out[[length(out) + 1]] <<- c(e, n); return(invisible()) }
    if (lx >= ly) { m <- corte(e, 1); rec(c(e[1], m, e[3], e[4])); rec(c(m, e[2], e[3], e[4])) }
    else          { m <- corte(e, 2); rec(c(e[1], e[2], e[3], m)); rec(c(e[1], e[2], m, e[4])) }
  }
  rec(c(floor(xmin(e0)), ceiling(xmax(e0)), floor(ymin(e0)), ceiling(ymax(e0))))
  b <- do.call(rbind, out); colnames(b) <- c("xmin", "xmax", "ymin", "ymax", "pontos_est")
  as.data.frame(b)
}

# 2D Savitzky-Golay kernel (2nd-degree polynomial, circular window of radius raio_m): value at the fit centre
sg_nucleo <- function(raio_m, r) {
  rc <- max(1, round(raio_m / r))
  o  <- expand.grid(dx = -rc:rc, dy = -rc:rc)
  o  <- o[sqrt(o$dx^2 + o$dy^2) <= rc + 0.5, ]
  X  <- cbind(1, o$dx, o$dy, o$dx^2, o$dx * o$dy, o$dy^2)
  W  <- matrix(0, 2 * rc + 1, 2 * rc + 1)
  W[cbind(o$dy + rc + 1, o$dx + rc + 1)] <- (solve(crossprod(X)) %*% t(X))[1, ]   # symmetric
  W
}
suavizar_em <- function(r, mascara, janela_m = SMOOTH_WIN_M, iter = SMOOTH_ITER) {
  if (is.null(mascara)) return(r)
  w <- 2 * floor(janela_m / res(r)[1] / 2) + 1
  w <- min(max(w, 3), 21)
  m <- resample(mascara, r, method = "near")
  x <- r
  for (i in 1:15) {
    if (global(is.na(x) & !is.na(m), "sum")[[1]] == 0) break
    xs <- focal(x, w = w, fun = "mean", na.rm = TRUE)
    x  <- ifel(!is.na(m) & is.na(x), xs, x)
  }
  for (i in seq_len(iter)) {
    xs <- focal(x, w = w, fun = "mean", na.rm = TRUE)
    x  <- ifel(!is.na(m) & !is.na(x), xs, x)
  }
  x
}

cut_chm <- function(h) cut(h, c(-Inf, 0.2, 0.5, 2, 5, 10, 15, Inf), right = FALSE,
                           labels = c("<0.2 m", "0.2-0.5 m", "0.5-2 m", "2-5 m",
                                      "5-10 m", "10-15 m", ">15 m"))

cobertura_orto <- function(sfc) {
  nn <- if (is.null(sfc)) 0 else nrow(sfc)
  if (is.null(ort) || nn == 0) return(rep(NA_real_, nn))
  tryCatch({
    v <- vect(sfc); if (!isTRUE(mesmo_crs)) v <- project(v, crs(ort))
    a <- terra::extract(ort[[if (nlyr(ort) >= 4) 4 else 1]], v)
    ok <- !is.na(a[[2]]) & (if (nlyr(ort) >= 4) a[[2]] > 0 else TRUE)
    fr <- tapply(ok, a[[1]], mean)
    out <- rep(NA_real_, nn); out[as.integer(names(fr))] <- as.numeric(fr)
    out
  }, error = function(e) rep(NA_real_, nn))
}

ler_poligonos <- function(arq) {
  if (is.null(arq)) return(NULL)
  if (!file.exists(arq)) { cat("    [WARNING] polygon file not found:", arq, "\n"); return(NULL) }
  v <- tryCatch(vect(arq), error = function(e) NULL)
  if (is.null(v) || nrow(v) == 0) return(NULL)
  if (crs(v) == "") crs(v) <- crs_las
  if (!same.crs(crs(v), crs_las)) v <- project(v, crs_las)
  v
}

# Quantile of the values of r in the RING around each polygon (buffer minus the polygon itself)
anel_quantil <- function(r, pol, largura, p) {
  n   <- nrow(pol)
  out <- rep(NA_real_, n)
  tryCatch({
    a <- terra::extract(r, buffer(pol, largura), cells = TRUE)
    b <- terra::extract(r, pol, cells = TRUE)
    a <- a[!(paste(a$ID, a$cell) %in% paste(b$ID, b$cell)), , drop = FALSE]
    if (nrow(a) == 0) return(out)
    q <- tapply(a[[2]], a$ID, function(x) if (all(is.na(x))) NA_real_ else
      unname(quantile(x, p, na.rm = TRUE)))
    out[as.integer(names(q))] <- as.numeric(q)
    out
  }, error = function(e) out)
}

# Length / width / area of the MINIMUM-WIDTH rectangle of each polygon (rotating calipers on the convex
# hull). Own implementation, so as not to depend on the GEOS version: st_minimum_rotated_rectangle gave
# the minimum-width rectangle up to GEOS 3.11 and the minimum-area one from 3.12 (L and W changed).
retangulo_min <- function(sfp) {
  g <- st_geometry(sfp)
  m <- t(vapply(seq_along(g), function(i) {
    co <- tryCatch(unique(st_coordinates(st_convex_hull(g[i]))[, 1:2, drop = FALSE]), error = function(e) NULL)
    if (is.null(co) || nrow(co) < 3) return(c(L = NA, W = NA, area_rect = NA))
    n  <- nrow(co); best <- c(Inf, NA, NA)
    for (k in seq_len(n)) {
      e  <- co[if (k == n) 1 else k + 1, ] - co[k, ]
      le <- sqrt(sum(e^2)); if (le == 0) next
      u  <- e / le; v <- c(-u[2], u[1])
      pu <- co %*% u; pv <- co %*% v
      comp <- diff(range(pu)); larg <- diff(range(pv))
      if (larg < best[1] - 1e-9) best <- c(larg, comp, larg)
    }
    c(L = max(best[2], best[3]), W = min(best[2], best[3]), area_rect = best[2] * best[3])
  }, numeric(3)))
  colnames(m) <- c("L", "W", "area_rect")
  m
}

# ==============================================================================
# [0] INPUT CHECK
# ==============================================================================
cat(">>> [0] Checking inputs...\n")
cat("    Products       :", PROD_TXT, "\n")                        # PRODUCTS
chk <- function(rotulo, caminho, obrigatorio = FALSE) {
  if (is.null(caminho)) { cat(sprintf("    %-15s: (not given)\n", rotulo)); return(invisible(FALSE)) }
  oks <- file.exists(caminho); ok <- all(oks)
  cat(sprintf("    %-15s: %s  [%s]\n", rotulo, caminho, ifelse(oks, "ok", "NOT FOUND")), sep = "")
  if (!ok && obrigatorio) stop("Required file not found: ", paste(caminho[!oks], collapse = ", "),
                               "\n   Check the path in STEP 0 (see the list above).")
  invisible(ok)
}
chk("LAS", las_file, TRUE)
ok_orto <- chk("Orthophoto", orthophoto)
ok_mdt  <- chk("External DTM", DTM_EXTERNAL)
chk("Polyg. remove", POLYGONS_REMOVE)
chk("Polyg. protect", POLYGONS_PROTECT)
chk("Polyg. vehicles", POLYGONS_VEHICLES)
if (!is.null(DTM_EXTERNAL) && !ok_mdt) stop("DTM_EXTERNAL given but not found.")
cat(sprintf("    Output         : %s\n", out_dir))

ort <- NULL
if (!is.null(orthophoto) && ok_orto) {
  ort <- tryCatch(rast(orthophoto), error = function(e) { cat("    [WARNING] could not open the orthophoto:", conditionMessage(e), "\n"); NULL })
  if (!is.null(ort) && nlyr(ort) < 3) { cat("    [WARNING] orthophoto with fewer than 3 bands: ignored.\n"); ort <- NULL }
  if (!is.null(ort) && (is.na(crs(ort)) || crs(ort) == "")) {
    cat("    [WARNING] orthophoto without CRS: ignored.\n"); ort <- NULL
  }
}

# ==============================================================================
# [1] READING, HEADER AND INITIAL STATISTICS
# ==============================================================================
cat(">>> [1] Reading point cloud...\n")
filtro_las <- ""
pol_rec <- NULL; pol_cic <- NULL
if (!is.null(POLYGON_FILE)) {
  if (!file.exists(POLYGON_FILE)) stop("Polygon not found: ", POLYGON_FILE, call. = FALSE)
  pol_rec <- vect(POLYGON_FILE)
  crs_las0 <- tryCatch(st_crs(readLASheader(las_file[1]))$wkt, error = function(e) NA_character_)
  if (is.na(crs_las0) || !nzchar(crs_las0)) crs_las0 <- paste0("EPSG:", EPSG)
  if (isTRUE(st_is_longlat(st_crs(crs_las0))))                 # stop here, before the clip returns 0 points
    stop("Area ", AREA, ": the CRS of the LAS is geographic (degrees): ", st_crs(crs_las0)$Name,
         "\n   The pipeline works in metres: use a projected CRS (e.g. UTM).", call. = FALSE)
  if (crs(pol_rec) == "") {                                   # shapefile without .prj: inferred from the coordinates
    e0 <- ext(pol_rec)
    crs(pol_rec) <- if (abs(xmin(e0)) <= 180 && abs(ymax(e0)) <= 90) "EPSG:4674" else crs_las0
  }
  pol_cic <- project(pol_rec, crs_las0)                        # study-area polygon (profiles and clipping)
  pol_rec <- NULL
  # a file with several features is dissolved into ONE geometry (clip_roi needs a single geometry, and the
  # buffers of nearby features would overlap and have their area summed twice)
  if (nrow(pol_cic) > 1) {
    cat(sprintf("    Polygon with %d features: dissolved into a single geometry\n", nrow(pol_cic)))
    pol_cic <- terra::aggregate(makeValid(pol_cic), dissolve = TRUE)
    values(pol_cic) <- NULL
  }
}
if (CLIP_TO_POLYGON && !is.null(pol_cic)) {
  pol_rec <- buffer(pol_cic, CLIP_BUFFER)
  if (!is.null(BLOCK)) pol_rec <- crop(pol_rec, ext(BLOCK$e[1] - BLOCK_EDGE, BLOCK$e[2] + BLOCK_EDGE,
                                                    BLOCK$e[3] - BLOCK_EDGE, BLOCK$e[4] + BLOCK_EDGE))
  er <- ext(pol_rec)
  filtro_las <- sprintf("-keep_xy %.3f %.3f %.3f %.3f", xmin(er), ymin(er), xmax(er), ymax(er))
  cat(sprintf("    Clip: polygon + %s m (%.2f ha) | %s\n", CLIP_BUFFER, sum(expanse(pol_rec)) / 1e4,
              basename(POLYGON_FILE)))
}
if (length(las_file) > 1) {
  n_hd <- sum(sapply(las_file, function(f) tryCatch(readLASheader(f)@PHB[["Number of point records"]], error = function(e) NA)))
  cat(sprintf("    %d LAS files read together (%s points in total)\n", length(las_file), format(n_hd, big.mark = ",")))
  # memory: see the decision below (RAM_GB / POINTS_MAX)
  # all the LAS files of one area must have the same CRS (or all none)
  crs_f_ <- lapply(las_file, function(f) tryCatch(st_crs(readLASheader(f)), error = function(e) st_crs(NA)))
  tem_f_ <- !vapply(crs_f_, is.na, logical(1))
  if (any(tem_f_) && (!all(tem_f_) || !all(vapply(crs_f_, function(c_) c_ == crs_f_[[1]], logical(1)))))
    stop("Area ", AREA, ": the LAS files do not have the same CRS:\n   ",
         paste(sprintf("%s -> %s", basename(las_file),
                       vapply(crs_f_, function(c_) if (is.na(c_)) "no CRS" else as.character(c_$input), "")),
               collapse = "\n   "),
         "\n   Reproject or fix the headers so that they all match.", call. = FALSE)
  rm(crs_f_, tem_f_)
}
# spatial index first: the sample below reads only the clip rectangle
if (CREATE_LAX) for (f_ in las_file) {                       # spatial index: reading the clip without scanning the whole file
  lax_ <- sub("\\.la[sz]$", ".lax", f_, ignore.case = TRUE)
  if (!file.exists(lax_)) tryCatch({
    cat("    Creating spatial index", basename(lax_), "(only once)...\n"); rlas::writelax(f_)
  }, error = function(e) cat("    [WARNING] could not create the .lax (continues without index):", conditionMessage(e), "\n"))
}
# ---- Points processed at once: from RAM_GB (POINTS_MAX = NULL) or POINTS_MAX as given ------------------
POINTS_MAX_CFG <- POINTS_MAX                                   # as set in STEP 0 (for the report)
if (is.null(POINTS_MAX)) {
  POINTS_MAX <- floor((RAM_GB - RAM_RESERVE_USED) * 1e9 / MEM_BYTES_PER_POINT)
  MEM_TXT <- sprintf("RAM %s GB - reserve %s GB%s -> up to ~%s M points at once (%s bytes per point)",
                     RAM_GB, format(round(RAM_RESERVE_USED, 2)), if (is.null(RAM_RESERVE_GB)) " (auto)" else "",
                     format(round(POINTS_MAX / 1e6)), MEM_BYTES_PER_POINT)
} else MEM_TXT <- if (is.finite(POINTS_MAX)) sprintf("POINTS_MAX set in STEP 0: up to ~%s M points at once",
                                                     format(round(POINTS_MAX / 1e6))) else "POINTS_MAX = Inf: no limit"
cat("    Memory .........:", MEM_TXT, "\n")
# ---- Points to read and decision: whole cloud/clip in one piece, blocks or thinning at reading --------------
# Clip: the points inside polygon + CLIP_BUFFER are counted in a systematic sample of the file (every n-th point
# inside the clip rectangle, ~2 million points read) and multiplied by n. An estimate from the header (density x
# area x 1.3) assumes a uniform density over the file rectangle and falls short where the flight lines overlap
# over the study area (one site: 59.5 million estimated, 107.2 million read); it is used only as a fallback.
# WHOLE CLOUD (clip = FALSE) above the memory limit: the footprint of the data (5 m cells with points in a
# systematic sample, + 10 m) becomes the area split into blocks, as a clip would be. The footprint holds the
# points of the file (only isolated points more than 10 m from any sampled cell can be left out).
# Each block of such a run reads its core + edge as a rectangle.
CLIP_FOOTPRINT <- FALSE
if (is.null(pol_rec) && BLOCKS_AUTO && !PROFILES_ONLY) tryCatch({
  crs_fp_ <- tryCatch(st_crs(readLASheader(las_file[1]))$wkt, error = function(e) NA_character_)
  if (is.na(crs_fp_) || !nzchar(crs_fp_)) crs_fp_ <- paste0("EPSG:", EPSG)
  if (!is.null(BLOCK)) {
    pol_rec <- vect(ext(BLOCK$e[1] - BLOCK_EDGE, BLOCK$e[2] + BLOCK_EDGE, BLOCK$e[3] - BLOCK_EDGE, BLOCK$e[4] + BLOCK_EDGE), crs = crs_fp_)
  } else if (is.finite(POINTS_MAX)) {
    n_fp_ <- sum(sapply(las_file, function(f) as.numeric(npoints(readLASheader(f)))))
    if (n_fp_ > POINTS_MAX) {
      cat("    Whole cloud above the memory limit: mapping the footprint of the data to split it into blocks...\n")
      op_ <- options(lidR.progress = FALSE)
      la_ <- readLAS(las_file, select = "xyz", filter = sprintf("-keep_every_nth %d", max(1L, as.integer(floor(n_fp_ / 2e6)))))
      options(op_)
      r5_ <- rast(xmin = floor(min(la_@data$X)) - 5, xmax = ceiling(max(la_@data$X)) + 5,
                  ymin = floor(min(la_@data$Y)) - 5, ymax = ceiling(max(la_@data$Y)) + 5, resolution = 5, crs = crs_fp_)
      r5_ <- rasterize(cbind(la_@data$X, la_@data$Y), r5_, values = 1)
      pol_rec <- terra::aggregate(buffer(as.polygons(r5_, dissolve = TRUE), 10), dissolve = TRUE)
      values(pol_rec) <- NULL
      suppressWarnings(rm(la_, r5_)); invisible(gc())
    }
  }
  if (!is.null(pol_rec)) {
    CLIP_FOOTPRINT <- TRUE
    er <- ext(pol_rec)
    filtro_las <- sprintf("-keep_xy %.3f %.3f %.3f %.3f", xmin(er), ymin(er), xmax(er), ymax(er))
    if (is.null(BLOCK)) cat(sprintf("    Footprint of the data: %.2f ha (whole cloud, clip = FALSE)\n", sum(expanse(pol_rec)) / 1e4))
  }
}, error = function(e) { cat("    [WARNING] footprint of the data failed (the cloud is read whole):", conditionMessage(e), "\n")
  pol_rec <<- NULL; CLIP_FOOTPRINT <<- FALSE })
CLIP_DESC <- if (CLIP_FOOTPRINT) "footprint of the data (whole cloud, clip = FALSE)" else
  if (!is.null(POLYGON_FILE)) sprintf("polygon %s + strip of %s m", basename(POLYGON_FILE), CLIP_BUFFER) else "none"
fracao_leitura <- 1; n_est_rec <- NA; n_est_fonte <- NA_character_; DECISAO_TXT <- NULL; DENS_R <- NULL
if (!PROFILES_ONLY && is.finite(POINTS_MAX)) tryCatch({
  hs_ <- lapply(las_file, readLASheader)
  n_t <- sum(sapply(hs_, function(h) as.numeric(npoints(h))))
  if (!is.null(pol_rec)) {
    t_am_ <- Sys.time()
    passo_ <- max(1L, as.integer(floor(n_t / 2e6)))
    n_est_rec <- tryCatch({
      la_ <- readLAS(las_file, select = "xyz", filter = paste(filtro_las, sprintf("-keep_every_nth %d", passo_)))
      if (is.empty(la_)) 0 else {
        r1_ <- rasterize(pol_rec, rast(ext(pol_rec), resolution = 1, crs = crs(pol_rec)))
        dentro_ <- !is.na(terra::extract(r1_, cbind(la_@data$X, la_@data$Y))[[1]])
        if (BLOCKS_AUTO && is.null(BLOCK) && sum(dentro_) * passo_ > POINTS_MAX)   # density map to split into blocks
          DENS_R <- tryCatch(rasterize(cbind(la_@data$X, la_@data$Y)[dentro_, , drop = FALSE],
                                       rast(ext(pol_rec), resolution = 5, crs = crs(pol_rec)), fun = "count") * passo_,
                             error = function(e) NULL)
        sum(dentro_) * passo_
      }
    }, error = function(e) { cat("    [WARNING] sample of the clip failed:", conditionMessage(e), "\n"); NA_real_ })
    if (is.finite(n_est_rec)) {
      n_est_fonte <- sprintf("sample of 1 in %s points of the rectangle read, %.0f s", format(passo_, big.mark = ","),
                             as.numeric(difftime(Sys.time(), t_am_, units = "secs")))
    } else {
      a_t <- sum(sapply(hs_, function(h) (h@PHB[["Max X"]] - h@PHB[["Min X"]]) * (h@PHB[["Max Y"]] - h@PHB[["Min Y"]])))
      n_est_rec <- 1.3 * n_t * sum(expanse(pol_rec)) / a_t
      n_est_fonte <- "header density x clip area x 1.3 (fallback; can fall short where flight lines overlap)"
    }
    suppressWarnings(rm(la_, r1_, dentro_)); invisible(gc())
  }
  n_ref_ <- if (!is.null(pol_rec)) n_est_rec else n_t
  vai_blocos <- BLOCKS_AUTO && is.null(BLOCK)
  if (!is.null(pol_rec) && n_ref_ > POINTS_MAX && !vai_blocos) {
    fracao_leitura <- round(POINTS_MAX / n_ref_, 3)
    filtro_las <- paste(filtro_las, sprintf("-keep_random_fraction %.3f", fracao_leitura))   # internal LASlib seed (fixed)
  }
  dec_ <- if (n_ref_ <= POINTS_MAX) "one piece" else if (is.null(pol_rec))
    "[WARNING] above the limit and BLOCKS_AUTO = FALSE (or the footprint failed): read whole; memory may run out"
  else if (vai_blocos) "blocks" else sprintf("reading randomly thinned to %.0f%% (%s)", 100 * fracao_leitura,
                                             if (!is.null(BLOCK)) "this block" else "BLOCKS_AUTO = FALSE")
  # one line for the log and the report: RAM informed, points, decision
  DECISAO_TXT <- sprintf("%s | %s | decision: %s", MEM_TXT,
                         if (!is.null(pol_rec)) sprintf("estimated points in the area read: %s (%s)", format(round(n_est_rec), big.mark = ","), n_est_fonte)
                         else sprintf("points in the file(s): %s", format(round(n_t), big.mark = ",")), dec_)
  cat("    Decision .......:", DECISAO_TXT, "\n")
  rm(hs_, n_ref_, dec_)
}, error = function(e) cat("    [WARNING] could not estimate the points to read:", conditionMessage(e), "\n"))
# ==============================================================================
# [1a] PROFILES ONLY: uses the existing products (DTM and CHM) and the original cloud; reprocesses nothing
# ==============================================================================
if (PROFILES_ONLY) {
  acha_prod <- function(nome) {
    f <- list.files(out_dir, pattern = sprintf("^%s_%s\\.tif$", nome, AREA), recursive = TRUE, full.names = TRUE)
    if (!length(f)) stop("PROFILES_ONLY: could not find ", nome, "_", AREA, ".tif in ", out_dir,
                         " (run the complete area first)", call. = FALSE)
    f[1]
  }
  mdt_p <- rast(acha_prod(sprintf("DTM_%sm", TAG))); chm_p <- rast(acha_prod(sprintf("CHM_%sm", TAG)))
  tem_cic_ <- !is.null(pol_cic)
  if (!tem_cic_) {
    pol_cic <- contorno_dados(mdt_p)
    cat("    No study-area polygon: only the vegetation cross-sections (scarp and edge profiles need a polygon)\n")
  }
  velhos <- list.files(out_dir, pattern = "^PROFILE", recursive = TRUE, full.names = TRUE)
  if (length(velhos)) { unlink(velhos, force = TRUE); cat(sprintf("    %d old profile files deleted\n", length(velhos))) }
  cat(if (tem_cic_) ">>> Straight profiles (Y and X across the scarp, vegetation, edges) from the existing products...\n" else
        ">>> Straight profiles (vegetation cross-sections) from the existing products...\n")
  # original cloud read only along each line; points above the top of the cleaned CHM are dropped (wire, pole)
  pf_las <- function(P) {
    Q <- reamostra(P, 2); out <- list(); mg <- PROFILES_WIDTH_M
    cortes <- unique(c(seq(1, nrow(Q), by = 20), nrow(Q)))
    for (j in seq_len(length(cortes) - 1)) {
      S_ <- Q[cortes[j]:cortes[j + 1], , drop = FALSE]
      l <- readLAS(las_file, select = "xyz", filter = sprintf("-keep_xy %.3f %.3f %.3f %.3f",
                                                              min(S_[, 1]) - mg, min(S_[, 2]) - mg,
                                                              max(S_[, 1]) + mg, max(S_[, 2]) + mg))
      if (is.empty(l)) next
      x <- l@data$X; y <- l@data$Y; z <- l@data$Z; rm(l)
      k <- attr(proj_linha(x, y, S_), "dist") <= mg / 2
      if (any(k)) out[[length(out) + 1]] <- data.frame(x = x[k], y = y[k], z = z[k])
    }
    if (!length(out)) return(NULL)
    d <- do.call(rbind, out); d <- d[!duplicated(d[, c("x", "y", "z")]), ]
    zm_ <- terra::extract(mdt_p, cbind(d$x, d$y), method = "bilinear")[[1]]
    zc_ <- zm_ + terra::extract(chm_p, cbind(d$x, d$y))[[1]]
    d <- d[is.na(zc_) | d$z <= zc_ + 0.5, ]
    d$solo <- abs(d$z - terra::extract(mdt_p, cbind(d$x, d$y), method = "bilinear")[[1]]) <= 0.15
    d$solo[is.na(d$solo)] <- FALSE
    d
  }
  lin <- linhas_fatias(mdt_p, chm_p, pol_cic, cicatriz = tem_cic_)
  n_ok <- if (is.null(lin)) 0L else desenhar_perfis(lin, mdt_p, chm_p, pol_cic, pf_las,
                                                    rot_solo = "ground (within 0.15 m of the DTM)", rot_veg = "vegetation",
                                                    cicatriz = tem_cic_)
  organizar_saida()
  cat(sprintf("\n>>> %d profiles redone in %s (figures/). Duration: %.1f min\n", n_ok, out_dir,
              as.numeric(difftime(Sys.time(), t_ini, units = "mins"))))
  if (interactive()) invokeRestart("abort") else quit(save = "no", status = 0)
}

# ==============================================================================
# [1b] LARGE CLOUD: splits into blocks, runs the pipeline on each one (full density) and builds the mosaic
# ==============================================================================
if (BLOCKS_AUTO && is.null(BLOCK) && !is.null(pol_rec) && is.finite(n_est_rec) && n_est_rec > POINTS_MAX) {
  cat(sprintf(">>> LARGE CLOUD: ~%s estimated points in the area read (> %s). Processing in BLOCKS at full density.\n",
              format(round(n_est_rec), big.mark = ","), format(POINTS_MAX, big.mark = ",", scientific = FALSE)))
  gdal_b <- c("COMPRESS=DEFLATE", "TILED=YES")
  BL <- dividir_blocos(pol_rec, n_est_rec / sum(expanse(pol_rec)), BLOCK_TARGET * POINTS_MAX, BLOCK_EDGE, DENS_R)
  BL$bloco <- seq_len(nrow(BL)); BL$status <- NA_character_; BL$minutos <- NA_real_
  cat(sprintf("    %d blocks (core + %s m edge; up to ~%s estimated points each):\n", nrow(BL), BLOCK_EDGE,
              format(round(BLOCK_TARGET * POINTS_MAX), big.mark = ",")))
  print(transform(BL[, c("bloco", "xmin", "xmax", "ymin", "ymax")], pontos_est = format(round(BL$pontos_est), big.mark = ",")), row.names = FALSE)
  dir_bl <- file.path(out_dir, "blocks"); dir.create(dir_bl, recursive = TRUE, showWarnings = FALSE)
  esse <- este_script()
  rs <- rscript_bin()
  env0 <- Sys.getenv(c("LIDAR_ROW", "LIDAR_BLOCK", "LIDAR_OUTPUT"), unset = NA)
  for (i in seq_len(nrow(BL))) {
    Sys.setenv(LIDAR_ROW = as.character(ROW), LIDAR_OUTPUT = dir_bl,
               LIDAR_BLOCK = paste(c(i, BL$xmin[i], BL$xmax[i], BL$ymin[i], BL$ymax[i]), collapse = ";"))
    t0 <- Sys.time(); cat(sprintf("    [%s] block %d of %d ...\n", format(t0, "%d/%m %H:%M"), i, nrow(BL)))
    lg <- file.path(dir_bl, sprintf("LOG_block_%02d.txt", i))
    st <- tryCatch(system2(rs, shQuote(esse), stdout = lg, stderr = lg), error = function(e) -1)
    BL$status[i]  <- if (identical(as.integer(st), 0L)) "ok" else paste("FAILED", st)
    BL$minutos[i] <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
    cat(sprintf("        %s in %.0f min%s\n", BL$status[i], BL$minutos[i], if (BL$status[i] == "ok") "" else
      paste0(" | last lines of the log:\n          ", paste(tail(readLines(lg, warn = FALSE), 6), collapse = "\n          "))))
  }
  for (k in names(env0)) if (is.na(env0[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, setNames(list(env0[[k]]), k))
  ok_b <- which(BL$status == "ok")
  if (!length(ok_b)) stop("No block finished: see the LOG_block_*.txt files in ", dir_bl, call. = FALSE)
  dir_b <- function(i) file.path(dir_bl, sprintf("Models_%s_b%02d", AREA, i))
  arq_b <- function(i, sub, nome, ext = ".tif") file.path(dir_b(i), sub, sprintf("%s_%s_b%02d%s", nome, AREA, i, ext))
  
  cat(">>> Mosaic of the blocks (cores, without the edges)...\n")
  mosaico <- function(sub, nome) {
    fs <- vapply(ok_b, function(i) arq_b(i, sub, nome), ""); tem <- file.exists(fs)
    if (!any(tem)) return(invisible(NULL))
    partes <- lapply(which(tem), function(j) { i <- ok_b[j]
    tryCatch(crop(rast(fs[j]), ext(BL$xmin[i], BL$xmax[i], BL$ymin[i], BL$ymax[i]), snap = "near"), error = function(e) NULL) })
    partes <- Filter(Negate(is.null), partes)
    m <- if (length(partes) == 1) partes[[1]] else merge(sprc(partes))
    writeRaster(m, saida(paste0(nome, ".tif")), overwrite = TRUE, gdal = gdal_b)
    invisible(m)
  }
  for (nm in c(sprintf("DTM_%sm", TAG), sprintf("DSM_%sm", TAG), sprintf("CHM_%sm", tag_r(RES_LIST)),
               sprintf("mask_removed_%sm", TAG), sprintf("mask_sparse_ground_%sm", TAG), if (DTM_005) "DTM_0_05m"))
    tryCatch(mosaico("products", nm), error = function(e) cat("    [WARNING] mosaic of", nm, "failed:", conditionMessage(e), "\n"))
  for (nm in c(sprintf("UNCERTAINTY_DTM_%sm", TAG), sprintf("DIFF_GROUND_LAS_minus_PIPELINE_%sm", TAG)))
    tryCatch(mosaico("quality", nm), error = function(e) cat("    [WARNING] mosaic of", nm, "failed:", conditionMessage(e), "\n"))
  # PRODUCTS: a product not requested has no mosaic (NULL)
  mdt_m <- tryCatch(rast(saida(sprintf("DTM_%sm.tif", TAG))), error = function(e) NULL)
  chm_m <- tryCatch(rast(saida(sprintf("CHM_%sm.tif", TAG))), error = function(e) NULL)
  mdt_extra_ok <- character()
  for (r_ in if (!is.null(mdt_m)) DTM_RES_EXTRA[DTM_RES_EXTRA > RES] else numeric(0)) tryCatch({   # PRODUCTS
    writeRaster(aggregate(mdt_m, fact = round(r_ / RES), fun = "mean", na.rm = TRUE), saida(sprintf("DTM_%sm.tif", tag_r(r_))),
                overwrite = TRUE, gdal = gdal_b)
    mdt_extra_ok <- c(mdt_extra_ok, sprintf("%.2f", r_))
  }, error = function(e) cat("    [WARNING] DTM at", r_, "m failed:", conditionMessage(e), "\n"))

  # automatic check of the mosaic: a block that lost the ground of an area gives a DTM far below its
  # surroundings and a false tall CHM (one development site, 4 blocks: plateau at the data edge 30-45 m too low).
  # Lists the suspect areas (patches of cells) with their coordinates; nothing is changed in the products.
  SUSP <- NULL
  tryCatch({
    lista_susp <- function(rb, rotulo, valor) {
      if (is.null(rb) || n_cel(rb) == 0) return(NULL)
      pa_ <- patches(rb, directions = 8)
      pv_ <- values(pa_, mat = FALSE); cc_ <- which(!is.na(pv_))
      xy_ <- xyFromCell(pa_, cc_)
      data.table(pid = pv_[cc_], x = xy_[, 1], y = xy_[, 2], v = values(valor, mat = FALSE)[cc_])[
        , .(test = rotulo, area_m2 = round(.N * prod(res(rb)), 1), x = round(mean(x), 1), y = round(mean(y), 1),
            xmin = round(min(x), 1), xmax = round(max(x), 1), ymin = round(min(y), 1), ymax = round(max(y), 1),
            max_value_m = round(max(v, na.rm = TRUE), 2)), by = pid][order(-area_m2)]
    }
    s_chm <- if (!is.null(chm_m))
      lista_susp(ifel(chm_m > BLOCK_CHECK_CHM_MAX, 1, NA), sprintf("CHM > %s m", BLOCK_CHECK_CHM_MAX), chm_m) else NULL
    s_dtm <- NULL
    if (!is.null(mdt_m)) {                                    # 2 m DTM; median in a window of BLOCK_CHECK_WIN_M m
      f2_ <- max(1, round(2 / res(mdt_m)[1]))
      m2_ <- if (f2_ > 1) aggregate(mdt_m, fact = f2_, fun = "mean", na.rm = TRUE) else mdt_m
      w2_ <- max(3, 2 * floor(BLOCK_CHECK_WIN_M / res(m2_)[1] / 2) + 1)
      queda_ <- focal(m2_, w = w2_, fun = "median", na.rm = TRUE) - m2_
      s_dtm <- lista_susp(ifel(queda_ > BLOCK_CHECK_DTM_DROP, 1, NA),
                          sprintf("DTM > %s m below the median of %s m around (2 m DTM)", BLOCK_CHECK_DTM_DROP, BLOCK_CHECK_WIN_M), queda_)
      rm(m2_, queda_)
    }
    SUSP <- rbindlist(list(s_chm, s_dtm))                    # NULL entries are skipped
    if (nrow(SUSP) > 0) {
      SUSP[, pid := NULL]
      write_csv_en(SUSP, saida("BLOCKS_suspect_cells.csv"), row.names = FALSE)
      cat(sprintf("    [WARNING] mosaic check: %d suspect area(s) (CHM > %s m or DTM > %s m below its surroundings): see BLOCKS_suspect_cells.csv\n",
                  nrow(SUSP), BLOCK_CHECK_CHM_MAX, BLOCK_CHECK_DTM_DROP))
      print(head(as.data.frame(SUSP), 10), row.names = FALSE)
    } else cat("    Mosaic check: no cell with CHM >", BLOCK_CHECK_CHM_MAX, "m or DTM >", BLOCK_CHECK_DTM_DROP, "m below its surroundings\n")
    rm(s_chm, s_dtm)
  }, error = function(e) cat("    [WARNING] mosaic check failed:", conditionMessage(e), "\n"))

  # Quality: table of each block + summary (median and range across blocks; status = that of the median block)
  le_csv <- function(i, nome) { f <- arq_b(i, "quality", nome, ".csv")
  if (!file.exists(f)) return(NULL)
  x <- read.csv(f, check.names = FALSE, encoding = "UTF-8", stringsAsFactors = FALSE)
  pt_ <- c(group = "grupo", indicator = "indicador", value = "valor", unit = "unidade", criterion = "criterio", reference = "referencia")
  names(x) <- ifelse(names(x) %in% names(pt_), pt_[names(x)], names(x))   # back to the internal names
  cbind(bloco = i, x) }
  Qb <- do.call(rbind, lapply(ok_b, le_csv, nome = "QUALITY"))
  Tb <- do.call(rbind, lapply(ok_b, le_csv, nome = "TESTS"))
  QA_RES <- NULL
  if (!is.null(Qb)) {
    Qb$ind <- gsub("\\s*\\([^()]*(n = |P05|r = |median of |NMAD )[^()]*\\)", "", Qb$indicador, perl = TRUE)
    # numbers in the name vary between blocks (e.g. "cells of 0.08 m (2 x ANPS)", "pipeline 1.42% x"): key without them
    Qb$chave <- gsub("(?<![<>=0-9.,])(?<![<>=] )[0-9]+([.,][0-9]+)?", "#", Qb$ind, perl = TRUE)   # thresholds (> 0.30 m) are kept
    num_ <- function(v) suppressWarnings(as.numeric(gsub(",", "", v)))
    f4 <- function(x) format(signif(x, 4), decimal.mark = ".", big.mark = ",", scientific = FALSE, trim = TRUE)
    ordem <- c("FAIL", "WARNING", "OK", "INFO", "NOT ASSESSED")
    QA_RES <- do.call(rbind, lapply(unique(Qb$chave), function(ch) {
      d <- Qb[Qb$chave == ch, ]; v <- num_(d$valor)
      nm <- if (length(unique(d$ind)) == 1) d$ind[1] else paste0(d$ind[1], " [numbers in the name vary by block]")
      val <- if (any(is.finite(v))) sprintf("%s [%s to %s]", f4(median(v, na.rm = TRUE)), f4(min(v, na.rm = TRUE)), f4(max(v, na.rm = TRUE)))
      else paste(unique(d$valor), collapse = " | ")
      # status = that of the block with the median value (the worst block alone gave FAIL in small blocks); counts the others
      im <- if (any(is.finite(v))) which.min(abs(v - median(v, na.rm = TRUE))) else 1
      st <- d$status[im]
      ruins <- sum(d$status %in% c("FAIL", "WARNING") & d$status != st)
      nota <- if (ruins > 0) sprintf("; %s in %d block(s)", paste(unique(d$status[d$status %in% c("FAIL", "WARNING") & d$status != st]),
                                                                  collapse = "/"), ruins) else ""
      data.frame(grupo = d$grupo[1], indicador = paste0(nm, " (median [min. to max.] in ", nrow(d), " blocks", nota, ")"),
                 valor = val, unidade = d$unidade[1], criterio = d$criterio[1], status = st, referencia = d$referencia[1])
    }))
    write_csv_en(QA_RES, saida("QUALITY.csv"), row.names = FALSE)
    w_ <- reshape(Qb[, c("bloco", "chave", "valor")], idvar = "chave", timevar = "bloco", direction = "wide")
    names(w_) <- sub("^valor\\.", "bloco_", names(w_)); write_csv_en(w_, saida("BLOCKS_quality.csv"), row.names = FALSE)
  }
  if (!is.null(Tb)) write_csv_en(Tb, saida("TESTS.csv"), row.names = FALSE)
  write_csv_en(BL, saida("BLOCKS_division.csv"), row.names = FALSE)
  
  # CHM of the whole area (mosaic; without the removed areas)
  qb <- c(-Inf, 0.2, 0.5, 2, 5, 10, 15, Inf); rot_e <- c("<0.2 m", "0.2-0.5 m", "0.5-2 m", "2-5 m", "5-10 m", "10-15 m", ">15 m")
  rem_m <- tryCatch(rast(saida(sprintf("mask_removed_%sm.tif", TAG))), error = function(e) NULL)
  tab_res <- NULL; tab_est <- NULL
  for (r_ in if (WANT_CHM) RES_LIST else numeric(0)) tryCatch({   # PRODUCTS
    ch <- rast(saida(sprintf("CHM_%sm.tif", tag_r(r_))))
    if (!is.null(rem_m)) ch <- mask(ch, resample(rem_m, ch, method = "near"), inverse = TRUE)
    v <- values(ch, mat = FALSE); v <- v[is.finite(v)]
    tab_res <- rbind(tab_res, data.frame(res_m = r_, celulas = length(v), media = mean(v), dp = sd(v),
                                         p10 = quantile(v, .1), p50 = quantile(v, .5), p90 = quantile(v, .9), p95 = quantile(v, .95),
                                         p99 = quantile(v, .99), hmax = max(v), row.names = tag_r(r_)))
    e_ <- 100 * prop.table(table(cut(v, qb, labels = rot_e, right = FALSE)))
    e_ <- setNames(data.frame(as.numeric(e_)), tag_r(r_))   # cbind(NULL, data.frame) fails in R: first column alone
    tab_est <- if (is.null(tab_est)) e_ else cbind(tab_est, e_)
  }, error = function(e) cat("    [WARNING] CHM metrics at", r_, "m:", conditionMessage(e), "\n"))
  if (!is.null(tab_est)) rownames(tab_est) <- rot_e
  if (!is.null(tab_res)) write_csv_en(tab_res, saida("CHM_metrics_by_resolution.csv"))
  if (!is.null(tab_est)) write_csv_en(tab_est, saida("CHM_strata_by_resolution.csv"))
  
  # Profiles: ORIGINAL cloud in a strip of PROFILES_WIDTH_M m; "ground" = within 0.15 m of the mosaic DTM
  n_perfis_ok <- 0L
  # the profiles of the mosaic need the DTM and CHM mosaics: with CHM only (or DTM only) they are skipped, with a note
  perfis_nota_ <- if (PROFILES_FIG && (is.null(mdt_m) || is.null(chm_m)))
    sprintf("profiles skipped: the mosaic has no %s (PRODUCTS = %s; in blocks the profiles need both DTM and CHM)",
            paste(c(if (is.null(mdt_m)) sprintf("DTM_%sm", TAG), if (is.null(chm_m)) sprintf("CHM_%sm", TAG)), collapse = " and "),
            paste(PRODUCTS, collapse = ", ")) else NULL
  if (!is.null(perfis_nota_)) cat("    [WARNING]", perfis_nota_, "\n")
  if (PROFILES_FIG && !is.null(mdt_m) && !is.null(chm_m)) tryCatch({   # PRODUCTS (profiles need the DTM and the CHM mosaics)
    cat(">>> Profiles (line of steepest descent + cross-sections)...\n")
    tem_cic_ <- !is.null(pol_cic)
    pol_pf_ <- if (tem_cic_) pol_cic else contorno_dados(mdt_m)     # no polygon: footprint of the data
    if (!tem_cic_) cat("    No study-area polygon: only the vegetation cross-sections (scarp and edge profiles need a polygon)\n")
    lin <- linhas_fatias(mdt_m, chm_m, pol_pf_, cicatriz = tem_cic_)
    pf_bloco <- function(P) {
      # reads the cloud in pieces of the polyline ITSELF (box of each ~40 m stretch): the chord of a curved
      # stretch lay far from the line and left holes in the profile
      Q <- reamostra(P, 2); out <- list(); mg <- PROFILES_WIDTH_M
      cortes <- unique(c(seq(1, nrow(Q), by = 20), nrow(Q)))
      for (j in seq_len(length(cortes) - 1)) {
        S_ <- Q[cortes[j]:cortes[j + 1], , drop = FALSE]
        l <- readLAS(las_file, select = "xyz", filter = sprintf("-keep_xy %.3f %.3f %.3f %.3f",
                                                                min(S_[, 1]) - mg, min(S_[, 2]) - mg,
                                                                max(S_[, 1]) + mg, max(S_[, 2]) + mg))
        if (is.empty(l)) next
        x <- l@data$X; y <- l@data$Y; z <- l@data$Z; rm(l)
        k <- attr(proj_linha(x, y, S_), "dist") <= mg / 2
        if (any(k)) out[[length(out) + 1]] <- data.frame(x = x[k], y = y[k], z = z[k])
      }
      if (!length(out)) return(NULL)
      d <- do.call(rbind, out); d <- d[!duplicated(d[, c("x", "y", "z")]), ]
      # ORIGINAL cloud: drops what lies above the top of the cleaned CHM (wires, poles, roofs, high noise)
      zc_ <- terra::extract(mdt_m, cbind(d$x, d$y), method = "bilinear")[[1]] + terra::extract(chm_m, cbind(d$x, d$y))[[1]]
      d <- d[is.na(zc_) | d$z <= zc_ + 0.5, ]
      d$solo <- abs(d$z - terra::extract(mdt_m, cbind(d$x, d$y), method = "bilinear")[[1]]) <= 0.15
      d$solo[is.na(d$solo)] <- FALSE
      d
    }
    if (!is.null(lin)) n_perfis_ok <- desenhar_perfis(lin, mdt_m, chm_m, pol_pf_, pf_bloco,
                                                      rot_solo = "ground (within 0.15 m of the DTM)", rot_veg = "vegetation",
                                                      cicatriz = tem_cic_)
    cat(sprintf("    %d profiles written\n", n_perfis_ok))
  }, error = function(e) { try(dev.off(), silent = TRUE); cat("    [WARNING] profiles failed:", conditionMessage(e), "\n") })
  
  # Report of the whole area (the complete reports of each block are in blocks/)
  sec(sprintf("DATA AND PROCESSING REPORT — pipeline %s | area: %s (PROCESSED IN %d BLOCKS)", VERSION, AREA_NAME, nrow(BL)))
  rlf("Generated on ........... : %s", format(Sys.time(), "%d/%m/%Y %H:%M:%S"))
  sec("1. SURVEY (provided by the user)")
  for (k in names(SURVEY_INFO)) rlf("%-38s: %s", k, SURVEY_INFO[[k]])
  sec("2. INPUT AND DIVISION INTO BLOCKS")
  rlf("LAS file ............... : %s (%s MB)", paste(las_file, collapse = " + "), fmt_n(sum(file.info(las_file)$size) / 1024^2, 1))
  rlf("Clip ................... : %s (%s ha)", CLIP_DESC, fmt_n(sum(expanse(pol_rec)) / 1e4, 2))
  rlf("Memory and decision .... : %s", if (!is.null(DECISAO_TXT)) DECISAO_TXT else MEM_TXT)
  rlf("Estimated points ....... : %s in the area read (%s) > limit %s -> %d blocks at FULL DENSITY (no thinning)",
      fmt_n(round(n_est_rec)), n_est_fonte, fmt_n(POINTS_MAX), nrow(BL))
  rl("Blocks are EXPERIMENTAL: inside a block the CSF can fail near the edge of the data; see the mosaic check (section 3).")
  rlf("Edge of each block ..... : %s m (classification with context on both sides; cut off in the mosaic). Each block reads the same area as the whole run (%s), limited to its core + edge", BLOCK_EDGE, CLIP_DESC)
  rl_tab(BL)
  rlf("Complete report of each block: blocks/Models_%s_b<n>/quality/REPORT_%s_b<n>.txt", AREA, AREA)
  if (length(ok_b) < nrow(BL)) rlf("[WARNING] %d block(s) failed: they remain as holes in the mosaic (see blocks/LOG_block_*.txt)", nrow(BL) - length(ok_b))
  sec("3. PRODUCTS (mosaic)")
  rlf("products/: %s, masks (_%s.tif)", paste(c(if (WANT_DTM) sprintf("DTM_%sm", TAG),   # PRODUCTS
                                                 if (length(mdt_extra_ok)) sprintf("DTM_%sm", tag_r(as.numeric(mdt_extra_ok))),
                                                 if (WANT_DSM) sprintf("DSM_%sm", TAG),
                                                 if (WANT_CHM) sprintf("CHM_%sm", tag_r(RES_LIST))), collapse = ", "), AREA)
  rlf("Products: %s", PROD_TXT)
  rlf("figures/ : %d straight profiles (PROFILE_<n>_<type>), PROFILES_map, PROFILES_table and PROFILES_lines; in the profiles, 'ground' = point of the original cloud within 0.15 m of the DTM", n_perfis_ok)
  if (!is.null(perfis_nota_)) rlf("[WARNING] %s", perfis_nota_)
  # mosaic check (suspect areas: ground lost in a block)
  rl("")
  if (!is.null(SUSP) && nrow(SUSP) > 0) {
    rlf("[WARNING] Mosaic check: %d suspect area(s) with CHM > %s m or DTM > %s m below the median of %s m around (2 m DTM).",
        nrow(SUSP), BLOCK_CHECK_CHM_MAX, BLOCK_CHECK_DTM_DROP, BLOCK_CHECK_WIN_M)
    rl("  Possible ground lost in a block (or a real deep gully / very tall tree): compare with the block reports. Largest areas:")
    s10_ <- head(as.data.frame(SUSP), 10)
    for (j in seq_len(nrow(s10_)))
      rlf("    %s | %s m² | centre x %s y %s | box x %s-%s, y %s-%s | max %s m", s10_$test[j], fmt_n(s10_$area_m2[j], 1),
          fmt_n(s10_$x[j], 1), fmt_n(s10_$y[j], 1), fmt_n(s10_$xmin[j], 1), fmt_n(s10_$xmax[j], 1),
          fmt_n(s10_$ymin[j], 1), fmt_n(s10_$ymax[j], 1), fmt_n(s10_$max_value_m[j], 1))
    rl("  Full list: quality/BLOCKS_suspect_cells.csv")
  } else if (!is.null(SUSP)) {
    rlf("Mosaic check: no cell with CHM > %s m or DTM > %s m below the median of %s m around.", BLOCK_CHECK_CHM_MAX,
        BLOCK_CHECK_DTM_DROP, BLOCK_CHECK_WIN_M)
  } else rl("Mosaic check: not run (see the log).")
  if (!is.null(tab_res)) { rl(""); rl("CHM by resolution (m), whole area, without removed areas:"); rl_tab(round(tab_res, 3)) }
  if (!is.null(tab_est)) { rl(""); rl("Area per physiognomic stratum (%):"); rl_tab(round(tab_est, 2)) }
  sec("4. QUALITY CONTROL (median [min. to max.] across blocks; status = that of the median block)")
  if (!is.null(QA_RES)) for (j in seq_len(nrow(QA_RES)))
    rlf("  [%-12s] %s = %s %s | criterion: %s", QA_RES$status[j], QA_RES$indicador[j], QA_RES$valor[j], QA_RES$unidade[j], QA_RES$criterio[j])
  if (!is.null(Tb)) { rl(""); rl("Automatic tests (all blocks):"); rl_tab(table(Tb$teste, Tb$resultado)) }
  sec("5. PROCESSING TIME")
  rlf("Total duration: %s min (blocks: %s)", fmt_n(as.numeric(difftime(Sys.time(), t_ini, units = "mins")), 1),
      paste(sprintf("%d = %s min", BL$bloco, fmt_n(BL$minutos, 0)), collapse = "; "))
  
  # SAVE_LAZ: the classified cloud of each block (core only) goes to products/ before the block rasters are deleted
  # (not merged into one file: the whole cloud did not fit in memory)
  for (i in ok_b) { f_ <- arq_b(i, "products", "CLOUD_classified", ".laz")
    if (file.exists(f_)) file.rename(f_, saida(sprintf("CLOUD_classified_b%02d.laz", i))) }
  if (!BLOCKS_KEEP) for (i in ok_b) unlink(file.path(dir_b(i), "products"), recursive = TRUE, force = TRUE)
  grava_sessao()                                               # session of the mosaic process
  organizar_saida()
  cat(sprintf("\n>>> End (%d blocks). Outputs in: %s\n", nrow(BL), out_dir))
  # exit code 1 when a block failed (its core is a hole in the mosaic), as in the run with several areas
  if (interactive()) invokeRestart("abort") else quit(save = "no", status = if (length(ok_b) < nrow(BL)) 1 else 0)
}
las <- readLAS(las_file, select = if (is.null(DENSITY_TARGET)) "xyzcnriRGBp" else "xyzcnriRGBpt", filter = filtro_las)
if (is.empty(las)) stop("Area ", AREA, ": no points read inside the polygon/clip. Check that the polygon overlaps the cloud and that both have the right CRS.", call. = FALSE)
# lidR guesses the sensor from the cloud; a steep, dense UAV cloud (relief/width > 0.1 and > 100 pts/m²,
# or > 1000 pts/m²) is taken as terrestrial (TLS) and the neighbour searches (SOR, point_metrics) use a 3D index.
# The TLS index can return inexact neighbour distances for isolated points (seen in one test site); the ALS
# index is exact and faster.
SENSOR_GUESS <- c("unknown", "ALS", "TLS", "UAV", "DAP", "MLS")[sensor(las) + 1]
if (sensor(las) != 1L) cat(sprintf("    Sensor guessed by lidR: %s -> set to ALS (airborne spatial index)\n", SENSOR_GUESS))
sensor(las) <- "als"
# LAS without CRS -> EPSG of STEP 0 with a [WARNING] (log and report); geographic CRS or horizontal
# units other than metres -> stop (all distances, cells and thresholds of the pipeline are in metres).
# Done right after reading, before the clip by polygon.
AVISO_CRS <- NULL
if (is.na(st_crs(las))) {
  AVISO_CRS <- sprintf("[WARNING] the LAS header has no CRS: EPSG:%s (EPSG in STEP 0) was assigned; check that it is the CRS of the survey.", EPSG)
  cat("   ", AVISO_CRS, "\n")
  st_crs(las) <- EPSG
}
if (isTRUE(st_is_longlat(st_crs(las))))
  stop("Area ", AREA, ": the CRS of the LAS is geographic (degrees): ", st_crs(las)$input,
       "\n   The pipeline works in metres: use a projected CRS (e.g. UTM).", call. = FALSE)
un_crs_ <- tryCatch(st_crs(las)$units_gdal, error = function(e) NULL)
if (length(un_crs_) == 1 && !is.na(un_crs_) && !tolower(un_crs_) %in% c("metre", "meter", "metres", "meters", "m"))
  stop("Area ", AREA, ": the horizontal unit of the CRS of the LAS is '", un_crs_, "', not metre: ", st_crs(las)$input,
       "\n   The pipeline works in metres: reproject the cloud.", call. = FALSE)
if (!is.null(pol_rec)) {                                      # from the rectangle to the polygon with the strip
  roi_ <- st_as_sf(pol_rec)                                   # clip_roi always receives ONE geometry
  if (nrow(roi_) > 1) roi_ <- st_as_sf(st_union(roi_))
  las <- clip_roi(las, roi_); rm(roi_)
  if (is.empty(las)) stop("Area ", AREA, ": no points read inside the polygon/clip. Check that the polygon overlaps the cloud and that both have the right CRS.", call. = FALSE)
  invisible(gc())
}
n_antes_dens <- npoints(las)
if (!is.null(DENSITY_TARGET)) {                               # equal density across areas (per pulse)
  las <- retrieve_pulses(las)
  las <- decimate_points(las, homogenize(DENSITY_TARGET, res = 5, use_pulse = TRUE))
  cat(sprintf("    Homogenized density: %s pulses/m² (5 m cells) | %s -> %s points\n", DENSITY_TARGET,
              format(n_antes_dens, big.mark = ","), format(npoints(las), big.mark = ",")))
  invisible(gc())
}
# ground already classified in the file (e.g. DJI Terra): kept only for comparison; the pipeline redoes the classification
solo_arq <- if (COMPARE_GROUND_LAS && any(las@data$Classification == 2L)) las@data[Classification == 2L, .(X, Y, Z)] else NULL
if (!is.null(solo_arq)) cat(sprintf("    Ground already classified in the LAS: %s points (for comparison only; not used)\n",
                                    format(nrow(solo_arq), big.mark = ",")))
crs_las  <- st_crs(las)$wkt
n0       <- npoints(las)
bb       <- st_bbox(las)
amostra  <- sample.int(n0, min(n0, 1e6))
# [[ ]] instead of $ (with $, a LAS without colour returned ReturnNumber through partial matching)
tem_rgb  <- all(c("R", "G", "B") %in% names(las@data)) && any(las@data[["R"]][amostra] > 0)
ESC_COLOR  <- if (tem_rgb && max(las@data[["R"]][amostra]) > 255) 65535 else 255
COLOR_SOURCE <- if (tem_rgb) "RGB of the LAS itself" else "none"
if (!tem_rgb && !(COLOR_FROM_ORTHO_IF_MISSING && !is.null(ort))) USE_COLOR <- FALSE
tab_ret  <- table(las$NumberOfReturns)
tab_cls  <- table(las$Classification)
# the classification in the file (DJI Terra ground, noise etc.) is reset: the pipeline classifies everything
# from scratch, exactly as for an unclassified cloud (the original ground only enters the comparison [8a])
las@data$Classification <- 0L
n_first  <- sum(las$ReturnNumber == 1L)
int_q    <- quantile(las$Intensity[amostra], c(.01, .10, .50, .90, .99))
z_stats  <- c(min = min(las$Z), max = max(las$Z), mean = mean(las$Z), sd = sd(las$Z))
dens_lidr <- lidR::density(las)
cat(sprintf("    Points: %s | Density (lidR): %.1f pts/m² | RGB in the LAS: %s\n",
            format(n0, big.mark = ","), dens_lidr, tem_rgb))
cat("    Returns per pulse:\n"); print(tab_ret)

hd  <- tryCatch(readLASheader(las_file[1]), error = function(e) NULL)
phb <- function(nm) {
  v <- tryCatch(hd@PHB[[nm]], error = function(e) NULL)
  if (is.null(v) || length(v) == 0) NA else v
}
md5 <- if (sum(file.info(las_file)$size) / 1024^3 <= MD5_MAX_GB)
  tryCatch(paste(unname(tools::md5sum(las_file)), collapse = " | "), error = function(e) NA) else
    sprintf("not computed (> %s GB); modified on %s", MD5_MAX_GB, paste(format(file.info(las_file)$mtime, "%d/%m/%Y %H:%M"), collapse = " | "))

mesmo_crs <- NA; cob_orto <- NA
if (!is.null(ort)) {
  mesmo_crs <- same.crs(crs(ort), crs_las)
  cob_orto <- tryCatch({
    pl <- as.polygons(ext(bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]]), crs = crs_las)
    if (!mesmo_crs) pl <- project(pl, crs(ort))
    e1 <- ext(pl); e2 <- ext(ort)
    ei <- intersect(e1, e2)
    if (is.null(ei)) 0 else 100 * ((ei$xmax - ei$xmin) * (ei$ymax - ei$ymin)) /
      ((e1$xmax - e1$xmin) * (e1$ymax - e1$ymin))
  }, error = function(e) NA)
  cat(sprintf("    Orthophoto: %d bands | resolution %.3f m | covers %.0f%% of the LAS area | same CRS: %s\n",
              nlyr(ort), res(ort)[1], cob_orto, mesmo_crs))
  if (!is.na(cob_orto) && cob_orto < 50)
    cat("    [WARNING] the orthophoto covers less than 50% of the cloud: check that it is the same area/CRS.\n")
}

sec(sprintf("DATA AND PROCESSING REPORT — pipeline %s | area: %s", VERSION, AREA_NAME))
rlf("Generated on ........... : %s", format(Sys.time(), "%d/%m/%Y %H:%M:%S"))
rlf("Software ............... : %s | lidR %s | terra %s | sf %s | RCSF %s", R.version.string,
    as.character(packageVersion("lidR")), as.character(packageVersion("terra")),
    as.character(packageVersion("sf")), as.character(packageVersion("RCSF")))
grava_sessao()
rlf("Full session ........... : quality/SESSION_INFO_%s.txt (sessionInfo, GDAL/GEOS/PROJ)", AREA)
rlf("Random seed ............ : %s (voxel thinning is reproducible)", SEED)
rlf("Audit mode ............. : %s", MODE_AUDIT)
rlf("Products ............... : %s", PROD_TXT)                  # PRODUCTS

sec("1. SURVEY (provided by the user)")
for (k in names(SURVEY_INFO)) rlf("%-38s: %s", k, SURVEY_INFO[[k]])

sec("2. INPUT FILES")
rlf("LAS file ............... : %s", paste(basename(las_file), collapse = " + "))
if (!is.null(pol_rec)) rlf("Clip ................... : %s (%s ha processed)", CLIP_DESC, fmt_n(sum(expanse(pol_rec)) / 1e4, 2))
rlf("Size ................... : %s MB", fmt_n(sum(file.info(las_file)$size) / 1024^2, 1))
# memory: RAM informed, points at once, estimate and decision (RAM_GB)
rlf("Memory and decision .... : %s", if (!is.null(DECISAO_TXT)) DECISAO_TXT else MEM_TXT)
if (!is.null(pol_rec) && is.finite(n_est_rec))
  rlf("Points read ............ : %s (estimated %s in the area read)", fmt_n(n0), fmt_n(round(n_est_rec)))
if (fracao_leitura < 1)
  rlf("Thinning at reading .... : %s%% of the points, at random (estimated %s in the area read > POINTS_MAX = %s; memory)",
      fmt_n(100 * fracao_leitura, 1), fmt_n(round(n_est_rec)), fmt_n(POINTS_MAX))
if (!is.null(DENSITY_TARGET))
  rlf("Homogenized density .... : %s pulses/m² per 5 m cell (thinning by pulse, lidR::homogenize) | %s -> %s points",
      DENSITY_TARGET, fmt_n(n_antes_dens), fmt_n(npoints(las)))
rlf("MD5 .................... : %s", md5)
rlf("LAS version ............ : %s.%s | point format %s", phb("Version Major"),
    phb("Version Minor"), phb("Point Data Format ID"))
rlf("Generating software .... : %s", phb("Generating Software"))
rlf("Scale X/Y/Z ............ : %s / %s / %s", phb("X scale factor"), phb("Y scale factor"), phb("Z scale factor"))
rlf("Offset X/Y/Z ........... : %s / %s / %s", phb("X offset"), phb("Y offset"), phb("Z offset"))
rlf("Coordinate system ...... : %s", st_crs(las)$input)
if (!is.null(AVISO_CRS)) rlf("                           %s", AVISO_CRS)
rlf("RGB colour in the LAS ... : %s (values 0-%s)", ifelse(tem_rgb, "yes", "no"), ESC_COLOR)
rlf("Intensity (quantiles 1/10/50/90/99%%) : %s", paste(round(int_q), collapse = " / "))
if (!is.null(ort)) {
  rlf("Orthophoto ............. : %s | %d bands | resolution %s cm | covers %s%% of the cloud | same CRS as the LAS: %s",
      basename(orthophoto), nlyr(ort), fmt_n(100 * res(ort)[1], 1), fmt_n(cob_orto, 0), mesmo_crs)
} else rl("Orthophoto ............. : not used")
rlf("External DTM ........... : %s", if (is.null(DTM_EXTERNAL)) "no (DTM computed in this script)" else DTM_EXTERNAL)
tick("reading")

# ==============================================================================
# [2] NOISE AND TEMPLATE GRIDS
# ==============================================================================
# SOR (k = 15, m = 4) computed here instead of classify_noise(sor()), so that gross outliers do not set the
# threshold (SOR_GROSS_FACTOR). With SOR_GROSS_FACTOR = Inf the result is identical to classify_noise(sor(k = 15, m = 4)).
las <- knn_distance(las, k = 15, name = "sor_d")
sor_d <- las$sor_d
# median 0 (most points with 15 duplicates) would make every point "gross": the gross test is then switched off
sor_med <- median(sor_d)
usa_gross_ <- is.finite(SOR_GROSS_FACTOR) && is.finite(sor_med) && sor_med > 0
if (is.finite(SOR_GROSS_FACTOR) && !usa_gross_)
  cat("    [WARNING] SOR: median distance to the 15 neighbours is 0: gross-outlier test off (standard SOR)\n")
sor_gross <- if (usa_gross_) sor_d > SOR_GROSS_FACTOR * sor_med else logical(length(sor_d))
sor_th <- mean(sor_d[!sor_gross]) + 4 * sd(sor_d[!sor_gross])
cls_ <- las$Classification; cls_[sor_gross | sor_d > sor_th] <- LASNOISE; las$Classification <- cls_
n_gross <- sum(sor_gross)
las <- remove_lasattribute(las, "sor_d"); rm(sor_d, sor_gross, cls_, sor_med)
n_noise <- sum(las$Classification == LASNOISE)
las_ruido <- if (GROUND_RESCUE_NOISE && n_noise > 0) filter_poi(las, Classification == LASNOISE) else NULL
las <- filter_poi(las, Classification != LASNOISE)
n1  <- npoints(las)
invisible(gc())

molde <- function(r) rast(xmin = floor(bb[["xmin"]] / r) * r, xmax = ceiling(bb[["xmax"]] / r) * r,
                          ymin = floor(bb[["ymin"]] / r) * r, ymax = ceiling(bb[["ymax"]] / r) * r,
                          resolution = r, crs = crs_las)
tpl   <- molde(RES)
tpl_c <- molde(CELL)
tpl_o <- molde(OBJ_RES)

if (NEED_DETECT) {   # PRODUCTS: steps [3] to [7] only serve the DTM/CHM (or a DSM without objects)
# ==============================================================================
# [3] THINNED CLOUD + APPROXIMATE HEIGHT (+ colour from the orthophoto, if the LAS has none)
# ==============================================================================
cat(">>> [2] Thinning the cloud for detection and estimating heights...\n")
lt <- decimate_points(las, random_per_voxel(res = THIN_RES, n = 1))
n_thin <- npoints(lt)
cat(sprintf("    Thinned cloud: %s points (%.1f%% of the original)\n",
            format(n_thin, big.mark = ","), 100 * n_thin / n1))
invisible(gc())

if (!tem_rgb && COLOR_FROM_ORTHO_IF_MISSING && !is.null(ort)) {
  cat("    LAS without RGB: colouring the thinned cloud with the orthophoto...\n")
  cor_ok <- tryCatch({
    xy <- cbind(lt@data$X, lt@data$Y)
    if (!mesmo_crs) xy <- crds(project(vect(xy, crs = crs_las), crs(ort)))
    ev <- terra::extract(ort, xy)
    ev <- ev[, 1:3, drop = FALSE]
    ESC_COLOR <<- if (max(unlist(ev), na.rm = TRUE) > 255) 65535 else 255
    fora <- !stats::complete.cases(ev)
    for (k in 1:3) { v <- ev[[k]]; v[is.na(v)] <- 0; ev[[k]] <- as.integer(round(v)) }
    lt@data$R <- ev[[1]]; lt@data$G <- ev[[2]]; lt@data$B <- ev[[3]]
    cat(sprintf("    Points outside the orthophoto (colour = 0): %.2f%%\n", 100 * mean(fora)))
    TRUE
  }, error = function(e) { cat("    [WARNING] colouring from the orthophoto failed:", conditionMessage(e), "\n"); FALSE })
  if (isTRUE(cor_ok)) { COLOR_SOURCE <- "orthophoto (colour assigned to the thinned points)"; USE_COLOR <- TRUE
  } else { USE_COLOR <- FALSE }
}

lt_f    <- classify_ground(lt, csf(sloop_smooth = FALSE, class_threshold = 0.15,
                                   cloth_resolution = 0.30, rigidness = 1))
dtm_f   <- rasterize_terrain(lt_f, res = 1, algorithm = tin())
slope_f <- terrain(dtm_f, "slope", unit = "degrees")
rm(lt_f, dtm_f); invisible(gc())

# COARSE CSF (rigid cloth, 1 m): does not drape over cars/trucks -> base for the detection heights
lt <- classify_ground(lt, csf(sloop_smooth = FALSE, class_threshold = 0.5,
                              cloth_resolution = 1, rigidness = 3))
dtm_g <- rasterize_terrain(lt, res = 1, algorithm = tin())
lt@data$Zabs <- lt@data$Z
lt <- normalize_height(lt, dtm_g)
tick("coarse CSF + approximate DTM")

# ==============================================================================
# [4a] LOW OBJECTS (simpler heuristic; only runs if REMOVE_OBJECTS or MODE_AUDIT)
# ==============================================================================
n_obj_cand <- NA; n_obj_ok <- NA; tab_obj <- NULL; obj_mask <- NULL; sf_obj <- NULL

detectar_objetos <- function(lt) {
  if (USE_COLOR) {
    f <- ~list(hmax = max(Z),
               multi = mean(NumberOfReturns[Z >= 0.3 & Z <= 3] > 1),
               gcc = mean((G / (R + G + B + 1))[Z >= 0.3]),
               brilho = mean(((R + G + B) / 3)[Z >= 0.3]) / ESC_COLOR)
  } else {
    f <- ~list(hmax = max(Z), multi = mean(NumberOfReturns[Z >= 0.3 & Z <= 3] > 1),
               gcc = NA_real_, brilho = NA_real_)
  }
  mo   <- pixel_metrics(lt, f, res = tpl_o)
  hm   <- mo$hmax
  flag <- ifel(is.na(hm), 0, ifel(hm >= 0.5, 1, 0))
  obj  <- ifel(hm >= OBJ_Z_MIN & hm <= OBJ_Z_MAX, 1, NA)
  if (USE_COLOR) obj <- ifel(!is.na(mo$gcc) & mo$gcc <= OBJ_GCC_MAX, obj, NA)
  obj  <- ifel(is.na(mo$multi) | mo$multi <= OBJ_MULTI_CELL, obj, NA)
  if (n_cel(obj) == 0) return(NULL)
  pa  <- patches(obj, directions = 8, zeroAsNA = TRUE)
  fr  <- freq(pa)
  ar  <- fr$count * OBJ_RES^2
  ids <- fr$value[ar >= OBJ_AREA_MIN & ar <= OBJ_AREA_MAX]
  if (length(ids) == 0) return(NULL)
  
  pol  <- as.polygons(ifel(pa %in% ids, pa, NA)); names(pol)[1] <- "id"
  buf  <- buffer(pol, OBJ_RING)
  exf  <- function(r, v, fn) terra::extract(r, v, fun = fn, na.rm = TRUE)[[2]]
  ones <- flag * 0 + 1
  ring_frac <- (exf(flag, buf, "sum") - exf(flag, pol, "sum")) /
    pmax(exf(ones, buf, "sum") - exf(ones, pol, "sum"), 1)
  
  sfo <- st_as_sf(pol)
  sfo$area_m2   <- as.numeric(st_area(sfo))
  sfo$hmax      <- exf(mo$hmax, pol, "max")
  sfo$multi     <- exf(mo$multi, pol, "mean")
  sfo$gcc       <- exf(mo$gcc, pol, "mean")
  sfo$brilho    <- exf(mo$brilho, pol, "mean")
  sfo$ring_frac <- ring_frac
  sfo$diag <- vapply(seq_len(nrow(sfo)), function(i) {
    b <- st_bbox(st_geometry(sfo)[[i]])
    sqrt((b[["xmax"]] - b[["xmin"]])^2 + (b[["ymax"]] - b[["ymin"]])^2)
  }, numeric(1))
  cen <- st_coordinates(st_centroid(st_geometry(sfo)))
  sfo$x <- round(cen[, 1], 1); sfo$y <- round(cen[, 2], 1)
  
  iso    <- !is.na(sfo$ring_frac) & sfo$ring_frac <= OBJ_RING_FRAC
  semveg <- if (USE_COLOR) (!is.na(sfo$gcc) & sfo$gcc <= OBJ_GCC_MAX) else rep(TRUE, nrow(sfo))
  claro  <- if (USE_COLOR) (!is.na(sfo$brilho) & sfo$brilho >= OBJ_BRIGHT_MIN) else rep(FALSE, nrow(sfo))
  rigido <- is.na(sfo$multi) | sfo$multi <= OBJ_MULTI
  sfo$cob_orto <- cobertura_orto(sfo)
  ok_cob <- is.na(sfo$cob_orto) | sfo$cob_orto >= ORTHO_COVER_MIN
  sfo$keep <- rigido & sfo$diag <= OBJ_DIAG_MAX & semveg & (iso | claro) & ok_cob
  
  st_write(sfo, saida("candidates_objects.gpkg"), delete_dsn = TRUE, quiet = TRUE)
  write_csv_en(st_drop_geometry(sfo), saida("candidates_objects.csv"), row.names = FALSE)
  
  msk <- NULL
  if (any(sfo$keep)) {
    oc  <- ifel(pa %in% sfo$id[sfo$keep], 1, NA)
    nbo <- 2 * ceiling(OBJ_BUFFER / OBJ_RES) + 1
    msk <- focal(oc, w = nbo, fun = "max", na.rm = TRUE)
    names(msk) <- "obj"
  }
  list(mask = msk, tab = st_drop_geometry(sfo), sf = sfo, n_cand = length(ids), n_ok = sum(sfo$keep))
}

if (REMOVE_OBJECTS || MODE_AUDIT) {
  cat(">>> [2b] Detecting cars/people (simpler heuristic)...\n")
  ro <- tryCatch(detectar_objetos(lt), error = function(e) {
    cat("    [WARNING] object detection failed:", conditionMessage(e), "\n"); NULL })
  if (!is.null(ro)) {
    obj_mask <- ro$mask; tab_obj <- ro$tab; sf_obj <- ro$sf
    n_obj_cand <- ro$n_cand; n_obj_ok <- ro$n_ok
    cat(sprintf("    Candidate objects: %d | marked: %d\n", n_obj_cand, n_obj_ok))
  } else cat("    No object candidate.\n")
}

# ==============================================================================
# [4b] VEHICLES
# ==============================================================================
vei_lista <- NULL; n_vei_cand <- 0; n_vei_ok <- 0; tab_vei <- NULL; sf_vei <- NULL; vei_auto <- NULL; vei_diag <- NULL

detectar_veiculos <- function(lt) {
  if (USE_COLOR) {
    f <- ~list(hmax = max(Z), multi = mean(NumberOfReturns > 1),
               gcc = mean(G / (R + G + B + 1)), brilho = mean((R + G + B) / 3) / ESC_COLOR,
               sat = mean((pmax(R, G, B) - pmin(R, G, B)) / (pmax(R, G, B) + 1)),
               zmin = min(Zabs), zmax = max(Zabs))
  } else {
    f <- ~list(hmax = max(Z), multi = mean(NumberOfReturns > 1), gcc = NA_real_, brilho = NA_real_,
               sat = NA_real_, zmin = min(Zabs), zmax = max(Zabs))
  }
  mv <- pixel_metrics(lt, f, res = tpl_o)
  hm <- mv$hmax
  # Height above the LOCAL ground (minimum in a window of VEH_WIN_LOCAL m); height used = the lower of the two
  wl   <- max(3, 2 * floor(VEH_WIN_LOCAL / OBJ_RES / 2) + 1)
  hloc <- mv$zmax - focal(mv$zmin, w = wl, fun = "min", na.rm = TRUE)
  hv   <- app(c(hm, hloc), fun = min)
  rug  <- focal(mv$zmax, w = 3, fun = "sd", na.rm = TRUE)          # roughness of the top (0.75 m window)
  rug_ch <- abs(mv$zmin - focal(mv$zmin, w = 5, fun = "median", na.rm = TRUE))   # roughness of the ground (slope removed)
  
  # 1) candidate cell: vehicle height, rigid surface (3x3 mean of multiple returns), not green,
  #    and (VEH_COLOR_NEUTRAL) light or dark neutral colour
  multi3 <- focal(mv$multi, w = 3, fun = "mean", na.rm = TRUE)
  cand <- (hv >= VEH_H_MIN) & (hv <= VEH_H_MAX) & (multi3 <= VEH_MULTI_CELL)
  if (USE_COLOR) cand <- cand & (mv$gcc <= VEH_GCC_MAX)
  if (USE_COLOR && VEH_COLOR_NEUTRAL)
    cand <- cand & (mv$sat <= VEH_SAT_MAX) & ((mv$brilho >= VEH_BRIGHT_MIN) | (mv$brilho <= VEH_DARK_MAX))
  b0 <- ifel(is.na(cand), 0, ifel(cand, 1, 0))
  
  # 2) 3x3 MAJORITY + CLOSING: the per-cell mask has "holes" (1-3 points per cell, glass, edges);
  #    without this the opening erased whole vehicles (test: 50% of candidate cells -> 0% after opening)
  b  <- ifel(focal(b0, w = 3, fun = "mean", na.rm = TRUE) >= 0.45, 1, 0)
  b  <- focal(focal(b, w = 3, fun = "max", na.rm = TRUE), w = 3, fun = "min", na.rm = TRUE)
  # 3) OPENING (erosion + dilation): detaches the vehicle from low walls, fences, people and thin branches
  wa <- max(3, 2 * floor(VEH_OPENING_M / OBJ_RES / 2) + 1)
  b  <- focal(focal(b, w = wa, fun = "min", na.rm = TRUE), w = wa, fun = "max", na.rm = TRUE)
  b  <- ifel(!is.na(b) & b > 0, 1, NA)
  vei_diag <<- list(hmax = hm, hv = hv, rug = rug, celulas = ifel(b0 > 0, 1, NA), morf = b, multi3 = multi3, gcc = mv$gcc,
                    sat = mv$sat, brilho = mv$brilho)
  if (n_cel(b) == 0) return(NULL)
  
  pa  <- patches(b, directions = 8, zeroAsNA = TRUE)
  fr  <- freq(pa)
  ar  <- fr$count * OBJ_RES^2
  vei_diag$manchas <<- pa
  vei_diag$area    <<- data.frame(id = fr$value, area_m2 = ar)
  ids <- fr$value[ar >= VEH_AREA_MIN & ar <= VEH_AREA_MAX]
  if (length(ids) == 0) return(NULL)
  
  pol <- as.polygons(ifel(pa %in% ids, pa, NA)); names(pol)[1] <- "id"
  sfv <- st_as_sf(pol)
  exf <- function(r, fn) terra::extract(r, pol, fun = fn, na.rm = TRUE)[[2]]
  d   <- retangulo_min(sfv)
  sfv$area_m2 <- as.numeric(st_area(sfv))
  sfv$L       <- d[, "L"]
  sfv$W       <- d[, "W"]
  sfv$retang  <- pmin(sfv$area_m2 / d[, "area_rect"], 1)
  sfv$hmax    <- exf(hm, "max")
  sfv$h_med   <- exf(hm, "median")
  sfv$h_p75   <- exf(hm, function(x, na.rm = TRUE) unname(quantile(x, 0.75, na.rm = TRUE)))
  sfv$h_anel  <- anel_quantil(hm, pol, VEH_RING, 0.25)        # lower part of the surroundings
  sfv$degrau  <- sfv$h_p75 - sfv$h_anel
  sfv$h_local <- exf(hv, "median")
  sfv$rug     <- exf(rug, "median")
  sfv$rug_anel <- anel_quantil(rug_ch, pol, VEH_RING, 0.5)    # surrounding ground: smooth road/yard, rough deposit
  sfv$h_p90   <- exf(hm, function(x, na.rm = TRUE) unname(quantile(x, 0.90, na.rm = TRUE)))
  sfv$multi   <- exf(mv$multi, "mean")
  sfv$gcc     <- exf(mv$gcc, "mean")
  sfv$brilho  <- exf(mv$brilho, "mean")
  sfv$sat     <- exf(mv$sat, "mean")
  sfv$cob_orto <- cobertura_orto(sfv)
  sfv$decl    <- anel_quantil(slope_f, pol, VEH_RING, 0.25)   # lower quartile of the ring: one flat side is enough
  # (car at the roadside, next to a bank)
  cen <- st_coordinates(st_centroid(st_geometry(sfv)))
  sfv$x <- round(cen[, 1], 1); sfv$y <- round(cen[, 2], 1)
  
  sfv$ok_forma  <- ok_(sfv$L >= VEH_L_MIN & sfv$L <= VEH_L_MAX & sfv$W >= VEH_W_MIN &
                         sfv$W <= VEH_W_MAX & sfv$retang >= VEH_RECT_MIN)
  sfv$ok_degrau <- ok_(sfv$degrau >= VEH_STEP_MIN)
  sfv$ok_rigido <- ok_(sfv$multi <= VEH_MULTI_MAX & sfv$rug <= VEH_ROUGH_MAX)
  sfv$ok_cor    <- if (USE_COLOR) ok_(sfv$gcc <= VEH_GCC_MAX &
                                       (!VEH_COLOR_NEUTRAL | sfv$sat <= VEH_SAT_MAX_PATCH)) else TRUE
  sfv$ok_orto   <- is.na(sfv$cob_orto) | sfv$cob_orto >= ORTHO_COVER_MIN
  sfv$ok_plano  <- (is.na(sfv$decl) | sfv$decl <= VEH_SLOPE_MAX) &
    (is.na(sfv$rug_anel) | sfv$rug_anel <= VEH_ROUGH_RING_MAX)
  sfv$keep  <- sfv$ok_forma & sfv$ok_degrau & sfv$ok_rigido & sfv$ok_cor & sfv$ok_orto & sfv$ok_plano
  sfv$falhou <- apply(cbind(forma = !sfv$ok_forma, degrau = !sfv$ok_degrau, rigido = !sfv$ok_rigido,
                            cor = !sfv$ok_cor, orto = !sfv$ok_orto, plano = !sfv$ok_plano), 1,
                      function(v) paste(c("shape", "step", "rigid", "colour", "ortho", "flat")[v], collapse = "+"))
  sfv$topo  <- pmin(sfv$h_p90, VEH_H_MAX) + VEH_MARGIN_TOP      # height up to which the points are removed
  # (p90 capped: a branch over the car is kept)
  sfv$area_m2 <- round(sfv$area_m2, 2)
  
  st_write(sfv, saida("candidates_vehicles.gpkg"), delete_dsn = TRUE, quiet = TRUE)
  write_csv_en(st_drop_geometry(sfv), saida("candidates_vehicles.csv"), row.names = FALSE)
  
  msk <- NULL
  if (any(sfv$keep)) {
    r   <- rasterize(vect(sfv[sfv$keep, ]), tpl_o, field = "topo", touches = TRUE)
    nbv <- 2 * ceiling(VEH_BUFFER / OBJ_RES) + 1
    msk <- focal(r, w = nbv, fun = "max", na.rm = TRUE)
    names(msk) <- "vei"
  }
  list(mask = msk, sf = sfv, tab = st_drop_geometry(sfv), n_cand = length(ids), n_ok = sum(sfv$keep))
}

if (REMOVE_VEHICLES || MODE_AUDIT) {
  cat(">>> [2c] Detecting vehicles (height above coarse CSF + opening + rectangle + step)...\n")
  rv <- tryCatch(detectar_veiculos(lt), error = function(e) {
    cat("    [WARNING] vehicle detection failed:", conditionMessage(e), "\n"); NULL })
  if (!is.null(rv)) {
    vei_auto <- rv$mask; sf_vei <- rv$sf; tab_vei <- rv$tab
    n_vei_cand <- rv$n_cand; n_vei_ok <- rv$n_ok
    cat(sprintf("    Candidate patches: %d | accepted as vehicle: %d\n", n_vei_cand, n_vei_ok))
    cols <- c("id", "x", "y", "area_m2", "L", "W", "retang", "hmax", "degrau", "multi", "rug", "rug_anel", "decl", "gcc",
              "brilho", "sat", "ok_forma", "ok_degrau", "ok_rigido", "ok_cor", "ok_plano", "keep")
    tv <- tab_vei[order(-tab_vei$keep, -tab_vei$ok_forma, -tab_vei$area_m2), cols]
    num <- vapply(tv, is.numeric, logical(1)); tv[num] <- lapply(tv[num], round, 2)
    cat("    Candidates (accepted first; check x, y on the orthophoto):\n")
    print(en_df(head(tv, 20)), row.names = FALSE)
  } else cat("    No vehicle candidate.\n")
}
tick("detection of objects and vehicles")
vei_lista <- if (!is.null(tab_vei)) tab_vei[tab_vei$keep, c("id", "x", "y", "L", "W", "hmax", "area_m2", "brilho", "sat")] else NULL
if (!is.null(vei_lista) && nrow(vei_lista) > 0) {
  vei_lista[-1] <- lapply(vei_lista[-1], round, 2)
  cat(sprintf("    >>> VEHICLES DETECTED AUTOMATICALLY: %d (check CHECK_candidates_vehicles.png)\n", nrow(vei_lista)))
  print(en_df(vei_lista), row.names = FALSE)
  write_csv_en(vei_lista, saida("vehicles_detected.csv"), row.names = FALSE)
} else cat("    >>> No vehicle detected automatically.\n")

vz <- pixel_metrics(lt, ~list(vazio = mean(Z > 0.5 & Z < max(Z) - 1), dsm = max(Zabs)), res = tpl_c)
hi <- filter_poi(lt, Z >= Z_OBJ, Z < 100)
rm(lt); invisible(gc())
cat(sprintf("    Thinned points above %.1f m: %s\n", Z_OBJ, format(npoints(hi), big.mark = ",")))

# ==============================================================================
# [5] WIRES
# ==============================================================================
cat(">>> [3] Detecting wires (linearity, in blocks)...\n")
# with fewer than 3 x K_NB high points every strip would be skipped anyway; with none, range() gave Inf
# and seq() stopped the run. The linearity step is now skipped with a message (same result: no wire by linearity).
pula_fios_ <- npoints(hi) < 3 * K_NB
if (pula_fios_) cat(sprintf("    [WARNING] only %s thinned points above %.1f m (< 3 x K_NB = %d): wire detection by linearity skipped\n",
                            format(npoints(hi), big.mark = ","), Z_OBJ, 3L * K_NB))
xr  <- if (pula_fios_) c(0, 1) else range(hi$X)
brk <- seq(xr[1], xr[2] + 1e-6, length.out = N_BLOCKS + 1)
lst <- vector("list", N_BLOCKS)
for (b in seq_len(if (pula_fios_) 0L else N_BLOCKS)) {
  x0 <- brk[b]; x1 <- brk[b + 1]
  sub <- filter_poi(hi, X >= x0 - BUF_BLOCK, X < x1 + BUF_BLOCK)
  if (npoints(sub) < 3 * K_NB) next
  pm  <- point_metrics(sub, .stdshapemetrics, k = K_NB)
  lc  <- grep("^lin", names(pm), value = TRUE)[1]
  if (is.na(lc)) stop("Linearity column not found: ", paste(names(pm), collapse = ", "))
  lin  <- pm[[lc]]
  sel  <- sub$X >= x0 & sub$X < x1 & !is.na(lin) & lin > LIN_TH & sub$Z >= WIRE_Z_MIN
  if (any(sel)) lst[[b]] <- cbind(sub$X[sel], sub$Y[sel], sub$Zabs[sel])
  rm(pm, sub); invisible(gc(verbose = FALSE))
  cat(sprintf("    block %d/%d\n", b, N_BLOCKS))
}
wpts <- do.call(rbind, lst); rm(lst)

wire_zr <- NULL; wire_cell <- NULL; n_wire_cand <- 0; n_wire_ok <- 0; corr_r <- NULL; n_drop_w2 <- 0
if (!is.null(wpts) && nrow(wpts) > 0) {
  r_lin <- rasterize(wpts[, 1:2, drop = FALSE], tpl_c, values = 1, background = NA)
  pt    <- patches(r_lin, directions = 8, zeroAsNA = TRUE)
  pol   <- st_as_sf(as.polygons(pt)); names(pol)[1] <- "id"
  geom  <- st_geometry(pol)
  diag_m <- vapply(seq_along(geom), function(i) {
    b <- st_bbox(geom[[i]])
    sqrt((b[["xmax"]] - b[["xmin"]])^2 + (b[["ymax"]] - b[["ymin"]])^2)
  }, numeric(1))
  area_m <- as.numeric(st_area(geom))
  ids   <- pol$id[diag_m >= WIRE_MIN_LEN & area_m / diag_m^2 <= WIRE_MAX_COMPACT]
  if (length(ids) > 0) {
    pv  <- values(pt)[, 1]; cel <- which(!is.na(pv))
    xyc <- xyFromCell(pt, cel); grp <- split(seq_along(cel), pv[cel])
    esb <- vapply(grp, function(ii) {
      if (length(ii) < 5) return(1)
      ev <- eigen(cov(xyc[ii, , drop = FALSE]), symmetric = TRUE, only.values = TRUE)$values
      sqrt(max(ev[2], 0) / ev[1])
    }, numeric(1))
    e_i <- esb[as.character(ids)]
    cat(sprintf("    Wires: %d patches passed length/compactness | %d also slenderness (<= %.2f)\n",
                length(ids), sum(!is.na(e_i) & e_i <= WIRE_MAX_SLENDER), WIRE_MAX_SLENDER))
    ids <- ids[!is.na(e_i) & e_i <= WIRE_MAX_SLENDER]
    if (WIRE_CORRIDOR && length(ids) > 0) {           # extends each wire along its main direction
      linhas <- lapply(ids, function(id) {
        P <- xyc[grp[[as.character(id)]], , drop = FALSE]
        ctr <- colMeans(P); v <- eigen(cov(P), symmetric = TRUE)$vectors[, 1]
        pr <- as.vector(sweep(P, 2, ctr) %*% v)
        st_linestring(rbind(ctr + (min(pr) - WIRE_EXT_M) * v, ctr + (max(pr) + WIRE_EXT_M) * v))
      })
      corr_sf <- st_buffer(st_union(st_sfc(linhas, crs = st_crs(crs_las))), WIRE_CORR_M)
      corr_r  <- rasterize(vect(corr_sf), tpl_c, field = 1, touches = TRUE)
      names(corr_r) <- "corr"
      cat(sprintf("    Wire corridor: %d lines extended %s m | %s m²\n", length(linhas), WIRE_EXT_M,
                  format(round(n_cel(corr_r) * CELL^2), big.mark = ",")))
    }
  }
  n_wire_cand <- nrow(pol); n_wire_ok <- length(ids)
  cat(sprintf("    Candidate linear patches: %d | accepted as wire: %d\n", n_wire_cand, n_wire_ok))
  if (length(ids) > 0) {
    wire_cell <- ifel(pt %in% ids, 1, NA)
    zmin <- rasterize(wpts[, 1:2, drop = FALSE], tpl_c, values = wpts[, 3], fun = "min")
    zmax <- rasterize(wpts[, 1:2, drop = FALSE], tpl_c, values = wpts[, 3], fun = "max")
    wire_zr <- c(mask(zmin, wire_cell), mask(zmax, wire_cell))
    names(wire_zr) <- c("zmin", "zmax")
  }
}
cat(sprintf("    Wire cells detected: %s\n", format(n_cel(wire_cell), big.mark = ",")))
tick("wires")

# ==============================================================================
# [6] ROOFS (geometry + colour)
# ==============================================================================
cat(">>> [4] Detecting roofs (rigid, compact, non-green surface)...\n")
if (USE_COLOR) {
  f_met <- ~list(n = length(Z), multi = mean(NumberOfReturns > 1), zsd = sd(Z), zmean = mean(Z),
                 gcc = mean(G / (R + G + B + 1)), brilho = mean((R + G + B) / 3) / ESC_COLOR)
} else {
  f_met <- ~list(n = length(Z), multi = mean(NumberOfReturns > 1), zsd = sd(Z), zmean = mean(Z),
                 gcc = NA_real_, brilho = NA_real_)
}
met     <- pixel_metrics(hi, f_met, res = tpl_c)
slope_c <- resample(slope_f, tpl_c, method = "bilinear")
roof <- (met$n >= ROOF_MIN_PTS) & (met$multi < ROOF_MULTI) & (met$zsd < ROOF_ZSD) &
  (met$zmean >= ROOF_Z_MIN) & (met$zmean <= ROOF_Z_MAX) & (slope_c < ROOF_MAX_SLOPE)
if (USE_COLOR) roof <- roof & (met$gcc <= GCC_MAX_ROOF)
roof <- ifel(roof, 1, NA)

roof_mask <- NULL; n_roof_cand <- 0; n_roof_ok <- 0; tab_roof <- NULL; sf_roof <- NULL
if (n_cel(roof) > 0) {
  rp  <- patches(roof, directions = 8, zeroAsNA = TRUE)
  fr  <- freq(rp)
  ids <- fr$value[fr$count * CELL^2 >= ROOF_MIN_AREA]
  n_roof_cand <- length(ids)
  if (length(ids) > 0) {
    polr <- as.polygons(ifel(rp %in% ids, rp, NA)); names(polr)[1] <- "id"
    sfr  <- st_as_sf(polr)
    exm  <- function(r) terra::extract(r, polr, fun = "mean", na.rm = TRUE)[[2]]
    sfr$area_m2  <- as.numeric(st_area(sfr))
    sfr$zmean    <- exm(met$zmean)
    sfr$gcc      <- exm(met$gcc)
    sfr$brilho   <- exm(met$brilho)
    sfr$vazio    <- exm(vz$vazio)
    sfr$solidez  <- sfr$area_m2 / as.numeric(st_area(st_convex_hull(st_geometry(sfr))))
    cen <- st_coordinates(st_centroid(st_geometry(sfr)))
    sfr$x <- round(cen[, 1], 1); sfr$y <- round(cen[, 2], 1)
    sfr$zsd      <- exm(met$zsd)
    sfr$multi    <- exm(met$multi)
    sfr$cob_orto <- cobertura_orto(sfr)
    ok_cob <- is.na(sfr$cob_orto) | sfr$cob_orto >= ORTHO_COVER_MIN
    sfr$degrau <- tryCatch({
      buf <- buffer(polr, ROOF_RING_EXT)
      q05 <- function(x, ...) quantile(x, 0.05, na.rm = TRUE)
      topo   <- exm(vz$dsm)
      baixo  <- terra::extract(vz$dsm, buf, fun = q05)[[2]]
      decliv <- terra::extract(slope_c, buf, fun = "mean", na.rm = TRUE)[[2]]
      topo - baixo - tan(pmin(decliv, 80) * pi / 180) * ROOF_RING_EXT
    }, error = function(e) { cat("    [WARNING] roof step failed:", conditionMessage(e), "\n"); rep(NA_real_, nrow(sfr)) })
    ok_deg <- is.na(sfr$degrau) | sfr$degrau >= ROOF_STEP_MIN
    amp_ <- function(x, ...) { x <- x[!is.na(x)]; if (length(x) < 5) NA_real_ else unname(diff(quantile(x, c(0.05, 0.95)))) }
    sfr$zrange <- tryCatch(terra::extract(vz$dsm, polr, fun = amp_)[[2]], error = function(e) rep(NA_real_, nrow(sfr)))
    ok_amp <- is.na(sfr$zrange) | sfr$zrange <= ROOF_ZRANGE_MAX
    sfr$keep <- !is.na(sfr$vazio) & sfr$vazio <= ROOF_EMPTY_MAX & sfr$solidez >= ROOF_SOLIDITY_MIN & ok_cob & ok_deg & ok_amp
    st_write(sfr, saida("candidates_roofs.gpkg"), delete_dsn = TRUE, quiet = TRUE)
    sf_roof  <- sfr
    tab_roof <- st_drop_geometry(sfr)
    write_csv_en(tab_roof, saida("candidates_roofs.csv"), row.names = FALSE)
    n_roof_ok <- sum(sfr$keep)
    cat(sprintf("    Candidate roofs: %d | kept: %d\n", n_roof_cand, n_roof_ok))
    cat("    Roof candidates (check x, y on the orthophoto; keep = TRUE will be removed):\n")
    print(en_df(round(tab_roof[order(-tab_roof$area_m2), c("id", "x", "y", "area_m2", "zmean", "gcc",
                                                     "brilho", "vazio", "solidez", "zsd", "multi", "cob_orto", "degrau", "zrange", "keep")], 2)), row.names = FALSE)
    ids <- sfr$id[sfr$keep]
  }
  if (length(ids) > 0) {
    roof_cell <- ifel(rp %in% ids, 1, NA)
    if (ROOF_GROW_ITER > 0) {
      roof_cell <- tryCatch({
        dsm <- vz$dsm
        rigido <- ifel(met$n >= 2 & met$multi < 0.15, 1, NA)
        cur <- roof_cell
        for (k in seq_len(ROOF_GROW_ITER)) {
          topo <- focal(ifel(!is.na(cur), dsm, NA), w = 3, fun = "mean", na.rm = TRUE)
          viz  <- focal(cur, w = 3, fun = "max", na.rm = TRUE)
          novo <- is.na(cur) & !is.na(viz) & !is.na(rigido) & !is.na(topo) & (abs(dsm - topo) <= ROOF_GROW_TOL)
          cur  <- ifel(!is.na(cur) | novo, 1, NA)
        }
        cat(sprintf("    Roof growing: %.0f m2 -> %.0f m2\n",
                    n_cel(roof_cell) * CELL^2, n_cel(cur) * CELL^2))
        cur
      }, error = function(e) { cat("    [WARNING] roof growing failed:", conditionMessage(e), "\n"); roof_cell })
    }
    nb        <- 2 * ceiling(ROOF_BUFFER / CELL) + 1
    roof_mask <- focal(roof_cell, w = nb, fun = "max", na.rm = TRUE)
    names(roof_mask) <- "roof"
  }
}
cat(sprintf("    Roof cells: %s\n", format(n_cel(roof_mask), big.mark = ",")))
rm(hi, met, vz); invisible(gc())
tick("roofs")

# Audit mode / switches: nothing is removed
if (MODE_AUDIT || !REMOVE_WIRES)     { wire_zr <- NULL; wire_cell <- NULL; corr_r <- NULL }
if (MODE_AUDIT || !REMOVE_ROOFS) { roof_mask <- NULL }
if (MODE_AUDIT || !REMOVE_OBJECTS)  { obj_mask <- NULL }
vei_mask <- if (MODE_AUDIT || !REMOVE_VEHICLES) NULL else vei_auto

# --- Manual curation -------------------------------------------------------------
n_pol_rem <- 0; n_pol_pro <- 0; n_pol_vei <- 0
if (!MODE_AUDIT) {
  pol_rem <- ler_poligonos(POLYGONS_REMOVE)
  pol_pro <- ler_poligonos(POLYGONS_PROTECT)
  pol_vei <- ler_poligonos(POLYGONS_VEHICLES)
  if (!is.null(pol_vei)) {                          # manual vehicles: added to the automatic detection
    n_pol_vei <- nrow(pol_vei)
    vm <- rasterize(buffer(pol_vei, VEH_BUFFER), tpl_o, field = VEH_TOP_MANUAL, touches = TRUE)
    vei_mask <- if (is.null(vei_mask)) vm else cover(vm, vei_mask)
    names(vei_mask) <- "vei"
  }
  if (!is.null(pol_pro)) {
    n_pol_pro <- nrow(pol_pro)
    pc <- rasterize(pol_pro, tpl_c, field = 1, touches = TRUE)
    po <- rasterize(pol_pro, tpl_o, field = 1, touches = TRUE)
    if (!is.null(roof_mask)) roof_mask <- mask(roof_mask, pc, inverse = TRUE)
    if (!is.null(wire_cell)) { wire_cell <- mask(wire_cell, pc, inverse = TRUE); wire_zr <- mask(wire_zr, pc, inverse = TRUE) }
    if (!is.null(obj_mask))  obj_mask  <- mask(obj_mask, po, inverse = TRUE)
    if (!is.null(vei_mask))  vei_mask  <- mask(vei_mask, po, inverse = TRUE)
  }
  if (!is.null(pol_rem)) {
    n_pol_rem <- nrow(pol_rem)
    rc <- rasterize(pol_rem, tpl_c, field = 1, touches = TRUE)
    roof_mask <- if (is.null(roof_mask)) rc else cover(roof_mask, rc)
    names(roof_mask) <- "roof"
  }
  if (!is.null(vei_mask) && n_cel(vei_mask) == 0) vei_mask <- NULL
  cat(sprintf("    Manual curation: %d polygons to remove | %d to protect | %d vehicles\n",
              n_pol_rem, n_pol_pro, n_pol_vei))
}

# ==============================================================================
# [7] REMOVES POINTS FROM THE FULL CLOUD (in batches)
# ==============================================================================
cat(">>> [5] Removing wire, roof, object and vehicle points from the full cloud...\n")
d <- las@data
n <- nrow(d)
drop_w <- logical(n); drop_r <- logical(n); drop_o <- logical(n); drop_v <- logical(n)
in_corr <- logical(n)
for (i in seq(1, n, by = CHUNK)) {
  j  <- i:min(i + CHUNK - 1, n)
  xy <- cbind(d$X[j], d$Y[j])
  if (!is.null(corr_r)) in_corr[j] <- !is.na(terra::extract(corr_r, xy)[["corr"]])
  if (!is.null(wire_zr)) {
    ex <- terra::extract(wire_zr, xy)
    drop_w[j] <- !is.na(ex[["zmin"]]) &
      d$Z[j] >= ex[["zmin"]] - Z_TOL & d$Z[j] <= ex[["zmax"]] + Z_TOL
  }
  if (!is.null(roof_mask)) {
    ex <- terra::extract(roof_mask, xy)
    drop_r[j] <- !is.na(ex[["roof"]])
  }
  if (!is.null(obj_mask)) {
    ex  <- terra::extract(obj_mask, xy)
    inm <- !is.na(ex[["obj"]])
    if (any(inm)) {
      g <- terra::extract(dtm_g, xy[inm, , drop = FALSE])[[1]]
      drop_o[j[inm]] <- !is.na(g) & (d$Z[j][inm] - g) >= OBJ_DZ
    }
  }
  if (!is.null(vei_mask)) {                         # vehicle: from OBJ_DZ above the ground up to the vehicle top
    tv  <- terra::extract(vei_mask, xy)[["vei"]]
    inv <- !is.na(tv)
    if (any(inv)) {
      g <- terra::extract(dtm_g, xy[inv, , drop = FALSE])[[1]]
      h <- d$Z[j][inv] - g
      drop_v[j[inv]] <- !is.na(g) & h >= OBJ_DZ & h <= tv[inv]
    }
  }
}
# Local floor = lowest point of the WIRE_VOXEL m columns around (3x3). Below a wire there is ground (or canopy)
# visible, many metres below; the ground has nothing below it. A point less than WIRE_FLOOR_MIN m above the local
# floor is NOT a wire (protects cut-slope/road-edge ground that the coarse CSF leaves "high").
n_salvo_fio <- 0L
piso_de <- NULL
if (WIRE_FLOOR_MIN > 0 && (any(drop_w) || (!is.null(corr_r) && any(in_corr)))) {
  cxa <- as.integer(floor((d$X - bb[["xmin"]]) / WIRE_VOXEL)); cya <- as.integer(floor((d$Y - bb[["ymin"]]) / WIRE_VOXEL))
  FLOOR <- data.table(cx = cxa, cy = cya, Z = d$Z)[, .(zmin = min(Z)), by = .(cx, cy)]
  setkey(FLOOR, cx, cy)
  piso_de <- function(idx) {
    out <- rep(Inf, length(idx))
    for (a in -1:1) for (b in -1:1) {
      zm <- FLOOR[data.table(cx = cxa[idx] + a, cy = cya[idx] + b), zmin, on = c("cx", "cy")]
      out <- pmin(out, zm, na.rm = TRUE)
    }
    out
  }
  w_i <- which(drop_w)
  if (length(w_i) > 0) {
    salva <- w_i[(d$Z[w_i] - piso_de(w_i)) < WIRE_FLOOR_MIN]
    drop_w[salva] <- FALSE; n_salvo_fio <- length(salva)
    cat(sprintf("    Wires: %s points at local floor level kept (not wire)\n", format(n_salvo_fio, big.mark = ",")))
    rm(w_i, salva)
  }
}
# "Suspended" points in the wire corridor: empty right below + few neighbours in 3D + far from the local floor
if (!is.null(corr_r) && any(in_corr)) {
  ic <- which(in_corr)
  vx <- WIRE_VOXEL
  ix <- floor((d$X[ic] - bb[["xmin"]]) / vx); iy <- floor((d$Y[ic] - bb[["ymin"]]) / vx)
  iz <- floor((d$Z[ic] - z_stats[["min"]]) / vx)
  k_gap_ <- max(2, ceiling(WIRE_GAP_M / vx))
  chave <- fab_chave(ix, iy, iz, pad_z = k_gap_)              # unique for any extent (was * 4000)
  ocup <- unique(chave(ix, iy, iz))
  g  <- terra::extract(dtm_g, cbind(d$X[ic], d$Y[ic]))[[1]]
  tt <- which(!is.na(g) & (d$Z[ic] - g) >= WIRE_H_MIN_CORR & !drop_w[ic])
  vazio <- rep(TRUE, length(tt))
  for (k in 2:k_gap_) vazio <- vazio & !(chave(ix[tt], iy[tt], iz[tt] - k) %in% ocup)
  nviz <- integer(length(tt))
  for (a in -1:1) for (b in -1:1) for (c in -1:1) if (a != 0 || b != 0 || c != 0)
    nviz <- nviz + (chave(ix[tt] + a, iy[tt] + b, iz[tt] + c) %in% ocup)
  fio2 <- ic[tt[vazio & nviz <= WIRE_NB_MAX]]
  if (!is.null(piso_de) && length(fio2) > 0) {
    perto <- (d$Z[fio2] - piso_de(fio2)) < WIRE_FLOOR_MIN
    n_salvo_fio <- n_salvo_fio + sum(perto)
    cat(sprintf("    Wire corridor: %s points at local floor level kept (cut-slope/edge ground)\n",
                format(sum(perto), big.mark = ",")))
    fio2 <- fio2[!perto]
  }
  n_drop_w2 <- length(fio2)
  drop_w[fio2] <- TRUE
  cat(sprintf("    Wire corridor: %s suspended points removed (of %s in the corridor)\n",
              format(n_drop_w2, big.mark = ","), format(length(ic), big.mark = ",")))
  rm(ic, ix, iy, iz, ocup, g, tt, vazio, nviz, fio2, chave, k_gap_)
}
# Wires in the whole cloud: suspended, thin and aligned voxels (catches wire spans far from the detected wires)
n_fio_global <- 0L; n_fio_lin <- 0L
if (WIRE_GLOBAL && REMOVE_WIRES && !MODE_AUDIT) tryCatch({
  vx <- WIRE_VOXEL
  pix <- as.integer(floor((d$X - bb[["xmin"]]) / vx)); piy <- as.integer(floor((d$Y - bb[["ymin"]]) / vx))
  piz <- as.integer(floor((d$Z - z_stats[["min"]]) / vx))
  U <- unique(data.table(ix = pix, iy = piy, iz = piz))
  setkey(U, ix, iy, iz)
  U[, gap := iz - data.table::shift(iz), by = .(ix, iy)]                 # empty space below, in the same column
  K  <- ceiling(WIRE_GAP_GLOBAL / vx)                         # continuous-patch test (strict)
  KL <- if (WIRE_LIN) min(K, ceiling(WIRE_LIN_GAP / vx)) else K   # line test (looser)
  cand <- U[!is.na(gap) & gap > KL, .(ix, iy, iz, gap)]       # (the lowest voxel of the column is ground: kept)
  if (nrow(cand) > 0) {
    mg <- rep(Inf, nrow(cand))                                # smallest empty space below in the 8 neighbouring columns
    for (dx in -1:1) for (dy in -1:1) {
      if (dx == 0 && dy == 0) next
      q <- data.table(ix = cand$ix + dx, iy = cand$iy + dy, iz = cand$iz - 2L)
      r <- U[q, on = .(ix, iy, iz), roll = Inf, x.iz]         # highest voxel <= iz-2 in the neighbouring column
      mg <- pmin(mg, ifelse(is.na(r), Inf, cand$iz - r))
    }
    cand[, `:=`(mg = mg)]
    cand <- cand[mg > KL]
  }
  if (nrow(cand) > 0) {                                       # thin: few neighbours in 3D
    ch <- fab_chave(U$ix, U$iy, U$iz, pad_z = 1)             # unique for any extent (was * 4000)
    kU <- ch(U$ix, U$iy, U$iz)
    nv <- integer(nrow(cand))
    for (a in -1:1) for (b in -1:1) for (cc in -1:1) if (a != 0 || b != 0 || cc != 0)
      nv <- nv + (ch(cand$ix + a, cand$iy + b, cand$iz + cc) %in% kU)
    cand <- cand[nv <= WIRE_NB_MAX]
    rm(kU, nv)
  }
  if (nrow(cand) > 0) {                                       # high enough above the ground
    xc <- bb[["xmin"]] + (cand$ix + 0.5) * vx; yc <- bb[["ymin"]] + (cand$iy + 0.5) * vx
    zc <- z_stats[["min"]] + (cand$iz + 0.5) * vx
    g  <- terra::extract(dtm_g, cbind(xc, yc))[[1]]
    hmin_l <- if (WIRE_LIN) min(WIRE_H_MIN_GLOBAL, WIRE_LIN_H) else WIRE_H_MIN_GLOBAL
    k  <- !is.na(g) & (zc - g) >= hmin_l
    cand <- cand[k]; xc <- xc[k]; yc <- yc[k]
    cand[, rig := gap > K & mg > K & (zc[k] - g[k]) >= WIRE_H_MIN_GLOBAL]   # passes the strict criterion
  }
  if (nrow(cand) > 0) {
    cel <- cellFromXY(tpl_c, cbind(xc, yc))
    # (a) continuous, long and thin patch (strict candidates only)
    ok_mancha <- rep(FALSE, nrow(cand))
    if (any(cand$rig)) {
      ir <- which(cand$rig)
      rr <- rast(tpl_c); values(rr) <- NA; rr[unique(cel[ir])] <- 1
      pid <- values(patches(rr, directions = 8), mat = FALSE)[cel[ir]]
      pt <- data.table(pid = pid, x = xc[ir], y = yc[ir], cel = cel[ir])[, .(diag = sqrt(diff(range(x))^2 + diff(range(y))^2),
                                                                             ncel = uniqueN(cel)), by = pid]
      pt[, compact := ncel * CELL^2 / pmax(diag, 1e-6)^2]
      bons <- pt[diag >= WIRE_GLOBAL_MIN_LEN & compact <= WIRE_GLOBAL_COMPACT, pid]
      ok_mancha[ir] <- pid %in% bons
      rm(rr, pt)
    }
    # (b) aligned scattered dots: PCA of the cells with a suspended voxel within WIRE_LIN_RADIUS m
    lin_ok <- rep(FALSE, nrow(cand))
    if (WIRE_LIN) {
      rl_ <- rast(tpl_c); values(rl_) <- NA; rl_[unique(cel)] <- 1
      ro <- max(1, round(WIRE_LIN_RADIUS / CELL))
      o  <- expand.grid(a = -ro:ro, b = -ro:ro)
      wl <- matrix(as.numeric(sqrt(o$a^2 + o$b^2) <= ro), 2 * ro + 1, 2 * ro + 1)
      gx <- (init(rl_, "x") - xmin(rl_)) * rl_; gy <- (init(rl_, "y") - ymin(rl_)) * rl_
      fs <- function(r) focal(r, w = wl, fun = "sum", na.rm = TRUE)
      S0 <- fs(rl_); Sx <- fs(gx); Sy <- fs(gy); Sxx <- fs(gx * gx); Syy <- fs(gy * gy); Sxy <- fs(gx * gy)
      vc <- cbind(S0[cel][[1]], Sx[cel][[1]], Sy[cel][[1]], Sxx[cel][[1]], Syy[cel][[1]], Sxy[cel][[1]])
      n_ <- vc[, 1]; mx <- vc[, 2] / n_; my <- vc[, 3] / n_
      cxx <- vc[, 4] / n_ - mx^2; cyy <- vc[, 5] / n_ - my^2; cxy <- vc[, 6] / n_ - mx * my
      tr <- (cxx + cyy) / 2; dl <- sqrt(pmax(((cxx - cyy) / 2)^2 + cxy^2, 0))
      l1 <- tr + dl; l2 <- pmax(tr - dl, 0)
      lin_ok <- !is.na(n_) & n_ >= WIRE_LIN_N & sqrt(12 * l1) >= WIRE_LIN_LEN & sqrt(l2) <= WIRE_LIN_WIDTH
      lin_ok[is.na(lin_ok)] <- FALSE
      n_fio_lin <- sum(lin_ok & !ok_mancha)
      rm(S0, Sx, Sy, Sxx, Syy, Sxy, gx, gy, vc, rl_)
    }
    cand <- cand[ok_mancha | lin_ok]
  }
  if (nrow(cand) > 0) {                                       # same key as above (cand and pix/piy/piz lie in U)
    fg <- which(ch(pix, piy, piz) %in% ch(cand$ix, cand$iy, cand$iz) & !drop_w)
    if (!is.null(piso_de) && length(fg) > 0) fg <- fg[(d$Z[fg] - piso_de(fg)) >= WIRE_FLOOR_MIN]   # cut-slope ground is kept
    drop_w[fg] <- TRUE; n_fio_global <- length(fg)
  }
  cat(sprintf("    Wires (whole cloud): %s suspended, thin and aligned points removed (%s voxels by the line test only)\n",
              format(n_fio_global, big.mark = ","), format(n_fio_lin, big.mark = ",")))
  rm(pix, piy, piz, U, cand); invisible(gc())
}, error = function(e) cat("    [WARNING] search for wires in the whole cloud failed:", conditionMessage(e), "\n"))
if (exists("FLOOR")) rm(FLOOR, cxa, cya)
rm(d, in_corr, piso_de); invisible(gc())
n_drop_w <- sum(drop_w); n_drop_r <- sum(drop_r); n_drop_o <- sum(drop_o); n_drop_v <- sum(drop_v)
cat(sprintf("    Removed -> wires: %s | roofs: %s | objects: %s | vehicles: %s\n",
            format(n_drop_w, big.mark = ","), format(n_drop_r, big.mark = ","),
            format(n_drop_o, big.mark = ","), format(n_drop_v, big.mark = ",")))
las@data$drop_w <- drop_w
las@data$drop_r <- drop_r
las@data$drop_o <- drop_o
las@data$drop_v <- drop_v
rm(drop_w, drop_r, drop_o, drop_v); invisible(gc())
} else {             # PRODUCTS: DSM only: nothing detected or removed; same defaults as "nothing found"
  cat(">>> [2]-[5] Skipped (PRODUCTS = DSM only, REMOVE_OBJECTS_DSM_CHM = FALSE): thinning, CSF and detection of wires, roofs and vehicles\n")
  n_thin <- NA; n_obj_cand <- NA; n_obj_ok <- NA; tab_obj <- NULL; obj_mask <- NULL; sf_obj <- NULL
  vei_lista <- NULL; n_vei_cand <- 0; n_vei_ok <- 0; tab_vei <- NULL; sf_vei <- NULL; vei_mask <- NULL
  wire_cell <- NULL; n_wire_cand <- 0; n_wire_ok <- 0; corr_r <- NULL; n_drop_w2 <- 0; n_fio_global <- 0L; n_fio_lin <- 0L
  roof_mask <- NULL; n_roof_cand <- 0; n_roof_ok <- 0; tab_roof <- NULL; sf_roof <- NULL
  n_pol_rem <- 0; n_pol_pro <- 0; n_pol_vei <- 0
  n_drop_w <- 0L; n_drop_r <- 0L; n_drop_o <- 0L; n_drop_v <- 0L
  las@data$drop_w <- FALSE; las@data$drop_r <- FALSE; las@data$drop_o <- FALSE; las@data$drop_v <- FALSE
}

# ==============================================================================
# [8] MEASURED AREA, HOLES AND REMOVED AREAS
# ==============================================================================
cat(">>> [5b] Mask of the measured area...\n")
dens_r <- rasterize_density(las, res = tpl_c)
foot_c <- focal(ifel(dens_r > 0, 1, NA), w = 3, fun = "max", na.rm = TRUE)
foot   <- resample(foot_c, tpl, method = "near")
rm(dens_r, foot_c); invisible(gc())

na_p     <- patches(ifel(is.na(foot), 1, NA), directions = 4)
# a hole is an NA region that does NOT touch the edge of the raster and does not leave the clip polygon.
# Before, only the region of the first cell (top-left corner) was "outside": the other corners of a clip by
# polygon (or of a rotated flight) were filled as holes, and with data in that corner the test failed.
nr_p_ <- nrow(na_p); nc_p_ <- ncol(na_p)
cel_borda_ <- unique(c(cellFromRowCol(na_p, rep(1, nc_p_), seq_len(nc_p_)), cellFromRowCol(na_p, rep(nr_p_, nc_p_), seq_len(nc_p_)),
                       cellFromRowCol(na_p, seq_len(nr_p_), rep(1, nr_p_)), cellFromRowCol(na_p, seq_len(nr_p_), rep(nc_p_, nr_p_))))
ids_fora <- unique(as.numeric(na_p[cel_borda_][[1]]))
if (!is.null(pol_rec)) ids_fora <- c(ids_fora, tryCatch({     # regions with cells outside the clip polygon
  dentro_ <- values(rasterize(pol_rec, na_p, touches = TRUE), mat = FALSE)
  vp_ <- values(na_p, mat = FALSE)
  unique(vp_[!is.na(vp_) & is.na(dentro_)])
}, error = function(e) { cat("    [WARNING] holes: clip polygon not used:", conditionMessage(e), "\n"); NULL }))
ids_fora <- unique(ids_fora[!is.na(ids_fora)])
fr_na    <- freq(na_p)
ids_hole <- fr_na$value[!fr_na$value %in% ids_fora & fr_na$count * RES^2 <= HOLE_MAX_AREA]
if (length(ids_hole) > 0) foot <- ifel(!is.na(foot) | (na_p %in% ids_hole), 1, NA)
n_holes <- length(ids_hole); n_regioes_sem_dado <- sum(!fr_na$value %in% ids_fora)   # internal regions only
rm(cel_borda_, ids_fora, nr_p_, nc_p_)
cat(sprintf("    Internal holes filled in the mask: %d (of %d regions without data)\n",
            n_holes, n_regioes_sem_dado))
rm(na_p, fr_na); invisible(gc())

a_bbox <- (bb[["xmax"]] - bb[["xmin"]]) * (bb[["ymax"]] - bb[["ymin"]])
a_med  <- n_cel(foot) * RES^2

binario <- function(m) if (is.null(m)) NULL else ifel(!is.na(m), 1, NA)
roof_t <- if (!is.null(roof_mask)) resample(roof_mask, tpl, method = "near") else NULL
w_t    <- if (!is.null(wire_cell)) resample(wire_cell, tpl, method = "near") else NULL
obj_t  <- if (!is.null(obj_mask))  resample(obj_mask,  tpl, method = "near") else NULL
vei_t  <- if (!is.null(vei_mask))  resample(vei_mask,  tpl, method = "near") else NULL   # value = top (m)
if (!is.null(vei_t) && n_cel(vei_t) == 0) vei_t <- NULL
# cells where wire points were removed (corridor, line test, suspended voxels): recorded in mask_removed too
fio_pts_t <- if (any(las@data$drop_w)) tryCatch(rasterize(cbind(las@data$X[las@data$drop_w], las@data$Y[las@data$drop_w]), tpl),
                                                error = function(e) NULL) else NULL
rem_t  <- NULL
for (m in list(roof_t, w_t, obj_t, vei_t, fio_pts_t)) if (!is.null(m)) rem_t <- if (is.null(rem_t)) binario(m) else cover(rem_t, binario(m))
rm(fio_pts_t)
# Cells that the CHM fills by moving average: roof and object. Wire and VEHICLE are not included
# (under a wire there is measured ground; under a vehicle the CHM is 0, see [11]).
excl_t <- NULL                       # unmeasured cells: excluded from the CHM metrics
for (m in list(roof_t, obj_t, vei_t))
  if (!is.null(m)) excl_t <- if (is.null(excl_t)) binario(m) else cover(excl_t, binario(m))
rem_suav <- NULL
for (m in list(roof_t, if (SMOOTH_WIRES) w_t, obj_t))
  if (!is.null(m)) rem_suav <- if (is.null(rem_suav)) binario(m) else cover(rem_suav, binario(m))

a_roof <- n_cel(roof_t) * RES^2
a_obj  <- n_cel(obj_t)  * RES^2
a_wire <- n_cel(w_t)    * RES^2
a_vei  <- n_cel(vei_t)  * RES^2
cat(sprintf("    Removed area: roofs %.0f m² (%.2f%%) | vehicles %.0f m² (%.2f%%) | objects %.0f m² | wires %.0f m²\n",
            a_roof, 100 * a_roof / a_med, a_vei, 100 * a_vei / a_med, a_obj, a_wire))
if (100 * a_roof / a_med > 1)
  cat("    [WARNING] More than 1% of the area marked as roof: check CHECK_removal.png.\n")
if (100 * a_vei / a_med > 1)
  cat("    [WARNING] More than 1% of the area marked as vehicle: check CHECK_candidates_vehicles.png.\n")

# --- Report: sections 3 and 4 ---------------------------------------------------
sec("3. POINT CLOUD")
rlf("Raw points ..................... : %s", fmt_n(n0))
rlf("Noise removed (SOR k=15, m=4) ... : %s (%s%%)", fmt_n(n_noise), fmt_n(100 * n_noise / n0, 2))
rlf("  threshold %.3f m (mean + 4 SD of the mean distance to the 15 neighbours)%s", sor_th,
    if (usa_gross_) sprintf("; %s gross outliers (> %g x median) left out of the mean/SD", fmt_n(n_gross), SOR_GROSS_FACTOR)
    else if (is.finite(SOR_GROSS_FACTOR)) "; gross-outlier test off (median distance 0)" else "")
rlf("Points after noise filter ....... : %s", fmt_n(n1))
rlf("X extent ........................ : %s to %s m", fmt_n(bb[["xmin"]], 1), fmt_n(bb[["xmax"]], 1))
rlf("Y extent ........................ : %s to %s m", fmt_n(bb[["ymin"]], 1), fmt_n(bb[["ymax"]], 1))
rlf("Elevation Z (min / mean / max) .. : %s / %s / %s m (SD %s)", fmt_n(z_stats[["min"]], 1),
    fmt_n(z_stats[["mean"]], 1), fmt_n(z_stats[["max"]], 1), fmt_n(z_stats[["sd"]], 1))
rlf("Bounding rectangle area ......... : %s m² (%s ha)", fmt_n(a_bbox), fmt_n(a_bbox / 1e4, 2))
rlf("Area actually measured .......... : %s m² (%s ha) = %s%% of the rectangle", fmt_n(a_med),
    fmt_n(a_med / 1e4, 2), fmt_n(100 * a_med / a_bbox, 1))
dens_med <- n1 / a_med
rlf("Mean density (measured area) .... : %s points/m²", fmt_n(dens_med, 1))
rlf("lidR density (all classes) ...... : %s points/m²", fmt_n(dens_lidr, 1))
rlf("First returns ................... : %s (%s per m², ~pulse density)", fmt_n(n_first),
    fmt_n(n_first / a_med, 1))
rlf("Nominal mean spacing ............ : %s cm (1/sqrt of density)", fmt_n(100 / sqrt(dens_med), 1))
rlf("Points per cell (mean) .......... : 0.05 m = %s | 0.10 m = %s | 0.20 m = %s | 0.50 m = %s",
    fmt_n(dens_med * 0.05^2, 1), fmt_n(dens_med * 0.10^2, 1), fmt_n(dens_med * 0.20^2, 1),
    fmt_n(dens_med * 0.50^2, 1))
rl("Returns per pulse (no. of returns -> points, %):")
for (k in names(tab_ret)) rlf("   %s return(s): %s (%s%%)", k, fmt_n(tab_ret[[k]]), fmt_n(100 * tab_ret[[k]] / n0, 1))
rlf("Maximum returns observed ........ : %s", max(as.integer(names(tab_ret))))
rl("Original classification in the file (class -> points):")
for (k in names(tab_cls)) rlf("   class %s: %s", k, fmt_n(tab_cls[[k]]))

if (!NEED_DETECT) {   # PRODUCTS
  sec("4. AUTOMATIC OBJECT REMOVAL")
  rl("Not run: PRODUCTS = DSM only with REMOVE_OBJECTS_DSM_CHM = FALSE (the DSM keeps everything measured).")
} else {             # PRODUCTS (original section 4 below)
sec("4. AUTOMATIC OBJECT REMOVAL")
rlf("Audit mode (nothing removed) .... : %s", MODE_AUDIT)
rlf("Thinned cloud for detection ..... : %s points (voxel %s m)", fmt_n(n_thin), THIN_RES)
rlf("Wires ......... : %s candidate linear patches, %s accepted | %s points removed (%s%%) | %s m² of cells",
    fmt_n(n_wire_cand), fmt_n(n_wire_ok), fmt_n(n_drop_w), fmt_n(100 * n_drop_w / n1, 3), fmt_n(a_wire))
if (!is.null(corr_r))
  rlf("  Wire corridor: %s m² (lines extended %s m, half-width %s m) | %s suspended points removed",
      fmt_n(n_cel(corr_r) * CELL^2), WIRE_EXT_M, WIRE_CORR_M, fmt_n(n_drop_w2))
if (WIRE_GLOBAL)
  rlf("  Wires in the whole cloud: %s points (suspended voxels with >= %s m of empty space below, <= %s neighbours, >= %s m above ground, lines >= %s m)",
      fmt_n(n_fio_global), WIRE_GAP_GLOBAL, WIRE_NB_MAX, WIRE_H_MIN_GLOBAL, WIRE_GLOBAL_MIN_LEN)
if (WIRE_GLOBAL && WIRE_LIN)
  rlf("  Wire by the line test: %s voxels (>= %s m of empty space below, >= %s m above ground, aligned within %s m: >= %s cells, length >= %s m, width <= %s m)",
      fmt_n(n_fio_lin), WIRE_LIN_GAP, WIRE_LIN_H, WIRE_LIN_RADIUS, WIRE_LIN_N, WIRE_LIN_LEN, WIRE_LIN_WIDTH)
rlf("Roofs ......... : %s candidates, %s kept | %s points removed (%s%%) | %s m² (%s%% of the measured area)",
    fmt_n(n_roof_cand), fmt_n(n_roof_ok), fmt_n(n_drop_r), fmt_n(100 * n_drop_r / n1, 3),
    fmt_n(a_roof), fmt_n(100 * a_roof / a_med, 2))
rlf("Vehicles ...... : %s candidate patches, %s accepted + %s manual polygons | %s points removed (%s%%) | %s m² (%s%%)%s",
    fmt_n(n_vei_cand), fmt_n(n_vei_ok), fmt_n(n_pol_vei), fmt_n(n_drop_v), fmt_n(100 * n_drop_v / n1, 3),
    fmt_n(a_vei), fmt_n(100 * a_vei / a_med, 3), if (isTRUE(REMOVE_OBJECTS_DSM_CHM)) " | CHM = 0 under the vehicle" else " | removed from the DTM only")
if (!is.null(vei_lista) && nrow(vei_lista) > 0) {
  rl("  Vehicles detected (x, y; dimensions L x W; height):")
  for (k in seq_len(nrow(vei_lista)))
    rlf("    V#%s  x %s  y %s  |  %s x %s m  |  h %s m", vei_lista$id[k], fmt_n(vei_lista$x[k], 1), fmt_n(vei_lista$y[k], 1),
        fmt_n(vei_lista$L[k], 1), fmt_n(vei_lista$W[k], 1), fmt_n(vei_lista$hmax[k], 1))
}
if (REMOVE_OBJECTS) {
  rlf("Objects ....... : %s candidates, %s marked | %s points removed (%s%%) | %s m²",
      fmt_n(n_obj_cand), fmt_n(n_obj_ok), fmt_n(n_drop_o), fmt_n(100 * n_drop_o / n1, 3), fmt_n(a_obj))
} else rl("Objects ....... : off (REMOVE_OBJECTS = FALSE)")
rlf("Criteria with RGB colour ........ : %s (source: %s)", ifelse(USE_COLOR, "yes", "no"), COLOR_SOURCE)
rlf("Manual curation ................. : %s polygons always removed | %s protected | %s vehicles",
    fmt_n(n_pol_rem), fmt_n(n_pol_pro), fmt_n(n_pol_vei))
rlf("Internal holes filled ........... : %s of %s regions without data (up to %s m²)", fmt_n(n_holes),
    fmt_n(n_regioes_sem_dado), HOLE_MAX_AREA)
if (isTRUE(REMOVE_OBJECTS_DSM_CHM)) {   # text follows ROOF_AS_NA and VEH_CHM_ZERO (roofs are NA by default)
  rlf("DSM without wire points and with DSM = DTM under roofs and vehicles (masks + %s / %s m%s); CHM without wires, roofs (mask + %s m) %s, vehicles %s; see mask_removed_%sm.tif",
      ROOF_BUFFER_DSM_CHM, VEH_BUFFER_DSM, if (NEED_GROUND) "" else "; NOT applied: PRODUCTS = DSM only, no DTM", ROOF_BUFFER_DSM_CHM,
      if (ROOF_AS_NA) "as NA (ROOF_AS_NA = TRUE)" else sprintf("filled by a moving window of %s m (%s passes)", SMOOTH_WIN_M, SMOOTH_ITER),
      if (VEH_CHM_ZERO) "with CHM = 0 up to their top" else "with their points removed (CHM not set to 0)", TAG)
} else rlf("DSM and CHM keep wires, roofs and vehicles (REMOVE_OBJECTS_DSM_CHM = FALSE); removed areas in mask_removed_%sm.tif", TAG)
}                    # PRODUCTS (end of section 4)
tick("removal")

# ==============================================================================
# [9] DSM
# ==============================================================================
cat(">>> [6] DSM...\n")
gdal_opt <- c("COMPRESS=DEFLATE", "TILED=YES")
las_nw <- if (REMOVE_OBJECTS_DSM_CHM) filter_poi(las, !drop_w, !drop_o, !drop_v) else las   # ver REMOVE_OBJECTS_DSM_CHM
mds <- rasterize_canopy(las_nw, res = tpl, algorithm = p2r(na.fill = tin()))
mds <- mask(mds, foot)
if (WANT_DSM) writeRaster(mds, saida(sprintf("DSM_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)   # PRODUCTS
rm(las_nw); invisible(gc())

if (NEED_GROUND) {   # PRODUCTS: [10] to [12] need the ground classification (DTM and/or CHM requested)
# ==============================================================================
# [10] FINE CSF + DTM (smoothed where ground is sparse)
# ==============================================================================
cat(">>> [7] Fine CSF on the cleaned cloud and DTM...\n")
# Points removed as wire/roof/object/vehicle: candidates to return as ground (if they lie at ground
# level) and basis of the lost-ground diagnosis
sel_perd  <- las@data$drop_w | las@data$drop_r | las@data$drop_o | las@data$drop_v
perd_dt   <- las@data[sel_perd]
perd_tipo <- ifelse(perd_dt$drop_v, "vehicles", ifelse(perd_dt$drop_r, "roofs",
                                                       ifelse(perd_dt$drop_w, "wires", "objects")))
rm(sel_perd)
las <- filter_poi(las, !drop_w, !drop_r, !drop_o, !drop_v)
invisible(gc())
alg_csf <- csf(sloop_smooth = CSF_SLOOP_SMOOTH, class_threshold = CSF_THR_FINE,
               cloth_resolution = CSF_CLOTH_FINE, rigidness = CSF_RIGIDNESS_FINE, iterations = CSF_ITER)
n_ref <- integer(0); n_plano_tot <- integer(0); n_min_cel <- NA; n_ref_ruido <- integer(0); n_fosso <- integer(0); n_env <- integer(0); env_rm <- integer(0); n_barr <- 0L
rej_conf <- NA; rej_fundo <- NA
nz <- data.table(X = numeric(), Y = numeric(), Z = numeric(), ok = logical(), src = character(), up = numeric())
pool_dt <- NULL
if (!is.null(GROUND_MIN_CELL) && GROUND_MIN_CELL > 0) {
  # 1) Lower envelope: 1st and 2nd lowest point of each cell of GROUND_MIN_CELL m
  dt <- data.table(ix = as.integer(floor((las@data$X - bb[["xmin"]]) / GROUND_MIN_CELL)),
                   iy = as.integer(floor((las@data$Y - bb[["ymin"]]) / GROUND_MIN_CELL)),
                   Z = las@data$Z, i = seq_len(npoints(las)))
  setorder(dt, ix, iy, Z)
  dt[, rk := rowid(ix, iy)]
  E   <- dt[rk == 1L, .(ix, iy, i, z1 = Z)]
  seg <- dt[rk == 2L, .(ix, iy, z2 = Z)]
  E   <- merge(E, seg, by = c("ix", "iy"), all.x = TRUE)
  if (GROUND_BANK) { zx <- dt[, .(zmax = Z[.N], npt = .N), by = .(ix, iy)]; E <- merge(E, zx, by = c("ix", "iy")); rm(zx) }
  setkey(E, ix, iy)
  rm(dt, seg); invisible(gc())
  n_min_cel <- nrow(E)
  # 2) CSF on the lower envelope only
  sel <- logical(npoints(las)); sel[E$i] <- TRUE
  las@data$i_pt <- seq_len(npoints(las)); las@data$sel_baixo <- sel; rm(sel)
  low <- classify_ground(filter_poi(las, sel_baixo), alg_csf)
  g_i <- low@data$i_pt[low@data$Classification == LASGROUND]
  rm(low); invisible(gc())
  las@data$Classification <- rep(1L, npoints(las))
  las@data$Classification[g_i] <- LASGROUND
  cat(sprintf("    CSF on the lower envelope (%s points, 1 per cell of %s m): %s ground\n",
              format(n_min_cel, big.mark = ","), GROUND_MIN_CELL, format(length(g_i), big.mark = ",")))
  rm(g_i)
  
  # Points marked as noise by SOR: ground candidates ONLY if confirmed by neighbours (below)
  # Rescue pool: SOR noise and points removed as wire/roof/vehicle. They return as ground only if
  # they lie at ground level (up to "up" above the DTM) and are confirmed by neighbours.
  partes <- list(); src <- character(0)
  if (!is.null(las_ruido) && npoints(las_ruido) > 0) {
    partes[[length(partes) + 1]] <- las_ruido@data; src <- c(src, rep("SOR noise", npoints(las_ruido)))
  }
  if (nrow(perd_dt) > 0) {
    partes[[length(partes) + 1]] <- perd_dt; src <- c(src, paste("removed as", perd_tipo))
  }
  if (length(partes) > 0) {
    pool_dt <- rbindlist(partes, fill = TRUE, use.names = TRUE)
    up <- ifelse(src == "SOR noise", if (GROUND_RESCUE_NOISE) GROUND_REFINE_CORR else -Inf,
                 if (GROUND_RESCUE_OBJECTS) GROUND_OBJ_DZ_MAX else -Inf)
    nz <- data.table(X = pool_dt$X, Y = pool_dt$Y, Z = pool_dt$Z, ok = FALSE, src = src, up = up)
  }
  rm(partes, src); invisible(gc())
  nz[, `:=`(ix = as.integer(floor((X - bb[["xmin"]]) / GROUND_MIN_CELL)),
            iy = as.integer(floor((Y - bb[["ymin"]]) / GROUND_MIN_CELL)))]
  
  # TIN of the ground points only (+ rescued noise), lighter than the whole cloud
  solo_las <- function() {
    G <- filter_poi(las, Classification == LASGROUND)
    if (any(nz$ok)) {
      rr <- pool_dt[nz$ok]
      rr[, Classification := LASGROUND]
      G@data <- rbindlist(list(G@data, rr), fill = TRUE, use.names = TRUE)
      G <- las_update(G)
    }
    G
  }
  tin_solo <- function() rasterize_terrain(solo_las(), res = tpl, algorithm = tin())
  tan_decl <- function(m) {                    # tangent of the slope (DTM aggregated to ~1 m)
    sl <- terrain(aggregate(m, fact = max(1, round(1 / RES)), fun = "mean", na.rm = TRUE), "slope", unit = "radians")
    function(x, y) { v <- terra::extract(sl, cbind(x, y))[[1]]; v[is.na(v)] <- 0; pmin(tan(v), 3) }
  }
  # Confirmation: the 2nd lowest point of the same cell OR the lowest point of a neighbouring cell
  # (up to GROUND_REFINE_NB_RADIUS cells) lies within GROUND_REFINE_CORR + distance x tan(slope).
  # (an isolated noise point has nothing to confirm it; a ground point on a steep slope does)
  confirma <- function(cix, ciy, z, tb, z_mesma) {
    ok <- !is.na(z_mesma) & abs(z_mesma - z) <= GROUND_REFINE_CORR
    rv <- GROUND_REFINE_NB_RADIUS
    if (GROUND_REFINE_NB) for (dx in -rv:rv) for (dy in -rv:rv) {
      if (dx == 0 && dy == 0) next
      q  <- data.table(ix = cix + dx, iy = ciy + dy)
      zn <- E[q, z1, on = c("ix", "iy")]
      d  <- GROUND_MIN_CELL * sqrt(dx^2 + dy^2)
      ok <- ok | (!is.na(zn) & abs(zn - z) <= GROUND_REFINE_CORR + d * tb)
    }
    ok
  }
  lim_fundo <- function(tb) pmin(GROUND_REFINE_MAX * (1 + tb), GROUND_REFINE_MAX_LIM)
  # Confirmation at a larger scale: other candidates within GROUND_PLANE_RADIUS m on the same inclined surface
  # (height difference predicted by the 1 m DTM slope). Isolated noise has no 2 coherent partners.
  confirma_plano <- function(x, y, z, m) {
    m1 <- aggregate(m, fact = max(1, round(1 / RES)), fun = "mean", na.rm = TRUE)
    sl <- terra::extract(terrain(m1, "slope", unit = "radians"), cbind(x, y))[[1]]
    as <- terra::extract(terrain(m1, "aspect", unit = "radians"), cbind(x, y))[[1]]
    sl[is.na(sl)] <- 0; as[is.na(as)] <- 0
    tg <- tan(pmin(sl, 1.25))
    Rr <- GROUND_PLANE_RADIUS
    d <- data.table(id = seq_along(x), x = x, y = y, z = z, gx = -tg * sin(as), gy = -tg * cos(as),
                    ix = as.integer(floor(x / Rr)), iy = as.integer(floor(y / Rr)))
    cnt <- integer(length(x))
    for (ddx in -1:1) for (ddy in -1:1) {
      q  <- copy(d)[, `:=`(ix = ix + ddx, iy = iy + ddy)]
      pr <- d[q, on = c("ix", "iy"), nomatch = NULL, allow.cartesian = TRUE,
              .(id = i.id, id2 = x.id, dxy = sqrt((x.x - i.x)^2 + (x.y - i.y)^2),
                res = (x.z - i.z) - (i.gx * (x.x - i.x) + i.gy * (x.y - i.y)))]
      pr <- pr[id != id2 & dxy <= Rr & abs(res) <= GROUND_REFINE_CORR + 0.1 * dxy]
      if (nrow(pr) > 0) { tt <- pr[, .N, by = id]; cnt[tt$id] <- cnt[tt$id] + tt$N }
    }
    cnt >= GROUND_PLANE_MIN
  }
  
  # 3) Downward refinement (depth limit and tolerance grow with slope)
  for (it in seq_len(GROUND_REFINE_ITER)) {
    mdt_it <- tin_solo(); tb_f <- tan_decl(mdt_it)
    ca <- E[las@data$Classification[i] != LASGROUND]
    xa <- las@data$X[ca$i]; ya <- las@data$Y[ca$i]
    m_a <- terra::extract(mdt_it, cbind(xa, ya), method = "bilinear")[[1]]
    tb  <- tb_f(xa, ya); dz <- ca$z1 - m_a
    abaixo <- !is.na(dz) & dz < -GROUND_REFINE_TOL
    pre    <- abaixo & dz > -lim_fundo(tb)
    conf   <- confirma(ca$ix[pre], ca$iy[pre], ca$z1[pre], tb[pre], ca$z2[pre])
    n_plano <- 0L
    if (GROUND_PLANE_LOCAL && sum(!conf) >= 3) {
      rj  <- which(pre)[!conf]
      ok2 <- tryCatch(confirma_plano(xa[rj], ya[rj], ca$z1[rj], mdt_it),
                      error = function(e) { cat("    [WARNING] plane confirmation failed:", conditionMessage(e), "\n"); rep(FALSE, length(rj)) })
      n_plano <- sum(ok2)
      conf[!conf] <- ok2
    }
    n_plano_tot <- c(n_plano_tot, n_plano)
    novos  <- ca$i[pre][conf]
    rej_fundo <- sum(abaixo & !pre); rej_conf <- sum(!conf)
    las@data$Classification[novos] <- LASGROUND
    n_ref <- c(n_ref, length(novos))
    n_rz <- 0L
    if (nrow(nz) > 0 && any(is.finite(nz$up))) {   # SOR noise / removed objects at ground level
      cb  <- which(!nz$ok)
      m_b <- terra::extract(mdt_it, cbind(nz$X[cb], nz$Y[cb]), method = "bilinear")[[1]]
      tbb <- tb_f(nz$X[cb], nz$Y[cb]); dzb <- nz$Z[cb] - m_b
      preb <- !is.na(dzb) & dzb < nz$up[cb] & dzb > -lim_fundo(tbb)
      if (any(preb)) {
        z_m  <- E[data.table(ix = nz$ix[cb][preb], iy = nz$iy[cb][preb]), z1, on = c("ix", "iy")]
        cfb  <- confirma(nz$ix[cb][preb], nz$iy[cb][preb], nz$Z[cb][preb], tbb[preb], z_m)
        nz$ok[cb[preb][cfb]] <- TRUE
        n_rz <- sum(cfb)
      }
    }
    n_ref_ruido <- c(n_ref_ruido, n_rz)
    cat(sprintf("    Refinement %d: +%s ground points (%s by the local plane) | +%s rescued (noise/objects) | rejected: %s without confirmation, %s too deep\n",
                it, format(length(novos), big.mark = ","), format(n_plano, big.mark = ","), format(n_rz, big.mark = ","),
                format(rej_conf, big.mark = ","), format(rej_fundo, big.mark = ",")))
    rm(mdt_it, ca, xa, ya, m_a, tb, dz, abaixo, pre, conf, novos); invisible(gc())
    if (length(n_ref) > 0 && tail(n_ref, 1) + n_rz < 100) break
  }
  
  # 3b) Lower envelope: ground "rising" over dense low vegetation on slopes returns to non-ground
  if (GROUND_ENVELOPE) for (it in seq_len(GROUND_ENV_ITER)) {
    n_e <- tryCatch({
      mdt_it <- tin_solo()
      m3  <- aggregate(mdt_it, fact = max(1, round(GROUND_ENV_SCALE / RES)), fun = "mean", na.rm = TRUE)
      slr <- terrain(m3, "slope", unit = "radians"); asr <- terrain(m3, "aspect", unit = "radians")
      cs  <- GROUND_ENV_CELL; x0 <- bb[["xmin"]]; y0 <- bb[["ymin"]]
      gi  <- which(las@data$Classification == LASGROUND)
      bi  <- if (any(nz$ok)) which(nz$ok) else integer(0)
      G <- data.table(src = c(rep(1L, length(gi)), rep(2L, length(bi))), id = c(gi, bi),
                      x = c(las@data$X[gi], nz$X[bi]), y = c(las@data$Y[gi], nz$Y[bi]), z = c(las@data$Z[gi], nz$Z[bi]))
      G[, `:=`(cx = as.integer(floor((x - x0) / cs)), cy = as.integer(floor((y - y0) / cs)))]
      S <- G[G[, .I[which.min(z)], by = .(cx, cy)]$V1, .(cx, cy, xs = x, ys = y, zs = z)]   # supports
      setkey(S, cx, cy)
      # vegetated cells: a point (any class) >= VEG_H above the cell ground, or green colour
      A <- data.table(cx = as.integer(floor((las@data$X - x0) / cs)), cy = as.integer(floor((las@data$Y - y0) / cs)),
                      z = las@data$Z)
      V <- A[, .(zmax = max(z)), by = .(cx, cy)]
      if (USE_COLOR && tem_rgb) {
        A[, gcc := las@data$G / (las@data$R + las@data$G + las@data$B + 1)]
        V <- merge(V, A[, .(gcc = mean(gcc)), by = .(cx, cy)], by = c("cx", "cy"))
      } else V[, gcc := NA_real_]
      rm(A)
      C <- merge(S[, .(cx, cy, zmin = zs)], V, by = c("cx", "cy"))
      C <- C[(zmax - zmin) >= GROUND_ENV_VEG_H | (!is.na(gcc) & gcc >= GROUND_ENV_GCC)]
      C[, `:=`(xc = x0 + (cx + 0.5) * cs, yc = y0 + (cy + 0.5) * cs)]
      sl <- terra::extract(slr, cbind(C$xc, C$yc))[[1]]; as_ <- terra::extract(asr, cbind(C$xc, C$yc))[[1]]
      sl[is.na(sl)] <- 0; as_[is.na(as_)] <- 0
      tg <- tan(pmin(sl, 1.25)); C[, `:=`(gx = -tg * sin(as_), gy = -tg * cos(as_))]
      # 2nd lowest "ceiling" = projection of the support + tolerance (>= GROUND_ENV_MIN supports below)
      m1 <- rep(Inf, nrow(C)); m2 <- rep(Inf, nrow(C)); na_ <- integer(nrow(C)); mp <- rep(Inf, nrow(C))
      mup <- rep(Inf, nrow(C)); mdn <- rep(Inf, nrow(C))      # lowest ceiling among upslope / downslope supports
      rc <- ceiling(GROUND_ENV_RADIUS / cs)
      for (dx in -rc:rc) for (dy in -rc:rc) {
        if (sqrt(dx^2 + dy^2) * cs > GROUND_ENV_RADIUS + cs / 2) next
        q  <- S[data.table(cx = C$cx + dx, cy = C$cy + dy), on = c("cx", "cy")]
        dd <- sqrt((q$xs - C$xc)^2 + (q$ys - C$yc)^2)
        tt <- q$zs + C$gx * (C$xc - q$xs) + C$gy * (C$yc - q$ys) + GROUND_ENV_DZ + GROUND_ENV_TOL_D * dd
        ok <- !is.na(tt)
        tt[!ok] <- Inf; na_ <- na_ + ok
        m2 <- pmin(m2, pmax(m1, tt)); m1 <- pmin(m1, tt)
        perto <- ok & dd <= GROUND_ENV_NEAR
        mp[perto] <- pmin(mp[perto], tt[perto])
        acima_enc <- (q$xs - C$xc) * C$gx + (q$ys - C$yc) * C$gy > 0   # support upslope of the cell
        u_ <- ok & acima_enc; d_ <- ok & !acima_enc
        mup[u_] <- pmin(mup[u_], tt[u_]); mdn[d_] <- pmin(mdn[d_], tt[d_])
      }
      teto <- if (GROUND_ENV_MIN <= 1) m1 else m2
      teto <- pmax(teto, mp)   # also above a NEARBY support (GROUND_ENV_NEAR; Inf = no effect)
      if (GROUND_ENV_TWO_SIDES) {
        # a shrub on a slope has lower ground on BOTH sides (upslope and downslope); the shoulder of a cut slope
        # only has lower ground downslope -> kept. On nearly flat terrain the test does not apply.
        # Only applies when there IS support on both sides: without support on one side (common inside a dense
        # shrub) the normal rule applies. (Before, a side without support = Inf protected the point.)
        inc  <- sqrt(C$gx^2 + C$gy^2) >= tan(GROUND_ENV_TWO_SLOPE * pi / 180)
        dois <- inc & is.finite(mup) & is.finite(mdn)
        teto <- ifelse(dois, pmax(teto, mup, mdn), teto)
        cat(sprintf("    Envelope (two sides): %s sloping vegetated cells with support on both sides; %s on one side only (normal rule)\n",
                    format(sum(dois), big.mark = ","), format(sum(inc & !dois), big.mark = ",")))
      }
      C[, teto := ifelse(na_ >= GROUND_ENV_MIN + 1, teto, Inf)]
      G <- merge(G, C[, .(cx, cy, xc, yc, gx, gy, teto)], by = c("cx", "cy"))
      G <- G[is.finite(teto) & z > teto + gx * (x - xc) + gy * (y - yc)]
      las@data$Classification[G[src == 1L, id]] <- 1L
      env_rm <- c(env_rm, G[src == 1L, id])
      if (any(G$src == 2L)) nz$ok[G[src == 2L, id]] <- FALSE
      nrow(G)
    }, error = function(e) { cat("    [WARNING] envelope filter failed:", conditionMessage(e), "\n"); 0L })
    n_env <- c(n_env, n_e)
    cat(sprintf("    Lower envelope %d: %s ground points above the projected ground (low vegetation) returned to non-ground\n",
                it, format(n_e, big.mark = ",")))
    invisible(gc())
    if (n_e < 100) break
  }
  
  # 3c) Bare bank: ground cut off at the edge of steep banks without vegetation becomes ground again
  if (GROUND_BANK) tryCatch({
    mdt_it <- tin_solo()
    sl1 <- terrain(aggregate(mdt_it, fact = max(1, round(1 / RES)), fun = "mean", na.rm = TRUE), "slope", unit = "degrees")
    ng  <- E[las@data$Classification[i] != LASGROUND & !(i %in% env_rm)]
    xa  <- las@data$X[ng$i]; ya <- las@data$Y[ng$i]
    dz  <- ng$z1 - terra::extract(mdt_it, cbind(xa, ya), method = "bilinear")[[1]]
    slv <- terra::extract(sl1, cbind(xa, ya))[[1]]
    nu  <- (ng$zmax - ng$z1) < GROUND_ENV_VEG_H & ng$npt >= BANK_MIN_PTS   # nothing high above and a dense surface
    if (USE_COLOR && tem_rgb) {
      gcc_ <- las@data$G[ng$i] / (las@data$R[ng$i] + las@data$G[ng$i] + las@data$B[ng$i] + 1)
      nu <- nu & gcc_ < GROUND_ENV_GCC                                # and not green
    }
    cand <- !is.na(dz) & !is.na(slv) & slv >= BANK_SLOPE & dz > BANK_DZ_MIN & dz <= BANK_DZ_MAX & nu
    Cd <- ng[cand, .(ix, iy, i, z1)]
    rm(ng, xa, ya, dz, slv, nu, cand, mdt_it, sl1)
    if (nrow(Cd) > 0) {
      front <- E[las@data$Classification[i] == LASGROUND, .(ix, iy, zs = z1)]; setkey(front, ix, iy)
      aceito <- rep(FALSE, nrow(Cd)); tg80 <- tan(80 * pi / 180)
      for (g in seq_len(BANK_ITER)) {                              # growing from the accepted ground
        ok <- rep(FALSE, nrow(Cd))
        for (dx in -BANK_NB:BANK_NB) for (dy in -BANK_NB:BANK_NB) {
          if (dx == 0 && dy == 0) next
          zn <- front[data.table(ix = Cd$ix + dx, iy = Cd$iy + dy), zs, on = c("ix", "iy")]
          d  <- GROUND_MIN_CELL * sqrt(dx^2 + dy^2)
          ok <- ok | (!is.na(zn) & abs(Cd$z1 - zn) <= GROUND_REFINE_CORR + d * tg80)
        }
        novo <- ok & !aceito
        if (!any(novo)) break
        aceito <- aceito | novo
        front <- Cd[novo, .(ix, iy, zs = z1)]; setkey(front, ix, iy)
      }
      las@data$Classification[Cd$i[aceito]] <- LASGROUND
      n_barr <- sum(aceito)
    }
    cat(sprintf("    Bare bank: %s candidates | %s points became ground again (slope >= %s°, up to %s m above the DTM, no vegetation)\n",
                format(nrow(Cd), big.mark = ","), format(n_barr, big.mark = ","), BANK_SLOPE, BANK_DZ_MAX))
    rm(Cd); invisible(gc())
  }, error = function(e) cat("    [WARNING] bank rescue failed:", conditionMessage(e), "\n"))
  
  # 4) Pit filter: a ground point inside a small CLOSED depression (the whole ring of radius
  #    GROUND_PIT_RADIUS around it lies > GROUND_PIT_DZ above it) returns to non-ground. Channels and valleys
  #    are not affected: the ring crosses the channel downstream, at a lower point.
  sh <- function(M, dr, dc) {                   # out[r, c] = M[r + dr, c + dc]
    nr <- nrow(M); nc <- ncol(M); out <- matrix(NA_real_, nr, nc)
    r <- max(1, 1 - dr):min(nr, nr - dr); cc <- max(1, 1 - dc):min(nc, nc - dc)
    out[r, cc] <- M[r + dr, cc + dc]; out
  }
  anel_min <- function(M, rc) {
    o  <- expand.grid(dr = -(rc + 1):(rc + 1), dc = -(rc + 1):(rc + 1))
    dd <- sqrt(o$dr^2 + o$dc^2); o <- o[dd >= rc - 0.5 & dd < rc + 1, ]
    out <- matrix(Inf, nrow(M), ncol(M))
    for (k in seq_len(nrow(o))) { s <- sh(M, o$dr[k], o$dc[k]); s[is.na(s)] <- -Inf; out <- pmin(out, s) }
    out
  }
  for (it in seq_len(GROUND_PIT_ITER)) {
    mdt_it <- tin_solo()
    M <- as.matrix(mdt_it, wide = TRUE)
    teto <- matrix(-Inf, nrow(M), ncol(M))
    for (R in GROUND_PIT_RADIUS) teto <- pmax(teto, anel_min(M, max(1, round(R / RES))))
    gi <- which(las@data$Classification == LASGROUND)
    rr <- rowFromY(mdt_it, las@data$Y[gi]); cc <- colFromX(mdt_it, las@data$X[gi])
    ok_rc <- !is.na(rr) & !is.na(cc)
    tt <- rep(-Inf, length(gi)); tt[ok_rc] <- teto[cbind(rr[ok_rc], cc[ok_rc])]
    tira <- gi[las@data$Z[gi] < tt - GROUND_PIT_DZ]
    las@data$Classification[tira] <- 1L
    n_tira <- length(tira)
    if (any(nz$ok)) {
      bi <- which(nz$ok)
      rr <- rowFromY(mdt_it, nz$Y[bi]); cc <- colFromX(mdt_it, nz$X[bi])
      ok_rc <- !is.na(rr) & !is.na(cc)
      tt <- rep(-Inf, length(bi)); tt[ok_rc] <- teto[cbind(rr[ok_rc], cc[ok_rc])]
      fora_b <- bi[nz$Z[bi] < tt - GROUND_PIT_DZ]
      nz$ok[fora_b] <- FALSE; n_tira <- n_tira + length(fora_b)
    }
    n_fosso <- c(n_fosso, n_tira)
    cat(sprintf("    Pit filter %d: %s ground points in small closed depressions returned to non-ground\n",
                it, format(n_tira, big.mark = ",")))
    rm(mdt_it, M, teto, gi, rr, cc, ok_rc, tt, tira); invisible(gc())
    if (n_tira == 0) break
  }
  
  # 5) Rescued noise enters the cloud (as ground) for the DTM and the normalization
  if (any(nz$ok)) {
    rr <- pool_dt[nz$ok]; rr[, Classification := LASGROUND]
    for (cl in intersect(c("drop_w", "drop_r", "drop_o", "drop_v"), names(rr))) set(rr, j = cl, value = FALSE)
    las@data <- rbindlist(list(las@data, rr), fill = TRUE, use.names = TRUE)
    las <- las_update(las)
    rm(rr); invisible(gc())
  }
  rm(E); invisible(gc())
} else {
  las <- classify_ground(las, alg_csf)
}
n_resgate <- sum(nz$ok)
rm(las_ruido); invisible(gc())
n_limpa  <- npoints(las)
n_solo_p <- sum(las$Classification == LASGROUND)
cat(sprintf("    Ground: %.1f%% of the points\n", 100 * n_solo_p / n_limpa))

# ---- Bumps on smooth terrain: a small object that entered the ground class (car/motorbike on a road) ----
# Provisional DTM - morphological opening of BUMP_WIN_M m. A small, compact, steep-edged patch on flat, smooth
# surrounding terrain (road, yard, lawn) is an object: its points leave the ground class and the cell joins
# the vehicle mask (CHM 0 up to the top). A boulder in the deposit is kept (rough ring).
n_sal <- 0L; n_sal_pts <- 0L; sal_tab <- NULL
if (BUMP_ON) tryCatch({
  m0 <- rasterize_terrain(las, res = tpl, algorithm = tin())
  k  <- 2 * max(1, round(BUMP_WIN_M / RES / 2)) + 1
  op <- focal(focal(m0, w = k, fun = "min", na.rm = TRUE), w = k, fun = "max", na.rm = TRUE)
  th <- m0 - op
  b  <- ifel(th > BUMP_DZ, 1, NA)
  if (!is.null(roof_t)) b <- mask(b, roof_t, inverse = TRUE)
  if (n_cel(b) > 0) {
    pa  <- patches(b, directions = 8)
    cc  <- which(!is.na(values(pa, mat = FALSE)))
    xy  <- xyFromCell(pa, cc)
    sl0 <- terrain(m0, "slope", unit = "degrees")
    pt  <- data.table(pid = values(pa, mat = FALSE)[cc], x = xy[, 1], y = xy[, 2],
                      th = values(th, mat = FALSE)[cc], sl = values(sl0, mat = FALSE)[cc])[
                        , .(n = .N, diag = sqrt(diff(range(x))^2 + diff(range(y))^2) + RES, hmax = max(th),
                            borda = as.numeric(quantile(sl, 0.9, na.rm = TRUE)), x = round(mean(x), 1), y = round(mean(y), 1)), by = pid]
    pt[, area_m2 := n * RES^2]
    pt <- pt[area_m2 >= BUMP_AREA_MIN & area_m2 <= BUMP_AREA_MAX & diag <= BUMP_DIAG_MAX &
               area_m2 / diag^2 >= BUMP_COMPACT & hmax >= BUMP_H_MIN & borda >= BUMP_EDGE_MIN]
    if (nrow(pt) > 0) {
      pol <- as.polygons(ifel(pa %in% pt$pid, pa, NA)); names(pol)[1] <- "pid"
      rug <- abs(m0 - focal(m0, w = 5, fun = "median", na.rm = TRUE))
      slo <- terrain(op, "slope", unit = "degrees")
      pt  <- merge(pt, data.table(pid = pol$pid, rug_anel = anel_quantil(rug, pol, BUMP_RING, 0.5),
                                  decl = anel_quantil(slo, pol, BUMP_RING, 0.5)), by = "pid")
      pt[, keep := ok_(rug_anel <= BUMP_ROUGH_MAX & decl <= BUMP_SLOPE_MAX)]
      sal_tab <- pt
      ok <- pt[keep == TRUE]
      if (nrow(ok) > 0) {
        topo_r <- classify(pa, cbind(ok$pid, pmax(ok$hmax, VEH_H_MAX) + VEH_MARGIN_TOP), others = NA)   # whole car (the opening underestimates the height)
        topo_r <- focal(topo_r, w = 3, fun = "max", na.rm = TRUE)          # 1-cell margin
        junta  <- function(m, nova) {                                     # masks on the same grid
          if (is.null(m)) return(nova)
          if (!compareGeom(m, nova, stopOnError = FALSE)) nova <- resample(nova, m, method = "near")
          cover(m, nova)
        }
        vei_t  <- junta(vei_t, topo_r)                                    # masks first, points afterwards
        rem_t  <- junta(rem_t, binario(topo_r))
        excl_t <- junta(excl_t, binario(topo_r))
        gi  <- which(las@data$Classification == LASGROUND)
        xyg <- cbind(las@data$X[gi], las@data$Y[gi])
        inm <- !is.na(terra::extract(topo_r, xyg)[[1]])
        if (any(inm)) {
          zo   <- terra::extract(op, xyg[inm, , drop = FALSE], method = "bilinear")[[1]]
          tira <- gi[inm][!is.na(zo) & (las@data$Z[gi[inm]] - zo) > BUMP_DZ / 2]
          las@data$Classification[tira] <- 1L
          n_sal_pts <- length(tira)
        }
        n_sal <- nrow(ok)
        rm(topo_r, gi, xyg, inm)
      }
      write_csv_en(sal_tab, saida("bumps_removed.csv"), row.names = FALSE)
      rm(pol, rug, slo)
    }
    rm(pa, cc, xy, sl0)
  }
  cat(sprintf("    Bumps on smooth terrain (object in the ground class): %d candidates, %d removed (%s ground points -> non-ground)\n",
              if (is.null(sal_tab)) 0L else nrow(sal_tab), n_sal, format(n_sal_pts, big.mark = ",")))
  rm(m0, op, th, b); invisible(gc())
}, error = function(e) cat("    [WARNING] bump filter failed:", conditionMessage(e), "\n"))

mdt <- rasterize_terrain(las, res = tpl, algorithm = tin())

# ---- Diagnosis: where are there still points at ground level outside the ground class? ----
# "at ground" = up to 0.3 m above / 0.5 m below the final DTM; "below" = more than 0.1 m below the DTM
diag_solo <- tryCatch({
  conta <- function(x, y, z, nome) {
    if (length(z) == 0) return(data.frame(origem = nome, pontos = 0, no_chao = 0, abaixo_mdt = 0))
    m <- terra::extract(mdt, cbind(x, y), method = "bilinear")[[1]]; d <- z - m
    data.frame(origem = nome, pontos = length(z), no_chao = sum(d > -0.5 & d < 0.3, na.rm = TRUE),
               abaixo_mdt = sum(d < -0.1, na.rm = TRUE))
  }
  out <- list()
  for (tp in unique(nz$src)) {
    k <- nz$src == tp & !nz$ok
    out[[length(out) + 1]] <- conta(nz$X[k], nz$Y[k], nz$Z[k], paste0(tp, " (not rescued)"))
  }
  ng <- las@data$Classification != LASGROUND
  out[[length(out) + 1]] <- conta(las@data$X[ng], las@data$Y[ng], las@data$Z[ng], "cleaned cloud, non-ground")
  do.call(rbind, out)
}, error = function(e) { cat("    [WARNING] ground diagnosis failed:", conditionMessage(e), "\n"); NULL })
if (!is.null(diag_solo)) {
  cat("    Points outside the ground class, relative to the final DTM:\n")
  print(en_df(diag_solo), row.names = FALSE)
}
tab_resgate <- if (nrow(nz) > 0) nz[, .(pontos = .N, resgatados = sum(ok)), by = .(origem = src)] else NULL
# wire/roof/vehicle/object points kept to return to the CHM (REMOVE_OBJECTS_DSM_CHM = FALSE)
pts_obj <- if (!REMOVE_OBJECTS_DSM_CHM && nrow(perd_dt) > 0) perd_dt else NULL
rm(perd_dt, nz, pool_dt); invisible(gc())
mdt <- mask(mdt, foot)

solo   <- filter_poi(las, Classification == LASGROUND)
n_solo <- mask(rasterize_density(solo, res = tpl) * RES^2, foot)
rm(solo); invisible(gc())
dist_g  <- suppressWarnings(mask(distance(ifel(n_solo >= 0.5, 1, NA)), foot))   # "pixels not square" warning: harmless
esparso <- ifel(!is.na(foot) & dist_g > D_SPARSE, 1, NA)
pct_cel_solo <- 100 * global(n_solo >= 0.5, "mean", na.rm = TRUE)[[1]]
pct_d <- sapply(c(0.5, 1, 2), function(l) 100 * global(dist_g > l, "mean", na.rm = TRUE)[[1]])
pct_esp <- 100 * n_cel(esparso) / n_cel(foot)
cat(sprintf("    Measured ground: %.1f%% of the %s m cells | area >0.5/1/2 m from ground: %.1f/%.1f/%.1f%%\n",
            pct_cel_solo, RES_TXT, pct_d[1], pct_d[2], pct_d[3]))
cat(sprintf("    DTM: %.1f%% of the measured area has ground more than %.2f m away%s\n", pct_esp, D_SPARSE,
            if (USE_DTM_SMOOTH) " -> smoothed" else " (pure TIN, no smoothing)"))
if (USE_DTM_SMOOTH) mdt <- suavizar_em(mdt, esparso, SMOOTH_DTM_WIN_M, SMOOTH_DTM_ITER)
pct_sg <- 0
if (DTM_SMOOTH_SPARSE) tryCatch({
  # 2D Savitzky-Golay: value at the centre of the 2nd-degree polynomial fitted by least squares in the window
  sg_suav <- function(r, raio_m) focal(r, w = sg_nucleo(raio_m, res(r)[1]), fun = "sum", na.rm = FALSE)
  rampa   <- function(d, ini, fim) clamp((d - ini) / (fim - ini), 0, 1, values = TRUE)
  # (1) where there is measured ground: TIN noise, change limited to +-SG_FINE_LIM (measured steps are kept)
  if (SG_FINE) {
    sgf <- sg_suav(mdt, SG_FINE_RADIUS_M)
    mdt <- ifel(is.na(sgf), mdt, mdt + clamp(sgf - mdt, -SG_FINE_LIM, SG_FINE_LIM, values = TRUE))
    rm(sgf)
  }
  # (2) missing ground: polynomial of SG_RADIUS_M m; (3) large gap: polynomial of SG_LARGE_RADIUS_M m
  sg <- sg_suav(mdt, SG_RADIUS_M)
  wg <- rampa(dist_g, SG_DIST_START, SG_DIST_END)
  mdt <- ifel(is.na(sg) | is.na(wg), mdt, mdt + wg * (sg - mdt))
  pct_sg <- 100 * global(wg > 0, "mean", na.rm = TRUE)[[1]]
  sgG <- sg_suav(mdt, SG_LARGE_RADIUS_M)
  wG  <- rampa(dist_g, SG_LARGE_START, SG_LARGE_END)
  mdt <- ifel(is.na(sgG) | is.na(wG), mdt, mdt + wG * (sgG - mdt))
  pct_sgG <- 100 * global(wG > 0, "mean", na.rm = TRUE)[[1]]
  cat(sprintf("    Smoothed DTM (2D Savitzky-Golay): noise +-%.2f m where there is ground%s | radius %s m where ground is missing (%.1f%% of the area) | radius %s m in gaps > %s m (%.1f%%)\n",
              SG_FINE_LIM, if (SG_FINE) "" else " (off)", SG_RADIUS_M, pct_sg, SG_LARGE_RADIUS_M, SG_LARGE_START, pct_sgG))
  rm(sg, wg, sgG, wG)
}, error = function(e) cat("    [WARNING] DTM smoothing failed:", conditionMessage(e), "\n"))
mdt <- suavizar_em(mdt, roof_t)
mdt <- mask(mdt, foot)
# The ground cannot lie above the surface (DSM). The moving window on steep slopes/ditches
# sometimes "raises" the DTM above the DSM; there the DTM becomes the DSM itself.
pct_inv_bruto <- 100 * global((mdt - mds) > 0.2, "mean", na.rm = TRUE)[[1]]   # T3: measured BEFORE the cut
acima_mds <- ifel(!is.na(mdt) & !is.na(mds) & mdt > mds, 1, NA)
pct_mdt_corr <- 100 * n_cel(acima_mds) / n_cel(foot)
if (DSM_RISES_TO_DTM) {
  # the DSM (highest point of the cell) sometimes does not "see" the ground on steep slopes; the terrain is not
  # lowered (lowering creates false pits in the DTM): the DSM is raised to the DTM (CHM = 0 there)
  mds <- ifel(!is.na(acima_mds), mdt, mds)
  if (WANT_DSM) writeRaster(mds, saida(sprintf("DSM_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)   # PRODUCTS
  cat(sprintf("    DSM raised to the DTM in %.2f%% of the measured area (DTM above DSM)\n", pct_mdt_corr))
} else {
  mdt <- ifel(!is.na(acima_mds), mds, mdt)
  cat(sprintf("    DTM above DSM corrected in %.2f%% of the measured area\n", pct_mdt_corr))
}
rm(acima_mds)
# REMOVE_OBJECTS_DSM_CHM: DSM = DTM under roofs (+ ROOF_BUFFER_DSM_CHM) and vehicles (+ VEH_BUFFER_DSM). Only the
# DSM changes here (the DTM is final above); the widened roof mask is also used for the CHM in [11].
roof_buf_t <- NULL; a_obj_dsm <- 0
if (isTRUE(REMOVE_OBJECTS_DSM_CHM)) tryCatch({
  alarga_ <- function(m, d) if (is.null(m) || n_cel(m) == 0) NULL else
    focal(binario(m), w = 2 * ceiling(d / RES) + 1, fun = "max", na.rm = TRUE)
  roof_buf_t <- alarga_(roof_t, ROOF_BUFFER_DSM_CHM)
  vei_buf_   <- alarga_(vei_t, VEH_BUFFER_DSM)
  sob_ <- NULL
  for (m in list(roof_buf_t, vei_buf_)) if (!is.null(m)) sob_ <- if (is.null(sob_)) m else cover(sob_, m)
  if (!is.null(sob_)) {
    sob_ <- mask(sob_, foot)
    mds  <- ifel(!is.na(sob_) & !is.na(mdt), mdt, mds)
    if (WANT_DSM) writeRaster(mds, saida(sprintf("DSM_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)
    rem_t <- if (is.null(rem_t)) sob_ else cover(rem_t, sob_)                     # mask_removed shows it
    if (!is.null(roof_buf_t)) rem_suav <- if (is.null(rem_suav)) roof_buf_t else cover(rem_suav, roof_buf_t)
    a_obj_dsm <- n_cel(sob_) * RES^2
    cat(sprintf("    DSM = DTM under roofs and vehicles (masks widened %s / %s m): %.0f m²\n",
                ROOF_BUFFER_DSM_CHM, VEH_BUFFER_DSM, a_obj_dsm))
  }
  rm(vei_buf_, sob_)
}, error = function(e) cat("    [WARNING] DSM under roofs/vehicles not changed:", conditionMessage(e), "\n"))
# Quality control (T12): DTM vs. the 2nd lowest return of each cell (robust to 1 noise point).
# DTM above a measured return = "floating" ground (the ground classification lost points).
# The DTM is compared at the POSITION of the 2nd lowest point (bilinear), not at the cell centre: on slopes,
# comparing at the centre creates a false "floating" of up to half a cell x slope (~0.07 m at 35°), larger
# the denser the cloud. qc_fl = DTM at the point - Z of the point.
qc_fl <- tryCatch({
  f_z2 <- function(X, Y, Z) {                      # lidR requires ~f(...) (does not accept ~{ ... })
    n <- length(Z)
    if (n >= 3) { k <- order(Z)[2]; list(z2 = Z[k], x2 = X[k], y2 = Y[k]) }
    else list(z2 = NA_real_, x2 = NA_real_, y2 = NA_real_)
  }
  pq <- pixel_metrics(las, ~f_z2(X, Y, Z), res = tpl)
  if (!compareGeom(pq, mdt, stopOnError = FALSE)) pq <- resample(pq, mdt, method = "near")
  vq <- values(pq, mat = TRUE); okq <- is.finite(vq[, "x2"])
  mp <- rep(NA_real_, nrow(vq))
  mp[okq] <- terra::extract(mdt, vq[okq, c("x2", "y2"), drop = FALSE], method = "bilinear")[[1]]
  mc <- values(mdt, mat = FALSE); mp[is.na(mp)] <- mc[is.na(mp)]
  r_ <- setValues(rast(mdt), mp - vq[, "z2"]); rm(pq, vq, mp, mc); r_
}, error = function(e) { cat("    [WARNING] DTM QC failed:", conditionMessage(e), "\n"); NULL })
qc_acima <- if (!is.null(qc_fl)) 100 * global(qc_fl > TOL_DTM_POINT, "mean", na.rm = TRUE)[[1]] else NA
cat(sprintf("    QC: DTM above the 2nd lowest return + %.2f m in %.1f%% of the cells\n", TOL_DTM_POINT, qc_acima))
if (WANT_DTM) writeRaster(mdt, saida(sprintf("DTM_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)   # PRODUCTS
# DTM at coarser resolutions (mean): slope, curvatures, TWI/SPI at 0.20 m become noise
mdt_extra_ok <- character()
for (r_ in if (WANT_DTM) DTM_RES_EXTRA[DTM_RES_EXTRA > RES] else numeric(0)) tryCatch({   # PRODUCTS
  f_ <- round(r_ / RES)
  if (abs(f_ * RES - r_) > 1e-6) stop("resolution ", r_, " is not a multiple of ", RES)
  m_ <- aggregate(mdt, fact = f_, fun = "mean", na.rm = TRUE)
  writeRaster(m_, saida(sprintf("DTM_%sm.tif", tag_r(r_))), overwrite = TRUE, gdal = gdal_opt)
  mdt_extra_ok <- c(mdt_extra_ok, sprintf("%.2f", r_)); rm(m_)
}, error = function(e) cat("    [WARNING] DTM at", r_, "m failed:", conditionMessage(e), "\n"))
if (length(mdt_extra_ok)) cat("    DTM also at", paste(mdt_extra_ok, collapse = ", "), "m (mean of the DTM at", RES, "m)\n")
# Clipped, cleaned and classified cloud (optional): allows reprocessing without the original cloud
ok_laz <- FALSE
if (SAVE_LAZ) tryCatch({
  cat("    Writing the classified cloud as LAZ...\n")
  # in a block, only the core (the edge belongs to the neighbouring block): the block clouds do not overlap
  writeLAS(if (is.null(BLOCK)) las else filter_poi(las, X >= BLOCK$e[1] & X < BLOCK$e[2] & Y >= BLOCK$e[3] & Y < BLOCK$e[4]),
           saida("CLOUD_classified.laz"))
  ok_laz <- TRUE
}, error = function(e) cat("    [WARNING] writing the LAZ failed:", conditionMessage(e), "\n"))
writeRaster(esparso, saida(sprintf("mask_sparse_ground_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)
if (!is.null(rem_t))
  writeRaster(rem_t, saida(sprintf("mask_removed_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)
if (!is.null(w_t))
  writeRaster(w_t, saida(sprintf("mask_wires_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)
if (!is.null(vei_t))
  writeRaster(vei_t, saida(sprintf("mask_vehicles_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)
print(global(mdt, c("mean", "sd", "min", "max"), na.rm = TRUE))
# 0.05 m DTM: only to compare with DJI products on the same grid (the CHM is still normalized by the ground points).
# Near measured ground = TIN at 0.05 m; where ground is missing = the final (smoothed) DTM, bilinear interpolation.
ok_mdt005 <- FALSE
if (WANT_DTM && DTM_005 && RES > 0.05) tryCatch({   # PRODUCTS
  t05  <- rast(ext(mdt), resolution = 0.05, crs = crs(mdt))
  tin5 <- rasterize_terrain(las, res = t05, algorithm = tin())
  if (!compareGeom(tin5, t05, stopOnError = FALSE)) tin5 <- resample(tin5, t05, method = "near")
  base <- resample(mdt, t05, method = "bilinear")
  w5   <- 1 - clamp((resample(dist_g, t05, method = "bilinear") - SG_DIST_START) / (SG_DIST_END - SG_DIST_START), 0, 1, values = TRUE)
  m05  <- mask(ifel(is.na(tin5) | is.na(w5), base, w5 * tin5 + (1 - w5) * base), base)
  # small polynomial at 0.05 m: removes noise/facets of the fine TIN (limited to +-SG_FINE_LIM where there is
  # measured ground) and the corners of the interpolated 0.20 m grid (free where ground is missing)
  if (SG_FINE) m05 <- tryCatch({
    s5 <- focal(m05, w = sg_nucleo(SG05_RADIUS_M, 0.05), fun = "sum", na.rm = FALSE)
    dd <- s5 - m05
    ifel(is.na(s5) | is.na(w5), m05, m05 + w5 * clamp(dd, -SG_FINE_LIM, SG_FINE_LIM, values = TRUE) + (1 - w5) * dd)
  }, error = function(e) { cat("    [WARNING] smoothing at 0.05 m failed:", conditionMessage(e), "\n"); m05 })
  writeRaster(m05, saida("DTM_0_05m.tif"), overwrite = TRUE, gdal = gdal_opt)
  ok_mdt005 <- TRUE
  cat("    0.05 m DTM written (comparison with DJI products)\n")
  rm(t05, tin5, base, w5, m05); invisible(gc())
}, error = function(e) cat("    [WARNING] 0.05 m DTM failed:", conditionMessage(e), "\n"))


# ==============================================================================
# [7b] QUALITY CONTROL OF THE CLOUD AND THE DTM (without reference data)
# ==============================================================================
if (QA_ON) tryCatch({
  cat(">>> [7b] Quality control of the cloud and the DTM...\n")
  t_qa <- Sys.time()
  x0 <- bb[["xmin"]]; y0 <- bb[["ymin"]]
  # --- A. Density, distribution and gaps (USGS Lidar Base Specification) ---
  dens_pulsos <- n_first / a_med
  anps <- 1 / sqrt(dens_pulsos)
  # reference labels separate literal USGS thresholds from the authors' own criteria
  qa_add("A. Data", "Pulse density (1st returns)", dens_pulsos, "pulses/m²", ">= 8 (QL0/QL1, OK); >= 2 (QL2, WARNING)",
         qa_st(dens_pulsos, 8, 2, maior = TRUE), "USGS LBS thresholds; OK/WARNING mapping by the authors")
  qa_add("A. Data", "Total point density", dens_med, "points/m²", "informative", "INFO", "")
  fr <- las@data$ReturnNumber == 1L
  # evaluated area: measured area without the 1 m strip along the edge (the mask includes 1 empty edge cell)
  # and without removed roofs/vehicles (empty by construction)
  foot_int <- focal(foot, w = 2 * max(1, round(1 / RES)) + 1, fun = "min", na.rm = FALSE)
  if (!is.null(excl_t)) foot_int <- mask(foot_int, resample(excl_t, foot_int, method = "near"), inverse = TRUE)
  foot_v <- function(cs) {
    t_ <- molde(cs); f_ <- resample(foot_int, t_, method = "near")
    list(t = t_, dentro = which(!is.na(values(f_, mat = FALSE))))
  }
  pct_ocup <- function(cs_) {                             # % of the cells of the measured area with >= 1 first return
    f_ <- foot_v(cs_); ce <- cellFromXY(f_$t, cbind(las@data$X[fr], las@data$Y[fr]))
    100 * mean(f_$dentro %in% unique(ce[!is.na(ce)]))
  }
  # USGS literal (designed for ALS of ~8 pulses/m² and evaluated per strip): in high-density UAV data over
  # slopes, cells of 2 x ANPS (~0.1 m) are empty because of shadowing and scan pattern -> only reported.
  c2 <- max(0.05, 2 * anps); c4 <- max(0.1, 4 * anps)
  qa_add("A. Data", sprintf("USGS literal: cells of %s m (2 x ANPS) with >= 1 first return", fmt_n(c2, 2)), pct_ocup(c2), "%",
         "reference: >= 90% (ALS, per strip)", "INFO", "USGS LBS, literal (spatial distribution); reported only")
  qa_add("A. Data", sprintf("USGS literal: gaps in cells of %s m (4 x ANPS)", fmt_n(c4, 2)), 100 - pct_ocup(c4), "% of the area",
         "reference: no voids >= (4 x ANPS)² in a single swath, except water, low reflectivity or shadowing", "INFO",
         "USGS LBS, data void definition; reported only")
  # At the product scale: distribution in cells of the DTM/CHM resolution and gaps in cells of 2 x resolution
  pct_dist <- pct_ocup(RES)
  qa_add("A. Data", sprintf("Cells of %s m (product resolution) with >= 1 first return", RES_TXT), pct_dist, "%",
         ">= 90% (OK); >= 80% (WARNING)", qa_st(pct_dist, 90, 80, maior = TRUE), "own criterion (USGS LBS test adapted to the product resolution)")
  pct_vazio <- 100 - pct_ocup(2 * RES)
  qa_add("A. Data", sprintf("Gaps in cells of %s m (2 x resolution) without a 1st return", fmt_n(2 * RES, 2)), pct_vazio, "% of the area",
         "<= 1% (OK); <= 3% (WARNING); without the edge or removed objects; includes shadowing on slopes", qa_st(pct_vazio, 1, 3), "own criterion (USGS LBS test adapted to the product resolution)")
  rm(fr); invisible(gc())
  pct_ruido <- 100 * n_noise / n0
  qa_add("A. Data", "Noise removed (SOR)", pct_ruido, "% of the points", "<= 2% (OK); <= 5% (WARNING)",
         qa_st(pct_ruido, 2, 5), "own criterion")
  # --- 1 m cells: minimum ground, top and cover ---
  gi <- which(las@data$Classification == LASGROUND)
  cs <- QA_CELL_PLANE
  A1 <- data.table(cx = as.integer(floor((las@data$X - x0) / cs)), cy = as.integer(floor((las@data$Y - y0) / cs)),
                   z = las@data$Z)[, .(zmax = max(z)), by = .(cx, cy)]
  G <- data.table(i = gi, cx = as.integer(floor((las@data$X[gi] - x0) / cs)), cy = as.integer(floor((las@data$Y[gi] - y0) / cs)),
                  x = las@data$X[gi], y = las@data$Y[gi], z = las@data$Z[gi])
  G[, `:=`(xr = x - (x0 + (cx + 0.5) * cs), yr = y - (y0 + (cy + 0.5) * cs))]
  G[, zc := z - mean(z), by = .(cx, cy)]
  tem_src <- "PointSourceID" %in% names(las@data) && uniqueN(las@data$PointSourceID[gi]) >= 2
  if (tem_src) G[, src := las@data$PointSourceID[i]]
  S <- G[, .(n = .N, zmin = min(z), sx = sum(xr), sy = sum(yr), sz = sum(zc), sxx = sum(xr^2), syy = sum(yr^2),
             sxy = sum(xr * yr), sxz = sum(xr * zc), syz = sum(yr * zc), szz = sum(zc^2)), by = .(cx, cy)]
  S <- merge(S, A1, by = c("cx", "cy"))
  S <- cbind(S, qa_plano(S))
  dens_solo <- length(gi) / a_med
  qa_add("A. Data", "Ground point density", dens_solo, "points/m²", "informative", "INFO", "")
  esp_solo <- 1 / sqrt(dens_solo)
  qa_add("A. Data", "Mean ground spacing vs DTM resolution", sprintf("%s m vs %s m", fmt_n(esp_solo, 2), RES_TXT), "",
         "spacing <= resolution", if (esp_solo <= RES) "OK" else if (esp_solo <= 2 * RES) "WARNING" else "FAIL",
         "own criterion (resolution compatible with the ground sampling density)")   # unreferenced citation removed
  
  # --- B. Precision on smooth (open and flat) surfaces and between strips ---
  lisa <- S[n >= 10 & (zmax - zmin) < QA_OPEN_H & decl < QA_PLANE_SLOPE & is.finite(sigma)]
  sig_med <- if (nrow(lisa) >= QA_MIN_N) median(lisa$sigma) else NA
  sig_p95 <- if (nrow(lisa) >= QA_MIN_N) unname(quantile(lisa$sigma, 0.95)) else NA
  qa_add("B. Relative precision", sprintf("Smooth surface: SD of ground around the plane (median of %s cells of %s m)",
                                         fmt_n(nrow(lisa)), fmt_n(cs, 0)), sig_med, "m", "<= 0.03 (QL0, OK); <= 0.06 (QL1, WARNING)", qa_st(sig_med, 0.03, 0.06),
         "USGS LBS thresholds (smooth-surface precision); test adapted: ground points in open flat cells")
  qa_add("B. Relative precision", "Smooth surface: P95 of the SD per cell", sig_p95, "m", "informative", "INFO", "")
  if (tem_src && nrow(lisa) >= QA_MIN_N) {
    Gl <- merge(G[, .(cx, cy, xr, yr, zc, src)], lisa[, .(cx, cy, a, b, c)], by = c("cx", "cy"))
    Gl[, r := zc - (a + b * xr + c * yr)]
    Rs <- Gl[, .(m = mean(r), n = .N), by = .(cx, cy, src)][n >= 3]
    Dd <- Rs[, .(d = max(m) - min(m), k = .N), by = .(cx, cy)][k >= 2]
    rmsd <- if (nrow(Dd) >= QA_MIN_N) sqrt(mean(Dd$d^2)) else NA
    qa_add("B. Relative precision", sprintf("Difference between overlapping strips (RMSDz, %s flat cells)", fmt_n(nrow(Dd))),
           rmsd, "m", "<= 0.04 (QL0, OK); <= 0.08 (QL1, WARNING)", qa_st(rmsd, 0.04, 0.08), "USGS LBS thresholds (swath overlap); test adapted")
    rm(Gl, Rs, Dd)
  } else {
    qa_add("B. Relative precision", "Difference between overlapping strips", "not assessed", "",
           "requires PointSourceID per strip in the LAS", "NOT ASSESSED", "USGS LBS, strip overlap")
  }
  
  # --- C. DTM cross-validation (point and block) ---
  set.seed(QA_SEED)
  ng <- nrow(G)
  qa_fora <- runif(ng) < QA_HOLDOUT_PTS
  tipo <- ifelse(qa_fora, "point", NA_character_)
  for (bs in QA_BLOCKS_M) {
    ox <- runif(1, 0, bs); oy <- runif(1, 0, bs)
    bx <- floor((G$x - x0 + ox) / bs); by_ <- floor((G$y - y0 + oy) / bs)
    qa_k <- paste(bx, by_)
    uk <- unique(qa_k); sel <- uk[runif(length(uk)) < QA_BLOCKS_FRAC]
    nb <- qa_k %in% sel
    tipo[nb & is.na(tipo)] <- paste0("block ", bs, " m")
    qa_fora <- qa_fora | nb
  }
  Lg <- filter_poi(las, Classification == LASGROUND)
  Lg <- add_attribute(Lg, seq_len(npoints(Lg)), "qid")
  qa_cl <- Lg@data$Classification; qa_cl[qa_fora] <- 1L
  Lg@data[, Classification := qa_cl]
  pres <- rasterize_density(filter_poi(Lg, Classification == LASGROUND), res = tpl)
  dret <- suppressWarnings(distance(ifel(pres > 0, 1, NA)))
  Ln <- suppressWarnings(normalize_height(Lg, tin(), na.rm = TRUE))
  hv <- Ln@data$Classification == 1L
  qa_q <- Ln@data$qid[hv]
  E  <- data.table(e = -Ln@data$Z[hv], tipo = tipo[qa_q], x = G$x[qa_q], y = G$y[qa_q])   # e = DTM(TIN without the point) - point
  rm(Lg, Ln, qa_cl, pres, qa_fora); invisible(gc())
  sl_r <- terrain(aggregate(mdt, fact = max(1, round(1 / RES)), fun = "mean", na.rm = TRUE), "slope", unit = "degrees")
  E[, dist := terra::extract(dret, cbind(x, y))[[1]]]
  E[, decl := terra::extract(sl_r, cbind(x, y))[[1]]]
  E[, veg := { cx_ <- as.integer(floor((x - x0) / cs)); cy_ <- as.integer(floor((y - y0) / cs))
  S[data.table(cx = cx_, cy = cy_), on = c("cx", "cy"), zmax - zmin] > QA_VEG_H }]
  E[is.na(veg), veg := FALSE]
  E[, cd := cut(dist, QA_DIST_CLASSES, right = FALSE, include.lowest = TRUE)]
  E[, cdecl := cut(decl, QA_SLOPE_CLASSES, right = FALSE, include.lowest = TRUE)]
  # point-wise (neighbours present): local interpolation precision, open vs vegetated
  for (vv in c(FALSE, TRUE)) {
    es <- qa_est(E[tipo == "point" & veg == vv, e])
    nm <- if (vv) "under vegetation > 2 m" else "open"
    crit <- if (vv) "informative" else "NMAD <= 0.05 (OK); <= 0.10 (WARNING)"   # threshold is the authors' own
    st <- if (vv) "INFO" else qa_st(es[["nmad"]], 0.05, 0.10)
    qa_add("C. DTM", sprintf("Point cross-validation, %s: NMAD (n = %s; bias %s, RMSE %s, LE95 %s m)", nm,
                             fmt_n(es[["n"]]), fmt_n(es[["vies"]], 3), fmt_n(es[["rmse"]], 3), fmt_n(es[["le95"]], 3)),
           es[["nmad"]], "m", crit, st, "own criterion; statistics (NMAD, LE95) after Höhle & Höhle (2009)")
  }
  # by blocks: error vs distance to measured ground vs slope
  E <- E[!is.na(cd) & !is.na(cdecl)]
  VC <- E[, as.list(qa_est(e)), by = .(cd, cdecl)][order(cd, cdecl)]
  VCd <- E[, as.list(qa_est(e)), by = .(cd)][order(cd)]
  QA_VC <- rbind(cbind(VCd[, .(cd)], cdecl = "all", VCd[, -1]), VC, fill = TRUE)
  setnames(QA_VC, c("cd", "cdecl"), c("dist_solo_m", "declividade_graus"))
  write_csv_en(QA_VC, saida("CROSS_VALIDATION_DTM.csv"), row.names = FALSE)
  e1 <- qa_est(E[dist >= 1 & dist < 2, e])
  qa_add("C. DTM", sprintf("Block cross-validation, 1 to 2 m from measured ground: RMSE (n = %s; NMAD %s, LE95 %s m)",
                           fmt_n(e1[["n"]]), fmt_n(e1[["nmad"]], 3), fmt_n(e1[["le95"]], 3)), e1[["rmse"]], "m",
         "<= 0.20 (OK); <= 0.35 (WARNING)", qa_st(e1[["rmse"]], 0.20, 0.35),
         "own criterion")   # unreferenced literature range removed
  # uncertainty map: LE95 by (distance, slope); a class with few points uses the mean of the distance class
  qa_tb <- CJ(cd = levels(E$cd), cdecl = levels(E$cdecl))
  qa_tb <- merge(qa_tb, VC[, .(cd = as.character(cd), cdecl = as.character(cdecl), n, le95)], by = c("cd", "cdecl"), all.x = TRUE)
  qa_tb <- merge(qa_tb, VCd[, .(cd = as.character(cd), le95_d = le95)], by = "cd", all.x = TRUE)
  qa_tb[is.na(n) | n < QA_MIN_N, le95 := le95_d]
  qa_tb[, ord := match(cd, levels(E$cd))]
  setorder(qa_tb, cdecl, ord)
  qa_tb[, le95 := { v <- le95; ult <- NA_real_
  for (j in seq_along(v)) { if (is.na(v[j])) v[j] <- ult; ult <- v[j] }; cummax(ifelse(is.na(v), 0, v)) }, by = cdecl]
  QA_CURVE <- qa_tb
  sl_t <- resample(sl_r, tpl, method = "bilinear")
  idd <- as.integer(cut(values(dist_g, mat = FALSE), QA_DIST_CLASSES, right = FALSE, include.lowest = TRUE))
  idc <- as.integer(cut(values(sl_t, mat = FALSE), QA_SLOPE_CLASSES, right = FALSE, include.lowest = TRUE))
  lk <- matrix(NA_real_, length(QA_DIST_CLASSES) - 1, length(QA_SLOPE_CLASSES) - 1)
  lk[cbind(qa_tb$ord, match(qa_tb$cdecl, levels(E$cdecl)))] <- qa_tb$le95
  inc <- rep(NA_real_, ncell(tpl)); qa_ok <- !is.na(idd) & !is.na(idc)
  inc[qa_ok] <- lk[cbind(idd[qa_ok], idc[qa_ok])]
  QA_UNC <- mask(setValues(rast(tpl), inc), foot); names(QA_UNC) <- "incerteza_LE95_m"
  writeRaster(QA_UNC, saida(sprintf("UNCERTAINTY_DTM_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)
  iv <- values(QA_UNC, mat = FALSE); iv <- iv[!is.na(iv)]
  # UNCERTAINTY_DTM = interpolation uncertainty of the ground TIN
  qa_add("C. DTM", "Area with DTM interpolation uncertainty (LE95) > 0.30 m", 100 * mean(iv > 0.30), "% of the area",
         "informative (map UNCERTAINTY_DTM; interpolation only)", "INFO", "")
  qa_add("C. DTM", "Area with DTM interpolation uncertainty (LE95) > 0.50 m", 100 * mean(iv > 0.50), "% of the area",
         "<= 5% (OK); <= 15% (WARNING)", qa_st(100 * mean(iv > 0.50), 5, 15), "own criterion")
  qa_add("C. DTM", "Area more than 1 m / 2 m from measured ground", sprintf("%s / %s", fmt_n(pct_d[2], 1), fmt_n(pct_d[3], 1)),
         "% of the area", "informative", "INFO", "")
  # plausibility
  qa_add("C. DTM", sprintf("DTM above the 2nd lowest return + %s m (T12)", TOL_DTM_POINT), qc_acima, "% of the cells",
         sprintf("<= 2%% (OK); <= %s%% (WARNING)", T12_MAX_PCT), qa_st(qc_acima, 2, T12_MAX_PCT), "own criterion")
  md5 <- focal(mdt, w = 5, fun = "median", na.rm = TRUE)
  pico <- 100 * global(abs(mdt - md5) > 0.5, "mean", na.rm = TRUE)[[1]]
  qa_add("C. DTM", "Isolated spikes/holes (|DTM - 5x5 median| > 0.5 m)", pico, "% of the cells",
         "<= 0.1% (OK); <= 0.5% (WARNING)", qa_st(pico, 0.1, 0.5), "own criterion")
  m1 <- aggregate(mdt, fact = max(1, round(1 / RES)), fun = "mean", na.rm = TRUE)
  M1 <- as.matrix(m1, wide = TRUE); W1 <- qa_preencher(M1)
  dep <- W1 - M1
  pct_dep <- 100 * sum(dep > 0.05, na.rm = TRUE) / sum(!is.na(M1))
  qa_add("C. DTM", "Spurious depressions at 1 m (after filling, > 0.05 m)", pct_dep, "% of the area",
         "<= 0.5% (OK); <= 1% (WARNING)", qa_st(pct_dep, 0.5, 1), "own criterion (1 m DTM filled after Planchon & Darboux, 2001)")
  rm(md5, m1, M1, W1, dep)
  if (GROUND_BANK)
    qa_add("C. DTM", "Ground points recovered on bare banks", 100 * n_barr / max(n_solo_p, 1), "% of the ground",
           "informative (check profiles on banks)", "INFO", "")
  if (GROUND_ENVELOPE && length(n_env))
    qa_add("C. DTM", "Ground points removed by the lower envelope", 100 * sum(n_env) / (n_solo_p + sum(n_env)),
           "% of the ground", "informative (> 40%: check profiles)", if (100 * sum(n_env) / (n_solo_p + sum(n_env)) > 40) "WARNING" else "INFO", "")
  QA_E <- E
  rm(G, S, A1, lisa, E, dret, sl_t, idd, idc, inc, iv); invisible(gc())
  cat(sprintf("    [DTM quality control | %.1f min]\n", as.numeric(difftime(Sys.time(), t_qa, units = "mins"))))
}, error = function(e) cat("    [WARNING] DTM quality control failed:", conditionMessage(e), "\n"))

mdt1 <- aggregate(mdt, fact = max(1, round(1 / RES)), fun = "mean", na.rm = TRUE)
sl1  <- as.vector(values(terrain(mdt1, "slope", unit = "degrees"))); sl1 <- sl1[!is.na(sl1)]
rm(mdt1, n_solo, dist_g); invisible(gc())

sec("5. GROUND AND DIGITAL TERRAIN MODEL")
rlf("Ground algorithm ................ : fine CSF (sloop_smooth %s, class_threshold %s m, cloth_resolution %s m, rigidness %s, %s iterations)",
    CSF_SLOOP_SMOOTH, CSF_THR_FINE, CSF_CLOTH_FINE, CSF_RIGIDNESS_FINE, CSF_ITER)
if (!is.null(GROUND_MIN_CELL) && GROUND_MIN_CELL > 0) {
  rlf("CSF input ....................... : lower envelope = lowest point of each cell of %s m (%s points)",
      GROUND_MIN_CELL, fmt_n(n_min_cel))
  rlf("Downward refinement ............. : %s passes | ground points added: %s",
      length(n_ref), paste(fmt_n(n_ref), collapse = " + "))
  rlf("  (lowest point of the cell >%s m below the DTM and less than min(%s x (1 + tan slope), %s) m;",
      GROUND_REFINE_TOL, GROUND_REFINE_MAX, GROUND_REFINE_MAX_LIM)
  rlf("   confirmed by the 2nd lowest of the cell within <=%s m%s)", GROUND_REFINE_CORR,
      if (GROUND_REFINE_NB) " or by the lowest of a neighbouring cell within <= CORR + distance x tan slope" else "")
  if (GROUND_PLANE_LOCAL)
    rlf("  Confirmed by the local plane ... : %s (>= %s candidates within %s m on the same inclined surface)",
        paste(fmt_n(n_plano_tot), collapse = " + "), GROUND_PLANE_MIN, GROUND_PLANE_RADIUS)
  rlf("  Rejected in the last pass ...... : %s without confirmation | %s too deep", fmt_n(rej_conf), fmt_n(rej_fundo))
  rlf("Rescued as ground ............... : %s points (at ground level and confirmed by neighbours):", fmt_n(n_resgate))
  if (!is.null(tab_resgate)) rl_tab(as.data.frame(tab_resgate))
  if (GROUND_ENVELOPE)
    rlf("Lower envelope .................. : %s points returned to non-ground (> %s m + %s x dist. above >= %s supports projected along the slope at %s m, radius %s m; vegetated cells only)",
        if (length(n_env)) paste(fmt_n(n_env), collapse = " + ") else "0", GROUND_ENV_DZ, GROUND_ENV_TOL_D, GROUND_ENV_MIN, GROUND_ENV_SCALE, GROUND_ENV_RADIUS)
  if (GROUND_BANK)
    rlf("Bare bank ....................... : %s points became ground again (0.1 m cell without vegetation, slope >= %s°, %s to %s m above the DTM, connected to ground)",
        fmt_n(n_barr), BANK_SLOPE, BANK_DZ_MIN, BANK_DZ_MAX)
  if (GROUND_PIT_ITER > 0)
    rlf("Pit filter ...................... : %s points returned to non-ground (closed depression < ~%s m wide and > %s m deep)",
        paste(fmt_n(n_fosso), collapse = " + "), fmt_n(2 * max(GROUND_PIT_RADIUS), 1), GROUND_PIT_DZ)
  if (!is.null(diag_solo)) {
    rl("Points outside the ground class vs final DTM (at_ground = from -0.5 to +0.3 m of the DTM; below_dtm = more than 0.1 m below):")
    rl_tab(diag_solo)
  }
  rl("  Note: the refinement uses the same principle as T12; T12 improves partly by construction.")
  rl("  Also evaluate by comparison with an independent DTM, by the spurious depressions and by the hillshade.")
} else rl("CSF input ....................... : whole cloud")
rlf("Ground points (cleaned cloud) ... : %s (%s%% of the %s points)", fmt_n(n_solo_p),
    fmt_n(100 * n_solo_p / n_limpa, 1), fmt_n(n_limpa))
rlf("Ground density .................. : %s points/m² (mean over the measured area)", fmt_n(n_solo_p / a_med, 1))
rlf("Cells of %s m with >= 1 ground point : %s%%", RES_TXT, fmt_n(pct_cel_solo, 1))
rlf("Area more than 0.5 / 1 / 2 m from the nearest measured ground : %s%% / %s%% / %s%%",
    fmt_n(pct_d[1], 1), fmt_n(pct_d[2], 1), fmt_n(pct_d[3], 1))
if (USE_DTM_SMOOTH) {
  rlf("DTM interpolation ............... : TIN; moving window of %s m (%s passes) in cells >%s m from measured ground (%s%% of the area)",
      SMOOTH_DTM_WIN_M, SMOOTH_DTM_ITER, D_SPARSE, fmt_n(pct_esp, 1))
} else rlf("DTM interpolation ............... : TIN of the ground points (%s%% of the area >%s m from measured ground)",
           fmt_n(pct_esp, 1), D_SPARSE)
if (DTM_SMOOTH_SPARSE)
  rlf("Smoothing where ground is missing : 2D Savitzky-Golay (2nd-degree polynomial, radius %s m), weight from 0 at %s m to 1 at %s m from measured ground (%s%% of the area); the CHM is not affected",
      SG_RADIUS_M, SG_DIST_START, SG_DIST_END, fmt_n(pct_sg, 1))
if (DTM_SMOOTH_SPARSE)
  rlf("Complementary smoothing ......... : gaps > %s m: radius %s m%s",
      SG_LARGE_START, SG_LARGE_RADIUS_M,
      if (SG_FINE) sprintf("; where there is ground: radius %s m, change limited to +-%s m", SG_FINE_RADIUS_M, SG_FINE_LIM) else "")
if (BUMP_ON)
  rlf("Bumps on smooth terrain ......... : %d removed from the ground (%s points; edge >= %s°, ring with slope <= %s° and roughness <= %s m)%s",
      n_sal, fmt_n(n_sal_pts), BUMP_EDGE_MIN, BUMP_SLOPE_MAX, BUMP_ROUGH_MAX,
      if (n_sal > 0) " -> bumps_removed.csv" else "")
if (length(mdt_extra_ok))
  rlf("DTM at other resolutions ........ : %s m (mean of the %s m DTM)", paste(mdt_extra_ok, collapse = ", "), RES_TXT)
rlf("Classified cloud (LAZ) .......... : %s", if (ok_laz) basename(saida("CLOUD_classified.laz")) else
  if (SAVE_LAZ) "failed (see console)" else "not written (SAVE_LAZ = FALSE)")
if (DTM_005)
  rlf("DTM at 0.05 m ................... : %s", if (ok_mdt005) paste(basename(saida("DTM_0_05m.tif")),
                                                                      "(TIN at 0.05 m near measured ground; final DTM interpolated where ground is missing; for comparison only)") else "not generated")
rlf("DTM QC (T12) .................... : DTM above the 2nd lowest return + %s m in %s%% of the %s m cells",
    TOL_DTM_POINT, fmt_n(qc_acima, 1), RES_TXT)
rl("Vehicles ........................ : points removed BEFORE the fine CSF (the DTM does not rise over the vehicle)")
rlf("DTM vs DSM ...................... : %s%% of the measured area had DTM > DSM (%s m above: %s%%) -> %s",
    fmt_n(pct_mdt_corr, 2), "0.2", fmt_n(pct_inv_bruto, 3),
    if (DSM_RISES_TO_DTM) "DSM raised to the DTM (the terrain was not lowered)" else "DTM lowered to the DSM")
rlf("Height normalization ............ : %s", if (!is.null(DTM_EXTERNAL)) paste("External DTM:", DTM_EXTERNAL)
    else if (USE_DTM_SMOOTH) "by the smoothed DTM raster (the same saved in DTM_*.tif)"
    else "point by point by the TIN of the ground points (NOT by the saved raster, which is smoothed under roofs and cut by the DSM)")
mm <- global(mdt, c("min", "mean", "max"), na.rm = TRUE)
rlf("DTM elevation (min/mean/max) .... : %s / %s / %s m (range %s m)", fmt_n(mm$min, 1), fmt_n(mm$mean, 1),
    fmt_n(mm$max, 1), fmt_n(mm$max - mm$min, 1))
rlf("Slope (1 m DTM) ................. : mean %s° | median %s° | P90 %s° | %s%% of the area above 30°",
    fmt_n(mean(sl1), 1), fmt_n(median(sl1), 1), fmt_n(unname(quantile(sl1, .9)), 1), fmt_n(100 * mean(sl1 > 30), 1))
tick("DTM")

if (WANT_CHM) {     # PRODUCTS: [11] normalization, CHM, metrics and profiles only when the CHM is requested
# ==============================================================================
# [11] NORMALIZATION AND CHM AT SEVERAL RESOLUTIONS
# ==============================================================================
cat(">>> [8] Normalizing heights and generating the CHM at several resolutions...\n")
if (!REMOVE_OBJECTS_DSM_CHM) {
  # Objects stay in the CHM: the points removed for the DTM return (as non-ground) and the treatments of
  # objects in the CHM (wire residue, poles, roof NA/smoothed, vehicle = 0, metrics without objects) are switched off.
  if (exists("pts_obj") && !is.null(pts_obj) && nrow(pts_obj) > 0) {
    pts_obj[, Classification := as(1L, class(las@data$Classification))]
    las@data <- rbindlist(list(las@data, pts_obj), fill = TRUE, use.names = TRUE)
    las <- las_update(las)
    cat(sprintf("    Objects kept in the CHM: %s wire/roof/vehicle points returned to the cloud\n",
                format(nrow(pts_obj), big.mark = ",")))
  }
  pts_obj <- NULL
  WIRE_RESIDUAL <- FALSE; POLE_ON <- FALSE; VEH_CHM_ZERO <- FALSE
  ROOF_AS_NA <- FALSE; METRICS_WITHOUT_REMOVED <- FALSE; rem_suav <- NULL
}
if (!is.null(DTM_EXTERNAL)) {
  cat("    Normalizing by the external DTM:", DTM_EXTERNAL, "\n")
  las <- normalize_height(las, rast(DTM_EXTERNAL))
} else if (USE_DTM_SMOOTH) {
  cat("    Normalizing by the smoothed DTM\n")
  las <- normalize_height(las, mdt)
} else {
  las <- normalize_height(las, tin())
}
n_norm_tot <- npoints(las)
n_z_na   <- sum(is.na(las@data$Z)); n_z_neg <- sum(las@data$Z <= -0.5, na.rm = TRUE)
n_z_alto <- sum(las@data$Z >= 60, na.rm = TRUE)
cat(sprintf("    Discarded in the normalization: %s without height | %s with Z <= -0.5 m | %s with Z >= 60 m (of %s)\n",
            format(n_z_na, big.mark = ","), format(n_z_neg, big.mark = ","), format(n_z_alto, big.mark = ","),
            format(n_norm_tot, big.mark = ",")))
las <- filter_poi(las, !is.na(Z), Z > -0.5, Z < 60)
las@data$Z <- pmax(las@data$Z, 0)
invisible(gc())

rlf("Points discarded in normalization : %s without height | %s below -0.5 m (%s%%) | %s above 60 m",
    fmt_n(n_z_na), fmt_n(n_z_neg), fmt_n(100 * n_z_neg / n_norm_tot, 3), fmt_n(n_z_alto))
rl("  (many points below -0.5 m in a region = DTM too high there)")
rlf("Objects in the DSM and CHM ...... : %s", if (REMOVE_OBJECTS_DSM_CHM)
  sprintf("removed (DSM without wire points, DSM = DTM under roofs and vehicles: %s m²; CHM without wires, roofs and vehicles)",
          fmt_n(a_obj_dsm)) else "kept (removed only from the DTM)")
rlf("CHM metrics and strata .......... : %s", if (METRICS_WITHOUT_REMOVED && !is.null(excl_t))
  sprintf("without removed roofs/vehicles/objects (%s m² excluded)", fmt_n(n_cel(excl_t) * RES^2)) else "whole measured area")
# Wire residue (high, thin points with nothing below, over open ground and aligned) is removed before the CHM
n_fio_res <- 0L; a_fio_res <- 0
if (WIRE_RESIDUAL) tryCatch({
  t0 <- molde(0.10)
  cel0 <- cellFromXY(t0, cbind(las@data$X, las@data$Y))
  D  <- data.table(cel = cel0, Z = las@data$Z)
  zt <- D[!is.na(cel), .(z = max(Z)), by = cel]
  zl <- D[!is.na(cel) & Z > 0.3, .(z = min(Z)), by = cel]
  D  <- D[!is.na(cel)]; D[zt, ztop := i.z, on = "cel"]
  zb <- D[Z < ztop - 0.3, .(z = max(Z)), by = cel]                 # highest point BELOW the top
  rm(D)
  rtop <- rast(t0); rtop[zt$cel] <- zt$z
  rlow <- rast(t0); rlow[zl$cel] <- zl$z
  rbel <- rast(t0); rbel[zb$cel] <- zb$z
  rbel <- ifel(is.na(rbel) & !is.na(rtop), 0, rbel)
  vao  <- rtop - focal(rbel, w = 3, fun = "max", na.rm = TRUE)       # vertical gap under the top (0.3 m window)
  rm(zb, rbel)
  if (is.null(w_t)) vao[] <- NA else                                   # only near a detected wire
    vao <- mask(vao, resample(ifel(distance(binario(w_t)) <= WIRE_RES_GAP_DIST, 1, NA), t0, method = "near"))
  k  <- 2 * max(1, round(WIRE_RES_WIDTH / 0.10 / 2)) + 1
  ab <- focal(focal(rtop, w = k, fun = "min", na.rm = TRUE), w = k, fun = "max", na.rm = TRUE)   # opening
  lo <- focal(rlow, w = 3, fun = "min", na.rm = TRUE)                                            # lowest non-ground
  kc <- 2 * max(1, ceiling(WIRE_RES_DIST / 0.5)) + 1                                            # canopy edge (0.5 m grid)
  perto_copa <- resample(focal(aggregate(ab > 2, fact = 5, fun = "max", na.rm = TRUE), w = kc, fun = "max", na.rm = TRUE),
                         ab, method = "near")
  fino <- (rtop - ab) > WIRE_RES_DZ &
    ((ab <= WIRE_RES_FLOOR & (is.na(lo) | lo >= WIRE_RES_HMIN) & (is.na(perto_copa) | perto_copa < 1)) |
       (!is.na(vao) & vao >= WIRE_RES_GAP))
  fino <- ifel(fino, 1, NA)
  if (n_cel(fino) > 0) {
    f5 <- aggregate(fino, fact = 5, fun = "max", na.rm = TRUE)                                   # 0.5 m
    # (a) long thin patch
    pa <- patches(f5, directions = 8)
    cc <- which(!is.na(values(pa, mat = FALSE)))
    xy <- xyFromCell(f5, cc)
    pt <- data.table(pid = values(pa, mat = FALSE)[cc], x = xy[, 1], y = xy[, 2])[
      , .(diag = sqrt(diff(range(x))^2 + diff(range(y))^2), n = .N), by = pid]
    longa <- pt[diag >= WIRE_RES_LEN & n * 0.25 / pmax(diag, 1e-6)^2 <= 0.15, pid]
    ok_a <- values(pa, mat = FALSE)[cc] %in% longa
    # (b) aligned points (PCA in a window of WIRE_RES_RADIUS m)
    ro <- max(1, round(WIRE_RES_RADIUS / 0.5)); o <- expand.grid(a = -ro:ro, b = -ro:ro)
    wl <- matrix(as.numeric(sqrt(o$a^2 + o$b^2) <= ro), 2 * ro + 1, 2 * ro + 1)
    gx <- (init(f5, "x") - xmin(f5)) * f5; gy <- (init(f5, "y") - ymin(f5)) * f5
    fs <- function(r) focal(r, w = wl, fun = "sum", na.rm = TRUE)[cc][[1]]
    n_ <- fs(f5); mx <- fs(gx) / n_; my <- fs(gy) / n_
    cxx <- fs(gx * gx) / n_ - mx^2; cyy <- fs(gy * gy) / n_ - my^2; cxy <- fs(gx * gy) / n_ - mx * my
    tr <- (cxx + cyy) / 2; dl <- sqrt(pmax(((cxx - cyy) / 2)^2 + cxy^2, 0))
    ok_b <- !is.na(n_) & n_ >= WIRE_RES_N & sqrt(12 * (tr + dl)) >= WIRE_RES_LEN & sqrt(pmax(tr - dl, 0)) <= WIRE_RES_LINEWIDTH
    ok_b[is.na(ok_b)] <- FALSE
    lin <- rast(f5); lin[cc[ok_a | ok_b]] <- 1
    alvo <- !is.na(fino) & !is.na(resample(lin, t0, method = "near"))   # 0.10 m cells to clean
    a_fio_res <- n_cel(ifel(alvo, 1, NA)) * 0.01
    if (a_fio_res > 0) {
      ia <- !is.na(cel0)
      sai <- rep(FALSE, length(cel0))
      av <- values(alvo, mat = FALSE)[cel0[ia]]; abv <- values(ab, mat = FALSE)[cel0[ia]]
      sai[ia] <- !is.na(av) & av == 1 & las@data$Z[ia] > pmax(abv, 0, na.rm = TRUE) + 0.3
      n_fio_res <- sum(sai)
      if (n_fio_res > 0) { las <- filter_poi(las, !sai) }
    }
    rm(f5, pa, gx, gy, lin, alvo)
  }
  cat(sprintf("    Wire residue in the CHM: %s points removed (%s m² of 0.10 m cells)\n",
              format(n_fio_res, big.mark = ","), fmt_n(a_fio_res, 1)))
  rm(rtop, rlow, ab, lo, fino, zt, zl, cel0, perto_copa, vao); invisible(gc())
}, error = function(e) cat("    [WARNING] wire residue cleaning failed:", conditionMessage(e), "\n"))
if (WIRE_RESIDUAL)
  rlf("Wire residue in the CHM .......... : %s points removed, %s m² (thin top > %s m above the opening of %s m, nothing below %s m or with a gap >= %s m below, in a line >= %s m)",
      fmt_n(n_fio_res), fmt_n(a_fio_res, 1), WIRE_RES_DZ, WIRE_RES_WIDTH, WIRE_RES_HMIN, WIRE_RES_GAP, WIRE_RES_LEN)
# Poles: thin, tall and close to a wire (otherwise the top and cross-arm remain in the CHM as an 8-10 m "tree")
n_poste <- 0L; n_poste_pts <- 0L
if (POLE_ON && !is.null(w_t)) tryCatch({
  t0   <- molde(0.10)
  cel0 <- cellFromXY(t0, cbind(las@data$X, las@data$Y))
  D    <- data.table(cel = cel0, Z = las@data$Z)[!is.na(cel), .(z = max(Z)), by = cel]
  rtop <- rast(t0); rtop[D$cel] <- D$z; rm(D)
  k  <- 2 * max(1, round(POLE_WIDTH / 0.10 / 2)) + 1
  ab <- focal(focal(rtop, w = k, fun = "min", na.rm = TRUE), w = k, fun = "max", na.rm = TRUE)   # surroundings
  cand <- ifel(rtop >= POLE_H_MIN & (rtop - ab) >= POLE_DZ, 1, NA)
  if (n_cel(cand) > 0) {
    cand <- focal(cand, w = 3, fun = "max", na.rm = TRUE)
    pa   <- patches(cand, directions = 8)
    fr   <- freq(pa)
    ids  <- fr$value[fr$count * 0.01 <= POLE_AREA_MAX]
    pv   <- values(pa, mat = FALSE)
    cc   <- which(pv %in% ids)
    if (length(cc) > 0) {
      dfio <- distance(binario(w_t))                                   # m to the nearest wire cell
      dd   <- terra::extract(dfio, xyFromCell(pa, cc))[[1]]
      pt   <- data.table(pid = pv[cc], d = dd)[, .(d = suppressWarnings(min(d, na.rm = TRUE))), by = pid]
      ok_ids <- pt[is.finite(d) & d <= POLE_DIST_WIRE, pid]
      if (length(ok_ids) > 0) {
        alvo <- rast(pa); alvo[which(pv %in% ok_ids)] <- 1
        alvo <- focal(alvo, w = 5, fun = "max", na.rm = TRUE)          # 0.2 m margin
        ia   <- !is.na(cel0)
        av   <- values(alvo, mat = FALSE)[cel0[ia]]; abv <- values(ab, mat = FALSE)[cel0[ia]]
        sai  <- rep(FALSE, length(cel0))
        sai[ia] <- !is.na(av) & las@data$Z[ia] > pmax(abv, 0, na.rm = TRUE) + 0.3
        n_poste <- length(ok_ids); n_poste_pts <- sum(sai)
        if (n_poste_pts > 0) las <- filter_poi(las, !sai)
        rm(alvo, av, abv, sai)
      }
      rm(dfio, dd, pt)
    }
    rm(pa, fr, pv, cc)
  }
  cat(sprintf("    Poles and loose wire pieces: %d patches removed from the CHM (%s points)\n", n_poste, format(n_poste_pts, big.mark = ",")))
  rm(t0, cel0, rtop, ab, cand); invisible(gc())
}, error = function(e) cat("    [WARNING] pole filter failed:", conditionMessage(e), "\n"))
if (POLE_ON)
  rlf("Poles and loose wire in the CHM .. : %d patches removed (%s points; thinner than %s m, >= %s m above the surroundings, within %s m of a wire)",
      n_poste, fmt_n(n_poste_pts), POLE_WIDTH, POLE_DZ, POLE_DIST_WIRE)
# CHM in BLOCKS when the cloud is large (pitfree on the whole cloud exhausts memory: "std::bad_alloc").
# Each block is computed with a 5 m edge and cropped back, so the mosaic equals the whole CHM.
canopy_blocos <- function(las, tpl_r, alg) {
  nb <- ceiling(sqrt(npoints(las) / CHM_BLOCK_PTS))
  if (nb <= 1) {                                         # points on or beyond the grid edge break pitfree
    e <- ext(tpl_r); eps <- res(tpl_r)[1] * 1e-3          # ("filter_with_grid: point out of raster"): drop them
    fora_ <- las@data$X <= xmin(e) + eps | las@data$X >= xmax(e) - eps | las@data$Y <= ymin(e) + eps | las@data$Y >= ymax(e) - eps
    if (any(fora_)) las <- filter_poi(las, !fora_)
    return(rasterize_canopy(las, res = tpl_r, algorithm = alg))
  }
  e <- ext(tpl_r); rr <- res(tpl_r)[1]; bd <- 5
  xb <- xmin(e) + round(seq(0, 1, length.out = nb + 1) * (xmax(e) - xmin(e)) / rr) * rr; xb[nb + 1] <- xmax(e)
  yb <- ymin(e) + round(seq(0, 1, length.out = nb + 1) * (ymax(e) - ymin(e)) / rr) * rr; yb[nb + 1] <- ymax(e)
  partes <- list()
  for (i in seq_len(nb)) for (j in seq_len(nb)) {
    tb <- crop(tpl_r, ext(xb[i] - bd, xb[i + 1] + bd, yb[j] - bd, yb[j + 1] + bd), snap = "out")
    eb <- ext(tb); eps <- res(tb)[1] * 1e-3              # points strictly INSIDE the block grid
    lb <- clip_rectangle(las, xmin(eb) + eps, ymin(eb) + eps, xmax(eb) - eps, ymax(eb) - eps)
    if (npoints(lb) < 10) next
    cb <- rasterize_canopy(lb, res = tb, algorithm = alg)
    rm(lb); invisible(gc())
    partes[[length(partes) + 1]] <- crop(cb, ext(xb[i], xb[i + 1], yb[j], yb[j + 1]), snap = "near")
  }
  m <- if (length(partes) == 1) partes[[1]] else merge(sprc(partes))
  m <- crop(extend(m, tpl_r), tpl_r)
  if (!compareGeom(m, tpl_r, stopOnError = FALSE)) m <- resample(m, tpl_r, method = "near")
  m
}
nb_chm <- ceiling(sqrt(npoints(las) / CHM_BLOCK_PTS))
if (nb_chm > 1) cat(sprintf("    Large cloud (%s points): CHM in %d x %d blocks\n", format(npoints(las), big.mark = ","), nb_chm, nb_chm))
resumo <- list(); estratos <- list(); chm_main <- NULL
for (r in RES_LIST) {
  cat(sprintf("    CHM at %.2f m...\n", r))
  tag   <- gsub("\\.", "_", sprintf("%.2f", r))
  tpl_r <- molde(r)
  chm_r <- canopy_blocos(las, tpl_r, pitfree(thresholds = c(0, 0.5, 2, 5, 10, 15), max_edge = c(0, 1.5)))
  chm_r <- ifel(chm_r < 0, 0, chm_r)
  if (ROOF_AS_NA && !is.null(roof_t)) {                          # widened roof mask (eave strip) when available
    chm_r <- mask(chm_r, resample(if (!is.null(roof_buf_t)) roof_buf_t else roof_t, tpl_r, method = "near"), inverse = TRUE)
  } else {
    chm_r <- suavizar_em(chm_r, rem_suav)
  }
  if (VEH_CHM_ZERO && !is.null(vei_t)) {                         # vehicle: CHM 0 up to the vehicle top
    vr    <- resample(vei_t, tpl_r, method = "near")             # (canopy above the vehicle is kept)
    chm_r <- ifel(!is.na(vr) & (is.na(chm_r) | chm_r <= vr), 0, chm_r)
  }
  chm_r <- mask(chm_r, resample(foot, tpl_r, method = "near"))
  writeRaster(chm_r, saida(sprintf("CHM_%sm.tif", tag)), overwrite = TRUE, gdal = gdal_opt)
  
  chm_m <- if (METRICS_WITHOUT_REMOVED && !is.null(excl_t))
    mask(chm_r, resample(excl_t, tpl_r, method = "near"), inverse = TRUE) else chm_r
  v <- as.vector(values(chm_m)); v <- v[!is.na(v)]; rm(chm_m)
  resumo[[tag]] <- c(res_m = r, celulas = length(v), media = mean(v), dp = sd(v),
                     p10 = unname(quantile(v, .10)), p50 = unname(quantile(v, .50)),
                     p90 = unname(quantile(v, .90)), p95 = unname(quantile(v, .95)),
                     p99 = unname(quantile(v, .99)), hmax = max(v))
  estratos[[tag]] <- 100 * prop.table(table(cut_chm(v)))
  if (isTRUE(all.equal(r, RES))) chm_main <- chm_r
  rm(chm_r, v); invisible(gc())
}
tab_res <- do.call(rbind, resumo)
tab_est <- do.call(cbind, estratos); colnames(tab_est) <- names(estratos)
cat("\nCHM metrics by resolution (m):\n");               print(en_df(round(tab_res, 3)))
cat("\nArea per physiognomic stratum (% of the valid area):\n"); print(round(tab_est, 2))
write_csv_en(tab_res, saida("CHM_metrics_by_resolution.csv"))

# ---- Profiles for presentation: CLEANED cloud (without wires, roofs, vehicles, poles), ground vs vegetation ----
# Longitudinal along the line of steepest descent (one per scar branch) + cross-sections in the local branch.
n_perfis_ok <- 0L
if (PROFILES_FIG && !is.null(chm_main)) tryCatch({
  cat(">>> Profiles of the cleaned cloud (line of steepest descent + cross-sections)...\n")
  tem_cic_ <- !is.null(pol_cic)
  base_pol <- if (tem_cic_) pol_cic else contorno_dados(mdt)       # no polygon: footprint of the data
  if (!tem_cic_) cat("    No study-area polygon: only the vegetation cross-sections (scarp and edge profiles need a polygon)\n")
  lin <- linhas_fatias(mdt, chm_main, base_pol, cicatriz = tem_cic_)
  tem_zref <- "Zref" %in% names(las@data)
  pf_mem <- function(P) {
    bp <- buffer(vect(P, type = "lines", crs = crs(mdt)), PROFILES_WIDTH_M / 2)
    lp <- clip_roi(las, st_as_sf(bp))
    if (is.empty(lp)) return(NULL)
    z <- if (tem_zref) lp@data$Zref else lp@data$Z + terra::extract(mdt, cbind(lp@data$X, lp@data$Y), method = "bilinear")[[1]]
    data.frame(x = lp@data$X, y = lp@data$Y, z = z, solo = lp@data$Classification == LASGROUND)
  }
  if (!is.null(lin)) n_perfis_ok <- desenhar_perfis(lin, mdt, chm_main, base_pol, pf_mem, cicatriz = tem_cic_)
  n_long <- if (is.null(lin)) 0 else sum(grepl("^Y", sapply(lin, `[[`, "tipo")))
  if (!tem_cic_) {
    cat(sprintf("    %d straight profiles written (vegetation cross-sections over the footprint of the data) + PROFILES_map\n", n_perfis_ok))
    rlf("Profiles (figures) .............. : %d vegetation cross-sections of %s m, strip of %s m, cleaned cloud, over the footprint of the data (no study-area polygon: the scarp and edge profiles need one). Metrics in PROFILES_table.csv, lines in PROFILES_lines.gpkg",
        n_perfis_ok, PROFILES_SHORT_M, PROFILES_WIDTH_M)
  } else {
  cat(sprintf("    %d straight profiles written (%d head(s): Y and X across the scarp; cross-sections by vegetation) + PROFILES_map\n", n_perfis_ok, n_long))
  rlf("Profiles (figures) .............. : %d straight, strip of %s m, cleaned cloud: Y (%s m) and X (edge to edge, up to %s m) across the scarp of %d head(s); %d of %s m per vegetation class inside the polygon; up to %d of %s m crossing the edge. Metrics in PROFILES_table.csv, lines in PROFILES_lines.gpkg",
      n_perfis_ok, PROFILES_WIDTH_M, PROFILES_LONG_M, PROFILES_X_MAX, n_long, PROFILES_PER_CLASS, PROFILES_SHORT_M, PROFILES_N_EDGE, PROFILES_SHORT_M)
  }
}, error = function(e) { try(dev.off(), silent = TRUE); cat("    [WARNING] profiles failed:", conditionMessage(e), "\n") })
write_csv_en(tab_est, saida("CHM_strata_by_resolution.csv"))
tick("CHM")
} else {             # PRODUCTS: CHM not requested
  chm_main <- NULL; tab_res <- NULL; tab_est <- NULL; n_perfis_ok <- 0L
  cat(">>> [8] Skipped (CHM not in PRODUCTS): normalization, CHM, CHM metrics and strata, profiles\n")
}


# ==============================================================================
# [8a] GROUND OF THE FILE (e.g. DJI Terra) vs PIPELINE GROUND — same interpolation (TIN), same grid
# ==============================================================================
# Isolates the ground CLASSIFICATION: both DTMs are made the same way; only which points are ground changes.
GROUND_CMP <- NULL
if (!is.null(solo_arq) && nrow(solo_arq) > 1000) tryCatch({
  cat(">>> [8a] Ground classified in the LAS vs pipeline ground...\n")
  lt <- suppressWarnings(LAS(cbind(solo_arq, Classification = 2L)))
  st_crs(lt) <- st_crs(las)
  mdt_t <- rasterize_terrain(lt, res = tpl, algorithm = tin())
  rm(lt); invisible(gc())
  if (!compareGeom(mdt_t, mdt, stopOnError = FALSE)) mdt_t <- resample(mdt_t, mdt, method = "bilinear")
  mdt_t <- mask(mdt_t, mdt)
  dif  <- mdt_t - mdt                                            # + = ground of the file higher
  writeRaster(dif, saida(sprintf("DIFF_GROUND_LAS_minus_PIPELINE_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)
  sl_t <- resample(terrain(aggregate(mdt, fact = max(1, round(1 / RES)), fun = "mean", na.rm = TRUE), "slope", unit = "degrees"),
                   mdt, method = "near")
  vd <- data.table(d = values(dif, mat = FALSE), sl = values(sl_t, mat = FALSE),
                   h = if (!is.null(chm_main)) values(chm_main, mat = FALSE) else NA_real_,
                   fn = if (!is.null(qc_fl)) values(qc_fl, mat = FALSE) else NA_real_)
  vd[, ft := fn + d]                                             # DTM of the LAS - 2nd lowest return
  vd <- vd[is.finite(d)]
  vd[, decl := cut(sl, c(-Inf, 15, 30, 45, Inf), labels = c("0-15°", "15-30°", "30-45°", ">45°"))]
  vd[, veg  := cut(h, c(-Inf, 0.5, 2, 5, Inf), labels = c("<0.5 m", "0.5-2 m", "2-5 m", ">5 m"))]
  resum <- function(x) x[, .(celulas = .N, dif_mediana_m = round(median(d), 3),
                             dif_nmad_m = round(1.4826 * median(abs(d - median(d))), 3),
                             terra_acima_0_3_pct = round(100 * mean(d > 0.3), 2),
                             terra_abaixo_0_3_pct = round(100 * mean(d < -0.3), 2),
                             flutua_pipeline_pct = round(100 * mean(fn > TOL_DTM_POINT, na.rm = TRUE), 2),
                             flutua_terra_pct = round(100 * mean(ft > TOL_DTM_POINT, na.rm = TRUE), 2))]
  GROUND_CMP <- rbind(cbind(fator = "all", classe = "all", resum(vd)),
                    vd[!is.na(decl), cbind(fator = "slope", classe = as.character(decl[1]), resum(.SD)), by = decl][, !"decl"],
                    vd[!is.na(veg),  cbind(fator = "vegetation (CHM)", classe = as.character(veg[1]), resum(.SD)), by = veg][, !"veg"])
  write_csv_en(GROUND_CMP, saida("GROUND_LAS_vs_PIPELINE.csv"), row.names = FALSE)
  print(en_df(GROUND_CMP))
  g <- GROUND_CMP[1]
  qa_add("F. Ground of the LAS", sprintf("Ground of the LAS - pipeline ground: median (NMAD %s m)", g$dif_nmad_m), g$dif_mediana_m, "m",
         "informative (same TIN interpolation; only the classification changes)", "INFO")
  qa_add("F. Ground of the LAS", "Ground of the LAS > 0.3 m ABOVE the pipeline (vegetation accepted as ground, or shoulder cut by the pipeline)",
         g$terra_acima_0_3_pct, "% of the cells", "informative (see GROUND_LAS_vs_PIPELINE.csv and the DIFF_GROUND map)", "INFO")
  qa_add("F. Ground of the LAS", "Ground of the LAS > 0.3 m BELOW the pipeline (ground lost by the pipeline, or low noise accepted)",
         g$terra_abaixo_0_3_pct, "% of the cells", "informative", "INFO")
  qa_add("F. Ground of the LAS", sprintf("DTM above the 2nd lowest return + %s m: pipeline %s%% vs ground of the LAS", TOL_DTM_POINT,
                                   format(g$flutua_pipeline_pct, decimal.mark = ".")),
         g$flutua_terra_pct, "% of the cells", "comparison: lower = less floating ground", "INFO")
  cat(sprintf("    Ground of the LAS - pipeline: median %.3f m | above > 0.3 m in %.1f%% | below in %.1f%% | floating: pipeline %.2f%% vs LAS %.2f%%\n",
              g$dif_mediana_m, g$terra_acima_0_3_pct, g$terra_abaixo_0_3_pct, g$flutua_pipeline_pct, g$flutua_terra_pct))
  rm(mdt_t, dif, sl_t, vd); invisible(gc())
}, error = function(e) cat("    [WARNING] comparison with the ground of the LAS failed:", conditionMessage(e), "\n"))
rm(solo_arq); invisible(gc())

# ==============================================================================
# [8b] CHM QUALITY CONTROL (without reference data)
# ==============================================================================
if (QA_ON && !WANT_CHM)                                           # PRODUCTS
  qa_add("D. CHM", "D. CHM: not computed", NA, "", "product not requested (CHM not in PRODUCTS)", "NOT ASSESSED", "")
if (QA_ON && !is.null(chm_main)) tryCatch({
  cat(">>> [8b] CHM quality control...\n")
  # D1. CHM vs highest point of the cell (the normalized cloud is the reference)
  celq <- cellFromXY(chm_main, cbind(las@data$X, las@data$Y))
  Zt <- data.table(cel = celq, z = las@data$Z)[!is.na(cel), .(zmax = max(z), n = .N), by = cel]
  Zt[, chm := values(chm_main, mat = FALSE)[cel]]
  dd <- Zt[n >= 3 & zmax > 2 & !is.na(chm), chm - zmax]
  d_med <- if (length(dd)) median(dd) else NA
  d_p05 <- if (length(dd)) unname(quantile(dd, 0.05)) else NA
  qa_add("D. CHM", sprintf("CHM - highest point of the cell (h > 2 m): median (P05 %s; P95 %s m)",
                           fmt_n(d_p05, 2), fmt_n(if (length(dd)) unname(quantile(dd, 0.95)) else NA, 2)), d_med, "m",
         "|median| <= 0.15 (OK); <= 0.5 (WARNING)", qa_st(abs(d_med), 0.15, 0.5),
         "own criterion (canopy underestimation)")
  qa_add("D. CHM", "CHM - highest point of the cell: P05 (pits)", d_p05, "m", ">= -1.0 (OK); >= -2.0 (WARNING)",
         qa_st(d_p05, -1, -2, maior = TRUE), "own criterion (pit-free CHM: Khosravipour et al., 2014)")
  rm(celq, Zt, dd); invisible(gc())
  # D2. pits: canopy cell > 1 m below the 3x3 median
  med3 <- focal(chm_main, w = 3, fun = "median", na.rm = TRUE)
  dos  <- chm_main > 2
  pit  <- 100 * global((med3 - chm_main) > 1 & dos, "sum", na.rm = TRUE)[[1]] / global(dos, "sum", na.rm = TRUE)[[1]]
  qa_add("D. CHM", "Pits in the canopy (cell > 1 m below the 3x3 median)", pit, "% of the canopy > 2 m",
         "<= 2% (OK); <= 5% (WARNING)", qa_st(pit, 2, 5), "own criterion (pit-free CHM: Khosravipour et al., 2014)")
  rm(med3, dos)
  # D3. CHM cover vs fraction of first returns > 2 m (5 m cells)
  fr <- las@data$ReturnNumber == 1L
  cc5 <- aggregate(chm_main > 2, fact = round(5 / RES), fun = "mean", na.rm = TRUE) * 100
  c5 <- cellFromXY(cc5, cbind(las@data$X[fr], las@data$Y[fr]))
  F5 <- data.table(cel = c5, a = las@data$Z[fr] > 2)[!is.na(cel), .(fci = 100 * mean(a), n = .N), by = cel]
  F5[, cob := values(cc5, mat = FALSE)[cel]]
  F5 <- F5[n >= 50 & !is.na(cob)]
  dif_cob <- if (nrow(F5)) mean(F5$cob - F5$fci) else NA
  qa_add("D. CHM", sprintf("Cover > 2 m: CHM - fraction of 1st returns (5 m cells; r = %s)",
                           fmt_n(if (nrow(F5) > 2) cor(F5$cob, F5$fci) else NA, 3)), dif_cob, "percentage points",
         "|diff| <= 10 (OK); <= 20 (WARNING)", qa_st(abs(dif_cob), 10, 20), "own criterion (CHM vs point cloud consistency)")
  rm(fr, c5, F5, cc5); invisible(gc())
  # D4. stability across resolutions (cover > 2 m)
  if (!is.null(tab_est) && ncol(tab_est) >= 2) {
    lin2 <- grep("^(2-5|5-10|10-15|>15)", rownames(tab_est))
    cob <- colSums(tab_est[lin2, , drop = FALSE])
    dcob <- max(cob) - min(cob)
    qa_add("D. CHM", sprintf("Cover > 2 m across resolutions (%s to %s m)", min(RES_LIST), max(RES_LIST)), dcob,
           "percentage points", "<= 5 (OK); <= 10 (WARNING)", qa_st(dcob, 5, 10), "own criterion")
  }
  qa_add("D. CHM", "CHM outside [0, 60] m", 100 * global(chm_main < 0 | chm_main > 60, "mean", na.rm = TRUE)[[1]],
         "% of the cells", "0", qa_st(100 * global(chm_main < 0 | chm_main > 60, "mean", na.rm = TRUE)[[1]], 0, 0.01), "")
  # with REMOVE_OBJECTS_DSM_CHM = FALSE the residue step is switched off (WIRE_RESIDUAL <- FALSE in [11]) and the
  # wires are returned to the CHM on purpose: 0 m² then meant "not run", not "no wire". Reported as such.
  if (WIRE_RESIDUAL) {
    qa_add("D. CHM", sprintf("Wire residue removed before the CHM (in addition to the %s m² of detected wire cells)", fmt_n(a_wire)),
           a_fio_res, "m²", "informative (check whether >> wire area)", "INFO", "")
  } else qa_add("D. CHM", "Wire residue removed before the CHM", NA, "",
                if (!REMOVE_OBJECTS_DSM_CHM) "not run: REMOVE_OBJECTS_DSM_CHM = FALSE (wires kept in the CHM)" else "not run: WIRE_RESIDUAL = FALSE",
                "NOT ASSESSED", "")
}, error = function(e) cat("    [WARNING] CHM quality control failed:", conditionMessage(e), "\n"))

# ---- E. Optional external reference (control points / field heights) ----
if (QA_ON && !is.null(CONTROL_POINTS)) tryCatch({
  pc <- read.csv(CONTROL_POINTS)
  names(pc) <- tolower(names(pc))
  pc$mdt <- terra::extract(mdt, cbind(pc$x, pc$y), method = "bilinear")[[1]]
  pc$e <- pc$mdt - pc$z
  # column 'class' = open/vegetated; 'classe' = aberto/vegetado accepted as synonyms. A column with no
  # recognised value is reported in the log and replaced by the class from the CHM (as if it were absent).
  if (!"class" %in% names(pc) && "classe" %in% names(pc)) pc$class <- pc$classe
  if ("class" %in% names(pc)) {
    cl_pc_ <- tolower(trimws(as.character(pc$class)))
    cl_pc_[cl_pc_ %in% c("aberto", "aberta")] <- "open"
    cl_pc_[cl_pc_ %in% c("vegetado", "vegetada")] <- "vegetated"
    n_nrec_ <- sum(!cl_pc_ %in% c("open", "vegetated"))
    if (n_nrec_ == length(cl_pc_)) {
      cat("    [WARNING] CONTROL_POINTS: column 'class' found but no value is open/vegetated (or aberto/vegetado):",
          "class taken from the CHM (> 0.5 m = vegetated)\n")
      pc$class <- NULL
    } else {
      if (n_nrec_ > 0) cat(sprintf("    [WARNING] CONTROL_POINTS: %d point(s) with a class other than open/vegetated: not used\n", n_nrec_))
      pc$class <- cl_pc_
    }
  }
  if (!"class" %in% names(pc) && is.null(chm_main)) {             # PRODUCTS: without CHM there is no open/vegetated split
    cat(sprintf("    [WARNING] CONTROL_POINTS without 'class' and %s: all points assessed together (INFO)\n",
                if (!WANT_CHM) "CHM not requested" else sprintf("CHM at RES = %s m not available (RES not in RES_LIST)", RES_TXT)))
    es <- qa_est(pc$e)
    qa_add("E. External reference", sprintf("RMSEz of all control points, open and vegetated together (n = %s; bias %s m; LE95 %s m)",
                                            fmt_n(es[["n"]]), fmt_n(es[["vies"]], 3), fmt_n(es[["le95"]], 3)), es[["rmse"]], "m",
           if (!WANT_CHM) "informative: give the column 'class' (open/vegetated) or request the CHM for NVA/VVA"
           else "informative: CHM at RES not available; give the column 'class' or put RES in RES_LIST", "INFO", "")
    pc$class <- NA_character_
  }
  if (!"class" %in% names(pc)) {
    hc <- terra::extract(chm_main, cbind(pc$x, pc$y))[[1]]
    pc$class <- ifelse(!is.na(hc) & hc > 0.5, "vegetated", "open")
  }
  for (cl_ in if (all(is.na(pc$class))) character(0) else c("open", "vegetated")) {   # PRODUCTS (no class, no CHM)
    es <- qa_est(pc$e[tolower(pc$class) == cl_])
    if (cl_ == "open") {
      st <- if (es[["n"]] < 30) "WARNING" else qa_st(es[["rmse"]], 0.05, 0.10)
      qa_add("E. External reference", sprintf("NVA: RMSEz in open terrain (n = %s; bias %s m)", fmt_n(es[["n"]]), fmt_n(es[["vies"]], 3)),
             es[["rmse"]], "m", "<= 0.05 (QL0, OK); <= 0.10 (QL1, WARNING); n >= 30", st, "USGS LBS thresholds (QL0/QL1); NVA term: ASPRS (2023)")
      # QL0/QL1 is USGS terminology, not ASPRS. USGS LBS / ASPRS (2023)
    } else {
      qa_add("E. External reference", sprintf("VVA: RMSEz under vegetation (n = %s; bias %s m; LE95 %s m)", fmt_n(es[["n"]]),
                                              fmt_n(es[["vies"]], 3), fmt_n(es[["le95"]], 3)), es[["rmse"]], "m", "report (no pass/fail)", "INFO",
             "ASPRS (2023): VVA is only reported")
    }
  }
}, error = function(e) cat("    [WARNING] assessment with control points failed:", conditionMessage(e), "\n"))
if (QA_ON && !is.null(FIELD_HEIGHTS) && !WANT_CHM)                 # PRODUCTS
  qa_add("E. External reference", "Tree height: CHM - field", NA, "", "product not requested (CHM not in PRODUCTS)", "NOT ASSESSED", "")
if (QA_ON && !is.null(FIELD_HEIGHTS) && WANT_CHM) tryCatch({        # PRODUCTS (WANT_CHM)
  ac <- read.csv(FIELD_HEIGHTS); names(ac) <- tolower(names(ac))
  pv <- buffer(vect(cbind(ac$x, ac$y), crs = crs(chm_main)), FIELD_HEIGHTS_RADIUS)
  ac$h_chm <- terra::extract(chm_main, pv, fun = max, na.rm = TRUE)[[2]]
  eh <- ac$h_chm - ac$h
  es <- qa_est(eh)
  qa_add("E. External reference", sprintf("Tree height: CHM - field (n = %s; bias %s m; rRMSE %s%%)", fmt_n(es[["n"]]),
                                          fmt_n(es[["vies"]], 2), fmt_n(100 * es[["rmse"]] / mean(ac$h, na.rm = TRUE), 1)), es[["rmse"]], "m",
         "informative", "INFO",
         "field heights also have measurement errors")   # unreferenced literature ranges removed
}, error = function(e) cat("    [WARNING] assessment with field heights failed:", conditionMessage(e), "\n"))

# ==============================================================================
# [12] VISUAL AUDIT (maps + orthophoto)
# ==============================================================================
hill <- shade(terrain(mdt, "slope", unit = "radians"),
              terrain(mdt, "aspect", unit = "radians"), angle = 40, direction = 315)
leg_rem <- "Removed: red = wires | blue = roofs | purple = vehicles | orange = objects"
png(saida("CHECK_removal.png"), width = 1600, height = 1600, res = 150)
plot(hill, col = grey(0:100 / 100), legend = FALSE, axes = FALSE, main = leg_rem)
if (!is.null(wire_cell)) plot(wire_cell, col = "red",        add = TRUE, legend = FALSE)
if (!is.null(roof_mask)) plot(roof_mask, col = "blue",       add = TRUE, legend = FALSE)
if (!is.null(vei_mask))  plot(binario(vei_mask), col = "purple", add = TRUE, legend = FALSE)
if (!is.null(obj_mask))  plot(obj_mask,  col = "darkorange", add = TRUE, legend = FALSE)
dev.off()

png(saida("CHECK_DTM_sparse_ground.png"), width = 1600, height = 1600, res = 150)
plot(hill, col = grey(0:100 / 100), legend = FALSE, axes = FALSE,
     main = "DTM: red = cells more than D_SPARSE m from measured ground (smoothed)")
plot(esparso, col = adjustcolor("red", 0.35), add = TRUE, legend = FALSE)
dev.off()

if (!is.null(chm_main)) {
  png(saida("CHECK_CHM.png"), width = 1200, height = 1200, res = 150)
  plot(chm_main, col = colorRampPalette(c("white", "lightgreen", "forestgreen", "darkgreen"))(50),
       main = sprintf("CHM final (%s m)", RES_TXT), axes = FALSE)
  dev.off()
}

para_orto <- function(m) {
  if (is.null(m)) return(NULL)
  if (isTRUE(mesmo_crs)) m else project(m, crs(ort), method = "near")
}
if (!is.null(ort)) {
  tryCatch({
    pl <- as.polygons(ext(bb[["xmin"]], bb[["xmax"]], bb[["ymin"]], bb[["ymax"]]), crs = crs_las)
    if (!isTRUE(mesmo_crs)) pl <- project(pl, crs(ort))
    png(saida("CHECK_removal_orthophoto.png"), width = 1800, height = 1800, res = 150)
    plotRGB(ort, r = 1, g = 2, b = 3, stretch = "lin", ext = ext(pl), maxcell = 2e6, axes = FALSE,
            main = paste("Orthophoto —", leg_rem))
    for (par_m in list(list(wire_cell, "red"), list(roof_mask, "blue"),
                       list(binario(vei_mask), "purple"), list(obj_mask, "darkorange")))
      if (!is.null(par_m[[1]])) plot(para_orto(par_m[[1]]), col = adjustcolor(par_m[[2]], 0.5), add = TRUE, legend = FALSE)
    dev.off()
  }, error = function(e) { try(dev.off(), silent = TRUE); cat("    [WARNING] map over the orthophoto failed:", conditionMessage(e), "\n") })
}

miniaturas <- function(sfc, arq, meia, rotulo, max_n = MAX_THUMBS, ncol = 6) {
  if (is.null(ort) || is.null(sfc) || nrow(sfc) == 0) return(invisible())
  tryCatch({
    s <- sfc[order(-sfc$keep, -sfc$area_m2), ]
    s <- s[seq_len(min(max_n, nrow(s))), ]
    if (!isTRUE(mesmo_crs)) s <- st_transform(s, st_crs(crs(ort)))
    cen <- st_coordinates(st_centroid(st_geometry(s)))
    n <- nrow(s); nc <- min(ncol, n); nr <- ceiling(n / nc)
    png(arq, width = 320 * nc, height = 370 * nr, res = 100)
    par(mfrow = c(nr, nc), mar = c(0, 0, 2.6, 0))
    for (i in seq_len(n)) {
      tit <- rotulo(s[i, ])
      ok <- tryCatch({
        cr <- crop(ort, ext(cen[i, 1] - meia, cen[i, 1] + meia, cen[i, 2] - meia, cen[i, 2] + meia))
        plotRGB(cr, r = 1, g = 2, b = 3, stretch = "lin", axes = FALSE, mar = c(0, 0, 2.6, 0))
        mtext(paste(strwrap(tit, 48), collapse = "\n"), side = 3, line = 0.2, cex = 0.7, font = 2)
        plot(vect(s[i, ]), add = TRUE, col = NA, lwd = 2, border = if (isTRUE(s$keep[i])) "red" else "yellow")
        TRUE
      }, error = function(e) FALSE)
      if (!ok) { plot.new(); mtext(paste(strwrap(tit, 48), collapse = "\n"), side = 3, line = 0.2, cex = 0.7, font = 2) }
    }
    dev.off()
    cat("    Thumbnails saved:", basename(arq), "\n")
  }, error = function(e) { try(dev.off(), silent = TRUE); cat("    [WARNING] thumbnails failed:", conditionMessage(e), "\n") })
}
if (THUMBS_ORTHO && !is.null(ort)) {
  cat(">>> Thumbnails of the candidates cropped from the orthophoto...\n")
  miniaturas(sf_roof, saida("CHECK_candidates_roofs.png"), 15,
             function(z) sprintf("T#%d %.0f m2 %s", z$id, z$area_m2, ifelse(isTRUE(z$keep), "REMOVE", "keep")))
  if (!is.null(sf_vei)) {                       # vehicles: only those that passed the shape test (the others are thousands)
    sv <- sf_vei[sf_vei$ok_forma | sf_vei$keep, ]
    miniaturas(sv, saida("CHECK_candidates_vehicles.png"), 8,
               function(z) sprintf("V#%d %.0fx%.1f step%.1f sat%.2f roughR%.3f slope%.0f %s", z$id, z$L, z$W, z$degrau, z$sat, z$rug_anel,
                                   z$decl, ifelse(isTRUE(z$keep), "REMOVE", paste("keep:", z$falhou))))
  }
  miniaturas(sf_obj, saida("CHECK_candidates_objects.png"), 7,
             function(z) sprintf("O#%d %.1f m2 %s", z$id, z$area_m2, ifelse(isTRUE(z$keep), "REMOVE", "keep")))
}

} else {             # PRODUCTS: DSM only: no ground, DTM, CHM, profiles or checks of the DTM
  mdt <- NULL; chm_main <- NULL; tab_res <- NULL; tab_est <- NULL; pct_d <- rep(NA_real_, 3); n_perfis_ok <- 0L
  # DSM only with object removal: the mask of removed areas is written here (it was written only with the DTM)
  if (NEED_DETECT && !is.null(rem_t))
    writeRaster(rem_t, saida(sprintf("mask_removed_%sm.tif", TAG)), overwrite = TRUE, gdal = gdal_opt)
  if (isTRUE(DSM_RISES_TO_DTM))
    cat("    [NOTE] DTM not computed (PRODUCTS = DSM): the DSM was NOT raised to the DTM (DSM_RISES_TO_DTM)\n")
  sec("5. GROUND AND DIGITAL TERRAIN MODEL")
  rl("Not computed: PRODUCTS = DSM only. The ground classification, the DTM, the CHM and the profiles were skipped.")
  if (isTRUE(DSM_RISES_TO_DTM))
    rl("DSM_RISES_TO_DTM not applied (it needs the DTM): the DSM can differ from a run with the DTM in the few cells where the DTM lay above the DSM.")
  if (QA_ON) tryCatch({                              # group A without the ground; the other groups need the ground/DTM/CHM
    dens_pulsos <- n_first / a_med
    qa_add("A. Data", "Pulse density (1st returns)", dens_pulsos, "pulses/m²", ">= 8 (QL0/QL1, OK); >= 2 (QL2, WARNING)",
           qa_st(dens_pulsos, 8, 2, maior = TRUE), "USGS LBS thresholds; OK/WARNING mapping by the authors")
    qa_add("A. Data", "Total point density", dens_med, "points/m²", "informative", "INFO", "")
    qa_add("A. Data", "Noise removed (SOR)", 100 * n_noise / n0, "% of the points", "<= 2% (OK); <= 5% (WARNING)",
           qa_st(100 * n_noise / n0, 2, 5), "own criterion")
    for (g_ in c("A. Data (distribution, gaps, ground density)", "B. Relative precision", "C. DTM", "D. CHM"))
      qa_add(sub(" \\(.*", "", g_), sprintf("%s: not computed", g_), NA, "", "product not requested (PRODUCTS = DSM)", "NOT ASSESSED", "")
  }, error = function(e) cat("    [WARNING] quality control (DSM only) failed:", conditionMessage(e), "\n"))
  tick("DSM")
}
# ==============================================================================
# [13] INTEGRIDADE
# ==============================================================================
cat(sprintf("\nIntegrity (grid of %s m):\n", RES_TXT))
ini_prod <- list(list(mdt, if (WANT_DTM) "DTM" else "DTM (internal, not written)"),   # PRODUCTS labels
                 list(mds, if (WANT_DSM) "DSM" else "DSM (internal, not written)"), list(chm_main, "CHM"))
linhas_prod <- list()
for (r in ini_prod) {
  rr <- r[[1]]; if (is.null(rr)) next
  na_n <- global(is.na(rr), "sum")[[1]]
  st   <- global(rr, c("min", "max", "mean", "sd"), na.rm = TRUE)
  cat(sprintf(" %-4s -> NAs: %s | Completeness: %5.1f%%\n", r[[2]], format(na_n, big.mark = ","),
              100 * (1 - na_n / ncell(rr))))
  linhas_prod[[r[[2]]]] <- data.frame(produto = r[[2]], res_m = res(rr)[1],
                                      celulas_validas = ncell(rr) - na_n, area_valida_ha = round((ncell(rr) - na_n) * res(rr)[1]^2 / 1e4, 2),
                                      NA_pct = round(100 * na_n / ncell(rr), 1), min = round(st$min, 2), max = round(st$max, 2),
                                      media = round(st$mean, 2), dp = round(st$sd, 2))
}
# PRODUCTS: grids compared among the rasters that exist
r_ok_ <- Filter(Negate(is.null), list(DTM = mdt, DSM = mds, CHM = chm_main))
grade_ok <- all(vapply(r_ok_, function(r) compareGeom(r_ok_[[1]], r, stopOnError = FALSE), logical(1)))
cat(if (grade_ok) sprintf("[OK] %s (%s m) on the same grid.\n", paste(names(r_ok_), collapse = ", "), RES_TXT) else "[FAIL] Different grids.\n")

# ==============================================================================
# [15] FINAL REPORT
# ==============================================================================
sec("6. RASTER PRODUCTS (main grid)")
rlf("Coordinate system ............... : %s", st_crs(las)$input)
rl_tab(do.call(rbind, linhas_prod))
rl("")
rl("Note: DTM and DSM in metres of elevation; CHM in metres above ground.")
rlf("Folder: %s", out_dir)
# PRODUCTS: only the rasters actually written are listed
rlf("products/  : %s", paste(c(if (WANT_DTM) sprintf("DTM_%sm_%s.tif", tag_r(sort(unique(c(RES, DTM_RES_EXTRA)))), AREA),
                               if (WANT_DSM) sprintf("DSM_%sm_%s.tif", TAG, AREA),
                               if (WANT_CHM) sprintf("CHM_%sm_%s.tif", tag_r(RES_LIST), AREA),
                               if (NEED_DETECT) sprintf("mask_removed_%sm_%s.tif", TAG, AREA)), collapse = ", "))
rlf("Products ........ : %s", PROD_TXT)
rlf("quality/  : REPORT, SESSION_INFO, QUALITY, CROSS_VALIDATION_DTM, UNCERTAINTY_DTM, CHECK_quality (_%s)", AREA)
rlf("checks/    : CHECK_removal_orthophoto, CHECK_candidates_*, candidates_vehicles.csv | figures/: PROFILE_<n>, PROFILES_map (_%s)", AREA)

sec("7. CHM BY RESOLUTION (height of the highest point per cell, pit-free)")
if (!is.null(tab_res)) {                                            # PRODUCTS
rl("Metrics (m):"); rl_tab(round(tab_res, 3))
rl(""); rl("Area per physiognomic stratum (% of the valid area):"); rl_tab(round(tab_est, 2))
} else rl("Not computed: CHM not in PRODUCTS.")

sec("8. PARAMETERS USED")
for (p in PARAMS) {
  val <- get(p)
  rlf("  %-22s = %s", p, if (is.null(val)) "NULL" else paste(format(val), collapse = ", "))
}

sec("9. LIMITATIONS AND NOTES")
# derived from the reference files actually given (CONTROL_POINTS, FIELD_HEIGHTS) and from the flag in STEP 0.2
tem_ref_ <- c(CONTROL_POINTS = !is.null(CONTROL_POINTS) && all(file.exists(CONTROL_POINTS)),
              FIELD_HEIGHTS  = !is.null(FIELD_HEIGHTS) && all(file.exists(FIELD_HEIGHTS)))
tem_E_ <- length(QA) > 0 && any(vapply(QA, function(q) identical(q$grupo[1], "E. External reference"), logical(1)))
if (any(tem_ref_)) {
  rlf("- External reference given (%s): absolute error in section 11, group E%s.", paste(names(tem_ref_)[tem_ref_], collapse = ", "),
      if (tem_E_) "" else if (!QA_ON) " (NOT computed: QA_ON = FALSE)" else " (NOT computed: the assessment failed, see the log)")
  if (!tem_ref_[["CONTROL_POINTS"]]) rl("  Without CONTROL_POINTS, the absolute error of the DTM was NOT quantified.")
  if (HAS_FIELD_VALIDATION) rl("- Further field validation was declared (section 1); it must be reported separately from this report.")
} else if (!HAS_FIELD_VALIDATION) {
  rl("- No independent field validation (no control points or measured tree heights):")
  rl("  the absolute error of the DTM and CHM was NOT quantified; the results describe internal consistency.")
} else {
  rl("- Field data were provided (section 1); the validation must be reported separately from this report.")
}
rl("- Absolute positioning depends on the positioning method reported in section 1. The vertical datum")
rl("  (ellipsoidal or orthometric) must be confirmed in the survey metadata before comparing with other sources.")
if (NEED_GROUND) {                                                  # PRODUCTS
rlf("- Ground classified by CSF (parameters in section 5). Under dense canopy the DTM is interpolated: %s%% of the area",
    fmt_n(pct_d[2], 1))
rlf("  lies more than 1 m from the nearest measured ground point (%s%% more than 2 m).", fmt_n(pct_d[3], 1))
} else rl("- PRODUCTS = DSM only: no ground classification, DTM or CHM; most quality indicators are NOT ASSESSED.")
# notes of the CHM and of the object detection only when those steps ran (WANT_CHM / NEED_DETECT)
if (WANT_CHM) {
  rl("- CHM = height of the highest point per cell (pit-free) above the DTM; it does not represent individual trees.")
  rl("  Isolated maxima (emergents) affect Hmax; for comparisons, prefer percentiles (P90, P95, P99).")
  rl("- The CHM is pit-free (gaps filled from the layers above) and the DSM is not; heights are also normalized by the")
  rl("  ground TIN, not by the smoothed DTM. In canopy gaps (~1% of the cells in the test sites) the CHM is therefore not")
  rl("  DSM - DTM and can lie up to several metres above it.")
}
if (NEED_DETECT) {
  rl("- Wires, roofs and vehicles were removed by heuristic automatic detection (geometry + colour),")
  rl("  with thresholds checked visually on the orthophoto, not calibrated against field truth.")
  rl("- Vehicles: the rule also accepts small rigid structures of the same size (shed, water tank),")
  rl("  which is desirable here (they are not vegetation). With REMOVE_OBJECTS_DSM_CHM = TRUE the CHM under")
  rlf("  vehicles is set to 0 and canopy passing over the vehicle is kept; roofs are %s.",
      if (ROOF_AS_NA) "set to NA (ROOF_AS_NA)" else "filled from the neighbours")
  rl("  The raster mask_removed_*.tif allows these areas to be excluded from statistics.")
  rlf("- Colour used in the criteria: %s.", COLOR_SOURCE)
  rl("- The thinning used only for detection is random per voxel; the fixed seed makes the result repeatable.")
}
if (WANT_CHM) {
  rlf("- With %s points/m², cells of 0.05 m have ~%s points; the comparison between resolutions is in section 7.",
      fmt_n(dens_med, 0), fmt_n(dens_med * 0.05^2, 1))
  rl("- Physiognomic strata: <0.2; 0.2-0.5; 0.5-2; 2-5; 5-10; 10-15; >15 m (intervals [a, b)).")
}

sec("10. PROCESSING TIME")
rlf("Total duration: %s min", fmt_n(as.numeric(difftime(Sys.time(), t_ini, units = "mins")), 1))


if (QA_ON && length(QA) > 0) {
  tab_qa <- do.call(rbind, QA)
  write_csv_en(tab_qa, saida("QUALITY.csv"), row.names = FALSE)
  sec("11. QUALITY CONTROL (without reference data)")
  rl("Status: OK = within the threshold | WARNING = check | FAIL = outside the threshold | INFO = reported only | NOT ASSESSED.")
  rl("Groups: A = input data | B = relative precision | C = DTM | D = CHM | E = external reference (if provided) | F = ground of the LAS.")
  # sources of the thresholds stated per indicator; T12 scope; interpolation uncertainty
  rl("Source of each threshold (last field): 'USGS LBS thresholds' = quality-level thresholds (QL0/QL1/QL2) of the USGS Lidar Base")
  rl("Specification (pulse density: literal thresholds, OK/WARNING mapping by the authors); '... test adapted' = USGS threshold applied")
  rl("to a test adapted by the authors (smooth surface, swath overlap); 'USGS LBS, literal ... reported only' = USGS test shown without")
  rl("status; 'own criterion' = threshold defined by the authors for UAV LiDAR under forest (not a published standard).")
  rl("NVA/VVA: ASPRS (2023) terms for control points; the NVA thresholds (QL0/QL1) are those of the USGS LBS.")
  rl("Cross-validation: ground points withheld (at random and in blocks of 1, 2 and 4 m), TIN rebuilt without them, error measured")
  rl("at them (e = DTM without the point - point). It measures only the INTERPOLATION error of the ground TIN: classification errors,")
  rl("systematic bias and positioning error are not included, and the published DTM is additionally smoothed. T12 flags vegetation")
  rl("taken as ground only in cells where a lower point exists; under vegetation not penetrated by the pulses it cannot detect it.")
  rl("The error by distance to measured ground and slope gives UNCERTAINTY_DTM (interpolation uncertainty, LE95 per cell).")
  rl("")
  for (g_ in sort(unique(tab_qa$grupo))) {
    rl(g_)
    tt <- tab_qa[tab_qa$grupo == g_, ]
    for (i in seq_len(nrow(tt)))
      rlf("  [%-12s] %s = %s %s | criterion: %s%s", tt$status[i], tt$indicador[i], tt$valor[i], tt$unidade[i], tt$criterio[i],
          if (nzchar(tt$referencia[i])) paste0(" | ", tt$referencia[i]) else "")
  }
  if (!is.null(QA_VC)) {
    rl("")
    rl("DTM cross-validation by distance to measured ground (m) and slope (degrees); errors in m:")
    vc_p <- as.data.frame(QA_VC)
    for (cc_ in c("vies", "rmse", "nmad", "le95")) vc_p[[cc_]] <- round(vc_p[[cc_]], 3)
    rl_tab(vc_p)
  }
  n_st <- table(factor(tab_qa$status, levels = c("OK", "WARNING", "FAIL", "INFO", "NOT ASSESSED")))
  rl("")
  rlf("Summary: %s OK | %s WARNING | %s FAIL | %s INFO | %s not assessed", n_st[["OK"]], n_st[["WARNING"]],
      n_st[["FAIL"]], n_st[["INFO"]], n_st[["NOT ASSESSED"]])
  try({
    png(saida("CHECK_quality.png"), width = 2200, height = 1000, res = 140)
    par(mfrow = c(1, 2), mar = c(5, 5, 3, 2))
    if (!is.null(QA_CURVE)) {
      cv <- as.data.frame(QA_CURVE); dcl <- unique(cv$cdecl); cores <- hcl.colors(length(dcl), "Dark 3")
      xl <- seq_len(length(QA_DIST_CLASSES) - 1)
      plot(NA, xlim = range(xl), ylim = c(0, max(cv$le95, 0.1, na.rm = TRUE)), xaxt = "n",
           xlab = "distance to measured ground (m)", ylab = "DTM interpolation error, LE95 (m)",
           main = "Cross-validation: error vs distance to ground")
      axis(1, at = xl, labels = levels(cut(0, QA_DIST_CLASSES, right = FALSE, include.lowest = TRUE)), cex.axis = 0.8)
      for (j in seq_along(dcl)) { s_ <- cv[cv$cdecl == dcl[j], ]; lines(s_$ord, s_$le95, col = cores[j], lwd = 2, type = "b") }
      legend("topleft", legend = paste("slope", dcl, "°"), col = cores, lwd = 2, bty = "n", cex = 0.8)
      abline(h = c(0.3, 0.5), lty = 3, col = "grey50")
    }
    if (!is.null(QA_UNC)) plot(clamp(QA_UNC, 0, 1, values = TRUE), col = hcl.colors(50, "YlOrRd", rev = TRUE),
                               main = "UNCERTAINTY_DTM: interpolation uncertainty (LE95, m)", axes = FALSE)
    dev.off()
  }, silent = TRUE); try(dev.off(), silent = TRUE)
  cat("\n=== QUALITY CONTROL ===\n")
  for (i_ in seq_len(nrow(tab_qa))) cat(sprintf("  [%-12s] %s = %s %s\n", tab_qa$status[i_], tab_qa$indicador[i_],
                                               tab_qa$valor[i_], tab_qa$unidade[i_]))
  cat(sprintf("Summary: %s OK | %s WARNING | %s FAIL (details in %s)\n", n_st[["OK"]], n_st[["WARNING"]], n_st[["FAIL"]],
              basename(saida("QUALITY.csv"))))
}
rl("")
rlf("Report saved to: %s", rel_file)

cat("\n", readLines(rel_file), sep = "\n")
if (OUTPUTS == "essential") {
  tags_chm <- gsub("\\.", "_", sprintf("%.2f", RES_LIST))
  manter <- basename(saida(c(sprintf("DTM_%sm.tif", TAG), sprintf("DSM_%sm.tif", TAG), "DTM_0_05m.tif",
                             sprintf("DTM_%sm.tif", tag_r(DTM_RES_EXTRA)), "CLOUD_classified.laz",
                             "PROFILES_map.png", "PROFILES_table.csv", "PROFILES_lines.gpkg",
                             sprintf("CHM_%sm.tif", tags_chm),
                             "REPORT.txt", "SESSION_INFO.txt", "vehicles_detected.csv",   # SESSION_INFO kept
                             sprintf("mask_removed_%sm.tif", TAG), sprintf("mask_sparse_ground_%sm.tif", TAG),
                             "CHECK_removal_orthophoto.png", "CHECK_candidates_vehicles.png",
                             "candidates_vehicles.csv", "bumps_removed.csv",
                             "CHECK_CHM.png", "CHM_metrics_by_resolution.csv", "CHM_strata_by_resolution.csv",
                             "QUALITY.csv", "CROSS_VALIDATION_DTM.csv", sprintf("UNCERTAINTY_DTM_%sm.tif", TAG),
                             "CHECK_quality.png", "GROUND_LAS_vs_PIPELINE.csv",
                             sprintf("DIFF_GROUND_LAS_minus_PIPELINE_%sm.tif", TAG))))
  todos <- list.files(out_dir)
  manter <- c(manter, grep("^PROFILE_", todos, value = TRUE))
  fora  <- setdiff(todos, manter)
  if (length(fora) > 0) {
    unlink(file.path(out_dir, fora), force = TRUE)
    cat(sprintf("\n>>> OUTPUTS = \"essential\": %d auxiliary files deleted (%s)\n", length(fora),
                paste(fora, collapse = ", ")))
  }
}
# Organizes into subfolders (products, quality, checks, figures)
organizar_saida()
arq_saida <- list.files(out_dir, full.names = TRUE, recursive = TRUE)
cat(sprintf("\n>>> Files generated in %s (%d):\n", out_dir, length(arq_saida)))
for (a in arq_saida) cat(sprintf("    %-55s %8s KB\n", substring(a, nchar(out_dir) + 2),
                                 fmt_n(file.info(a)$size / 1024, 0)))
cat("\n>>> End. Outputs in:", out_dir, "\n")