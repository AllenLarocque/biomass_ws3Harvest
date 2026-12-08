# buildInventoryRaster(): convert cohortData + pixelGroupMap to a 3-band inventory GeoTIFF
# for ws3.spatial.ForestRaster.
#
# Arguments:
#   cohortData    data.table — must have: pixelGroup, speciesCode, site_quality,
#                              ecoregionGroup, age, B (site_quality pre-binned by caller)
#   pixelGroupMap SpatRaster — integer pixel group IDs; NA where no forest
#   period_length integer    — years per WS3 period (for age class binning)
#   base_year     integer    — current calendar year (= time(sim)); used in filename
#   out_dir       character  — output directory (same dir step 8 reads from)
#
#   extraThemes character  — columns of cohortData that are further ws3 themes after the 3 dev
#                              type columns (e.g. the zone combination); none by default
#
# With curveKeys = TRUE (curveSource "yieldCurves"), the 3 dev type themes are the
# three '|'-separated parts of curveID instead (in the speciesCode, site_quality and ecoregionGroup
# columns of hdt_table), as buildWs3Inventory() keys development types by curveID.
#
# Returns: list(path = character scalar, hdt_table = data.table(hash_val, speciesCode,
#                                                                site_quality, ecoregionGroup,
#                                                                <extraThemes>))
#
# GeoTIFF band layout (INT4S, nodata=0):
#   Band 1: ws3.common.hash_dt((speciesCode, site_quality, ecoregionGroup, <extraThemes>)) for dominant cohort
#   Band 2: age class in years for dominant cohort, as in buildWs3Inventory (ws3AgeClass)
#   Band 3: pixelGroup ID (block ID for ForestRaster randblk allocation)
#
# Non-forest pixels (NA in pixelGroupMap) are written as 0 in all bands.
# ForestRaster.__init__ identifies non-forest as band1 == 0.

buildInventoryRaster <- function(cohortData, pixelGroupMap, period_length, base_year, out_dir,
                                 extraThemes = character(0), curveKeys = FALSE) {
  themeCols <- c("speciesCode", "site_quality", "ecoregionGroup", extraThemes)
  stopifnot(
    data.table::is.data.table(cohortData),
    inherits(pixelGroupMap, "SpatRaster"),
    all(c("pixelGroup", "speciesCode", "site_quality", "ecoregionGroup", "age", "B", extraThemes)
        %in% names(cohortData)),
    length(period_length) == 1L, period_length > 0L,
    length(base_year) == 1L,
    length(out_dir) == 1L
  )

  # ── 1. Dominant cohort per pixelGroup (max B) ─────────────────────────────
  dom <- dominantCohort(cohortData)
  if (isTRUE(curveKeys)) {
    parts <- strsplit(as.character(dom$curveID), "|", fixed = TRUE)
    if (any(lengths(parts) != 3L))
      stop("buildInventoryRaster: curveID must be three '|'-separated parts")
    dom[, c("speciesCode", "site_quality", "ecoregionGroup") :=
          list(vapply(parts, `[`, "", 1L), vapply(parts, `[`, "", 2L), vapply(parts, `[`, "", 3L))]
  }
  dom <- dom[, c("pixelGroup", themeCols, "age"), with = FALSE]

  # ── 2. Hash unique dev type tuples via ws3.common.hash_dt ─────────────────
  # Import once; hash_dt(tuple) → numpy int32. py_to_r returns R numeric (double),
  # so as.integer() is required for correct INT4S rasterization.
  ws3_common    <- reticulate::import("ws3.common")
  unique_dtypes <- unique(dom[, themeCols, with = FALSE])
  unique_dtypes[, hash_val := vapply(seq_len(.N), function(i) {
    as.integer(reticulate::py_to_r(
      ws3_common$hash_dt(do.call(reticulate::tuple, lapply(themeCols, function(cc) unique_dtypes[[cc]][i])))
    ))
  }, integer(1L))]

  if (any(unique_dtypes$hash_val == 0L))
    stop("buildInventoryRaster: hash_dt returned 0 for dev-type tuple(s) ",
         paste(do.call(paste, unique_dtypes[hash_val == 0L, themeCols, with = FALSE]), collapse = ", "),
         " — 0 is reserved as the non-forest sentinel in the inventory GeoTIFF")

  ## with curve IDs as keys (any provider's), two development types on one hash would share the
  ## ForestRaster's hash map entry (hash_dt() joins the themes with '.', so "a.b|c" and "a|b.c"
  ## collide): stop rather than allocate one's cut to the other's cells
  if (isTRUE(curveKeys) && anyDuplicated(unique_dtypes$hash_val)) {
    h <- unique_dtypes$hash_val[duplicated(unique_dtypes$hash_val)][1]
    stop("buildInventoryRaster: development types ",
         paste(do.call(paste, c(unique_dtypes[hash_val == h, themeCols, with = FALSE], sep = "|")),
               collapse = " and "),
         " have the same ws3 hash (ws3.common.hash_dt joins the themes with '.'); rename a curveID")
  }

  dom <- merge(dom, unique_dtypes, by = themeCols, all.x = TRUE)

  # ── 3. Age class and block ID ────────────────────────────────────────
  dom[, age_class := ws3AgeClass(age, period_length)]
  dom[, block_id    := as.integer(pixelGroup)]

  # ── 4. Rasterize: one classify() call per band ───────────────────────────
  # cbind(from, to): pixelGroup IDs → band values.
  # others=NA ensures pixel groups absent from dom (no cohortData entry) become NA → 0.
  # Without others=NA, terra::classify keeps the original integer, bypassing the NA→0 step.
  pg <- as.integer(dom$pixelGroup)

  band1 <- terra::classify(pixelGroupMap, cbind(pg, dom$hash_val),    others = NA)
  band2 <- terra::classify(pixelGroupMap, cbind(pg, dom$age_class),    others = NA)
  band3 <- terra::classify(pixelGroupMap, cbind(pg, dom$block_id),     others = NA)

  inv_rast <- c(band1, band2, band3)

  # Replace NA (non-forest) with 0: ForestRaster identifies non-forest as band1 == 0.
  # If terra's INT4S NA sentinel (-2147483648) were written, rasterio would read it
  # as a large negative hash, misidentifying non-forest pixels as forested.
  inv_rast[is.na(inv_rast)] <- 0L

  inv_path <- file.path(out_dir, sprintf("inventory_%d.tif", as.integer(base_year)))
  terra::writeRaster(inv_rast, inv_path, datatype = "INT4S",
                     gdal = "COMPRESS=LZW", NAflag = 0L, overwrite = TRUE)

  # ── 5. Return path (scalar string) + hdt_table ────────────────────────────
  list(
    path      = as.character(inv_path),
    hdt_table = unique_dtypes[, c("hash_val", themeCols), with = FALSE]
  )
}

# ws3ExactAgeAllocation(): make a ws3.spatial.ForestRaster take only cells of exactly the
# scheduled age. ws3 (1.0.5) accepts cells within one period length of it, so with 10-year age
# classes an age-40 prescription can cut age-30 cells, below the minimum harvest age. During each
# call, other ages are moved out of reach and then restored; cells it transitions are all of the
# scheduled age, so none of them is shifted back. Remove once ws3 matches ages exactly.
ws3ExactAgeAllocation <- function(fr) {
  reticulate::py_run_string("
def _ws3_exact_age(fr):
    orig = fr._transition_cells
    def _transition_cells(from_dtk, from_age, *args, **kwargs):
        ages = fr._x[1]
        away = (ages != from_age) & (fr._x[0] != 0)
        ages[away] += 1000000
        try:
            return orig(from_dtk, from_age, *args, **kwargs)
        finally:
            ages[away] -= 1000000
    fr._transition_cells = _transition_cells
    return fr
")
  reticulate::py_eval("_ws3_exact_age")(fr)
  invisible(fr)
}

# ws3AllocateSpatial(): allocate the solved schedule of the current period to cells, writing one
# clearcut_<year>.tif (and null_<year>.tif) per year of the period into outDir.
#
# Arguments:
#   fm           ws3 ForestModel, with the solution applied (applyWs3Solution)
#   hdtTable     data.table(hash_val, <one column per theme, in theme order>), as returned by
#                buildInventoryRaster()$hdt_table. The number of theme columns must equal the
#                model's theme count (fm.nthemes()), which also sets the all-wildcard mask.
#   invPath      path of the inventory GeoTIFF (buildInventoryRaster()$path)
#   outDir       folder to write the rasters into
#   baseYear     calendar year of the period's first year
#   periodLength years per period
#   cellArea     NULL (default), or the area in hectares ForestRaster counts per cell. NULL keeps
#                ws3's own, (x resolution in m)^2; pass the area the LP inventory used per cell.
#   seed         NULL (default): nothing is seeded. Otherwise one non-negative integer (the
#                `pythonSeed` parameter): the random number generators are seeded from (seed,
#                baseYear) with seedWs3Rngs() just before the allocation.
#
# Returns the ws3.spatial.ForestRaster, invisibly.
ws3AllocateSpatial <- function(fm, hdtTable, invPath, outDir, baseYear, periodLength,
                               cellArea = NULL, seed = NULL) {
  if (!is.null(cellArea) && !(length(cellArea) == 1L && is.finite(cellArea) && cellArea > 0))
    stop("ws3AllocateSpatial: cellArea must be NULL or one positive number")
  py_main <- reticulate::import_main()
  py_main$`_ws3fm`             <- fm
  py_main$`_ws3_hdt_table`     <- reticulate::r_to_py(hdtTable)
  py_main$`_ws3_inv_path`      <- as.character(invPath)
  py_main$`_ws3_snk_path`      <- as.character(outDir)
  py_main$`_ws3_base_year`     <- as.integer(baseYear)
  py_main$`_ws3_period_length` <- as.integer(periodLength)

  reticulate::py_run_string("
import ws3.common as _ws3c, ws3.spatial as _ws3s
# One theme column per model theme, in theme order (the 3 LandR dev type columns by default),
# checked before anything below changes the model
_theme_cols = [c for c in _ws3_hdt_table.columns if c != 'hash_val']
if len(_theme_cols) != _ws3fm.nthemes():
    raise ValueError('ws3AllocateSpatial: the inventory table has %d theme columns (%s), the ws3 model %d themes'
                     % (len(_theme_cols), ', '.join(_theme_cols), _ws3fm.nthemes()))
# Workaround for ws3 (<= 1.0.5, main 2026-08): a transition with no age condition is stored
# under age -1, and ForestModel.apply_action() falls back to it, but
# ForestRaster.allocate_schedule() looks transitions up by exact age, with no fallback, and
# raises KeyError: ('null', 9). Copy each age -1 transition to every age that has none: the
# same target, so the aspatial model is unchanged. Remove once ws3 falls back to -1 there.
for _dt in _ws3fm.dtypes.values():
    for (_acode, _age), _target in list(_dt.transitions.items()):
        if _age == -1:
            for _a in range(0, _ws3fm.max_age + 1):
                _dt.transitions.setdefault((_acode, _a), _target)
_hdt_map = {
    int(row['hash_val']): tuple(row[c] for c in _theme_cols)
    for _, row in _ws3_hdt_table.iterrows()
}
_fr = _ws3s.ForestRaster(
    hdt_map          = _hdt_map,
    hdt_func         = _ws3c.hash_dt,
    src_path         = _ws3_inv_path,
    snk_path         = _ws3_snk_path,
    acode_map        = {'clearcut': 'clearcut', 'null': 'null'},  # every applied action needs a sink
    forestmodel      = _ws3fm,
    base_year        = _ws3_base_year,
    period_length    = _ws3_period_length,
    horizon          = 1,
    piggyback_acodes = {}
)
")
  fr <- reticulate::py_eval("_fr", convert = FALSE)
  if (!is.null(cellArea)) reticulate::py_set_attr(fr, "_pixel_area", as.numeric(cellArea))
  ws3ExactAgeAllocation(fr)
  if (!is.null(seed)) seedWs3Rngs(seed, baseYear)
  reticulate::py_run_string("_fr.allocate_schedule(mask=tuple(['?'] * _ws3fm.nthemes()), sda_mode='randblk', nthresh=1)")
  invisible(fr)
}

# pythonSeedArg(): the `pythonSeed` parameter as ws3AllocateSpatial()'s `seed`: NULL (nothing is
# seeded) when NA, otherwise one non-negative integer.
pythonSeedArg <- function(pythonSeed) {
  if (length(pythonSeed) == 0 || is.na(pythonSeed[1])) return(NULL)
  if (length(pythonSeed) != 1 || pythonSeed < 0 || pythonSeed != round(pythonSeed))
    stop("biomass_ws3Harvest: pythonSeed must be NA or one non-negative integer")
  as.integer(pythonSeed)
}

# seedWs3Rngs(): seed the random number generators ws3's spatial allocation draws from, from
# `seed` and `year`. ws3.spatial.ForestRaster.allocate_schedule() picks cells and, in block mode
# (randblk), shuffles blocks with numpy's global RandomState (np.random.choice,
# np.random.shuffle), which R's set.seed() does not reach. numpy's global RandomState is seeded
# with [seed, year] and Python's `random` with "seed-year" (as spades_ws3's seed_rngs()), so each
# (seed, year) has its own stream: years differ from each other but repeat from run to run.
seedWs3Rngs <- function(seed, year) {
  seed <- pythonSeedArg(seed)
  if (is.null(seed)) stop("seedWs3Rngs: seed must be one non-negative integer")
  if (length(year) != 1L || is.na(year) || year < 0 || year != round(year))
    stop("seedWs3Rngs: year must be one non-negative integer")
  reticulate::py_run_string(sprintf(
    "import numpy as _np, random as _random\n_np.random.seed([%d, %d])\n_random.seed('%d-%d')",
    seed, as.integer(year), seed, as.integer(year)))
  invisible(NULL)
}
