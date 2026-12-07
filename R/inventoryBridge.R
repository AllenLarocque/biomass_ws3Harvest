# buildWs3Inventory(): translate cohortData into WS3 dev type area table
#
# Note: site quality binning (maxANPP/species$maxANPP → low/med/high) is performed
# by the calling module event (via binSiteQuality() from siteQuality.R) BEFORE
# this function is called. cohortData must already have a `site_quality` column.
# This separation keeps the pure-R aggregation logic unit-testable without SpaDES.

# dominantCohort(): one row per pixelGroup, the cohort with the most biomass. ws3 holds each
# pixel in one development type and age, so the aspatial inventory (buildWs3Inventory) and the
# raster inventory (buildInventoryRaster) must both use this, or the schedule cannot be allocated.
dominantCohort <- function(cohortData) {
  cohortData[cohortData[, .I[which.max(B)], by = pixelGroup]$V1]
}

# ws3AgeClass(): stand age for ws3, in years, floored to a multiple of the period length.
# ws3 ages stands by period_length per period, and its yield curves and operability limits are
# in years. Binning keeps one age per period step, as the model only visits those.
ws3AgeClass <- function(age, periodLength) {
  as.integer(floor(age / periodLength) * periodLength)
}

# ws3PixelArea(): forested area per pixel group, data.table(pixelGroup, area_ha). Every cell gets
# the area ws3.spatial.ForestRaster will use for it, (x resolution in m)^2, so the LP and the
# raster allocation count the same hectares; grids where that is wrong are refused.
ws3PixelArea <- function(pixelGroupMap) {
  if (terra::is.lonlat(pixelGroupMap) || !isTRUE(terra::linearUnits(pixelGroupMap) == 1)) {
    stop("ws3PixelArea: pixelGroupMap must be in a projected CRS in metres")
  }
  res <- terra::res(pixelGroupMap)
  if (!isTRUE(all.equal(res[1], res[2]))) {
    stop("ws3PixelArea: pixelGroupMap must have square cells (resolution ", paste(res, collapse = " x "), ")")
  }
  pg <- terra::values(pixelGroupMap, mat = FALSE)
  data.table(pixelGroup = pg[!is.na(pg) & pg > 0L])[, .(area_ha = .N * res[1]^2 / 1e4), by = pixelGroup]
}

buildWs3Inventory <- function(cohortData, pixelArea, periodLength,
                               minHarvestAge = 40L, extraThemes = character(0), curveKeys = FALSE) {
  # cohortData must have columns: pixelGroup, speciesCode, ecoregionGroup,
  #   age, B, site_quality (pre-binned by binSiteQuality)
  # pixelArea: data.table(pixelGroup, area_ha)
  # periodLength: integer, years per WS3 period (for age class binning)
  # minHarvestAge: minimum age, in years, for harvestable flag
  # extraThemes: names of columns of cohortData appended, in order, to the dev type key as
  #   further ws3 themes (e.g. the zone combination); none by default
  # curveKeys: FALSE (default): the dev type key is speciesCode|site_quality|ecoregion (any curveID
  #   column is ignored). TRUE (curveSource "yieldCurves"): it is the stand table's `curveID` column
  #   (then the extraThemes)

  stopifnot(
    is.data.table(cohortData),
    is.data.table(pixelArea),
    all(c("pixelGroup", "speciesCode", "ecoregionGroup", "age", "site_quality", "B") %in% names(cohortData)),
    all(c("pixelGroup", "area_ha") %in% names(pixelArea)),
    is.character(extraThemes), all(extraThemes %in% names(cohortData)),
    length(periodLength) == 1L, periodLength > 0,
    length(minHarvestAge) == 1L, minHarvestAge >= 0,
    !isTRUE(curveKeys) || "curveID" %in% names(cohortData)
  )

  if (nrow(cohortData) == 0L) {
    return(data.table(devTypeKey = character(), age_class = integer(), area_ha = numeric(),
                      harvestable = logical()))
  }

  # Each pixel group counts once, under its dominant cohort, so areas sum to the forested area
  cd <- dominantCohort(cohortData)

  # Build dev type key for each cohort (scalar devTypeTupleKey called row-by-row)
  if (isTRUE(curveKeys)) cd[, devTypeKey := as.character(curveID)] else
    cd[, devTypeKey  := mapply(devTypeTupleKey, speciesCode, site_quality, ecoregionGroup)]
  if (length(extraThemes))
    cd[, devTypeKey := do.call(paste, c(list(devTypeKey), lapply(.SD, as.character), sep = "|")),
       .SDcols = extraThemes]
  cd[, age_class   := ws3AgeClass(age, periodLength)]
  cd[, harvestable := age >= minHarvestAge]

  cd <- merge(cd, pixelArea, by = "pixelGroup", all.x = TRUE)

  n_missing_area <- sum(is.na(cd$area_ha))
  if (n_missing_area > 0) {
    warning("buildWs3Inventory: ", n_missing_area,
            " cohort(s) have no matching pixelArea entry — area will be treated as NA")
  }

  inv <- cd[, .(area_ha = sum(area_ha, na.rm = TRUE),
                harvestable = any(harvestable)),
            by = .(devTypeKey, age_class)]
  inv[]
}

# loadWs3Inventory(): replace the inventory held by a ws3 ForestModel with `inv`.
# With `keys` (the development type keys of this plan's curves), rows of other keys are left out
# too, although an earlier plan may have created their development type; counted in the warning.
# Always period 0: ForestModel.reset() starts the plan from period 0's areas and discards the
# others, so loading any other period leaves ws3 replanning from the first inventory it saw.
# inv: data.table(devTypeKey, age_class, area_ha)
loadWs3Inventory <- function(fm, inv, keys = NULL) {
  dropped <- 0
  if (!is.null(keys)) {
    out <- !inv$devTypeKey %in% keys
    dropped <- sum(inv$area_ha[out])
    inv <- inv[!out]
  }
  reticulate::py_run_string("
def _ws3_load_inventory(fm, keys, ages, areas):
    for dt in fm.dtypes.values():
        dt.reset_areas(0)
    missing = 0.
    for key, age, area in zip(keys, ages, areas):
        dtk = tuple(key.split('|'))
        if dtk in fm.dtypes:
            fm.dt(dtk).area(0, int(age), float(area))
        else:
            missing += float(area)
    return missing
")
  load_fn <- reticulate::py_eval("_ws3_load_inventory")
  missing <- reticulate::py_to_r(load_fn(fm, as.list(inv$devTypeKey), as.list(inv$age_class),
                                         as.list(inv$area_ha))) + dropped
  if (missing > 0) {
    warning("loadWs3Inventory: ", round(missing, 2), " ha left out of the plan: ",
            "its development types have no yield curve")
  }
  invisible(fm)
}
