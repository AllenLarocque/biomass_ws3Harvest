# This module's clearcut history, kept across plans with useHarvestConstraints.
#
# A cell this module clearcut that has no cohorts at a later plan (nothing regenerated, or
# regeneration not yet simulated) has no stand in that plan: no pixel group, and no inventory
# row. Left out, its area would drop out of its zones and its young age with it, so a later plan
# would see a zone's young share as smaller than it is, and maxShareBelowAge (including the check
# for zones already over their limit) would not hold across plans. Such cells therefore enter each
# plan as stands of their own development type: first theme `cutNotRegeneratedCode`, site quality
# and ecoregion "none", a zero-volume yield curve and no harvest operability, aged the years since
# their cut, one stand per cut year. In the plan they are split by zone combination like any other
# stand, so they count in their zones' areas, in each share row's young area while younger than
# belowAge, and in ws3ZonesOverLimit(). A cut cell back in the plan's stands (it has cohorts, or
# an inventory row with age and leading species, again) is planned from those, and leaves the
# history.

# The first-theme value (in place of a species code) of the cut cells' development type
cutNotRegeneratedCode <- "cutNotRegenerated"

# The development type key of the cut cells (without the zone combination)
cutNotRegeneratedKey <- function() devTypeTupleKey(cutNotRegeneratedCode, "none", "none")

# recordCuts(): `history` (data.table(pixelIndex, year), or NULL) with `cells` cut in `year`: one
# row per cell, the year of its last cut, in pixelIndex order
recordCuts <- function(history, cells, year) {
  if (is.null(history)) history <- data.table(pixelIndex = integer(), year = integer())
  cells <- unique(as.integer(cells))
  if (!length(cells)) return(history)
  if (length(year) != 1L || is.na(year)) stop("recordCuts: year must be one number")
  out <- rbind(history[!pixelIndex %in% cells],
               data.table(pixelIndex = cells, year = rep(as.integer(year), length(cells))))
  data.table::setorderv(out, "pixelIndex")
  out[]
}

# addCutStands(): the plan's stands and stand map, with the cut cells of `history` that the map
# leaves out (NA or 0) added as stands (see the top of this file).
#
#   stands    stand table (or cohorts), the stand's ID in `pixelGroup`
#   standMap  SpatRaster of stand IDs (NA or 0 where there is no stand)
#   history   recordCuts() result, or NULL
#   planYear  year of the plan; cells are aged planYear - cut year (cuts in planYear or later are
#             ignored)
#
# Returns list(stands, standMap, history, nCells): the new stands get IDs above every stand ID of
# `stands` and `standMap`, one per cut year; `history` drops the cells that are in `standMap` (they
# are planned from their own stands again); nCells is the number of cut cells added.
addCutStands <- function(stands, standMap, history, planYear) {
  same <- list(stands = stands, standMap = standMap, history = history, nCells = 0L)
  if (is.null(history) || !nrow(history)) return(same)
  ids <- terra::values(standMap, mat = FALSE)
  inMap <- history$pixelIndex >= 1L & history$pixelIndex <= length(ids)
  if (any(!inMap)) stop("addCutStands: cut history has cells outside the stand map")
  inModel <- !is.na(ids[history$pixelIndex]) & ids[history$pixelIndex] != 0
  history <- history[!inModel]
  same$history <- history
  h <- history[year < planYear]
  if (!nrow(h)) return(same)

  h <- data.table::copy(h)[, age := as.integer(planYear) - year]
  ages <- sort(unique(h$age))
  firstID <- max(c(0, ids, stands$pixelGroup), na.rm = TRUE)
  newIDs <- firstID + seq_along(ages)
  if (is.numeric(ids)) storage.mode(newIDs) <- storage.mode(ids)
  new <- data.table(pixelGroup = newIDs, speciesCode = cutNotRegeneratedCode, site_quality = "none",
                    ecoregionGroup = "none", age = ages, B = 0)
  if ("curveID" %in% names(stands)) new[, curveID := cutNotRegeneratedKey()]   # curveSource "yieldCurves"
  for (col in c("pixelGroup", "age", "B"))
    if (col %in% names(stands)) storage.mode(new[[col]]) <- storage.mode(stands[[col]])
  ids[h$pixelIndex] <- newIDs[match(h$age, ages)]
  list(stands = rbind(stands, new, fill = TRUE),
       standMap = terra::setValues(terra::rast(standMap), ids),
       history = history, nCells = nrow(h))
}

# cutNotRegeneratedCurve(): the zero-volume yield curve of the cut cells' development type, on
# ages 0..maxAge
cutNotRegeneratedCurve <- function(maxAge) {
  data.table(age = c(0L, as.integer(maxAge)), vol_m3ha = c(0, 0))
}
