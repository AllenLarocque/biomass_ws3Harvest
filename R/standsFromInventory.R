# The ws3 stand table from the shared stand inventory (`standInventory`, one row per forested
# pixel: pixelIndex, standID, year, age, leadingSpecies, ...), read by column name.
#
# The stand table is what the plan builds from cohortData by default: one row per stand, with the
# columns of cohortData (site_quality included), the stand ID in `pixelGroup`. By default the stand
# is the pixel group and its row is the pixel group's largest cohort (dominantCohort()). From the
# inventory, the stand is the inventory's standID, its age and species are the inventory's age and
# leadingSpecies, and its ecoregion and site quality are those of the leading species' cohorts in
# the stand's pixel group (pixelGroupMap and cohortData): the inventory has no ecoregion.

standInventoryColumns <- c("pixelIndex", "standID", "year", "age", "leadingSpecies")

# checkStandInventory(): stop unless `standInventory` has the required columns and, when it has any
# rows, is for `year` only. An inventory with no rows is accepted (no forest: no stands).
checkStandInventory <- function(standInventory, year = NULL) {
  missingCols <- setdiff(standInventoryColumns, names(standInventory))
  if (length(missingCols))
    stop("standInventory is missing column(s): ", paste(missingCols, collapse = ", "))
  if (!is.null(year) && NROW(standInventory) > 0L) {
    invYear <- unique(standInventory$year)
    if (length(invYear) != 1L || is.na(invYear) || invYear != year)
      stop("standInventory is for year ", paste(invYear, collapse = ", "),
           " but the simulation year is ", year)
  }
  invisible(standInventory)
}

# inventoryPixels(): the inventory's pixels that can be planned, data.table(pixelIndex, standID,
# age, leadingSpecies): rows with NA age or leadingSpecies are left out (they are not planned).
inventoryPixels <- function(standInventory) {
  checkStandInventory(standInventory)
  inv <- data.table(pixelIndex = as.integer(standInventory$pixelIndex),
                    standID = as.integer(standInventory$standID),
                    age = as.numeric(standInventory$age),
                    leadingSpecies = as.character(standInventory$leadingSpecies))
  if (anyDuplicated(inv$pixelIndex)) stop("standInventory has duplicate pixelIndex values")
  inv <- inv[!is.na(age) & !is.na(leadingSpecies)]
  if (anyNA(inv$standID) || any(inv$standID <= 0L))
    stop("standInventory: standID must be a positive integer wherever age and leadingSpecies are given")
  inv
}

# standMapFromInventory(): SpatRaster like pixelGroupMap, holding each planned inventory pixel's
# standID (NA elsewhere). It takes the place of pixelGroupMap for the pixel areas and the raster
# inventory, so stands are counted and allocated by standID.
standMapFromInventory <- function(standInventory, pixelGroupMap) {
  inv <- inventoryPixels(standInventory)
  vals <- rep(NA_integer_, terra::ncell(pixelGroupMap))
  vals[inv$pixelIndex] <- inv$standID
  terra::setValues(terra::rast(pixelGroupMap), vals)
}

# standsFromInventory(): the stand table (see the top of this file) from `standInventory`.
#
#   standInventory  data.table, one row per forested pixel (columns standInventoryColumns)
#   cohortData      LandR cohorts with site_quality (binned by binSiteQuality)
#   pixelGroupMap   SpatRaster of pixel groups
#
# Each stand's row is the largest cohort of its leading species in its pixel group, with `age`
# replaced by the inventory's age (floored to whole years when cohortData's age is integer) and
# `pixelGroup` by the standID. Stands are in the order of their pixel group's first row in
# cohortData, then by standID, as dominantCohort() orders pixel groups. Stops when a pixel's
# leading species has no cohort in its pixel group, or when a stand has more than one age,
# leading species, ecoregion or site quality.
standsFromInventory <- function(standInventory, cohortData, pixelGroupMap) {
  stopifnot(is.data.table(cohortData), inherits(pixelGroupMap, "SpatRaster"),
            all(c("pixelGroup", "speciesCode", "ecoregionGroup", "age", "B", "site_quality")
                %in% names(cohortData)))
  inv <- inventoryPixels(standInventory)
  if (nrow(inv) == 0L) return(cohortData[0])

  inv[, pixelGroup := as.integer(terra::values(pixelGroupMap, mat = FALSE)[pixelIndex])]

  # per pixel group and species, the species' largest cohort (the first one on a tie)
  top <- cohortData[cohortData[, .I[which.max(B)], by = list(pixelGroup, speciesCode)]$V1]
  top[, topRow := .I]
  inv[, topRow := top[inv, on = list(pixelGroup, speciesCode = leadingSpecies), x.topRow]]
  if (anyNA(inv$topRow)) {
    bad <- inv[is.na(topRow)]
    stop("standInventory: ", nrow(bad), " pixel(s) have no cohort of their leadingSpecies in ",
         "their pixel group (pixelGroupMap and cohortData), e.g. pixelIndex ",
         paste(head(bad$pixelIndex, 5), collapse = ", "))
  }
  inv[, `:=`(ecoregionGroup = top$ecoregionGroup[topRow], site_quality = top$site_quality[topRow])]

  # one age, species, ecoregion and site quality per stand
  for (col in c("age", "leadingSpecies", "ecoregionGroup", "site_quality")) {
    n <- inv[, list(n = data.table::uniqueN(get(col))), by = standID][n > 1L]
    if (nrow(n))
      stop("standInventory: stand(s) ", paste(head(n$standID, 5), collapse = ", "),
           " have more than one ", if (col %in% c("ecoregionGroup", "site_quality"))
             paste(col, "(from their pixel groups)") else col)
  }

  # one row per stand: its first pixel's pixel group gives the cohort row
  st <- inv[order(pixelIndex)][, .SD[1L], by = standID, .SDcols = c("pixelGroup", "topRow", "age")]
  pgOrder <- match(st$pixelGroup, unique(cohortData$pixelGroup))
  st <- st[order(pgOrder, standID)]
  stands <- top[st$topRow]
  stands[, topRow := NULL]
  standIDs <- st$standID
  storage.mode(standIDs) <- storage.mode(cohortData$pixelGroup)
  standAges <- if (is.integer(cohortData$age)) as.integer(floor(st$age)) else st$age
  stands[, `:=`(pixelGroup = standIDs, age = standAges)]
  stands[]
}
