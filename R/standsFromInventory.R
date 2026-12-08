# The ws3 stand table from the shared stand inventory (`standInventory`, one row per forested
# pixel: pixelIndex, standID, year, age, leadingSpecies, ...), read by column name.
#
# The stand table is what the plan builds from cohortData by default: one row per stand, with the
# columns of cohortData (site_quality included), the stand's block ID in `pixelGroup`. By default
# the stand is the pixel group and its row is the pixel group's largest cohort (dominantCohort()).
# From the inventory, the stand is the inventory's standID, its age and species are the inventory's
# age and leadingSpecies, and its ecoregion and site quality are those of the leading species'
# cohorts in the stand's pixel group (pixelGroupMap and cohortData): the inventory has no ecoregion.
# With curveSource "yieldCurves" the stand's key is the inventory's curveID instead, and the stand
# table comes from the inventory alone (curveStandsFromInventory()).
#
# Block IDs: ws3 needs positive stand (block) IDs, and 0 marks non-forest in the raster inventory,
# while the inventory schema allows any integer standID. When every planned standID is positive it
# is its own block ID (so standID = pixelGroup gives the default path's blocks); otherwise all
# planned stands get block IDs 1..n in increasing standID order. The stand table carries the lookup
# as attribute "standLookup", data.table(blockID, standID).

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

# inventoryPixels(): the inventory's pixels that can be planned, checked once per plan:
# data.table(pixelIndex, standID, blockID, age, leadingSpecies, pixelGroup), with attribute
# "pixelGroupMapCells" (ncell of pixelGroupMap). Rows with NA age or leadingSpecies are left out
# (they are not planned). With `year`, the inventory must be for that year (checkStandInventory()).
# Stops on pixelIndex outside 1..ncell(pixelGroupMap), duplicate pixelIndex, NA standID, and
# planned pixels with no pixel group (NA or 0 in pixelGroupMap). With `curveID = TRUE` (curveSource
# "yieldCurves"), the result also has the inventory's `curveID` (character), the planned pixels are
# those with age and curveID (leadingSpecies may be NA), and a pixel with age and leadingSpecies but
# NA curveID, or an inventory with no curveID column, stops.
inventoryPixels <- function(standInventory, pixelGroupMap, year = NULL, curveID = FALSE) {
  checkStandInventory(standInventory, year)
  if (isTRUE(curveID) && !"curveID" %in% names(standInventory))
    stop("standInventory has no curveID column (curveSource = \"yieldCurves\" reads it)")
  nCells <- terra::ncell(pixelGroupMap)
  inv <- data.table(pixelIndex = wholeIntegers(standInventory$pixelIndex, "pixelIndex"),
                    standID = wholeIntegers(standInventory$standID, "standID"),
                    age = as.numeric(standInventory$age),
                    leadingSpecies = as.character(standInventory$leadingSpecies))
  if (isTRUE(curveID)) inv[, curveID := as.character(standInventory$curveID)]
  outside <- inv[is.na(pixelIndex) | pixelIndex < 1L | pixelIndex > nCells, pixelIndex]
  if (length(outside))
    stop("standInventory: ", length(outside), " pixelIndex value(s) outside 1..", nCells,
         " (the cells of pixelGroupMap), e.g. ", paste(head(outside, 5), collapse = ", "))
  if (anyDuplicated(inv$pixelIndex)) stop("standInventory has duplicate pixelIndex values")
  if (isTRUE(curveID)) {
    ## planned: age and curveID given (a classified pixel needs no leading species); a pixel with
    ## age and leadingSpecies but no curveID is unclassified forest and stops below
    inv <- inv[!is.na(age) & (!is.na(curveID) | !is.na(leadingSpecies))]
    if (anyNA(inv$standID))
      stop("standInventory: standID is NA where age and curveID (or leadingSpecies) are given")
  } else {
    inv <- inv[!is.na(age) & !is.na(leadingSpecies)]
    if (anyNA(inv$standID))
      stop("standInventory: standID is NA where age and leadingSpecies are given")
  }
  if (isTRUE(curveID) && anyNA(inv$curveID))
    stop("standInventory: ", sum(is.na(inv$curveID)), " pixel(s) with age and leadingSpecies have ",
         "no curveID, e.g. pixelIndex ", paste(head(inv$pixelIndex[is.na(inv$curveID)], 5), collapse = ", "))

  if (any(inv$standID <= 0L)) inv[, blockID := match(standID, sort(unique(standID)))] else
    inv[, blockID := standID]

  inv[, pixelGroup := as.integer(terra::values(pixelGroupMap, mat = FALSE)[pixelIndex])]
  noGroup <- inv[is.na(pixelGroup) | pixelGroup == 0L, pixelIndex]
  if (length(noGroup))
    stop("standInventory: ", length(noGroup), " pixel(s) have no pixel group in pixelGroupMap ",
         "(NA or 0), e.g. pixelIndex ", paste(head(noGroup, 5), collapse = ", "))
  data.table::setcolorder(inv, c("pixelIndex", "standID", "blockID", "age", "leadingSpecies", "pixelGroup"))
  data.table::setattr(inv, "pixelGroupMapCells", nCells)
  inv[]
}

# wholeIntegers(): `x` as integer, stopping (naming the column) on values that are not whole
# numbers in the integer range, rather than truncating them; NA stays NA
wholeIntegers <- function(x, name) {
  if (is.integer(x)) return(x)
  if (!is.numeric(x) && !all(is.na(x)))
    stop("standInventory: ", name, " must be whole numbers, not ", class(x)[1])
  x <- as.numeric(x)
  bad <- !is.na(x) & (!is.finite(x) | x != round(x) | abs(x) > .Machine$integer.max)
  if (any(bad))
    stop("standInventory: ", sum(bad), " ", name, " value(s) are not whole numbers in the integer ",
         "range, e.g. ", paste(head(x[bad], 5), collapse = ", "))
  as.integer(x)
}

# The inventoryPixels() of `x`, which is a standInventory or already an inventoryPixels() result
asInventoryPixels <- function(x, pixelGroupMap, curveID = FALSE) {
  if (!is.null(attr(x, "pixelGroupMapCells"))) {
    if (!identical(attr(x, "pixelGroupMapCells"), terra::ncell(pixelGroupMap)))
      stop("inventory pixels were made for another pixelGroupMap")
    if (isTRUE(curveID) && !"curveID" %in% names(x))
      stop("inventory pixels were made without curveID (inventoryPixels(curveID = TRUE))")
    return(x)
  }
  inventoryPixels(x, pixelGroupMap, curveID = curveID)
}

# standMapFromInventory(): SpatRaster like pixelGroupMap, holding each planned inventory pixel's
# block ID (NA elsewhere). It takes the place of pixelGroupMap for the stand areas and the raster
# inventory, so stands are counted and allocated by stand. `standInventory` may be an
# inventoryPixels() result.
standMapFromInventory <- function(standInventory, pixelGroupMap) {
  inv <- asInventoryPixels(standInventory, pixelGroupMap)
  vals <- rep(NA_integer_, terra::ncell(pixelGroupMap))
  vals[inv$pixelIndex] <- inv$blockID
  terra::setValues(terra::rast(pixelGroupMap), vals)
}

# standsFromInventory(): the stand table (see the top of this file) from `standInventory`, for
# curveSource "ws3YieldCurves" (the stand's key comes from its cohort; for curveSource "yieldCurves"
# see curveStandsFromInventory() below).
#
#   standInventory  data.table, one row per forested pixel (columns standInventoryColumns), or an
#                   inventoryPixels() result
#   cohortData      LandR cohorts with site_quality (binned by binSiteQuality)
#   pixelGroupMap   SpatRaster of pixel groups
#
# Each stand's row is the largest cohort of its leading species in its pixel group, with `age`
# replaced by the inventory's age (floored to whole years when cohortData's age is integer) and
# `pixelGroup` by the block ID. Stands are in the order of their pixel group's first row in
# cohortData, then by block ID, as dominantCohort() orders pixel groups. Stops when a pixel's
# leading species has no cohort in its pixel group, or when a stand has more than one age,
# leading species, ecoregion or site quality.
standsFromInventory <- function(standInventory, cohortData, pixelGroupMap) {
  stopifnot(is.data.table(cohortData), inherits(pixelGroupMap, "SpatRaster"),
            all(c("pixelGroup", "speciesCode", "ecoregionGroup", "age", "B", "site_quality")
                %in% names(cohortData)))
  inv <- data.table::copy(asInventoryPixels(standInventory, pixelGroupMap))
  if (nrow(inv) == 0L) {
    out <- cohortData[0]
    data.table::setattr(out, "standLookup", data.table(blockID = integer(), standID = integer()))
    return(out)
  }

  # per pixel group and species, the species' largest cohort (the first one on a tie)
  top <- cohortData[cohortData[, .I[which.max(B)], by = list(pixelGroup, speciesCode)]$V1]
  top[, topRow := .I]
  inv[, topRow := top[inv, on = list(pixelGroup, speciesCode = leadingSpecies), x.topRow]]
  if (anyNA(inv$topRow)) {
    bad <- inv[is.na(topRow)]
    stop("standInventory: ", nrow(bad), " pixel(s) have no cohort of their leadingSpecies in ",
         "their pixel group (cohortData), e.g. pixelIndex ",
         paste(head(bad$pixelIndex, 5), collapse = ", "))
  }
  inv[, `:=`(ecoregionGroup = top$ecoregionGroup[topRow], site_quality = top$site_quality[topRow])]

  # one age, species, ecoregion and site quality per stand; offenders looked up only on failure
  checkOnePerStand(inv, c("age", "leadingSpecies", "ecoregionGroup", "site_quality"))

  # one row per stand: its first pixel's pixel group gives the cohort row
  st <- inv[order(pixelIndex)][, .SD[1L], by = blockID,
                                .SDcols = c("standID", "pixelGroup", "topRow", "age")]
  pgOrder <- match(st$pixelGroup, unique(cohortData$pixelGroup))
  st <- st[order(pgOrder, blockID)]
  stands <- top[st$topRow]
  stands[, topRow := NULL]
  blockIDs <- st$blockID
  storage.mode(blockIDs) <- storage.mode(cohortData$pixelGroup)
  standAges <- if (is.integer(cohortData$age)) as.integer(floor(st$age)) else st$age
  stands[, `:=`(pixelGroup = blockIDs, age = standAges)]
  data.table::setattr(stands, "standLookup", data.table(blockID = st$blockID, standID = st$standID))
  stands[]
}

# checkOnePerStand(): stop unless every stand (blockID) of the inventory pixels `inv` has one value
# of each of `cols`, naming up to 5 offending stand IDs; offenders are looked up only on failure
checkOnePerStand <- function(inv, cols) {
  nStands <- data.table::uniqueN(inv$blockID)
  for (col in cols) {
    if (data.table::uniqueN(inv, by = c("blockID", col)) != nStands) {
      bad <- inv[, list(n = data.table::uniqueN(get(col))), by = list(blockID, standID)][n > 1L]
      stop("standInventory: stand(s) ", paste(head(bad$standID, 5), collapse = ", "),
           " have more than one ", if (col %in% c("ecoregionGroup", "site_quality"))
             paste(col, "(from their pixel groups)") else col)
    }
  }
  invisible(TRUE)
}

# splitStandsByCurve(): the inventory pixels `px` (inventoryPixels(curveID = TRUE)) with each stand
# whose pixels carry more than one curveID split into one block per (standID, curveID), for
# curveSource "yieldCurves": a provider that classifies pixels (e.g. FEMIC by BEC zone and site
# index) can give one standID (e.g. a LandR pixel group) several curves, and ws3 holds each block
# in one development type. As zoneStands() splits stands by zone combination: of a split stand, the
# part holding the stand's first pixel (lowest pixelIndex) keeps the stand's block ID, and the other
# parts get new block IDs after the largest one, in order of standID, then of their first pixel.
# When those IDs would come within `headroom` of the integer range (very large standIDs), every
# planned block is renumbered 1..n instead, in order of standID, then first pixel (as inventoryPixels()
# numbers blocks when a standID is <= 0); `headroom` keeps room above the largest block ID for the
# IDs addCutStands() gives the cut-not-regenerated stands (one per cut year) after it. The standID
# column is kept, so the stand lookup (block ID -> standID) still names each part's stand. Block
# IDs of split parts are not stable between plans. A stand with no second curveID keeps its block
# ID, so with one curveID per stand (LandR keys) `px` is returned unchanged (checked cheaply, as in
# checkOnePerStand()). Ages are checked per stand before the split: a stand with more than one age
# stops, as before (it is not split by age). Returns `px` itself when nothing splits; otherwise a new
# table (the argument is not modified, its attributes included) with attribute "nSplit", the number
# of stands split.
splitStandsByCurve <- function(px, headroom = 1e5) {
  stopifnot("curveID" %in% names(px), !is.null(attr(px, "pixelGroupMapCells")))
  checkOnePerStand(px, "age")
  nStands <- data.table::uniqueN(px$blockID)
  if (data.table::uniqueN(px, by = c("blockID", "curveID")) == nStands) return(px)
  nCurves <- px[, list(n = data.table::uniqueN(curveID)), by = blockID]
  split <- nCurves$blockID[nCurves$n > 1L]
  out <- data.table::copy(px)
  parts <- out[, list(first = min(pixelIndex), standID = standID[1L]), by = list(blockID, curveID)]
  data.table::setorderv(parts, c("standID", "first"))
  parts[, keep := first == min(first), by = blockID]
  nNew <- sum(!parts$keep)
  if (as.numeric(max(out$blockID)) + nNew + headroom > .Machine$integer.max) {
    parts[, newBlock := seq_len(.N)]   # renumber every block 1..n
  } else {
    parts[, newBlock := as.integer(blockID)]
    parts[keep == FALSE, newBlock := as.integer(max(out$blockID)) + seq_len(nNew)]
  }
  out[parts, blockID := i.newBlock, on = c("blockID", "curveID")]
  data.table::setattr(out, "pixelGroupMapCells", attr(px, "pixelGroupMapCells"))
  data.table::setattr(out, "nSplit", length(split))
  out[]
}

# curveStandsFromInventory(): the stand table for curveSource "yieldCurves", from the inventory
# alone (pixelIndex, standID, age, curveID, and pixelGroupMap for the pixels' pixel groups): no
# cohort is looked up and nothing is binned, so any curve provider's curveIDs can key the stands.
#
#   standInventory  data.table with a curveID column, or an inventoryPixels(curveID = TRUE) result
#   pixelGroupMap   SpatRaster of pixel groups
#   groupOrder      NULL, or pixel group IDs (planGroupOrder()): the order of the stands
#
# One row per stand: `pixelGroup` the block ID, `age` the inventory's age, `curveID` the inventory's
# curveID (its development type key), `speciesCode` its first pixel's leadingSpecies (not used as a
# key; NA allowed), `ecoregionGroup` and `site_quality` NA, `B` 0 (so the stand-table helpers that pick a
# largest row, dominantCohort(), take the one row). A stand whose pixels have more than one age or
# curveID stops, naming the stand IDs. Stands are in the order of their first pixel's pixel group in
# `groupOrder` (pixel groups not in it after the others, by ID; all by ID when NULL), then by block
# ID. With groupOrder = planGroupOrder(cohortData, speciesEcoregion) that is the order standsFromInventory() gives
# on the default path, so the zone stands' block IDs, which the spatial allocation shuffles, are
# the same as there and LandR-keyed plans are unchanged. Attribute "standLookup" as above.
curveStandsFromInventory <- function(standInventory, pixelGroupMap, groupOrder = NULL) {
  stopifnot(inherits(pixelGroupMap, "SpatRaster"))
  inv <- asInventoryPixels(standInventory, pixelGroupMap, curveID = TRUE)
  if (nrow(inv) == 0L) {
    out <- data.table(pixelGroup = integer(), speciesCode = character(), ecoregionGroup = character(),
                      site_quality = character(), age = numeric(), B = numeric(), curveID = character())
    data.table::setattr(out, "standLookup", data.table(blockID = integer(), standID = integer()))
    return(out)
  }
  checkOnePerStand(inv, c("age", "curveID"))

  st <- inv[order(pixelIndex)][, .SD[1L], by = blockID,
                                .SDcols = c("standID", "pixelGroup", "age", "leadingSpecies", "curveID")]
  pgOrder <- if (is.null(groupOrder)) st$pixelGroup else match(st$pixelGroup, groupOrder)
  st <- st[order(pgOrder, pixelGroup, blockID)]
  stands <- data.table(pixelGroup = st$blockID, speciesCode = st$leadingSpecies,
                       ecoregionGroup = NA_character_, site_quality = NA_character_,
                       age = st$age, B = 0, curveID = st$curveID)
  data.table::setattr(stands, "standLookup", data.table(blockID = st$blockID, standID = st$standID))
  stands[]
}

# planGroupOrder(): the pixel group IDs in the order the default path's stand table has them: the
# order of their first row in binPlanCohorts(), the very call the default path bins with (its
# merges sort the cohorts, NA keys and column types included). Only that order is used, never the
# site qualities, so the call gets only what the sort depends on: cohortData's pixelGroup and key
# columns (no other column can collide with the merges, e.g. a maxANPP column in cohortData), and
# speciesEcoregion's key columns with a constant maxANPP (the merges sort by key, whatever the
# values; no maxANPP arithmetic can fail or warn). The key columns keep their types, which set the
# merges' sort. speciesEcoregion's keys are made unique first (a multi-year table has one row per key
# and year), so a single-year table gives the same order and a multi-year one cannot multiply rows. binSiteQuality()'s warning on unmatched ecoregions is muffled. NULL when cohortData
# or speciesEcoregion is NULL or lacks speciesCode or ecoregionGroup (pixelGroup too for cohortData):
# the stands are then ordered by the inventory alone (pixel group, block ID).
planGroupOrder <- function(cohortData, speciesEcoregion) {
  keys <- c("speciesCode", "ecoregionGroup")
  if (is.null(cohortData) || is.null(speciesEcoregion) ||
      !all(c("pixelGroup", keys) %in% names(cohortData)) || !all(keys %in% names(speciesEcoregion)))
    return(NULL)
  cd <- data.table::as.data.table(cohortData)[, c("pixelGroup", keys), with = FALSE]
  ## unique keys only: a multi-year speciesEcoregion (one row per key and year) would multiply the
  ## cohorts in the merges (and data.table stops on such a join); one row per key gives the same order
  se <- unique(data.table::as.data.table(speciesEcoregion)[, keys, with = FALSE])[, maxANPP := 1]
  binned <- withCallingHandlers(binPlanCohorts(cd, se),
    warning = function(w) if (grepl("^binSiteQuality:", conditionMessage(w))) invokeRestart("muffleWarning"))
  unique(binned$pixelGroup)
}

# ws3StandArea(): forested area per stand for the inventory path, data.table(pixelGroup, area_ha)
# (pixelGroup = block ID), with attribute "cellArea_ha". Every planned cell counts as the mean true
# area of the planned cells (terra::cellSize(transform = TRUE)), so the LP's stand areas (cell count x
# that area) and the raster allocation, given the same area per cell, agree, and the total is the
# true forested area. rcx at the raster's largest dimension makes cellSize() compute every cell
# exactly (above rcx rows or columns it interpolates from an aggregated raster).
ws3StandArea <- function(standMap) {
  ids <- terra::values(standMap, mat = FALSE)
  planned <- !is.na(ids)
  cellArea <- NA_real_
  if (any(planned)) {
    sizes <- terra::cellSize(standMap, mask = TRUE, unit = "ha", transform = TRUE,
                             rcx = max(dim(standMap)[1:2]))
    cellArea <- mean(terra::values(sizes, mat = FALSE)[planned])
    if (!is.finite(cellArea) || cellArea <= 0)
      stop("ws3StandArea: the mean true area of the planned cells is not a positive number (",
           cellArea, "); check the CRS of pixelGroupMap")
  }
  out <- data.table(pixelGroup = ids[planned])[, list(area_ha = .N * cellArea), by = pixelGroup]
  data.table::setattr(out, "cellArea_ha", cellArea)
  out
}

# inventoryYoungOffset(): the young-clock offset of every cell of pixelGroupMap (0 where there is
# none), from the inventory's yearsSinceDisturbance (NA = none recorded) and the planned pixels `px`
# (inventoryPixels()): youngClockOffset() of each pixel's age and years since disturbance. The offset
# is 0 (no change to any result, and no extra development type) where it cannot matter: in cells
# outside every share-rule zone (`inShareZone` FALSE, one value per cell; NULL = all inside), and
# where the young clock's age class is at least `maxBelowAge` (the largest belowAge of the share rules:
# such a pixel is not young by its young clock or its age before ws3 harvests it, and after a harvest
# the offset no longer applies).
inventoryYoungOffset <- function(standInventory, px, periodLength, inShareZone = NULL, maxBelowAge = Inf) {
  ysd <- wholeIntegers(standInventory$yearsSinceDisturbance, "yearsSinceDisturbance")
  ysd <- ysd[match(px$pixelIndex, as.integer(standInventory$pixelIndex))]
  if (any(ysd < 0L, na.rm = TRUE)) stop("standInventory: yearsSinceDisturbance has negative values")
  o <- youngClockOffset(px$age, ysd, periodLength)
  clock <- ws3AgeClass(px$age, periodLength) - o
  o[clock >= maxBelowAge] <- 0L
  if (!is.null(inShareZone)) o[!inShareZone[px$pixelIndex]] <- 0L
  off <- integer(attr(px, "pixelGroupMapCells"))
  off[px$pixelIndex] <- o
  off
}
