# Where the plan's yield curves and development-type keys come from (`curveSource`), and what it
# does with a stand whose curve is missing (`missingCurveAction`).
#
# curveSource "ws3YieldCurves" (default): the keys are built from the cohorts
# (devTypeTupleKey(speciesCode, site_quality, ecoregionGroup)) and the curves are the named list
# `ws3YieldCurves`, as before. "yieldCurves" (needs useStandInventory): each stand's key is the
# shared stand inventory's `curveID`, and the curves are the shared `yieldCurves` table
# (integrationSchemas schema), turned into the same named list by yieldCurvesToWs3().
#
# missingCurveAction "skip" (default): a stand whose key has no curve is left out of the plan, with
# loadWs3Inventory()'s warning, as before. "fallback": integrationSchemas::resolveCurves() names a
# curve to use instead, and that curve is added under the missing key, so the stand keeps its own
# development type. "stop": the plan stops, naming the missing keys. Unless both parameters are at
# their defaults, every plan with a missing key writes missingCurves_year<YYYY>.csv to the output path.

curveSources        <- c("ws3YieldCurves", "yieldCurves")
missingCurveActions <- c("skip", "fallback", "stop")

# checkCurveSource(): stop unless the two parameters are allowed values, and curveSource
# "yieldCurves" comes with useStandInventory (its keys are the inventory's curveID)
checkCurveSource <- function(curveSource, missingCurveAction, useStandInventory) {
  if (length(curveSource) != 1L || !curveSource %in% curveSources)
    stop("curveSource must be one of: ", paste(curveSources, collapse = ", "))
  if (length(missingCurveAction) != 1L || !missingCurveAction %in% missingCurveActions)
    stop("missingCurveAction must be one of: ", paste(missingCurveActions, collapse = ", "))
  if (curveSource == "yieldCurves" && !isTRUE(useStandInventory))
    stop("curveSource = \"yieldCurves\" needs useStandInventory = TRUE: the stands' curve keys ",
         "are standInventory's curveID")
  invisible(TRUE)
}

# yieldCurvesToWs3(): the `yieldCurves` table (one row per curveID and age; integrationSchemas
# schema, validated) as the named list the plan reads: one data.frame(age, vol_m3ha) per curveID,
# ages increasing, named and ordered by first appearance of curveID in the table. The order is that
# of the ws3 development types the plan creates, which shapes the LP: a table written in the order
# of a ws3YieldCurves list gives that list back, and the same plan.
yieldCurvesToWs3 <- function(yieldCurves) {
  integrationSchemas::validateYieldCurves(yieldCurves)
  ids <- unique(as.character(yieldCurves$curveID))
  rows <- split(seq_len(nrow(yieldCurves)), factor(yieldCurves$curveID, levels = ids))
  lapply(rows, function(i) {
    i <- i[order(yieldCurves$age[i])]
    data.frame(age = as.integer(yieldCurves$age[i]), vol_m3ha = as.numeric(yieldCurves$volume[i]))
  })
}

# checkCurveThemes(): stop unless every key is three non-empty '|'-separated parts, the three
# themes of the plan's ws3 model (species, site quality, ecoregion for LandR keys)
checkCurveThemes <- function(keys, what) {
  keys <- unique(as.character(keys))
  parts <- strsplit(keys, "|", fixed = TRUE)
  bad <- keys[lengths(parts) != 3L | grepl("^\\||\\|$|\\|\\|", keys) | is.na(keys)]
  if (length(bad))
    stop(what, ": curve ID(s) ", paste(head(bad, 5), collapse = ", "), " are not three ",
         "'|'-separated parts; the ws3 model has three development-type themes")
  invisible(TRUE)
}

# standCurveKeys(): each stand's curve key: its `curveID` with curveKeys = TRUE, otherwise
# devTypeTupleKey() of its species, site quality and ecoregion (buildWs3Inventory()'s key)
standCurveKeys <- function(stands, curveKeys = FALSE) {
  if (isTRUE(curveKeys)) return(as.character(stands$curveID))
  as.character(mapply(devTypeTupleKey, stands$speciesCode, stands$site_quality, stands$ecoregionGroup,
                      USE.NAMES = FALSE))
}

# resolveStandCurves(): the plan's curves with the missing keys of `stands` resolved.
#
#   stands     stand table (one or more rows per stand, the ws3 stand ID in `pixelGroup`), with a
#              column `.standID` (the stand's ID for the report; NA for the cut-not-regenerated
#              stands, which are not resolved)
#   pixelArea  data.table(pixelGroup, area_ha)
#   curves     named list of curves (yieldCurvesToWs3() or ws3YieldCurves, plus the cut curve)
#   action     missingCurveAction
#   curveKeys  TRUE when the keys are the stand table's curveID (curveSource "yieldCurves")
#
# Each stand is counted once, under its dominant row (as buildWs3Inventory() does). Returns
# list(curves, missing): with "fallback", `curves` gets each missing key, after the others, holding
# the curve of its usedCurveID; otherwise unchanged. `missing` is resolveCurves()'s table (curveID,
# usedCurveID, reason, area) plus nStands and exampleStandIDs (up to 10, space-separated), one row
# per missing key in order of the stands; zero rows when none is missing. "stop" stops, naming them.
# The cut-not-regenerated curve (zero volume) is never offered as a fallback.
resolveStandCurves <- function(stands, pixelArea, curves, action, curveKeys = FALSE) {
  st <- dominantCohort(stands)
  st <- st[st$speciesCode != cutNotRegeneratedCode]
  key <- standCurveKeys(st, curveKeys)
  area <- pixelArea$area_ha[match(st$pixelGroup, pixelArea$pixelGroup)]
  area[is.na(area)] <- 0
  available <- setdiff(names(curves), cutNotRegeneratedKey())
  missing <- integrationSchemas::resolveCurves(key, area, available, action = action)
  if (nrow(missing)) {
    ids <- data.table(curveID = key, standID = st$.standID)
    per <- ids[curveID %in% missing$curveID,
               list(nStands = data.table::uniqueN(standID),
                    exampleStandIDs = paste(head(sort(unique(standID)), 10L), collapse = " ")),
               by = curveID]
    missing <- per[missing, on = "curveID"]
    data.table::setcolorder(missing, c("curveID", "usedCurveID", "reason", "area", "nStands",
                                       "exampleStandIDs"))
    if (action == "fallback") curves[missing$curveID] <- curves[missing$usedCurveID]
  }
  list(curves = curves, missing = missing[])
}

# missingCurvesFile(): the report of a plan year's missing curves, in `outputPath`
missingCurvesFile <- function(outputPath, year)
  file.path(outputPath, sprintf("missingCurves_year%d.csv", as.integer(year)))
