# Where the plan's yield curves and development-type keys come from (`curveSource`), and what it
# does with a stand whose curve is missing (`missingCurveAction`).
#
# curveSource "ws3YieldCurves" (default): the keys are built from the cohorts
# (devTypeTupleKey(speciesCode, site_quality, ecoregionGroup)) and the curves are the named list
# `ws3YieldCurves`, as before. "yieldCurves" (needs useStandInventory; ws3YieldCurves is then not
# read): each stand's key is the shared stand inventory's `curveID`, and the curves are the shared
# `yieldCurves` table (integrationSchemas schema), turned into the same named list by
# yieldCurvesToWs3().
#
# missingCurveAction "skip" (default): a stand whose key has no curve is left out of the plan, with
# loadWs3Inventory()'s warning, as before. "fallback": integrationSchemas::resolveCurves() names a
# curve to use instead, and that curve is added under the missing key, so the stand keeps its own
# development type; the candidates come from the `curveFallbacks` input (a function; NULL means
# integrationSchemas::curveFallbacksLandR on the default path, and on "yieldCurves" when every stand's
# curveID is a LandR key; otherwise no candidates, so the generic curve: defaultCurveFallbacks()). "stop": the plan writes the report below, then stops,
# naming the missing keys. Unless both parameters are at their defaults, every plan with a missing
# key writes missingCurves_year<YYYY>.csv to the output path.
#
# With "yieldCurves", the curve IDs may be any provider's: a three-part ID ("Pice_mar|high|E1",
# "40|BWBS_AT+SW|M") is its own ws3 key, any other ID becomes (ID, "_", "_") (ws3CurveKeys()). The
# stands come from the inventory alone (curveStandsFromInventory()): no site-quality binning and no
# cohort lookup.

# landrCurveIDs(): which IDs are LandR keys: three parts "speciesCode|site_quality|ecoregion" with a
# site quality low, med or high (the keys curveFallbacksLandR() understands)
landrCurveIDs <- function(ids) {
  p <- strsplit(as.character(ids), "|", fixed = TRUE)
  vapply(p, function(x) length(x) == 3L && x[2L] %in% c("low", "med", "high"), logical(1))
}

# genericOnlyFallbacks(): a fallback rule with no candidates, so resolveCurves() gives every missing
# key the generic curve (the available curve with the most requested area; reason "generic")
genericOnlyFallbacks <- function(curveID, available) structure(character(), reason = character())

# defaultCurveFallbacks(): the fallback rule when no `curveFallbacks` is supplied. With curveKeys FALSE
# (curveSource "ws3YieldCurves", LandR keys from the cohorts), or when every curve ID in `curveIDs` (the
# plan's stands') is a LandR key, integrationSchemas::curveFallbacksLandR, as before; otherwise
# genericOnlyFallbacks(): the LandR rule would read another provider's IDs as LandR parts (e.g.
# "40|BWBS_AT+SW|M" as species 40) and report wrong candidates that look valid.
defaultCurveFallbacks <- function(curveIDs, curveKeys = TRUE) {
  if (!isTRUE(curveKeys) || all(landrCurveIDs(curveIDs))) integrationSchemas::curveFallbacksLandR else
    genericOnlyFallbacks
}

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

# ws3CurveKeys(): the ws3 development-type key ("a|b|c": the model's three development-type
# themes) of each curve ID (curveSource "yieldCurves"). A curve ID of exactly three non-empty
# '|'-separated parts is its own key, as the LandR keys of integrationSchemas::classifyStandsLandR()
# and FEMIC's "40|BWBS_AT+SW|M" are (so LandR-keyed plans keep their development types); any other
# ID, which then has no '|', is the first theme: (ID, "_", "_"). ws3 1.0.5 holds a theme value as any
# Python string, but this module joins and splits keys on '|', ws3 reads '?' as the wildcard of a
# mask and white space separates the parts of its text masks, so this stops, naming the IDs (`what`
# says where they come from), on: an empty or NA ID, '|' in an ID that is not three non-empty parts,
# white space, and a part that is '?'. Other characters ('+', '.', '-', '~', '_', accents) are fine
# in these themes ('+' and '~' have a meaning only in the zone theme). With reserved = TRUE, a key
# whose first theme is cutNotRegeneratedCode stops too: that development type is the cut cells'.
ws3CurveKeys <- function(curveID, what, reserved = TRUE) {
  id <- as.character(curveID)
  if (!length(id)) return(character())
  fail <- function(bad, why) stop(what, ": curve ID(s) ", paste(head(unique(bad), 5), collapse = ", "),
                                  " ", why, call. = FALSE)
  empty <- is.na(id) | !nzchar(id)
  if (any(empty)) fail(ifelse(is.na(id[empty]), "NA", "\"\""), "are empty or NA")
  three <- lengths(strsplit(id, "|", fixed = TRUE)) == 3L & !grepl("^\\||\\|$|\\|\\|", id)
  pipe <- grepl("|", id, fixed = TRUE) & !three
  if (any(pipe))
    fail(id[pipe], paste("contain '|' but are not three non-empty '|'-separated parts (the ws3 model's",
                         "three development-type themes); an ID with no '|' is one theme"))
  space <- grepl("[[:space:][:cntrl:]]", id)
  if (any(space)) fail(id[space], "contain white space, which ws3 cannot hold in a theme value")
  key <- ifelse(three, id, paste(id, "_", "_", sep = "|"))
  parts <- strsplit(key, "|", fixed = TRUE)
  wild <- vapply(parts, function(p) any(p == "?"), logical(1))
  if (any(wild)) fail(id[wild], "have a part '?', which ws3 reads as the wildcard of a mask")
  if (isTRUE(reserved)) {
    cut <- vapply(parts, `[`, "", 1L) == cutNotRegeneratedCode
    if (any(cut)) fail(id[cut], paste0("start with '", cutNotRegeneratedCode, "', which is reserved ",
                                       "for the cut-not-regenerated development type"))
  }
  key
}

# ws3KeyMap(): the ws3 key of each of the distinct curve IDs `ids`, named by ID (ws3CurveKeys(),
# the reserved name allowed: the cut-not-regenerated key is among them when there are cut cells).
# Stops when two IDs would be the same key (e.g. "X" and "X|_|_").
ws3KeyMap <- function(ids) {
  ids <- unique(as.character(ids))
  key <- ws3CurveKeys(ids, "curve IDs", reserved = FALSE)
  dup <- key[duplicated(key)]
  if (length(dup)) {
    k <- dup[1]
    stop("curve IDs ", paste(ids[key == k], collapse = " and "), " would both be ws3 key ", k,
         call. = FALSE)
  }
  stats::setNames(key, ids)
}

# usableCurves(): `curves` (yieldCurvesToWs3()) without the curves that no stand uses (`used`: the
# stands' curve IDs, and the IDs of `regenCurveMap`, which regenTargets() has checked: a key clash
# with them then stops in ws3KeyMap() rather than dropping the map's curve) and whose ID ws3 cannot
# hold (ws3CurveKeys()), or whose ws3 key is that of a used ID (whether or not the table has that ID's curve: a missing one may get a fallback under its
# own key) or of another kept ID (e.g. an unused "X|_|_" beside "X"). The dropped IDs are named in a
# warning, and are not offered as fallbacks. Used IDs are not checked here (the plan checks them,
# and stops, before this), so the curves left can never stop the plan by their IDs.
usableCurves <- function(curves, used) {
  ids <- names(curves)
  ok <- vapply(ids, function(i) !inherits(tryCatch(ws3CurveKeys(i, "yieldCurves"),
                                                   error = function(e) e), "error"), logical(1))
  ok[ids %in% used] <- TRUE
  keys <- rep(NA_character_, length(ids))
  keys[ok] <- vapply(ids[ok], function(i) tryCatch(ws3CurveKeys(i, "x", reserved = FALSE),
                                                    error = function(e) NA_character_), "")
  ## a key taken twice: the used IDs keep it, present in the table or not, then the first kept one
  used <- unique(as.character(used))
  usedKeys <- vapply(used, function(i) tryCatch(ws3CurveKeys(i, "x", reserved = FALSE),
                                                error = function(e) NA_character_), "")
  pri <- order(!(ids %in% used), seq_along(ids))
  clash <- logical(length(ids))
  clash[pri] <- duplicated(keys[pri]) & !is.na(keys[pri]) & !(ids[pri] %in% used)
  clash <- clash | (keys %in% usedKeys[!is.na(usedKeys)] & !(ids %in% used))
  drop <- !ok | clash
  if (any(drop))
    warning("biomass_ws3Harvest: yieldCurves: ", sum(drop), " curve(s) no stand uses left out, as ",
            "ws3 cannot hold their IDs or another ID has their ws3 key: ",
            paste(head(ids[drop], 5), collapse = ", "), call. = FALSE)
  curves[!drop]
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
#   fallbacks  with action "fallback", the function(curveID, available) resolveCurves() asks for
#              candidates (the `curveFallbacks` input; integrationSchemas::curveFallbacksLandR by
#              default). Not used with the other actions.
#
# Each stand is counted once, under its dominant row (as buildWs3Inventory() does). Returns
# list(curves, missing, stopMessage): with "fallback", `curves` gets each missing key, after the
# others, holding the curve of its usedCurveID; otherwise unchanged. `missing` is resolveCurves()'s
# table (curveID, usedCurveID, reason, area) plus nStands and exampleStandIDs (up to 10,
# space-separated), one row per missing key in order of the stands; zero rows when none is missing.
# With "stop" and a missing key, `missing` lists them with reason "stopped" and `stopMessage` is
# resolveCurves()' error message, so the caller can write the report before it stops; otherwise
# `stopMessage` is NULL. The cut-not-regenerated curve (zero volume) is never offered as a fallback.
resolveStandCurves <- function(stands, pixelArea, curves, action, curveKeys = FALSE,
                               fallbacks = integrationSchemas::curveFallbacksLandR) {
  st <- dominantCohort(stands)
  st <- st[!st$speciesCode %in% cutNotRegeneratedCode]   # (speciesCode may be NA on "yieldCurves")
  key <- standCurveKeys(st, curveKeys)
  area <- pixelArea$area_ha[match(st$pixelGroup, pixelArea$pixelGroup)]
  area[is.na(area)] <- 0
  available <- setdiff(names(curves), cutNotRegeneratedKey())
  ## "stop": the table first (as "skip" gives it), the error after the caller has written it
  missing <- integrationSchemas::resolveCurves(key, area, available, fallbacks = fallbacks,
                                               action = if (action == "stop") "skip" else action)
  stopMessage <- NULL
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
    if (action == "stop") {
      missing[, reason := "stopped"]
      stopMessage <- tryCatch({
        integrationSchemas::resolveCurves(key, area, available, action = "stop")
        "yield curves missing"   # not reached: resolveCurves() stops when a key is missing
      }, error = conditionMessage)
    }
  }
  list(curves = curves, missing = missing[], stopMessage = stopMessage)
}

# missingCurvesFile(): the report of a plan year's missing curves, in `outputPath`
missingCurvesFile <- function(outputPath, year)
  file.path(outputPath, sprintf("missingCurves_year%d.csv", as.integer(year)))
