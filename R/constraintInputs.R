# The shared timber harvesting land base (`thlb`) and harvest constraints (`harvestConstraints`),
# read for the ws3 plan (parameters useThlb and useHarvestConstraints).
#
# `harvestConstraints` is a list with `zones`, a multi-layer SpatRaster (one named layer per zone,
# 1 inside, NA outside; NULL when there are no rules) and `rules`, a data.table with one row per
# rule: ruleID, zoneLayer, type, category, minAge, maxShare, belowAge, rotationAge, source (other
# columns allowed). It is read by column name and checked only lightly, as simpleHarvestPlanning
# does. `thlb` is a SpatRaster: a cell is in the THLB (operable) where its value is 1; NA, 0 and
# fractions below 1 are outside it.
#
# In the plan, every stand is split by the combination of zones its cells are in (one ws3 theme;
# see ws3Constraints.R). Cells outside the THLB are in the reserved zone "notThlb", which carries a
# noHarvest rule: they stay in the model, never harvested, and count in their zones' areas.

# The zone that holds the cells outside the THLB
notThlbZone <- "notThlb"

# readHarvestConstraints(): list(zones, rules) to apply: `zones` holds only the layers the rules
# name (NULL when there is no rule), `rules` the rules (character ruleID, zoneLayer and type).
# A rule of another type than noHarvest, minAge, rotation or maxShareBelowAge stops, naming the
# type(s) and rule(s); with `skipUnsupported` it is dropped with a warning instead. The supported
# types and their parameter columns are .ws3RuleParams (ws3Constraints.R). Stops on missing
# columns or parameters, rules naming layers not in `zones`, zones whose geometry differs from
# `template`, zone layers with values other than 1 and NA, zone names that cannot be a ws3 theme
# value ("none", or containing "+" or "|"), and, with `useThlb`, a zone named "notThlb" (reserved
# for the cells outside the THLB).
readHarvestConstraints <- function(harvestConstraints, template, skipUnsupported = FALSE,
                                   useThlb = FALSE) {
  if (!is.list(harvestConstraints) || !"rules" %in% names(harvestConstraints))
    stop("harvestConstraints must be a list with elements zones and rules")
  none <- list(zones = NULL, rules = data.table(ruleID = character(), zoneLayer = character(),
                                                type = character()))
  rules <- harvestConstraints$rules
  if (is.null(rules) || NROW(rules) == 0L) return(none)
  rules <- data.table::copy(data.table::as.data.table(rules))
  missingCols <- setdiff(c("ruleID", "zoneLayer", "type"), names(rules))
  if (length(missingCols))
    stop("harvestConstraints$rules is missing column(s): ", paste(missingCols, collapse = ", "))
  for (col in c("ruleID", "zoneLayer", "type"))   # factors would be matched by their codes
    data.table::set(rules, j = col, value = as.character(rules[[col]]))

  supported <- .ws3RuleParams
  unsupported <- !rules$type %in% names(supported)
  if (any(unsupported)) {
    msg <- paste0("harvestConstraints: rule type(s) not supported by biomass_ws3Harvest: ",
                  paste(unique(rules$type[unsupported]), collapse = ", "), " (rule(s) ",
                  paste(rules$ruleID[unsupported], collapse = ", "), "). Supported types: ",
                  paste(names(supported), collapse = ", "), ".")
    if (!isTRUE(skipUnsupported))
      stop(msg, " Set skipUnsupportedConstraints = TRUE to ignore them.")
    warning(msg, " These rules are ignored.", call. = FALSE)
    rules <- rules[!unsupported]
    if (nrow(rules) == 0L) return(none)
  }

  zones <- harvestConstraints$zones
  if (!inherits(zones, "SpatRaster"))
    stop("harvestConstraints$zones must be a SpatRaster when there are rules")
  dupLayers <- unique(names(zones)[duplicated(names(zones))])
  if (length(dupLayers))
    stop("harvestConstraints$zones has duplicate layer name(s): ", paste(dupLayers, collapse = ", "))
  noLayer <- setdiff(rules$zoneLayer, names(zones))
  if (length(noLayer))
    stop("harvestConstraints: rule(s) name zone layer(s) not in zones: ", paste(noLayer, collapse = ", "))
  ruleZones <- unique(rules$zoneLayer)
  badName <- ruleZones[ruleZones == "none" | grepl("+", ruleZones, fixed = TRUE) |
                         grepl("|", ruleZones, fixed = TRUE)]
  if (length(badName))
    stop("harvestConstraints: zone name(s) ", paste0("'", badName, "'", collapse = ", "),
         " cannot be used: a zone may not be named 'none' or contain '+' or '|'")
  if (isTRUE(useThlb) && notThlbZone %in% ruleZones)
    stop("harvestConstraints: the zone name '", notThlbZone, "' is reserved for the cells outside ",
         "the thlb when useThlb is TRUE")
  if (!terra::compareGeom(zones, template, stopOnError = FALSE))
    stop("harvestConstraints$zones geometry (extent, resolution or CRS) differs from pixelGroupMap")
  zones <- zones[[ruleZones]]
  m <- terra::values(zones, mat = TRUE)
  for (j in seq_len(ncol(m))) {
    if (any(!is.na(m[, j]) & m[, j] != 1))
      stop("harvestConstraints$zones layer ", names(zones)[j], " has values other than 1 and NA (",
           paste(head(setdiff(unique(m[, j]), c(1, NA)), 5), collapse = ", "), ")")
  }

  for (i in seq_len(nrow(rules))) {
    for (p in supported[[rules$type[i]]]) {
      if (!p %in% names(rules) || is.na(rules[[p]][i]))
        stop("harvestConstraints: rule ", rules$ruleID[i], " (", rules$type[i], ") needs column ", p)
      val <- rules[[p]][i]
      ok <- is.numeric(val) && switch(p, maxShare = val > 0 && val <= 1, val > 0 && is.finite(val))
      if (!ok)
        stop("harvestConstraints: rule ", rules$ruleID[i], " (", rules$type[i], "): column ", p,
             if (p == "maxShare") " must be in (0, 1]" else " must be positive and finite",
             ", not ", val)
    }
  }
  list(zones = zones, rules = rules[])
}

# readThlb(): logical, one value per cell of `template`: TRUE where `thlb` is 1
readThlb <- function(thlb, template) {
  if (is.null(thlb)) stop("useThlb is TRUE but thlb is not supplied")
  if (!inherits(thlb, "SpatRaster")) stop("thlb must be a SpatRaster")
  if (!terra::compareGeom(thlb, template, stopOnError = FALSE))
    stop("thlb geometry (extent, resolution or CRS) differs from pixelGroupMap")
  v <- terra::values(thlb, mat = TRUE)[, 1]
  !is.na(v) & v == 1
}

# zoneMembership(): data.frame, one row per cell of `template` and one logical column per zone:
# the rule zones' layers (1 inside, NA outside, as readHarvestConstraints() checks), then "notThlb"
# when `operable` is given
zoneMembership <- function(template, zones = NULL, operable = NULL) {
  out <- data.frame(row.names = seq_len(terra::ncell(template)))
  if (!is.null(zones)) {
    m <- terra::values(zones, mat = TRUE)
    for (j in seq_len(ncol(m))) out[[names(zones)[j]]] <- !is.na(m[, j])
  }
  if (!is.null(operable)) out[[notThlbZone]] <- !operable
  out
}

# zoneStands(): the stands split by zone combination.
#
#   stands    stand table (one row per stand, or cohorts: each stand's largest cohort is taken,
#             as dominantCohort() does), the stand's ID in `pixelGroup`
#   standMap  SpatRaster of stand IDs (NA or 0 where there is no stand)
#   member    zoneMembership() result for the cells of standMap
#   youngOffset  NULL, or an integer per cell of standMap: the young-clock offset (youngClockOffset())
#             appended to the cell's combination (ws3YoungTheme()), so stands are split by it too.
#             Zone names may then not contain "~" (it marks the offset)
#
# Returns list(stands, standMap, standLookup): one stand row per stand and zone combination present
# in its cells, with the combination in `zoneCombo` ("A", "A+B", ..., or "none") and a new block ID
# 1..n in `pixelGroup` (in stand order, then by each combination's first cell); a map of those block
# IDs (NA elsewhere, including cells of stand IDs not in `stands`); and data.table(blockID, standID).
zoneStands <- function(stands, standMap, member, youngOffset = NULL) {
  st <- dominantCohort(stands)
  ids <- terra::values(standMap, mat = FALSE)
  cells <- which(!is.na(ids) & ids != 0 & ids %in% st$pixelGroup)
  combo <- if (ncol(member) == 0L) rep("none", length(cells)) else
    ws3ZoneThemes(data.table(cell = cells), member[cells, , drop = FALSE])$zoneCombo
  if (!is.null(youngOffset)) {
    tilde <- grep("~", names(member), fixed = TRUE, value = TRUE)
    if (length(tilde))
      stop("zone name(s) ", paste0("'", tilde, "'", collapse = ", "), " cannot be used with ",
           "standInventory's yearsSinceDisturbance and a maxShareBelowAge rule: '~' marks the ",
           "young-clock offset in the zone theme")
    combo <- ws3YoungTheme(combo, youngOffset[cells])
  }
  px <- data.table(cell = cells, standID = ids[cells], zoneCombo = combo)
  blocks <- px[, list(first = min(cell)), by = list(standID, zoneCombo)]
  blocks[, standOrder := match(standID, st$pixelGroup)]
  data.table::setorderv(blocks, c("standOrder", "first"))
  blocks[, blockID := seq_len(.N)]
  px[blocks, blockID := i.blockID, on = c("standID", "zoneCombo")]

  out <- st[blocks$standOrder]
  blockIDs <- blocks$blockID
  storage.mode(blockIDs) <- storage.mode(st$pixelGroup)
  out[, `:=`(pixelGroup = blockIDs, zoneCombo = blocks$zoneCombo)]
  vals <- rep(NA_integer_, terra::ncell(standMap))
  vals[px$cell] <- px$blockID
  list(stands = out[], standMap = terra::setValues(terra::rast(standMap), vals),
       standLookup = data.table(blockID = blocks$blockID, standID = as.integer(blocks$standID)))
}
