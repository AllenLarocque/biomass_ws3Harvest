# Planned rows for the shared disturbance table (package disturbanceTable), written in place of,
# or as well as, this module's own clearcut

.bwhSource <- "biomass_ws3Harvest"

# plannedRowsFromAllocation(): the planned rows of one year's clearcut raster (cells with value 1),
# as `disturbanceTable::disturbanceTableColumns("planned")`. Each row is a whole-pixel clearcut,
# as applyClearcut() does it: speciesCode, ageMin and ageMax NA (every cohort), severity 1.
# Cells in `skipCells` get no row. NULL or a raster with no cut cell gives zero rows, with every
# column of the schema. `clearcutRaster` may also be the raster's values vector.
plannedRowsFromAllocation <- function(clearcutRaster, year, prescription = NA_character_,
                                      skipCells = integer()) {
  if (length(prescription) != 1L || !(is.character(prescription) || is.na(prescription)))
    stop("harvestPrescription must be a single string (or NA_character_)")
  rows <- disturbanceTable::newDisturbanceTable("planned")
  cells <- setdiff(clearcutCells(clearcutRaster), skipCells)
  if (!length(cells)) return(rows)
  n <- length(cells)
  rows <- data.table::data.table(
    year          = rep(as.integer(year), n),
    pixelIndex    = as.integer(cells),
    speciesCode   = NA_character_,
    ageMin        = NA_integer_,
    ageMax        = NA_integer_,
    severity      = 1,
    severityBasis = "biomass",
    type          = "clearcut",
    source        = .bwhSource,
    stage         = "planned",
    prescription  = as.character(prescription)
  )
  disturbanceTable::validateDisturbanceTable(rows, "planned")
}

# clearcutCells(): the cells with value 1 of a clearcut raster, or of its values vector
# (integer(0) for NULL)
clearcutCells <- function(clearcut) {
  if (is.null(clearcut)) return(integer())
  vals <- if (inherits(clearcut, "SpatRaster")) terra::values(clearcut, mat = FALSE) else clearcut
  which(!is.na(vals) & vals == 1)
}

# appliedRowKeys(): one string per applied disturbance row, identifying it by its contents
appliedRowKeys <- function(applied) {
  if (is.null(applied) || !nrow(applied)) return(character())
  cols <- intersect(c("year", "pixelIndex", "source", "type", "speciesCode", "age", "severity",
                      "removedB"), names(applied))
  do.call(paste, c(lapply(cols, function(cl) as.character(applied[[cl]])), sep = "\r"))
}

# disturbedByOtherSources(): cells of applied disturbance rows (disturbanceTableColumns("applied"),
# e.g. disturbanceApply_LandR's appliedDisturbances) from a source other than this module, in
# year `sinceYear` or later, leaving out the rows whose appliedRowKeys() are in `exclude` (the rows
# already there when the plan was made, which the plan saw). NULL or an empty table gives integer(0).
disturbedByOtherSources <- function(applied, sinceYear, exclude = character()) {
  if (is.null(applied) || !nrow(applied)) return(integer())
  keep <- !is.na(applied$source) & applied$source != .bwhSource &
    !is.na(applied$year) & applied$year >= sinceYear & !(appliedRowKeys(applied) %in% exclude)
  sort(unique(as.integer(applied$pixelIndex[keep])))
}

# plannedWholeCellByOthers(): cells for which another source has planned a whole-cell row in
# `year` (stage "planned", severity 1, speciesCode, ageMin and ageMax NA) in disturbanceTable
plannedWholeCellByOthers <- function(disturbanceTable, year) {
  dt <- disturbanceTable
  if (is.null(dt) || !nrow(dt)) return(integer())
  keep <- dt$stage %in% "planned" & dt$year %in% as.integer(year) &
    !is.na(dt$source) & dt$source != .bwhSource & dt$severity %in% 1 &
    is.na(dt$speciesCode) & is.na(dt$ageMin) & is.na(dt$ageMax)
  sort(unique(as.integer(dt$pixelIndex[keep])))
}

# plannedSkips(): which of the year's planned `cells` get no row, and why. A cell is skipped only on
# evidence of a disturbance since the plan, never because it changed by growth or senescence:
#   "no cohorts"         - the cell has no cohorts now (NA, pixelGroup 0, or a group not in cohortData);
#   "disturbed by another source since the plan" - in `disturbedSincePlan` (cells collected from
#                          other sources' applied rows since the plan);
#   "planned by another source this year" - another source planned a whole-cell row this year.
# A cell meeting several is counted under the first. Returns data.table(pixelIndex, reason).
plannedSkips <- function(cells, cohortData, pixelGroupMap, disturbedSincePlan = integer(),
                         disturbanceTable = NULL, year) {
  out <- data.table::data.table(pixelIndex = integer(), reason = character())
  if (!length(cells)) return(out)
  pg <- terra::values(pixelGroupMap, mat = FALSE)[cells]
  noCohorts <- cells[is.na(pg) | pg == 0 | !(pg %in% cohortData$pixelGroup)]
  others <- setdiff(intersect(cells, disturbedSincePlan), noCohorts)
  plannedOther <- setdiff(intersect(cells, plannedWholeCellByOthers(disturbanceTable, year)),
                          c(noCohorts, others))
  rbind(out,
        data.table::data.table(pixelIndex = as.integer(noCohorts), reason = rep("no cohorts", length(noCohorts))),
        data.table::data.table(pixelIndex = as.integer(others),
                               reason = rep("disturbed by another source since the plan", length(others))),
        data.table::data.table(pixelIndex = as.integer(plannedOther),
                               reason = rep("planned by another source this year", length(plannedOther))))
}

# skipMessage(): one line with the number of skipped cells by reason, or NULL when none
skipMessage <- function(skips, year) {
  if (!nrow(skips)) return(NULL)
  n <- skips[, .N, by = "reason"]
  paste0("biomass_ws3Harvest: year ", year, ": ", nrow(skips), " planned cell(s) skipped (",
         paste0(n$N, " ", n$reason, collapse = ", "), ")")
}
