# Planned rows for the shared disturbance table (package disturbanceTable), written in place of,
# or as well as, this module's own clearcut

# plannedRowsFromAllocation(): the planned rows of one year's clearcut raster (cells with value 1),
# as `disturbanceTable::disturbanceTableColumns("planned")`. Each row is a whole-pixel clearcut,
# as applyClearcut() does it: speciesCode, ageMin and ageMax NA (every cohort), severity 1.
# Cells in `skipCells` get no row. NULL or a raster with no cut cell gives zero rows, with every
# column of the schema.
plannedRowsFromAllocation <- function(clearcutRaster, year, prescription = NA_character_,
                                      skipCells = integer()) {
  if (length(prescription) != 1L || !(is.character(prescription) || is.na(prescription)))
    stop("harvestPrescription must be a single string (or NA_character_)")
  rows <- disturbanceTable::newDisturbanceTable("planned")
  if (is.null(clearcutRaster)) return(rows)
  vals <- terra::values(clearcutRaster, mat = FALSE)
  cells <- which(!is.na(vals) & vals == 1)
  cells <- setdiff(cells, skipCells)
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
    source        = "biomass_ws3Harvest",
    stage         = "planned",
    prescription  = as.character(prescription)
  )
  disturbanceTable::validateDisturbanceTable(rows, "planned")
}

# standAgeByCell(): the age of the oldest cohort of each cell (NA where the cell has no cohorts:
# NA, pixelGroup 0, or a pixelGroup with no cohortData rows). An integer vector, one per cell.
standAgeByCell <- function(cohortData, pixelGroupMap) {
  oldest <- cohortData[, list(age = max(as.integer(age))), by = "pixelGroup"]
  pg <- terra::values(pixelGroupMap, mat = FALSE)
  oldest$age[match(pg, oldest$pixelGroup)]
}

# resetCells(): the cells reset since the plan. `planAge` is standAgeByCell() at planning time.
# A cell that had cohorts then is reset if it has none now, or if its oldest cohort is now younger
# than it was then (cohorts only get older without a disturbance, so the stand was killed, e.g.
# burned and regenerated). Pixel group numbers are not compared: LandR renumbers them as cohorts
# grow, so a changed number alone does not mean a disturbance.
resetCells <- function(planAge, cohortData, pixelGroupMap) {
  nowAge <- standAgeByCell(cohortData, pixelGroupMap)
  if (length(planAge) != length(nowAge))
    stop("resetCells: the plan's stand ages have ", length(planAge), " cells, the map ", length(nowAge))
  which(!is.na(planAge) & (is.na(nowAge) | nowAge < planAge))
}
