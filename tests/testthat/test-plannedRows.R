# Planned rows for the shared disturbanceTable (writeDisturbanceTable), turning the module's own
# clearcut off (applyHarvest), and the event priorities (planPriority, harvestPriority)

plannedCols <- function() names(disturbanceTable::disturbanceTableColumns("planned"))

## ── plannedRowsFromAllocation(): no ws3 needed ──────────────────────────────

test_that("plannedRowsFromAllocation() gives one whole-pixel clearcut row per cut cell", {
  skip_if_not_installed("disturbanceTable")
  r <- mock_harvest_raster(c(2L, 5L, 9L))
  rows <- plannedRowsFromAllocation(r, 2015, prescription = "rx1")
  expect_no_error(disturbanceTable::validateDisturbanceTable(rows, "planned"))
  expect_identical(names(rows), plannedCols())
  expect_identical(rows$pixelIndex, c(2L, 5L, 9L))
  expect_identical(rows$year, rep(2015L, 3))
  expect_true(all(is.na(rows$speciesCode)) && is.character(rows$speciesCode))
  expect_true(all(is.na(rows$ageMin)) && all(is.na(rows$ageMax)) && is.integer(rows$ageMin))
  expect_identical(rows$severity, rep(1, 3))
  expect_true(all(rows$severityBasis == "biomass"))
  expect_true(all(rows$type == "clearcut"))
  expect_true(all(rows$source == "biomass_ws3Harvest"))
  expect_true(all(rows$stage == "planned"))
  expect_true(all(rows$prescription == "rx1"))
})

test_that("plannedRowsFromAllocation() drops skipCells, and gives the full schema when empty", {
  skip_if_not_installed("disturbanceTable")
  r <- mock_harvest_raster(c(2L, 5L, 9L))
  rows <- plannedRowsFromAllocation(r, 2015, prescription = NA_character_, skipCells = c(5L, 7L))
  expect_identical(rows$pixelIndex, c(2L, 9L))
  expect_true(all(is.na(rows$prescription)) && is.character(rows$prescription))
  empty0 <- disturbanceTable::newDisturbanceTable("planned")
  for (none in list(NULL, mock_harvest_raster(integer()), r)) {
    skip <- if (identical(none, r)) c(2L, 5L, 9L) else integer()
    rows <- plannedRowsFromAllocation(none, 2015, prescription = "rx1", skipCells = skip)
    expect_identical(rows, empty0)
  }
})

appliedRows <- function(pixelIndex, year, source) {
  n <- length(pixelIndex)
  rbind(disturbanceTable::newDisturbanceTable("applied"), data.table::data.table(
    year = as.integer(year), pixelIndex = as.integer(pixelIndex), speciesCode = "Pice_mar",
    ageMin = NA_integer_, ageMax = NA_integer_, severity = 0.4, severityBasis = "biomass",
    type = "fire", source = source, stage = "applied", prescription = NA_character_,
    age = 50L, removedB = 100))
}

plannedRowsOther <- function(pixelIndex, year, source = "other", severity = 1, speciesCode = NA_character_) {
  rbind(disturbanceTable::newDisturbanceTable("planned"), data.table::data.table(
    year = as.integer(year), pixelIndex = as.integer(pixelIndex), speciesCode = speciesCode,
    ageMin = NA_integer_, ageMax = NA_integer_, severity = severity, severityBasis = "biomass",
    type = "clearcut", source = source, stage = "planned", prescription = NA_character_))
}

test_that("disturbedByOtherSources() keeps other sources' cells from the plan year on", {
  skip_if_not_installed("disturbanceTable")
  applied <- rbind(appliedRows(c(3, 4), 2011, "fire"), appliedRows(5, 2010, "fire"),
                   appliedRows(6, 2012, "biomass_ws3Harvest"), appliedRows(4, 2012, "fire"))
  expect_identical(disturbedByOtherSources(applied, 2011), c(3L, 4L))
  expect_identical(disturbedByOtherSources(applied, 2012), 4L)
  expect_identical(disturbedByOtherSources(NULL, 2011), integer())
  expect_identical(disturbedByOtherSources(disturbanceTable::newDisturbanceTable("applied"), 2011), integer())
})

test_that("plannedWholeCellByOthers() keeps only other sources' whole-cell rows of the year", {
  skip_if_not_installed("disturbanceTable")
  dt <- rbind(plannedRowsOther(1, 2015), plannedRowsOther(2, 2016),
              plannedRowsOther(3, 2015, source = "biomass_ws3Harvest"),
              plannedRowsOther(4, 2015, severity = 0.5),
              plannedRowsOther(5, 2015, speciesCode = "Pice_mar"))
  expect_identical(plannedWholeCellByOthers(dt, 2015), 1L)
  expect_identical(plannedWholeCellByOthers(NULL, 2015), integer())
})

test_that("plannedSkips() skips on disturbance evidence only, never on senescence", {
  skip_if_not_installed("disturbanceTable")
  pgm <- mock_pixelGroupMap()               # cells 1-2 group 1, 3-4 group 2, 5-6 group 3, 7-9 NA
  cd <- mock_cohortData_binned()
  ## nothing happened, or the oldest cohort of group 1 died (only the 30-year one left): no skip
  expect_identical(nrow(plannedSkips(1:6, cd, pgm, year = 2015)), 0L)
  cdSenesced <- cd[!(pixelGroup == 1L & age == 50L)]
  expect_identical(nrow(plannedSkips(1:6, cdSenesced, pgm, year = 2015)), 0L)
  ## cell 1 emptied (group 0), cell 7 NA, group 3 lost its cohorts (cells 5, 6)
  pgmNow <- pgm
  pgmNow[1] <- 0L
  sk <- plannedSkips(c(1:7), cd[pixelGroup != 3L], pgmNow,
                     disturbedSincePlan = c(2L, 5L, 9L),
                     disturbanceTable = rbind(plannedRowsOther(3, 2015), plannedRowsOther(2, 2015),
                                              plannedRowsOther(4, 2014)),
                     year = 2015)
  expect_identical(sk$pixelIndex, c(1L, 5L, 6L, 7L, 2L, 3L))
  expect_identical(sk$reason, c(rep("no cohorts", 4), "disturbed by another source since the plan",
                                "planned by another source this year"))
  ## only the year's planned cells are looked at
  expect_identical(nrow(plannedSkips(c(3L, 4L), cd, pgmNow, disturbedSincePlan = 9L, year = 2015)), 0L)
  expect_identical(skipMessage(sk, 2015), paste0(
    "biomass_ws3Harvest: year 2015: 6 planned cell(s) skipped (4 no cohorts, ",
    "1 disturbed by another source since the plan, 1 planned by another source this year)"))
  expect_null(skipMessage(sk[0], 2015))
})

test_that("applyClearcut() and clearcutCells() take the raster's values as well as the raster", {
  r <- mock_harvest_raster(c(1L, 3L, 8L))
  v <- terra::values(r, mat = FALSE)
  cd <- mock_cohortData_binned(); pgm <- mock_pixelGroupMap()
  a <- applyClearcut(r, cd, pgm); b <- applyClearcut(v, cd, pgm)
  expect_identical(a$cohortData, b$cohortData)
  expect_identical(terra::values(a$pixelGroupMap), terra::values(b$pixelGroupMap))
  expect_identical(clearcutCells(v), clearcutCells(r))
  expect_error(applyClearcut(v[-1], cd, pgm))
})

## ── module metadata ─────────────────────────────────────────────────────────

test_that("the new parameters are declared with defaults that change nothing", {
  skip_if_not_installed("SpaDES.core")
  md <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest", path = bwhModulePath())
  prm <- md$parameters
  dflt <- function(p) prm$default[[match(p, prm$paramName)]]
  expect_identical(dflt("writeDisturbanceTable"), FALSE)
  expect_identical(dflt("applyHarvest"), TRUE)
  expect_identical(dflt("harvestPrescription"), NA_character_)
  expect_identical(dflt("planPriority"), 2)
  expect_identical(dflt("harvestPriority"), 2.5)
  expect_true("disturbanceTable" %in% md$inputObjects$objectName)
  inp <- md$inputObjects
  expect_true("appliedDisturbances" %in% inp$objectName)
  expect_match(inp$desc[match("appliedDisturbances", inp$objectName)], "^Optional.*`writeDisturbanceTable`")
  expect_true("disturbanceTable" %in% md$outputObjects$objectName)
  expect_true(any(grepl("^AllenLarocque/disturbanceTable@a38702bde0351b4797d037264fa85957de2a4647",
                        unlist(md$reqdPkgs))))
})

## ── module runs (need ws3) ──────────────────────────────────────────────────

test_that("defaults unchanged: the same objects, rasters and events as before these parameters", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ## made with the module before these parameters; see fixtures/make_defaultRun_base.R
  ref <- readRDS(file.path("fixtures", "defaultRun_base.rds"))
  expect_gt(sum(lengths(ref$cuts)), 0)
  sameAsRef <- function(run) {
    st <- toyRunState(run)
    exact <- setdiff(names(ref), "ws3HarvestSchedule")   # cells, maps, cohorts, events
    expect_identical(st[exact], ref[exact])
    expect_identical(st$ws3HarvestSchedule$period, ref$ws3HarvestSchedule$period)
    expect_equal(st$ws3HarvestSchedule$vol_harvested, ref$ws3HarvestSchedule$vol_harvested,
                 tolerance = 1e-6)   # solver output
    expect_identical(run$warnings, character())
    expect_identical(run$skipMessages, character())
  }
  run <- toyRun()
  sameAsRef(run)
  expect_null(run$sim$disturbanceTable)
  ## explicit defaults give the same
  sameAsRef(toyRun(list(writeDisturbanceTable = FALSE, applyHarvest = TRUE,
                        harvestPrescription = NA_character_, planPriority = 2,
                        harvestPriority = 2.5)))
  ## a table supplied by another module is left as it was
  existing <- disturbanceTable::newDisturbanceTable("planned")
  existing <- rbind(existing, data.table::data.table(
    year = 2011L, pixelIndex = 1L, speciesCode = "x", ageMin = 1L, ageMax = 1L, severity = 0.5,
    severityBasis = "biomass", type = "partial", source = "other", stage = "planned",
    prescription = NA_character_))
  runExisting <- toyRun(objects = list(disturbanceTable = data.table::copy(existing)), end = 2012)
  expect_identical(runExisting$sim$disturbanceTable, existing)
})

test_that("planPriority and harvestPriority set the event priorities", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- toyRun(list(planPriority = 2.25, harvestPriority = 2.75), end = 2012)
  ev <- data.table::as.data.table(SpaDES.core::completed(run$sim))
  expect_identical(unique(ev[eventType == "ws3Plan", eventPriority]), 2.25)
  expect_identical(unique(ev[eventType == "harvest", eventPriority]), 2.75)
})

test_that("planPriority must be below harvestPriority, both single finite numbers", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  for (bad in list(list(planPriority = 3, harvestPriority = 2.5),
                   list(planPriority = 2.5, harvestPriority = 2.5),
                   list(planPriority = NA_real_),
                   list(harvestPriority = c(2.5, 3)))) {
    expect_error(toyRun(bad, end = 2011), "planPriority and harvestPriority")
  }
})

test_that("writeDisturbanceTable without applyHarvest: each year's rows are its clearcut cells, cohorts untouched", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  land <- toyLandscape()
  run <- toyRun(list(writeDisturbanceTable = TRUE, applyHarvest = FALSE, harvestPrescription = "rxA"))
  dt <- run$sim$disturbanceTable
  expect_no_error(disturbanceTable::validateDisturbanceTable(dt, "planned"))
  expect_identical(names(dt), plannedCols())
  expect_gt(nrow(dt), 0)
  for (y in names(run$cuts)) {
    expect_identical(sort(dt[year == as.integer(y), pixelIndex]), sort(run$cuts[[y]]),
                     label = paste("planned cells of", y))
  }
  expect_true(all(is.na(dt$speciesCode)) && all(is.na(dt$ageMin)) && all(is.na(dt$ageMax)))
  expect_true(all(dt$severity == 1))
  expect_true(all(dt$type == "clearcut" & dt$source == "biomass_ws3Harvest" & dt$stage == "planned"))
  expect_true(all(dt$prescription == "rxA"))
  ## the module cut nothing itself
  expect_identical(run$sim$cohortData, land$cohortData)
  expect_identical(terra::values(run$sim$pixelGroupMap, mat = FALSE),
                   terra::values(land$pixelGroupMap, mat = FALSE))
})

test_that("writeDisturbanceTable with applyHarvest: rows written and the module still cuts", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ref <- readRDS(file.path("fixtures", "defaultRun_base.rds"))
  run <- toyRun(list(writeDisturbanceTable = TRUE))
  st <- toyRunState(run)
  expect_identical(st[c("cohortData", "pixelGroupMap", "cuts")], ref[c("cohortData", "pixelGroupMap", "cuts")])
  dt <- run$sim$disturbanceTable
  expect_identical(sort(dt$pixelIndex), sort(unlist(ref$cuts, use.names = FALSE)))
})

test_that("an empty year writes no rows, and the table exists with the full schema", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ## nothing reaches the minimum harvest age: no cut in any year
  run <- toyRun(list(writeDisturbanceTable = TRUE, applyHarvest = FALSE, ws3MinHarvestAge = 290L),
                end = 2012)
  expect_identical(sum(lengths(run$cuts)), 0L)
  expect_identical(run$sim$disturbanceTable, disturbanceTable::newDisturbanceTable("planned"))
})

## Run with planned rows only, pausing after 2011 to change the state with `change(sim, cutsOf)`,
## where cutsOf(year) gives the cells of that year's clearcut raster; on to `end`
pausedRun <- function(change, end = 2014) {
  between <- function(sim) {
    cutsOf <- function(y) which(terra::values(terra::rast(file.path(
      SpaDES.core::outputPath(sim), "harvest", sprintf("clearcut_%d.tif", y))), mat = FALSE) %in% 1)
    change(sim, cutsOf)
  }
  toyRun(list(writeDisturbanceTable = TRUE, applyHarvest = FALSE),
         end = end, pauseAt = 2011, between = between)
}

## the year's planned cells all have a row, except `skipped`
expectRowsExcept <- function(run, year, skipped = integer()) {
  dt <- run$sim$disturbanceTable[source == "biomass_ws3Harvest"]
  expect_true(all(skipped %in% run$cuts[[as.character(year)]]))   # the test chose planned cells
  yr <- as.integer(year)
  expect_identical(sort(dt$pixelIndex[dt$year == yr]),
                   sort(setdiff(run$cuts[[as.character(year)]], skipped)))
}

test_that("a cell emptied between planning and its year has no row, with a message", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  chosen <- NULL
  run <- pausedRun(function(sim, cutsOf) {
    chosen <<- cutsOf(2013)[1]
    pg <- terra::values(sim$pixelGroupMap, mat = FALSE)
    pg[chosen] <- 0L                                              # e.g. cut by another module
    sim$pixelGroupMap <- terra::setValues(sim$pixelGroupMap, pg)
    sim
  })
  expect_length(chosen, 1); expect_false(anyNA(chosen))
  expectRowsExcept(run, 2013, chosen)
  expectRowsExcept(run, 2012)
  expectRowsExcept(run, 2014)
  expect_identical(run$skipMessages,
                   "biomass_ws3Harvest: year 2013: 1 planned cell(s) skipped (1 no cohorts)")
})

test_that("senescence is not a disturbance: a cell whose oldest cohort died still gets its row", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  chosen <- NULL
  run <- pausedRun(function(sim, cutsOf) {
    chosen <<- cutsOf(2013)[1]
    ## its old cohort died; a young one is left (a new pixel group for that cell)
    pg <- terra::values(sim$pixelGroupMap, mat = FALSE)
    pg[chosen] <- 9L
    sim$pixelGroupMap <- terra::setValues(sim$pixelGroupMap, pg)
    sim$cohortData <- rbind(sim$cohortData, data.table::data.table(
      pixelGroup = 9L, speciesCode = "Pice_mar", ecoregionGroup = "E1", age = 5L, B = 10L))
    sim
  })
  expect_length(chosen, 1); expect_false(anyNA(chosen))
  expectRowsExcept(run, 2013)
  expect_true(chosen %in% run$sim$disturbanceTable[year == 2013L, pixelIndex])
  expect_identical(run$skipMessages, character())
})

test_that("a cell another source disturbed since the plan has no row; earlier or own rows do not count", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  chosen <- list()
  run <- pausedRun(function(sim, cutsOf) {
    chosen$fire   <<- cutsOf(2013)[1]   # burned in the plan year: skipped
    chosen$old    <<- cutsOf(2013)[2]   # burned before the plan: not skipped
    chosen$own    <<- cutsOf(2014)[1]   # this module's own applied row: not skipped
    sim$appliedDisturbances <- rbind(appliedRows(chosen$fire, 2011, "fire"),
                                     appliedRows(chosen$old, 2010, "fire"),
                                     appliedRows(chosen$own, 2011, "biomass_ws3Harvest"))
    sim
  }, end = 2021)
  expect_length(unlist(chosen), 3); expect_false(anyNA(unlist(chosen)))
  expectRowsExcept(run, 2013, chosen$fire)
  expectRowsExcept(run, 2014)
  expectRowsExcept(run, 2012)
  expect_identical(run$skipMessages, paste(
    "biomass_ws3Harvest: year 2013: 1 planned cell(s) skipped",
    "(1 disturbed by another source since the plan)"))
  ## the 2021 plan starts a new collection: the 2011 fire is before it
  expect_identical(run$sim$.ws3PlanYear, 2021L)
  expect_identical(run$sim$.ws3DisturbedSincePlan, integer())
})

## Planned rows only, with `atPlan` as appliedDisturbances before ws3Plan runs; after 2011,
## `newApplied(chosen)` (if given) replaces it, chosen = the first planned cell of 2013. To 2014.
appliedRun <- function(atPlan, newApplied = NULL) {
  chosen <- NA_integer_
  run <- toyRun(list(writeDisturbanceTable = TRUE, applyHarvest = FALSE),
                objects = list(appliedDisturbances = atPlan), end = 2014, pauseAt = 2011,
                between = function(sim) {
                  cells <- which(terra::values(terra::rast(file.path(SpaDES.core::outputPath(sim),
                    "harvest", "clearcut_2013.tif")), mat = FALSE) %in% 1)
                  chosen <<- cells[1]
                  if (!is.null(newApplied)) sim$appliedDisturbances <- newApplied(chosen)
                  sim
                })
  expect_false(is.na(chosen))
  run$chosen <- chosen
  run
}
skippedOneSinceMsg <- paste("biomass_ws3Harvest: year 2013: 1 planned cell(s) skipped",
                            "(1 disturbed by another source since the plan)")

test_that("applied rows there when the plan was made, unchanged since, skip nothing", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ## another source's applied rows of the plan year on every cell
  run <- appliedRun(appliedRows(1:100, 2011, "fire"))
  for (y in 2011:2014) expectRowsExcept(run, y)
  expect_identical(run$skipMessages, character())
})

test_that("a new applied object after the plan counts, even a row matching a plan-time row but for prescription", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  atPlan <- appliedRows(1:100, 2011, "fire")
  run <- appliedRun(atPlan, function(chosen) {
    row <- atPlan[pixelIndex == chosen]
    row[, prescription := "rxFire"]
    row
  })
  expectRowsExcept(run, 2012)
  expectRowsExcept(run, 2013, run$chosen)
  expectRowsExcept(run, 2014)
  expect_identical(run$skipMessages, skippedOneSinceMsg)
})

test_that("duplicate rows in a new applied object still skip the cell", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ## two rows identical to the cell's plan-time row (the same event recorded twice)
  atPlan <- appliedRows(1:100, 2011, "fire")
  run <- appliedRun(atPlan, function(chosen) {
    rbind(atPlan[pixelIndex == chosen], atPlan[pixelIndex == chosen])
  })
  expectRowsExcept(run, 2013, run$chosen)
  expectRowsExcept(run, 2014)
  expect_identical(run$skipMessages, skippedOneSinceMsg)
})

test_that("a cell another source planned a whole-cell row for this year has no row", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  chosen <- list()
  run <- pausedRun(function(sim, cutsOf) {
    chosen$whole   <<- cutsOf(2013)[1]
    chosen$partial <<- cutsOf(2013)[2]
    sim$disturbanceTable <- rbind(sim$disturbanceTable,
                                  plannedRowsOther(chosen$whole, 2013, source = "fire"),
                                  plannedRowsOther(chosen$partial, 2013, source = "fire", severity = 0.5))
    sim
  })
  expect_length(unlist(chosen), 2); expect_false(anyNA(unlist(chosen)))
  expectRowsExcept(run, 2013, chosen$whole)
  expect_identical(run$skipMessages, paste(
    "biomass_ws3Harvest: year 2013: 1 planned cell(s) skipped",
    "(1 planned by another source this year)"))
})
