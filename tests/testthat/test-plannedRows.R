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

test_that("resetCells() finds cells with no cohorts, or whose oldest cohort is younger than at the plan", {
  pgm <- mock_pixelGroupMap()               # cells 1-2 group 1, 3-4 group 2, 5-6 group 3, 7-9 NA
  cd <- mock_cohortData_binned()            # oldest: group 1 50, group 2 80, group 3 10
  planAge <- standAgeByCell(cd, pgm)
  expect_identical(planAge, c(50L, 50L, 80L, 80L, 10L, 10L, NA, NA, NA))
  expect_identical(resetCells(planAge, cd, pgm), integer())
  ## growth since the plan: nothing reset
  cdOlder <- data.table::copy(cd)[, age := age + 5L]
  expect_identical(resetCells(planAge, cdOlder, pgm), integer())
  ## cell 1 emptied (group 0), cell 3 burned and regenerated (new group 4, age 2),
  ## cell 5's group lost its cohorts, cell 7 newly forested (no plan age: not a planned cell)
  pgmNow <- pgm
  pgmNow[1] <- 0L; pgmNow[3] <- 4L; pgmNow[7] <- 4L
  cdNow <- rbind(cdOlder[pixelGroup != 3L],
                 data.table::data.table(pixelGroup = 4L, speciesCode = "Pice_mar",
                                        ecoregionGroup = "ECO_1", age = 2L, B = 10L,
                                        aNPPAct = 1L, mortality = 0L, site_quality = "low"))
  expect_identical(resetCells(planAge, cdNow, pgmNow), c(1L, 3L, 5L, 6L))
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
  run <- toyRun()
  expect_identical(toyRunState(run), ref)
  expect_null(run$sim$disturbanceTable)
  ## explicit defaults give the same
  runExplicit <- toyRun(list(writeDisturbanceTable = FALSE, applyHarvest = TRUE,
                             harvestPrescription = NA_character_, planPriority = 2,
                             harvestPriority = 2.5))
  expect_identical(toyRunState(runExplicit), ref)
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

test_that("cells emptied or reset between planning and their year have no row", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  chosen <- list()
  between <- function(sim) {
    cutsOf <- function(y) which(terra::values(terra::rast(file.path(
      SpaDES.core::outputPath(sim), "harvest", sprintf("clearcut_%d.tif", y))), mat = FALSE) %in% 1)
    chosen$emptied <<- cutsOf(2013)[1]
    chosen$reset   <<- cutsOf(2014)[1]
    pg <- terra::values(sim$pixelGroupMap, mat = FALSE)
    pg[chosen$emptied] <- 0L                                      # e.g. cut by another module
    pg[chosen$reset]   <- 5L                                      # burned and regenerated
    sim$pixelGroupMap <- terra::setValues(sim$pixelGroupMap, pg)
    sim$cohortData <- rbind(sim$cohortData, data.table::data.table(
      pixelGroup = 5L, speciesCode = "Pice_mar", ecoregionGroup = "E1", age = 1L, B = 10L))
    sim
  }
  run <- toyRun(list(writeDisturbanceTable = TRUE, applyHarvest = FALSE),
                end = 2014, pauseAt = 2011, between = between)
  dt <- run$sim$disturbanceTable
  expect_length(chosen$emptied, 1); expect_false(is.na(chosen$emptied))
  expect_length(chosen$reset, 1); expect_false(is.na(chosen$reset))
  expect_false(chosen$emptied %in% dt[year == 2013L, pixelIndex])
  expect_false(chosen$reset %in% dt[year == 2014L, pixelIndex])
  expect_identical(sort(dt[year == 2013L, pixelIndex]), sort(setdiff(run$cuts[["2013"]], chosen$emptied)))
  expect_identical(sort(dt[year == 2014L, pixelIndex]), sort(setdiff(run$cuts[["2014"]], chosen$reset)))
  expect_identical(sort(dt[year == 2012L, pixelIndex]), sort(run$cuts[["2012"]]))
})
