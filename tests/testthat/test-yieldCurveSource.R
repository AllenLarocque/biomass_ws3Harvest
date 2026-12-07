# curveSource ("ws3YieldCurves" default | "yieldCurves") and missingCurveAction ("skip" default |
# "fallback" | "stop"), on the toy landscape of helper-toyRun.R: 100 cells of 1 ha in 4 pixel groups
# (1 and 3 Pice_mar, 2 and 4 Pice_gla, all ecoregion E1, site quality "high"), curves
# "Pice_mar|high|E1" and "Pice_gla|high|E1".

## the toy landscape's inventory for `year` (each pixel group a stand, one cohort each; cells with no
## cohort left out), curveID filled by the shared LandR classifier with `bins`
ycInventory <- function(cohortData, pixelGroupMap, year, bins = c(0.33, 0.67),
                        speciesEcoregion = toyLandscape()$speciesEcoregion) {
  pg <- terra::values(pixelGroupMap, mat = FALSE)
  i <- match(pg, cohortData$pixelGroup)
  inv <- data.table(pixelIndex = seq_along(pg), standID = as.integer(pg), year = as.integer(year),
                    age = as.numeric(cohortData$age[i]), yearsSinceDisturbance = NA_integer_,
                    leadingSpecies = as.character(cohortData$speciesCode[i]),
                    stratum = NA_character_, curveID = NA_character_, volume = NA_real_)[!is.na(i)]
  integrationSchemas::classifyStandsLandR(inv, cohortData, speciesEcoregion, pixelGroupMap, bins = bins)
}

## a ws3YieldCurves list as the shared yieldCurves table (columns of biomass_yieldTablesWS3 0.3.0:
## the schema's plus lowConfidence), rows in the list's order, then age
ycTable <- function(curves) {
  data.table::rbindlist(lapply(names(curves), function(k) data.table(
    curveID = k, age = as.integer(curves[[k]]$age), volume = as.numeric(curves[[k]]$vol_m3ha),
    biomass = NA_real_, source = "test", volumeTotal = NA_real_, native = "volume",
    conversion = "none", utilisation = "12.5/10/30", volumeBasis = "gross", lowConfidence = FALSE)))
}

## the toy's curves with "Pice_gla|high|E1" renamed "Pice_gla|med|E1"
renamedCurves <- function(curves = toyLandscape()$ws3YieldCurves) {
  names(curves)[names(curves) == "Pice_gla|high|E1"] <- "Pice_gla|med|E1"
  curves
}

## a toy run with the inventory; the inventory is rebuilt for the second plan (2021)
## (or `between(sim)` does, when given)
ycRun <- function(moduleParams = list(), objects = list(), bins = c(0.33, 0.67), end = 2021,
                  between = NULL, ...) {
  L <- toyLandscape()
  inv <- ycInventory(L$cohortData, L$pixelGroupMap, 2011, bins = bins)
  if (is.null(between)) between <- function(sim) {
    sim$standInventory <- ycInventory(sim$cohortData, sim$pixelGroupMap, 2021, bins = bins)
    sim
  }
  toyRun(modifyList(list(useStandInventory = TRUE), moduleParams),
         objects = c(list(standInventory = inv), objects),
         pauseAt = if (end > 2020) 2020 else NULL, end = end, between = between, ...)
}

lpForestArea <- function(fm) reticulate::py_to_r(reticulate::py_eval(
  "lambda fm: sum(sum(dt._areas[0].values()) for dt in fm.dtypes.values())")(fm))
toyCellArea <- function() mean(terra::values(terra::cellSize(toyLandscape()$pixelGroupMap, unit = "ha",
                                                             transform = TRUE), mat = FALSE))

## ── helpers: no ws3 needed ──────────────────────────────────────────────────

test_that("yieldCurvesToWs3() gives the named list in first-appearance order of curveID", {
  curves <- toyLandscape()$ws3YieldCurves
  out <- yieldCurvesToWs3(ycTable(curves))
  expect_identical(names(out), names(curves))
  for (k in names(curves)) {
    expect_identical(out[[k]]$age, as.integer(curves[[k]]$age))
    expect_identical(out[[k]]$vol_m3ha, as.numeric(curves[[k]]$vol_m3ha))
  }
  ## rows of a curve in any order: ages increasing; curves in the order they first appear
  tab <- ycTable(rev(curves))[c(31:1, 62:32)]
  out <- yieldCurvesToWs3(tab)
  expect_identical(names(out), rev(names(curves)))
  expect_identical(out[["Pice_mar|high|E1"]]$age, seq(0L, 300L, 10L))
  expect_error(yieldCurvesToWs3(tab[, -"volume"]), "volume")
})

test_that("checkCurveSource() takes the allowed values; yieldCurves needs useStandInventory", {
  expect_true(checkCurveSource("ws3YieldCurves", "skip", FALSE))
  expect_true(checkCurveSource("yieldCurves", "fallback", TRUE))
  expect_error(checkCurveSource("yieldCurves", "skip", FALSE), "needs useStandInventory = TRUE")
  expect_error(checkCurveSource("other", "skip", TRUE), "curveSource must be one of")
  expect_error(checkCurveSource("ws3YieldCurves", "drop", TRUE), "missingCurveAction must be one of")
})

test_that("standsFromInventory(curveID = TRUE) carries curveID, and stops on a stand with two", {
  L <- toyLandscape()
  speciesMaxANPP <- L$speciesEcoregion[, list(globalMaxANPP = max(maxANPP)), by = speciesCode]
  cd <- binSiteQuality(L$cohortData, L$speciesEcoregion, speciesMaxANPP)
  inv <- ycInventory(L$cohortData, L$pixelGroupMap, 2011)
  plain <- standsFromInventory(inv, cd, L$pixelGroupMap)
  expect_false("curveID" %in% names(plain))   # the default: no change to the stand table
  st <- standsFromInventory(inv, cd, L$pixelGroupMap, curveID = TRUE)
  ## stands in the order of their pixel group's first row in the binned cohorts (2, 4, 1, 3)
  expect_identical(st$pixelGroup, c(2L, 4L, 1L, 3L))
  expect_identical(st$curveID, c("Pice_gla|high|E1", "Pice_gla|high|E1", "Pice_mar|high|E1",
                                 "Pice_mar|high|E1"))
  expect_identical(st[, -"curveID"], plain)
  two <- data.table::copy(inv)[pixelIndex %in% c(3L, 60L), curveID := "Pice_mar|med|E1"]
  expect_error(standsFromInventory(two, cd, L$pixelGroupMap, curveID = TRUE),
               "stand\\(s\\) 1, 3 have more than one curveID")
  expect_error(standsFromInventory(inv[, -"curveID"], cd, L$pixelGroupMap, curveID = TRUE),
               "no curveID column")
  expect_error(standsFromInventory(data.table::copy(inv)[5L, curveID := NA], cd, L$pixelGroupMap,
                                   curveID = TRUE), "1 pixel\\(s\\) with age and leadingSpecies have no curveID")
})

test_that("buildWs3Inventory(curveKeys = TRUE) keys development types by curveID; otherwise it is ignored", {
  st <- data.table(pixelGroup = 1:2, speciesCode = "Pice_mar", ecoregionGroup = "E1", age = 60L,
                   B = 1, site_quality = "high", curveID = c("A|b|c", "D|e|f"))
  area <- data.table(pixelGroup = 1:2, area_ha = c(3, 4))
  inv <- buildWs3Inventory(st, area, periodLength = 10L, curveKeys = TRUE)
  expect_identical(inv$devTypeKey, c("A|b|c", "D|e|f"))
  ## by default a curveID column is ignored
  expect_identical(buildWs3Inventory(st, area, periodLength = 10L),
                   buildWs3Inventory(st[, -"curveID"], area, periodLength = 10L))
  expect_identical(buildWs3Inventory(st, area, periodLength = 10L)[, devTypeKey], "Pice_mar|high|E1")
  expect_error(buildWs3Inventory(st[, -"curveID"], area, periodLength = 10L, curveKeys = TRUE))
})

test_that("checkCurveThemes() wants three '|'-separated parts", {
  expect_true(checkCurveThemes(c("a|b|c", "d|e|f"), "x"))
  expect_error(checkCurveThemes(c("a|b|c", "RSYC_12", "a||c"), "yieldCurves"),
               "yieldCurves: curve ID\\(s\\) RSYC_12, a\\|\\|c are not three")
})

## ── module (needs ws3) ──────────────────────────────────────────────────────

test_that("curveSource and missingCurveAction are declared, with today's behaviour as defaults", {
  skip_if_not_installed("SpaDES.core")
  md <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest", path = bwhModulePath())
  prm <- md$parameters
  expect_identical(prm$default[[match("curveSource", prm$paramName)]], "ws3YieldCurves")
  expect_identical(prm$default[[match("missingCurveAction", prm$paramName)]], "skip")
  expect_true("yieldCurves" %in% md$inputObjects$objectName)
  expect_true(any(grepl("integrationSchemas@0133850", unlist(md$reqdPkgs), fixed = TRUE)))
})

test_that("curveSource = \"yieldCurves\" with useStandInventory = FALSE stops at init", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3()
  for (prm in list(list(curveSource = "yieldCurves"),
                   list(curveSource = "yieldCurves", useStandInventory = FALSE))) {
    expect_error({
      sim <- bwhSimInit(params = list(biomass_ws3Harvest = prm))
      suppressMessages(SpaDES.core::spades(sim, events = "init"))
    }, "needs useStandInventory = TRUE")
  }
  expect_error({
    sim <- bwhSimInit(params = list(biomass_ws3Harvest = list(missingCurveAction = "drop")))
    suppressMessages(SpaDES.core::spades(sim, events = "init"))
  }, "missingCurveAction must be one of")
})

test_that("yieldCurves and curveID give the identical schedule and planned rows as ws3YieldCurves", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  prm <- list(writeDisturbanceTable = TRUE)
  ref <- ycRun(prm)
  run <- ycRun(c(prm, list(curveSource = "yieldCurves")),
               objects = list(yieldCurves = ycTable(L$ws3YieldCurves)))
  expect_gt(length(ref$cuts[["2011"]]) + length(ref$cuts[["2021"]]), 0)
  expect_gt(length(ref$cuts[["2021"]]), 0)   # the second plan, on the rebuilt inventory, cuts too
  expect_identical(toyRunState(run), toyRunState(ref))
  expect_identical(run$sim$disturbanceTable, ref$sim$disturbanceTable)
  expect_gt(nrow(ref$sim$disturbanceTable), 0)
  ## nothing missing: no report
  expect_false(any(file.exists(missingCurvesFile(run$outputPath, c(2011, 2021)))))
})

test_that("with zones and cut-not-regenerated stands too, yieldCurves gives the identical plan", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  zone <- 51:100
  v <- rep(NA_real_, 100); v[zone] <- 1
  hc <- list(zones = terra::setValues(terra::rast(L$pixelGroupMap), v),
             rules = data.table(ruleID = "z:share", zoneLayer = "z", type = "maxShareBelowAge",
                                minAge = NA_real_, maxShare = 0.2, belowAge = 20, rotationAge = NA_real_,
                                category = "test", source = "test"))
  names(hc$zones) <- "z"
  prm <- list(useHarvestConstraints = TRUE, writeDisturbanceTable = TRUE)
  ref <- ycRun(prm, objects = list(harvestConstraints = hc))
  run <- ycRun(c(prm, list(curveSource = "yieldCurves")),
               objects = list(harvestConstraints = hc, yieldCurves = ycTable(L$ws3YieldCurves)))
  ## the second plan has the first plan's cut cells as cut-not-regenerated stands
  keys <- reticulate::py_to_r(reticulate::py_eval("lambda fm: [k[0] for k in fm.dtypes.keys()]")(run$sim$.ws3fm))
  expect_true("cutNotRegenerated" %in% unlist(keys))
  expect_gt(length(ref$cuts[["2021"]]), 0)
  expect_identical(toyRunState(run), toyRunState(ref))
  expect_identical(run$sim$disturbanceTable, ref$sim$disturbanceTable)
})

test_that("fallback: a missing curve takes the curve of another site quality under its own key", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- ycRun(list(curveSource = "yieldCurves", missingCurveAction = "fallback"),
               objects = list(yieldCurves = ycTable(renamedCurves())), end = 2011)
  cellArea <- toyCellArea()
  ## no area lost, and no warning (toyRun expects none)
  expect_equal(lpForestArea(run$sim$.ws3fm), 100 * cellArea, tolerance = 1e-9)
  dtKeys <- vapply(reticulate::py_to_r(reticulate::py_eval(
    "lambda fm: ['|'.join(k) for k in fm.dtypes.keys()]")(run$sim$.ws3fm)), identity, "")
  expect_true("Pice_gla|high|E1" %in% dtKeys)   # the stands keep their own development type
  rep <- data.table::fread(missingCurvesFile(run$outputPath, 2011), colClasses = list(character = "exampleStandIDs"))
  expect_identical(rep$curveID, "Pice_gla|high|E1")
  expect_identical(rep$usedCurveID, "Pice_gla|med|E1")
  expect_identical(rep$reason, "site quality")
  expect_equal(rep$area, 50 * cellArea, tolerance = 1e-6)
  expect_identical(rep$nStands, 2L)
  expect_identical(rep$exampleStandIDs, "2 4")
  expect_true(any(grepl("1 curve ID\\(s\\) have no yield curve; .* ha planned on fallback curves", run$messages)))
  ## the same curve under the stands' own key: the same plan as with the curve present
  ref <- ycRun(list(curveSource = "yieldCurves"),
               objects = list(yieldCurves = ycTable(toyLandscape()$ws3YieldCurves)), end = 2011)
  expect_identical(toyRunState(run)$ws3HarvestSchedule, toyRunState(ref)$ws3HarvestSchedule)
})

test_that("fallback: stands classified with other site-quality bins are listed in the report", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  ## bins above the toy's ratio of 1: every stand is "low", which has no curve
  run <- ycRun(list(curveSource = "yieldCurves", missingCurveAction = "fallback"),
               objects = list(yieldCurves = ycTable(L$ws3YieldCurves)), bins = c(1.5, 2), end = 2011)
  expect_equal(lpForestArea(run$sim$.ws3fm), 100 * toyCellArea(), tolerance = 1e-9)
  rep <- data.table::fread(missingCurvesFile(run$outputPath, 2011), colClasses = list(character = "exampleStandIDs"))
  ## in the order of the stands (2, 4, 1, 3)
  expect_identical(rep$curveID, c("Pice_gla|low|E1", "Pice_mar|low|E1"))
  expect_identical(rep$usedCurveID, c("Pice_gla|high|E1", "Pice_mar|high|E1"))
  expect_identical(rep$reason, c("site quality", "site quality"))
  expect_identical(rep$nStands, c(2L, 2L))
  expect_identical(rep$exampleStandIDs, c("2 4", "1 3"))
})

test_that("missingCurveAction = \"stop\" stops, naming the missing curve", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  expect_error(ycRun(list(curveSource = "yieldCurves", missingCurveAction = "stop"),
                     objects = list(yieldCurves = ycTable(renamedCurves())), end = 2011),
               "year 2011: yield curves missing for 1 curve ID\\(s\\): Pice_gla\\|high\\|E1")
})

test_that("missingCurveAction = \"skip\" leaves the area out with today's warning, and reports it", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- ycRun(list(curveSource = "yieldCurves"), objects = list(yieldCurves = ycTable(renamedCurves())),
               end = 2011, allowWarnings = "ha left out of the plan: its development types have no yield curve")
  expect_true(any(grepl("left out of the plan", run$warnings)))
  expect_equal(lpForestArea(run$sim$.ws3fm), 50 * toyCellArea(), tolerance = 1e-9)
  rep <- data.table::fread(missingCurvesFile(run$outputPath, 2011))
  expect_identical(rep$curveID, "Pice_gla|high|E1")
  expect_true(is.na(rep$usedCurveID) || identical(rep$usedCurveID, ""))
  expect_identical(rep$reason, "skipped")
})

test_that("a stand with two curveIDs stops the plan, naming the stand", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  inv <- ycInventory(L$cohortData, L$pixelGroupMap, 2011)[pixelIndex == 30L, curveID := "Pice_gla|med|E1"]
  expect_error(toyRun(list(useStandInventory = TRUE, curveSource = "yieldCurves"),
                      objects = list(standInventory = inv, yieldCurves = ycTable(L$ws3YieldCurves)),
                      end = 2011),
               "stand\\(s\\) 2 have more than one curveID")
})

test_that("fallback works with ws3YieldCurves too (keys from the cohorts)", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- toyRun(list(missingCurveAction = "fallback"), objects = list(ws3YieldCurves = renamedCurves()),
                end = 2011)
  rep <- data.table::fread(missingCurvesFile(run$outputPath, 2011), colClasses = list(character = "exampleStandIDs"))
  expect_identical(rep$curveID, "Pice_gla|high|E1")
  expect_identical(rep$reason, "site quality")
  expect_identical(rep$exampleStandIDs, "2 4")
  ## the default path: (x resolution)^2 = 1 ha per cell, all planned
  expect_equal(lpForestArea(run$sim$.ws3fm), 100, tolerance = 1e-9)
  ref <- toyRun(end = 2011)
  expect_identical(toyRunState(run)$ws3HarvestSchedule, toyRunState(ref)$ws3HarvestSchedule)
  expect_false(file.exists(missingCurvesFile(ref$outputPath, 2011)))   # defaults: no report
})

## ── fix round 1: curves across plans, defaults ignore a curveID column and touch no report ──

## the curve ws3 holds for development type `key` ("a|b|c"), at `ages`
modelVol <- function(fm, key, ages) {
  f <- reticulate::py_eval("lambda fm, k, a: [float(fm.dt(tuple(k.split('|'))).ycomp('vol')[int(x)]) for x in a]")
  unlist(reticulate::py_to_r(f(fm, key, as.list(as.integer(ages)))))
}

test_that("a fallback curve is replaced by the real curve when it arrives at a later plan", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  half <- renamedCurves()
  half[["Pice_gla|med|E1"]]$vol_m3ha <- half[["Pice_gla|med|E1"]]$vol_m3ha / 2
  run <- ycRun(list(curveSource = "yieldCurves", missingCurveAction = "fallback"),
               objects = list(yieldCurves = ycTable(half)), end = 2020)
  fm1 <- run$sim$.ws3fm
  expect_equal(modelVol(fm1, "Pice_gla|high|E1", 100), 144)   # the fallback (half of 288)
  ## second plan: the real curve is in the table (and the fallback curve still is)
  run2 <- ycRun(list(curveSource = "yieldCurves", missingCurveAction = "fallback"),
                objects = list(yieldCurves = ycTable(half)), end = 2021,
                between = function(sim) {
                  sim$standInventory <- ycInventory(sim$cohortData, sim$pixelGroupMap, 2021)
                  sim$yieldCurves <- ycTable(c(half, L$ws3YieldCurves["Pice_gla|high|E1"]))
                  sim
                })
  expect_true(file.exists(missingCurvesFile(run2$outputPath, 2011)))
  expect_false(file.exists(missingCurvesFile(run2$outputPath, 2021)))   # nothing missing in 2021
  expect_equal(modelVol(run2$sim$.ws3fm, "Pice_gla|high|E1", c(80, 100)), c(216, 288))
  expect_equal(modelVol(run2$sim$.ws3fm, "Pice_gla|med|E1", 100), 144)
})

test_that("a curve present at the first plan and missing at the next is skipped or replaced, as reported", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  tenth <- renamedCurves()
  tenth[["Pice_gla|med|E1"]]$vol_m3ha <- tenth[["Pice_gla|med|E1"]]$vol_m3ha / 10
  at2021 <- new.env()
  later <- function(sim) {
    sim$standInventory <- ycInventory(sim$cohortData, sim$pixelGroupMap, 2021)
    sim$yieldCurves <- ycTable(tenth)   # Pice_gla|high|E1 gone, Pice_gla|med|E1 at a tenth
    at2021$inv <- sim$standInventory
    at2021$pgm <- sim$pixelGroupMap
    sim
  }
  ## skip: the 2021 plan leaves Pice_gla's stands out, with the warning, although 2011 made their type
  skip <- ycRun(list(curveSource = "yieldCurves"), objects = list(yieldCurves = ycTable(L$ws3YieldCurves)),
                between = later, allowWarnings = "ha left out of the plan: its development types have no yield curve")
  expect_true(any(grepl("left out of the plan", skip$warnings)))
  rep <- data.table::fread(missingCurvesFile(skip$outputPath, 2021))
  expect_identical(rep$reason, "skipped")
  expect_false(file.exists(missingCurvesFile(skip$outputPath, 2011)))
  ## the 2021 model holds only the Pice_mar stands' area
  cellArea <- attr(ws3StandArea(standMapFromInventory(at2021$inv, at2021$pgm)), "cellArea_ha")
  nMar <- sum(at2021$inv$leadingSpecies == "Pice_mar")
  expect_lt(nMar, nrow(at2021$inv))
  expect_equal(lpForestArea(skip$sim$.ws3fm), nMar * cellArea, tolerance = 1e-9)
  ## fallback: the 2021 plan's model holds the reported fallback curve
  fb <- ycRun(list(curveSource = "yieldCurves", missingCurveAction = "fallback"),
              objects = list(yieldCurves = ycTable(L$ws3YieldCurves)), between = later)
  rep <- data.table::fread(missingCurvesFile(fb$outputPath, 2021))
  expect_identical(rep$usedCurveID, "Pice_gla|med|E1")
  expect_equal(modelVol(fb$sim$.ws3fm, "Pice_gla|high|E1", 80), 21.6)
})

test_that("at the defaults a curveID column in cohortData is ignored", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  cd <- data.table::copy(L$cohortData)[, curveID := "other|med|E1"]
  ref <- toyRun(end = 2021)
  run <- toyRun(objects = list(cohortData = cd), end = 2021)
  st <- toyRunState(run); stRef <- toyRunState(ref)
  st$cohortData$curveID <- NULL
  expect_identical(st, stRef)
  ## and with the inventory, on the ws3YieldCurves path
  inv <- ycInventory(L$cohortData, L$pixelGroupMap, 2011)
  refInv <- toyRun(list(useStandInventory = TRUE), objects = list(standInventory = inv), end = 2020)
  runInv <- toyRun(list(useStandInventory = TRUE), objects = list(standInventory = inv, cohortData = cd),
                   end = 2020)
  expect_identical(runInv$cuts, refInv$cuts)
  expect_identical(toyRunState(runInv)$ws3HarvestSchedule, toyRunState(refInv)$ws3HarvestSchedule)
})

test_that("at the defaults an existing missing-curve report is left alone; other settings replace it", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  stale <- function(sim) {
    f <- missingCurvesFile(SpaDES.core::outputPath(sim), 2021)
    writeLines("stale", f)
    sim
  }
  run <- toyRun(end = 2021, pauseAt = 2020, between = stale)
  expect_identical(readLines(missingCurvesFile(run$outputPath, 2021)), "stale")
  run <- toyRun(list(missingCurveAction = "fallback"), end = 2021, pauseAt = 2020, between = stale)
  expect_false(file.exists(missingCurvesFile(run$outputPath, 2021)))   # nothing missing: removed
})

test_that("every stand losing its curve at a later plan (skip) plans no harvest, with warnings and the report", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  other <- list("Pice_ban|high|E1" = L$ws3YieldCurves[["Pice_mar|high|E1"]])
  run <- ycRun(list(curveSource = "yieldCurves"), objects = list(yieldCurves = ycTable(L$ws3YieldCurves)),
               between = function(sim) {
                 sim$standInventory <- ycInventory(sim$cohortData, sim$pixelGroupMap, 2021)
                 sim$yieldCurves <- ycTable(other)   # no stand's curve
                 sim
               },
               allowWarnings = "left out of the plan|no stand with a yield curve to plan at year 2021")
  expect_gt(sum(lengths(run$cuts[as.character(2011:2020)])), 0)   # the first plan cuts
  expect_identical(run$cuts[["2021"]], integer())
  expect_null(run$sim$ws3HarvestSchedule)
  expect_true(any(grepl("left out of the plan", run$warnings)))
  expect_true(any(grepl("no stand with a yield curve to plan at year 2021", run$warnings)))
  rep <- data.table::fread(missingCurvesFile(run$outputPath, 2021))
  expect_setequal(rep$curveID, c("Pice_mar|high|E1", "Pice_gla|high|E1"))
  expect_true(all(rep$reason == "skipped"))
})
