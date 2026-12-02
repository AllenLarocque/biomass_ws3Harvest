# The shared THLB (`thlb`, behind `useThlb`) and harvest constraints (`harvestConstraints`, behind
# `useHarvestConstraints`) in the plan, on the toy landscape of helper-toyRun.R:
# 100 cells of 1 ha, pixel groups 1 (cells 1-25, age 60), 2 (26-50, age 80), 3 (51-75, age 30) and
# 4 (76-100, age 100). In 2011-2020 the default plan cuts 8 cells of pixel group 2 and cells 76-95
# of pixel group 4, and none of pixel groups 1 and 3.

## a zone raster like pixelGroupMap: one layer per element of `cells` (1 inside, NA outside)
zoneRaster <- function(cells, template = toyLandscape()$pixelGroupMap) {
  layers <- lapply(cells, function(cc) {
    v <- rep(NA_real_, terra::ncell(template))
    v[cc] <- 1
    terra::setValues(terra::rast(template), v)
  })
  out <- terra::rast(layers)
  names(out) <- names(cells)
  out
}

## harvestConstraints in the integrationSchemas layout
toyConstraints <- function(cells, ...) {
  rules <- toyRules(...)
  rules[, `:=`(category = "test", source = "test")]
  list(zones = zoneRaster(cells), rules = rules)
}

thlbRaster <- function(outside = integer(), template = toyLandscape()$pixelGroupMap) {
  v <- rep(1, terra::ncell(template))
  v[outside] <- NA
  terra::setValues(terra::rast(template), v)
}

cutCells <- function(run, years = 2011:2020) sort(unlist(run$cuts[as.character(years)], use.names = FALSE))

## ── reading the objects: no ws3 needed ─────────────────────────────────────

test_that("harvestConstraints is checked lightly, by column name, as simpleHarvestPlanning does", {
  tmpl <- toyLandscape()$pixelGroupMap
  hc <- toyConstraints(list(A = 1:10, B = 5:20, unused = 30:40),
                       list(zoneLayer = "A", type = "noHarvest"),
                       list(zoneLayer = "B", type = "minAge", minAge = 70))
  out <- readHarvestConstraints(hc, tmpl)
  expect_identical(names(out$zones), c("A", "B"))         # only the layers rules name
  expect_identical(out$rules$zoneLayer, c("A", "B"))
  ## factors read as their labels
  hcF <- hc; hcF$rules <- data.table::copy(hc$rules)[, type := factor(type)]
  expect_identical(readHarvestConstraints(hcF, tmpl)$rules$type, c("noHarvest", "minAge"))
  ## no rules: nothing to apply
  expect_identical(nrow(readHarvestConstraints(list(zones = NULL, rules = hc$rules[0]), tmpl)$rules), 0L)
  expect_null(readHarvestConstraints(list(zones = NULL, rules = hc$rules[0]), tmpl)$zones)

  expect_error(readHarvestConstraints(list(hc$zones), tmpl), "must be a list with elements zones and rules")
  expect_error(readHarvestConstraints(list(zones = hc$zones, rules = hc$rules[, -"type"]), tmpl),
               "rules is missing column\\(s\\): type")
  expect_error(readHarvestConstraints(list(zones = NULL, rules = hc$rules), tmpl),
               "zones must be a SpatRaster when there are rules")
  bad <- hc; bad$rules <- data.table::copy(hc$rules)[2, zoneLayer := "C"]
  expect_error(readHarvestConstraints(bad, tmpl), "name zone layer\\(s\\) not in zones: C")
  bad <- hc; bad$rules <- data.table::copy(hc$rules)[2, minAge := NA]
  expect_error(readHarvestConstraints(bad, tmpl), "rule B:minAge \\(minAge\\) needs column minAge")
  bad <- hc; bad$rules <- toyRules(list(zoneLayer = "A", type = "maxShareBelowAge", maxShare = 1.5, belowAge = 20))
  expect_error(readHarvestConstraints(bad, tmpl), "maxShare must be in \\(0, 1\\]")
  bad <- hc; bad$zones <- terra::aggregate(hc$zones, 2)
  expect_error(readHarvestConstraints(bad, tmpl), "geometry .* differs from pixelGroupMap")
  ## notThlb is reserved only when the THLB is read
  nt <- hc; names(nt$zones)[1] <- "notThlb"; nt$rules <- data.table::copy(hc$rules)[1, zoneLayer := "notThlb"]
  expect_error(readHarvestConstraints(nt, tmpl, useThlb = TRUE),
               "harvestConstraints: the zone name 'notThlb' is reserved .* when useThlb is TRUE")
  expect_identical(names(readHarvestConstraints(nt, tmpl)$zones), c("notThlb", "B"))
  ## names that cannot be a ws3 theme value
  for (nm in c("none", "a+b", "a|b")) {
    bad <- hc; names(bad$zones)[1] <- nm; bad$rules <- data.table::copy(hc$rules)[1, zoneLayer := nm]
    expect_error(readHarvestConstraints(bad, tmpl), "harvestConstraints: zone name\\(s\\) .* cannot be used",
                 label = nm)
  }
  ## '~' is allowed in zone names (it is refused only with the young clock, in zoneStands())
  ok <- hc; names(ok$zones)[1] <- "riparian~east"; ok$rules <- data.table::copy(hc$rules)[1, zoneLayer := "riparian~east"]
  expect_true("riparian~east" %in% names(readHarvestConstraints(ok, tmpl)$zones))
  ## zone layers hold 1 and NA only, so every planner reads the same membership
  for (v in c(0, 2, 0.5)) {
    vals <- terra::values(hc$zones); vals[30, "B"] <- v
    bad <- hc; bad$zones <- terra::setValues(terra::rast(hc$zones), vals)
    expect_error(readHarvestConstraints(bad, tmpl),
                 paste0("harvestConstraints\\$zones layer B has values other than 1 and NA \\(", v, "\\)"),
                 label = v)
  }
  vals <- terra::values(hc$zones); vals[1, "unused"] <- 5   # a layer no rule names is not read
  bad <- hc; bad$zones <- terra::setValues(terra::rast(hc$zones), vals)
  expect_silent(readHarvestConstraints(bad, tmpl))
})

test_that("an unsupported rule type stops, naming it, unless skipUnsupported drops it with a warning", {
  tmpl <- toyLandscape()$pixelGroupMap
  hc <- toyConstraints(list(A = 1:10, B = 5:20),
                       list(zoneLayer = "A", type = "noHarvest"),
                       list(zoneLayer = "B", type = "maxCutblockSize"))
  expect_error(readHarvestConstraints(hc, tmpl),
               "not supported by biomass_ws3Harvest: maxCutblockSize \\(rule\\(s\\) B:maxCutblockSize\\).*skipUnsupportedConstraints")
  expect_warning(out <- readHarvestConstraints(hc, tmpl, skipUnsupported = TRUE),
                 "maxCutblockSize.*These rules are ignored")
  expect_identical(out$rules$zoneLayer, "A")
  expect_identical(names(out$zones), "A")
})

test_that("thlb: value 1 is operable; NA, 0 and fractions below 1 are not", {
  tmpl <- toyLandscape()$pixelGroupMap
  v <- rep(1, 100); v[1:3] <- c(NA, 0, 0.5)
  expect_identical(readThlb(terra::setValues(terra::rast(tmpl), v), tmpl), c(FALSE, FALSE, FALSE, rep(TRUE, 97)))
  expect_error(readThlb(NULL, tmpl), "useThlb is TRUE but thlb is not supplied")
  expect_error(readThlb(terra::aggregate(thlbRaster(), 2), tmpl), "thlb geometry .* differs from pixelGroupMap")
})

test_that("zoneStands() splits stands by zone combination, with new block IDs and a matching map", {
  L <- toyLandscape()
  stands <- data.table::copy(L$cohortData)[, site_quality := "high"]
  pgm <- L$pixelGroupMap
  pgm[95:100] <- 0                                       # no cohorts: not a stand
  member <- data.frame(A = seq_len(100) %in% c(1:10, 30), notThlb = seq_len(100) %in% 1:5)
  out <- zoneStands(stands, pgm, member)
  ## blocks in stand order, then by each combination's first cell
  expect_identical(out$stands$zoneCombo, c("A+notThlb", "A", "none", "none", "A", "none", "none"))
  expect_identical(out$stands$pixelGroup, 1:7)
  expect_identical(out$stands$age, c(60L, 60L, 60L, 80L, 80L, 30L, 100L))
  expect_identical(out$standLookup$standID, c(1L, 1L, 1L, 2L, 2L, 3L, 4L))
  m <- terra::values(out$standMap, mat = FALSE)
  expect_identical(m[c(1, 6, 11, 26, 30, 51, 76, 95)], c(1L, 2L, 3L, 4L, 5L, 6L, 7L, NA))
  expect_identical(sum(!is.na(m)), 94L)
  ## no zone columns: one combination, "none"
  out0 <- zoneStands(stands, L$pixelGroupMap, data.frame(row.names = 1:100))
  expect_identical(unique(out0$stands$zoneCombo), "none")
  expect_identical(out0$stands$pixelGroup, 1:4)
  ## young-clock offsets split stands further and go into the combination value
  off <- integer(100); off[51:55] <- 30L
  out1 <- zoneStands(stands, L$pixelGroupMap, data.frame(row.names = 1:100), youngOffset = off)
  expect_identical(out1$stands$zoneCombo, c("none", "none", "none~30", "none", "none"))
  expect_identical(out1$stands$age, c(60L, 80L, 30L, 30L, 100L))
  expect_identical(terra::values(out1$standMap, mat = FALSE)[c(51, 56)], c(3L, 4L))
})

test_that("recordCuts() keeps each cell's last cut year", {
  h <- recordCuts(NULL, c(5, 3, 5), 2011)
  expect_identical(h, data.table(pixelIndex = c(3L, 5L), year = c(2011L, 2011L)))
  h <- recordCuts(h, integer(), 2012)
  expect_identical(h$pixelIndex, c(3L, 5L))
  h <- recordCuts(h, c(5, 7), 2013)
  expect_identical(h, data.table(pixelIndex = c(3L, 5L, 7L), year = c(2011L, 2013L, 2013L)))
})

test_that("addCutStands() adds the cut cells with no stand, one stand per cut year, aged since the cut", {
  L <- toyLandscape()
  stands <- data.table::copy(L$cohortData)[, site_quality := "high"]
  pgm <- L$pixelGroupMap
  pgm[c(1:4, 26:27)] <- 0                     # cut, no cohorts
  hist <- recordCuts(recordCuts(recordCuts(NULL, 1:2, 2011), c(3, 26, 27), 2014), 60, 2015)
  hist <- recordCuts(hist, 4, 2021)           # a cut in the plan year is not counted yet
  out <- addCutStands(stands, pgm, hist, 2021)
  expect_identical(out$nCells, 5L)
  new <- out$stands[speciesCode == cutNotRegeneratedCode]
  expect_identical(new$pixelGroup, c(5L, 6L))   # above every stand ID
  expect_identical(new$age, c(7L, 10L))
  expect_identical(unique(new$site_quality), "none")
  expect_identical(unique(as.character(new$ecoregionGroup)), "none")
  m <- terra::values(out$standMap, mat = FALSE)
  expect_identical(m[c(1:3, 26:27)], c(6L, 6L, 5L, 5L, 5L))
  expect_identical(m[-c(1:3, 26:27)], terra::values(pgm, mat = FALSE)[-c(1:3, 26:27)])
  expect_identical(m[4], 0L)
  ## cell 60 has its stand again: it leaves the history; cell 4 (cut in 2021) stays
  expect_identical(out$history$pixelIndex, c(1L, 2L, 3L, 4L, 26L, 27L))
  ## the stands keep the cohort columns' types, and zoneStands() takes them as stands
  expect_identical(class(out$stands$age), class(stands$age))
  z <- zoneStands(out$stands, out$standMap, data.frame(A = seq_len(100) == 1))
  expect_identical(sum(z$stands$speciesCode == cutNotRegeneratedCode), 3L)   # 2011 cut split by zone A
  ## nothing to add
  expect_identical(addCutStands(stands, pgm, NULL, 2021)$nCells, 0L)
  expect_identical(addCutStands(stands, L$pixelGroupMap, recordCuts(NULL, 1, 2011), 2021)$history$pixelIndex,
                   integer())
})

## ── module (needs ws3) ──────────────────────────────────────────────────────

test_that("the new parameters are declared, FALSE by default, and thlb and harvestConstraints are inputs", {
  skip_if_not_installed("SpaDES.core")
  md <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest", path = bwhModulePath())
  prm <- md$parameters
  for (p in c("useThlb", "useHarvestConstraints", "skipUnsupportedConstraints"))
    expect_identical(prm$default[[match(p, prm$paramName)]], FALSE, label = p)
  expect_match(prm$paramDesc[[match("useThlb", prm$paramName)]], "`thlb`")
  expect_match(prm$paramDesc[[match("useHarvestConstraints", prm$paramName)]], "`harvestConstraints`")
  inp <- md$inputObjects
  expect_true(all(c("thlb", "harvestConstraints") %in% inp$objectName))
  expect_match(inp$desc[match("thlb", inp$objectName)], "^Optional.*`useThlb`")
  expect_match(inp$desc[match("harvestConstraints", inp$objectName)], "^Optional.*`useHarvestConstraints`")
})

test_that("defaults unchanged: thlb and harvestConstraints are ignored unless asked for", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ref <- readRDS(file.path("fixtures", "defaultRun_base.rds"))
  hc <- toyConstraints(list(A = 1:100), list(zoneLayer = "A", type = "noHarvest"))
  for (prm in list(list(), list(useThlb = FALSE, useHarvestConstraints = FALSE,
                                skipUnsupportedConstraints = FALSE))) {
    run <- toyRun(prm, objects = list(thlb = thlbRaster(1:100), harvestConstraints = hc))
    st <- toyRunState(run)
    exact <- setdiff(names(ref), "ws3HarvestSchedule")
    expect_identical(st[exact], ref[exact])
    expect_equal(st$ws3HarvestSchedule$vol_harvested, ref$ws3HarvestSchedule$vol_harvested,
                 tolerance = 1e-6)
  }
})

test_that("a THLB covering every stand and no rules give the default plan and cut cells", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ref <- toyRunState(toyRun())
  hc <- toyConstraints(list(A = 1:10), list(zoneLayer = "A", type = "minAge", minAge = 10))
  for (prm in list(list(useThlb = TRUE), list(useThlb = TRUE, useHarvestConstraints = TRUE))) {
    st <- toyRunState(toyRun(prm, objects = list(thlb = thlbRaster(), harvestConstraints = hc)))
    expect_identical(st[names(st) != "ws3HarvestSchedule"], ref[names(ref) != "ws3HarvestSchedule"])
    expect_equal(st$ws3HarvestSchedule$vol_harvested, ref$ws3HarvestSchedule$vol_harvested,
                 tolerance = 1e-6)
  }
})

test_that("useThlb and useHarvestConstraints need their objects", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  expect_error(toyRun(list(useThlb = TRUE), end = 2011), "useThlb is TRUE but thlb is not supplied")
  expect_error(toyRun(list(useHarvestConstraints = TRUE), end = 2011),
               "useHarvestConstraints is TRUE but harvestConstraints is not supplied")
})

test_that("no planned row in a noHarvest zone", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  zone <- c(41:50, 76:100)
  ref <- toyRun(list(writeDisturbanceTable = TRUE), end = 2021)
  expect_gt(sum(ref$sim$disturbanceTable$pixelIndex %in% zone), 0)   # cut without the rule
  run <- toyRun(list(writeDisturbanceTable = TRUE, useHarvestConstraints = TRUE), end = 2021,
                objects = list(harvestConstraints = toyConstraints(list(reserve = zone),
                                                                   list(zoneLayer = "reserve", type = "noHarvest"))))
  dt <- run$sim$disturbanceTable
  expect_gt(nrow(dt), 0)
  expect_false(any(dt$pixelIndex %in% zone))
  expect_false(any(cutCells(run, 2011:2021) %in% zone))
})

test_that("no planned row younger than a zone's minAge, the largest over overlapping zones", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  age <- L$cohortData$age[terra::values(L$pixelGroupMap, mat = FALSE)]   # no growth in the toy run
  ref <- toyRun(end = 2021)
  expect_gt(sum(cutCells(ref, 2011:2021) %in% 76:90), 0)
  expect_gt(sum(cutCells(ref, 2011:2021) %in% 26:50), 0)
  ## old: cells 76-90 at 110 (above pixel group 4's 100); mid: cells 26-100 at 50; PG2 (80) passes mid.
  ## The larger floor comes first, in the layers and the rules, so a last-match rule would give 50
  hc <- toyConstraints(list(old = 76:90, mid = 26:100),
                       list(zoneLayer = "old", type = "minAge", minAge = 110),
                       list(zoneLayer = "mid", type = "minAge", minAge = 50))
  run <- toyRun(list(writeDisturbanceTable = TRUE, useHarvestConstraints = TRUE), end = 2021,
                objects = list(harvestConstraints = hc))
  ## and the other order gives the same cuts
  hcRev <- toyConstraints(list(mid = 26:100, old = 76:90),
                          list(zoneLayer = "mid", type = "minAge", minAge = 50),
                          list(zoneLayer = "old", type = "minAge", minAge = 110))
  runRev <- toyRun(list(writeDisturbanceTable = TRUE, useHarvestConstraints = TRUE), end = 2021,
                   objects = list(harvestConstraints = hcRev))
  expect_identical(runRev$cuts, run$cuts)
  px <- run$sim$disturbanceTable$pixelIndex
  floorAge <- pmax(40, ifelse(seq_len(100) %in% 26:100, 50, 0), ifelse(seq_len(100) %in% 76:90, 110, 0))
  expect_gt(length(px), 0)
  expect_true(all(age[px] >= floorAge[px]))
  expect_false(any(px %in% 76:90))
  expect_gt(sum(px %in% c(26:50, 91:100)), 0)   # cells passing both floors are still cut
  ## a zone's minimum age alone: old pixel group 2 (80) not cut under a 90 floor
  run2 <- toyRun(list(useHarvestConstraints = TRUE), end = 2021,
                 objects = list(harvestConstraints = toyConstraints(list(z = 26:50),
                                                                    list(zoneLayer = "z", type = "minAge", minAge = 90))))
  expect_false(any(cutCells(run2, 2011:2021) %in% 26:50))
})

test_that("rotation acts as a minimum operable age", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  rot <- toyRun(list(useHarvestConstraints = TRUE), end = 2021,
                objects = list(harvestConstraints = toyConstraints(list(z = 76:90),
                                                                   list(zoneLayer = "z", type = "rotation", rotationAge = 110))))
  minA <- toyRun(list(useHarvestConstraints = TRUE), end = 2021,
                 objects = list(harvestConstraints = toyConstraints(list(z = 76:90),
                                                                    list(zoneLayer = "z", type = "minAge", minAge = 110))))
  expect_false(any(cutCells(rot, 2011:2021) %in% 76:90))
  expect_gt(length(cutCells(rot, 2011:2021)), 0)
  expect_identical(rot$cuts, minA$cuts)
})

## young share of `zone` in each of `years`, on true cell areas: the zone's cells cut less than
## `below` years before (none regenerates in the toy run), plus its initially young cells still
## young and never cut, over the zone's area (every zone cell, cut or not)
yearlyYoungShare <- function(run, zone, below, ages, template, years = 2011:2020) {
  area <- terra::values(terra::cellSize(template, unit = "ha", transform = TRUE), mat = FALSE)
  vapply(years, function(y) {
    cutYoung <- cutCells(run, max(2011, y - below + 1):y)
    young <- zone[ages[zone] + (y - 2011) < below & !zone %in% cutCells(run, 2011:y)]
    sum(area[c(intersect(cutYoung, zone), young)]) / sum(area[zone])
  }, numeric(1))
}

test_that("a zone's young share stays at or below maxShare in every year of the period", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  zone <- 51:100
  age <- L$cohortData$age[terra::values(L$pixelGroupMap, mat = FALSE)]
  ref <- toyRun(end = 2020)
  expect_gt(max(yearlyYoungShare(ref, zone, 20, age, L$pixelGroupMap)), 0.2)   # binding without the rule
  hc <- toyConstraints(list(z = zone), list(zoneLayer = "z", type = "maxShareBelowAge",
                                            maxShare = 0.2, belowAge = 20))
  run <- toyRun(list(useHarvestConstraints = TRUE), end = 2020, objects = list(harvestConstraints = hc))
  share <- yearlyYoungShare(run, zone, 20, age, L$pixelGroupMap)
  expect_true(all(share <= 0.2 + 1e-6), info = paste(round(share, 4), collapse = " "))
  expect_gt(sum(cutCells(run) %in% zone), 0)    # the zone is still harvested
  ## the rows reach the problem: the share changed the plan
  expect_false(identical(run$cuts, ref$cuts))
})

test_that("a zone over its share limit at the start of a period gets no harvest in it, with a message", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  L$cohortData[pixelGroup == 3L, age := 10L]     # cells 51-75 young: 50 % of the zone
  zone <- 51:100
  ref <- toyRun(end = 2020, objects = L)
  expect_gt(sum(cutCells(ref) %in% zone), 0)
  hc <- toyConstraints(list(z = zone), list(zoneLayer = "z", type = "maxShareBelowAge",
                                            maxShare = 0.2, belowAge = 20))
  run <- toyRun(list(useHarvestConstraints = TRUE), end = 2020,
                objects = c(L, list(harvestConstraints = hc)))
  expect_false(any(cutCells(run) %in% zone))
  expect_gt(length(cutCells(run)), 0)            # harvest goes on elsewhere
  expect_true(any(grepl("zone z is over its young-area limit with no harvest in period\\(s\\) 1", run$messages)))
})

test_that("cut cells with no cohorts stay in a zone's share at the next plan: young, aging, never cut", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  zone <- 51:100
  age <- L$cohortData$age[terra::values(L$pixelGroupMap, mat = FALSE)]
  hc <- toyConstraints(list(z = zone), list(zoneLayer = "z", type = "maxShareBelowAge",
                                            maxShare = 0.2, belowAge = 20))
  ## two plans (2011, 2021); nothing regenerates, so the first plan's cuts are young until 2030
  run <- toyRun(list(useHarvestConstraints = TRUE), end = 2030, objects = list(harvestConstraints = hc))
  expect_gt(sum(cutCells(run, 2011:2020) %in% zone), 0)
  share <- yearlyYoungShare(run, zone, 20, age, L$pixelGroupMap, years = 2011:2030)
  expect_true(all(share <= 0.2 + 1e-6), info = paste(round(share, 4), collapse = " "))
  ## the second plan's model holds every zone cell, cut ones included
  cellArea <- mean(terra::values(terra::cellSize(L$pixelGroupMap, unit = "ha", transform = TRUE), mat = FALSE))
  expect_equal(ws3ZoneAreas(run$sim$.ws3fm, "z", zoneTheme = 4L), c(z = 50 * cellArea), tolerance = 1e-9)
  ## the cut cells' development types have no harvest operability, and no cell is cut twice
  oper <- reticulate::py_eval(paste("lambda fm: [('clearcut' in dt.oper_expr) for k, dt in fm.dtypes.items()",
                                    "if k[0] == 'cutNotRegenerated']"))(run$sim$.ws3fm)
  expect_gt(length(oper), 0)
  expect_false(any(unlist(oper)))
  allCuts <- unlist(run$cuts, use.names = FALSE)
  expect_identical(anyDuplicated(allCuts), 0L)
})

test_that("the cut history holds the planned rows' cells when another module applies them", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  hc <- toyConstraints(list(z = 51:100), list(zoneLayer = "z", type = "minAge", minAge = 40))
  run <- toyRun(list(useHarvestConstraints = TRUE, applyHarvest = FALSE, writeDisturbanceTable = TRUE),
                end = 2014, objects = list(harvestConstraints = hc))
  dt <- run$sim$disturbanceTable
  expect_gt(nrow(dt), 0)
  hist <- run$sim$.ws3CutHistory
  expect_identical(hist$pixelIndex, sort(dt$pixelIndex))
  expect_identical(hist$year, dt$year[match(hist$pixelIndex, dt$pixelIndex)])
  ## without harvest constraints no history is kept
  run0 <- toyRun(list(applyHarvest = FALSE, writeDisturbanceTable = TRUE), end = 2012)
  expect_null(run0$sim$.ws3CutHistory)
})

test_that("a zone over its share limit at a later plan because of earlier cuts gets no harvest", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  zone <- 26:100
  ## first plan: a rule that changes nothing (the global minimum age); it cuts 28 cells of the zone
  first <- toyConstraints(list(z = zone), list(zoneLayer = "z", type = "minAge", minAge = 40))
  share <- toyConstraints(list(z = zone), list(zoneLayer = "z", type = "maxShareBelowAge",
                                               maxShare = 0.2, belowAge = 20))
  run <- toyRun(list(useHarvestConstraints = TRUE), end = 2030, objects = list(harvestConstraints = first),
                pauseAt = 2020, between = function(sim) {
                  sim$harvestConstraints <- share
                  sim
                })
  expect_gt(sum(cutCells(run, 2011:2020) %in% zone), 0.2 * length(zone))   # over the limit by 2021
  expect_false(any(cutCells(run, 2021:2030) %in% zone))
  expect_gt(length(cutCells(run, 2021:2030)), 0)                          # harvest goes on elsewhere
  expect_true(any(grepl("zone z is over its young-area limit with no harvest in period\\(s\\) 1", run$messages)))
})

test_that("stands outside the THLB are never cut, but count in their zones' areas", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  outside <- 76:90
  ref <- toyRun(end = 2021)
  expect_gt(sum(cutCells(ref, 2011:2021) %in% outside), 0)
  run <- toyRun(list(useThlb = TRUE), end = 2021, objects = list(thlb = thlbRaster(outside)))
  expect_false(any(cutCells(run, 2011:2021) %in% outside))
  expect_gt(length(cutCells(run, 2011:2021)), 0)
  ## with a share rule on cells 76-100: the zone's area is all 25 cells, not the 10 in the THLB
  zone <- 76:100
  hc <- toyConstraints(list(z = zone), list(zoneLayer = "z", type = "maxShareBelowAge",
                                            maxShare = 0.2, belowAge = 20))
  run2 <- toyRun(list(useThlb = TRUE, useHarvestConstraints = TRUE), end = 2020,
                 objects = list(thlb = thlbRaster(outside), harvestConstraints = hc))
  cellArea <- mean(terra::values(terra::cellSize(L$pixelGroupMap, unit = "ha", transform = TRUE), mat = FALSE))
  expect_equal(ws3ZoneAreas(run2$sim$.ws3fm, "z"), c(z = 25 * cellArea), tolerance = 1e-9)
  cut <- cutCells(run2)
  expect_false(any(cut %in% outside))
  expect_lte(sum(cut %in% zone), 5)
  expect_gt(sum(cut %in% zone), 2)               # above 20 % of the 10 THLB cells
})

test_that("with an unsupported rule the run stops, unless skipUnsupportedConstraints drops it", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  hc <- toyConstraints(list(reserve = 76:100, big = 1:50),
                       list(zoneLayer = "reserve", type = "noHarvest"),
                       list(zoneLayer = "big", type = "maxCutblockSize"))
  expect_error(toyRun(list(useHarvestConstraints = TRUE), end = 2011, objects = list(harvestConstraints = hc)),
               "not supported by biomass_ws3Harvest: maxCutblockSize")
  run <- toyRun(list(useHarvestConstraints = TRUE, skipUnsupportedConstraints = TRUE), end = 2020,
                objects = list(harvestConstraints = hc), allowWarnings = "maxCutblockSize")
  expect_true(any(grepl("These rules are ignored", run$warnings)))
  only <- toyRun(list(useHarvestConstraints = TRUE), end = 2020,
                 objects = list(harvestConstraints = toyConstraints(list(reserve = 76:100),
                                                                    list(zoneLayer = "reserve", type = "noHarvest"))))
  expect_identical(run$cuts, only$cuts)
})

test_that("with constraints on a non-equal-area grid, the LP counts true areas", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  crs <- "+proj=lcc +lat_0=0 +lon_0=-95 +lat_1=49 +lat_2=77 +x_0=0 +y_0=0 +datum=WGS84 +units=m"
  pgm <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1000, ymin = 2000000, ymax = 2001000, crs = crs)
  L$pixelGroupMap <- terra::setValues(pgm, terra::values(L$pixelGroupMap, mat = FALSE))
  hc <- toyConstraints(list(z = 1:10), list(zoneLayer = "z", type = "minAge", minAge = 50))
  hc$zones <- zoneRaster(list(z = 1:10), L$pixelGroupMap)
  run <- toyRun(list(useHarvestConstraints = TRUE), end = 2011, objects = c(L, list(harvestConstraints = hc)))
  trueArea <- terra::values(terra::cellSize(L$pixelGroupMap, unit = "ha", transform = TRUE), mat = FALSE)
  expect_gt(abs(mean(trueArea) - 1), 0.05)
  lpForest <- reticulate::py_to_r(reticulate::py_eval(
    "lambda fm: sum(sum(dt._areas[0].values()) for dt in fm.dtypes.values())")(run$sim$.ws3fm))
  expect_equal(lpForest, sum(trueArea), tolerance = 1e-9)
  ## a zone's area is its cells x the mean true cell area (not the sum of its own cells' true areas)
  expect_equal(ws3ZoneAreas(run$sim$.ws3fm, "z", zoneTheme = 4L), c(z = 10 * mean(trueArea)), tolerance = 1e-9)
  expect_gt(abs(10 * mean(trueArea) - sum(trueArea[1:10])), 1e-4)   # 4e-4 ha here, far above the 1e-9 tolerance
})

test_that("useThlb with a THLB of NA everywhere: the run finishes, cutting nothing, without warnings", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- toyRun(list(useThlb = TRUE), end = 2021, objects = list(thlb = thlbRaster(1:100)))  # no unexpected warning
  expect_identical(length(cutCells(run, 2011:2021)), 0L)
  expect_identical(run$warnings, character())
  expect_identical(run$sim$cohortData, toyLandscape()$cohortData)
})

## ── young clock: yearsSinceDisturbance in the inventory (needs ws3) ──────────

## the toy landscape's inventory for `year` (each pixel group a stand, one cohort each), with
## yearsSinceDisturbance when `ysd` is given (one value per cell, or one for all)
toyInventory <- function(L = toyLandscape(), year = 2011L, ysd = NULL) {
  pg <- terra::values(L$pixelGroupMap, mat = FALSE)
  i <- match(pg, L$cohortData$pixelGroup)
  inv <- data.table(pixelIndex = seq_along(pg), standID = as.integer(pg), year = as.integer(year),
                    age = as.numeric(L$cohortData$age[i]), leadingSpecies = L$cohortData$speciesCode[i])
  if (!is.null(ysd)) inv[, yearsSinceDisturbance := as.integer(ysd)]
  inv[]
}
shareRule <- function(zone = 51:100) toyConstraints(list(z = zone), list(zoneLayer = "z", type = "maxShareBelowAge",
                                                                         maxShare = 0.2, belowAge = 20))
invRun <- function(inv, hc = shareRule(), end = 2020)
  toyRun(list(useStandInventory = TRUE, useHarvestConstraints = TRUE), end = end,
         objects = list(standInventory = inv, harvestConstraints = hc))

test_that("a pixel aged 30 but disturbed 5 years ago is young for belowAge 20: the zone is over its limit", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  zone <- 51:100
  ref <- invRun(toyInventory())                                   # by age, the zone is not over
  expect_gt(sum(cutCells(ref) %in% zone), 0)
  ysd <- rep(NA_integer_, 100); ysd[51:75] <- 5L                   # pixel group 3 (age 30): 50 % of the zone
  run <- invRun(toyInventory(ysd = ysd))
  expect_false(any(cutCells(run) %in% zone))
  expect_gt(length(cutCells(run)), 0)                             # harvest goes on elsewhere
  expect_true(any(grepl("zone z is over its young-area limit with no harvest in period\\(s\\) 1", run$messages)))
  ## growth keeps the cohort age: the young pixels' development type holds them at age 30
  ages <- reticulate::py_to_r(reticulate::py_eval(paste(
    "lambda fm: sorted(set(a for k, dt in fm.dtypes.items() if k[3] == 'z~30'",
    "for a, v in dt._areas[0].items() if v > 0))"))(run$sim$.ws3fm))
  expect_identical(as.integer(unlist(ages)), 30L)
})

test_that("a share row counts the pixels young by time since disturbance", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  zone <- 51:100
  age <- L$cohortData$age[terra::values(L$pixelGroupMap, mat = FALSE)]
  ref <- invRun(toyInventory())
  ysd <- rep(NA_integer_, 100); ysd[51:55] <- 5L                   # 10 % of the zone young at the start
  run <- invRun(toyInventory(ysd = ysd))
  youngAge <- pmin(age, ifelse(is.na(ysd), age, ysd))
  share <- yearlyYoungShare(run, zone, 20, youngAge, L$pixelGroupMap)
  expect_true(all(share <= 0.2 + 1e-6), info = paste(round(share, 4), collapse = " "))
  expect_gt(sum(cutCells(run) %in% zone), 0)
  expect_lt(sum(cutCells(run) %in% zone), sum(cutCells(ref) %in% zone))
})

test_that("NA or long-ago yearsSinceDisturbance falls back to age: the same plan as without the column", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ref <- invRun(toyInventory())
  for (ysd in list(NA_integer_, 500L, c(rep(NA_integer_, 50), rep(500L, 50)))) {
    run <- invRun(toyInventory(ysd = ysd))
    expect_identical(run$cuts, ref$cuts)
    expect_identical(run$sim$ws3HarvestSchedule$period, ref$sim$ws3HarvestSchedule$period)
    expect_equal(run$sim$ws3HarvestSchedule$vol_harvested, ref$sim$ws3HarvestSchedule$vol_harvested,
                 tolerance = 1e-6)
  }
})

test_that("yearsSinceDisturbance is not used without a maxShareBelowAge rule", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  hc <- toyConstraints(list(z = 51:100), list(zoneLayer = "z", type = "minAge", minAge = 40))
  ysd <- rep(NA_integer_, 100); ysd[51:75] <- 5L
  ref <- invRun(toyInventory(), hc = hc)
  run <- invRun(toyInventory(ysd = ysd), hc = hc)
  expect_identical(run$cuts, ref$cuts)
  combos <- reticulate::py_to_r(reticulate::py_eval("lambda fm: sorted(set(k[3] for k in fm.dtypes))")(run$sim$.ws3fm))
  expect_false(any(grepl("~", unlist(combos), fixed = TRUE)))
})

test_that("a negative yearsSinceDisturbance stops", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  expect_error(invRun(toyInventory(ysd = -1L), end = 2011), "yearsSinceDisturbance.*negative")
})

test_that("a zone named with '~' works unless the young clock is active, where it stops", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  zone <- 51:100
  hc <- shareRule(zone); hcT <- toyConstraints(list(`riparian~east` = zone),
    list(zoneLayer = "riparian~east", type = "maxShareBelowAge", maxShare = 0.2, belowAge = 20))
  ## inactive: no yearsSinceDisturbance column, or no inventory; the same plan as a plain name
  expect_identical(invRun(toyInventory(), hc = hcT)$cuts, invRun(toyInventory(), hc = hc)$cuts)
  plain <- toyRun(list(useHarvestConstraints = TRUE), end = 2020, objects = list(harvestConstraints = hc))
  tilde <- toyRun(list(useHarvestConstraints = TRUE), end = 2020, objects = list(harvestConstraints = hcT))
  expect_identical(tilde$cuts, plain$cuts)
  ## active: the column and a share rule
  ysd <- rep(NA_integer_, 100); ysd[51:55] <- 5L
  expect_error(invRun(toyInventory(ysd = ysd), hc = hcT, end = 2011), "riparian~east.*young-clock")
})

test_that("pixels outside share zones, or old by their young clock, get no offset and no extra development type", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ysd <- rep(NA_integer_, 100)
  ysd[1:25] <- 5L      # pixel group 1 (age 60): outside the share zone 51-100
  ysd[76:100] <- 50L   # pixel group 4 (age 100): young clock 50 >= belowAge 20
  ref <- invRun(toyInventory())
  run <- invRun(toyInventory(ysd = ysd))
  expect_identical(run$cuts, ref$cuts)
  nd <- reticulate::py_eval("lambda fm: sorted(k[3] for k, dt in fm.dtypes.items() if sum(dt._areas[0].values()) > 0)")
  expect_identical(reticulate::py_to_r(nd(run$sim$.ws3fm)), reticulate::py_to_r(nd(ref$sim$.ws3fm)))
  expect_false(any(grepl("~", unlist(reticulate::py_to_r(nd(run$sim$.ws3fm))), fixed = TRUE)))
  ## inventoryYoungOffset() itself
  L <- toyLandscape()
  px <- inventoryPixels(toyInventory(ysd = ysd), L$pixelGroupMap, 2011)
  off <- inventoryYoungOffset(toyInventory(ysd = ysd), px, 10L,
                              inShareZone = seq_len(100) %in% 51:100, maxBelowAge = 20)
  expect_identical(off, integer(100))
  ysd[51:75] <- 5L     # pixel group 3 (age 30), in the zone: offset 30
  px <- inventoryPixels(toyInventory(ysd = ysd), L$pixelGroupMap, 2011)
  off <- inventoryYoungOffset(toyInventory(ysd = ysd), px, 10L,
                              inShareZone = seq_len(100) %in% 51:100, maxBelowAge = 20)
  expect_identical(which(off > 0), 51:75)
  expect_identical(unique(off[51:75]), 30L)
})
