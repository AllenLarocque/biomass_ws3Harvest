# standInventory read through `useStandInventory`: stand age, leading species and stand ID come
# from the shared stand inventory; ecoregion and site quality still come from cohortData

## A landscape with several cohorts per pixel group: 100 cells of 1 ha in 5 pixel groups (20
## cells each), two ecoregions. In pixel groups 1 and 5 the species of the largest cohort is not
## the species with the largest summed biomass, and everywhere the largest cohort's age differs
## from the biomass-weighted age, so an inventory built with another rule gives other stands.
## No two cohorts of a pixel group tie for the largest biomass.
richLandscape <- function() {
  pgm <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000,
                     crs = "EPSG:3005")
  pgm <- terra::setValues(pgm, rep(1:5, each = 20))
  cohortData <- data.table::data.table(
    pixelGroup     = c(1L, 1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L, 5L, 5L, 5L),
    speciesCode    = c("Pice_mar", "Pice_gla", "Pice_gla", "Pice_gla", "Pice_mar", "Pice_mar",
                       "Pice_gla", "Pice_mar", "Pice_gla", "Pice_gla", "Pice_mar", "Pice_mar"),
    ecoregionGroup = c("E1", "E1", "E1", "E1", "E1", "E1", "E1", "E2", "E2", "E2", "E2", "E2"),
    age            = c(70L, 40L, 30L, 90L, 20L, 30L, 50L, 100L, 60L, 80L, 80L, 70L),
    B              = c(4000L, 3000L, 2000L, 6000L, 1000L, 3000L, 1500L, 7000L, 500L, 5000L,
                       2000L, 3500L))
  ## Pice_mar grows half as fast in E2: site quality "med" there, "high" elsewhere
  speciesEcoregion <- data.table::data.table(
    speciesCode = c("Pice_mar", "Pice_gla", "Pice_mar", "Pice_gla"),
    ecoregionGroup = c("E1", "E1", "E2", "E2"), maxANPP = c(100, 100, 50, 100))
  curve <- function(m) data.table::data.table(
    age = seq(0L, 300L, 10L), vol_m3ha = m * pmin(300, pmax(0, (seq(0, 300, 10) - 20) * 3)))
  list(cohortData = cohortData, pixelGroupMap = pgm, speciesEcoregion = speciesEcoregion,
       ws3YieldCurves = list("Pice_mar|high|E1" = curve(1), "Pice_gla|high|E1" = curve(1.2),
                             "Pice_mar|med|E2" = curve(0.7), "Pice_gla|high|E2" = curve(1.1)))
}

## The cohorts with site quality, as the plan bins them
richBinned <- function(L = richLandscape()) {
  speciesMaxANPP <- L$speciesEcoregion[, list(globalMaxANPP = max(maxANPP)), by = speciesCode]
  binSiteQuality(L$cohortData, L$speciesEcoregion, speciesMaxANPP, bins = c(0.33, 0.67))
}

## An inventory built with this module's own rule, written out independently of its code: per
## pixel group the cohort with the largest biomass gives the age and the leading species; the
## pixel group is the stand. One row per forested pixel, in the standInventory columns.
inventoryBwhRule <- function(cohortData, pixelGroupMap, year) {
  cd <- data.table::as.data.table(cohortData)
  top <- cd[, list(age = age[B == max(B)][1], leadingSpecies = as.character(speciesCode[B == max(B)][1]),
                   nMax = sum(B == max(B))), by = pixelGroup]
  stopifnot(all(top$nMax == 1L))   # no ties, so no tie-break rule is involved
  pg <- terra::values(pixelGroupMap, mat = FALSE)
  pix <- data.table::data.table(pixelIndex = seq_along(pg), pixelGroup = pg)[!is.na(pixelGroup) & pixelGroup > 0]
  inv <- top[pix, on = "pixelGroup", nomatch = NULL]
  data.table::setorder(inv, pixelIndex)
  inv[, list(pixelIndex = as.integer(pixelIndex), standID = as.integer(pixelGroup),
             year = as.integer(year), age = as.numeric(age), leadingSpecies,
             stratum = NA_character_, curveID = NA_character_, volume = NA_real_)]
}

## An inventory built with the LandR builder's rule: leading species = largest summed biomass,
## age = biomass-weighted age
inventoryLandRRule <- function(cohortData, pixelGroupMap, year) {
  cd <- data.table::as.data.table(cohortData)
  sp <- cd[, list(B = sum(B)), by = list(pixelGroup, speciesCode)]
  data.table::setorderv(sp, c("pixelGroup", "B", "speciesCode"), c(1L, -1L, 1L))
  lead <- sp[, list(leadingSpecies = speciesCode[1]), by = pixelGroup]
  grp <- cd[, list(age = sum(B * age) / sum(B)), by = pixelGroup][lead, on = "pixelGroup"]
  pg <- terra::values(pixelGroupMap, mat = FALSE)
  pix <- data.table::data.table(pixelIndex = seq_along(pg), pixelGroup = pg)[!is.na(pixelGroup) & pixelGroup > 0]
  inv <- grp[pix, on = "pixelGroup", nomatch = NULL]
  data.table::setorder(inv, pixelIndex)
  inv[, list(pixelIndex = as.integer(pixelIndex), standID = as.integer(pixelGroup),
             year = as.integer(year), age = as.numeric(age), leadingSpecies,
             stratum = NA_character_, curveID = NA_character_, volume = NA_real_)]
}

## ── standsFromInventory(): no ws3 needed ────────────────────────────────────

test_that("an inventory built with the module's own rule gives the module's own stand table", {
  L <- richLandscape()
  cd <- richBinned(L)
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  stands <- standsFromInventory(inv, cd, L$pixelGroupMap)
  expect_identical(attr(stands, "standLookup"), data.table::data.table(blockID = 1:5, standID = 1:5))
  data.table::setattr(stands, "standLookup", NULL)
  expect_identical(as.data.frame(stands), as.data.frame(dominantCohort(cd)))
  expect_identical(names(stands), names(cd))
  ## the same raster inventory: the stand map is the pixel group map on the inventory's pixels
  sm <- standMapFromInventory(inv, L$pixelGroupMap)
  expect_identical(terra::values(sm, mat = FALSE), terra::values(L$pixelGroupMap, mat = FALSE))
  expect_true(terra::compareGeom(sm, L$pixelGroupMap))
})

test_that("age and leading species come from the inventory, site quality and ecoregion from LandR", {
  L <- richLandscape()
  cd <- richBinned(L)
  inv <- inventoryLandRRule(L$cohortData, L$pixelGroupMap, 2011)
  stands <- standsFromInventory(inv, cd, L$pixelGroupMap)
  data.table::setkey(stands, pixelGroup)
  expect_identical(stands$pixelGroup, 1:5)
  ## pixel groups 1 and 5: the largest summed biomass is not the largest cohort's species
  expect_identical(stands$speciesCode, c("Pice_gla", "Pice_gla", "Pice_mar", "Pice_mar", "Pice_mar"))
  ## biomass-weighted ages, floored to whole years (the column stays integer)
  expect_identical(stands$age, c(51L, 80L, 36L, 97L, 76L))
  expect_identical(stands$ecoregionGroup, c("E1", "E1", "E1", "E2", "E2"))
  expect_identical(stands$site_quality, c("high", "high", "high", "med", "med"))
  ## the leading species' largest cohort in the pixel group gives the other columns
  expect_identical(stands$B, c(3000L, 6000L, 3000L, 7000L, 3500L))
})

test_that("stands are the inventory's standID, which may split a pixel group", {
  L <- richLandscape()
  cd <- richBinned(L)
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  inv[pixelIndex %in% 11:20, `:=`(standID = 6L, age = 45)]   # half of pixel group 1
  stands <- standsFromInventory(inv, cd, L$pixelGroupMap)
  expect_identical(stands[pixelGroup == 6L, list(speciesCode, ecoregionGroup, site_quality, age)],
                   data.table::data.table(speciesCode = "Pice_mar", ecoregionGroup = "E1",
                                          site_quality = "high", age = 45L))
  expect_identical(stands[pixelGroup == 1L, age], 70L)
  sm <- terra::values(standMapFromInventory(inv, L$pixelGroupMap), mat = FALSE)
  expect_identical(sm[11:20], rep(6L, 10))
  expect_identical(sm[1:10], rep(1L, 10))
})

test_that("pixels with NA age or leading species are left out of the stands and the stand map", {
  L <- richLandscape()
  cd <- richBinned(L)
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  inv[standID == 2L, age := NA_real_]
  inv[pixelIndex %in% 41:60, leadingSpecies := NA_character_]  # pixel group 3
  stands <- standsFromInventory(inv, cd, L$pixelGroupMap)
  expect_identical(attr(stands, "standLookup")[order(blockID)],
                   data.table::data.table(blockID = c(1L, 4L, 5L), standID = c(1L, 4L, 5L)))
  expect_identical(sort(stands$pixelGroup), c(1L, 4L, 5L))   # positive standIDs kept, gaps and all
  sm <- terra::values(standMapFromInventory(inv, L$pixelGroupMap), mat = FALSE)
  expect_true(all(is.na(sm[21:60])))
  expect_identical(sm[c(1, 61, 81)], c(1L, 4L, 5L))
})

test_that("an empty inventory gives a stand table with no rows and the same columns", {
  L <- richLandscape()
  cd <- richBinned(L)
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)[0]
  stands <- standsFromInventory(inv, cd, L$pixelGroupMap)
  expect_identical(nrow(stands), 0L)
  expect_identical(lapply(stands, class), lapply(cd, class))
  expect_true(all(is.na(terra::values(standMapFromInventory(inv, L$pixelGroupMap), mat = FALSE))))
})

test_that("a malformed inventory stops, saying what is wrong", {
  L <- richLandscape()
  cd <- richBinned(L)
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  expect_error(standsFromInventory(inv[, -c("age", "standID")], cd, L$pixelGroupMap),
               "standInventory is missing column\\(s\\): standID, age")
  expect_error(standMapFromInventory(inv[, -"pixelIndex"], L$pixelGroupMap),
               "standInventory is missing column\\(s\\): pixelIndex")
  expect_error(standsFromInventory(rbind(inv, inv[1]), cd, L$pixelGroupMap), "duplicate pixelIndex")
  bad <- data.table::copy(inv)[pixelIndex == 1L, standID := NA_integer_]
  expect_error(standsFromInventory(bad, cd, L$pixelGroupMap), "standID is NA")
  ## pixelIndex outside the raster
  for (pi in c(0L, 101L, NA_integer_)) {
    bad <- data.table::copy(inv)[pixelIndex == 1L, pixelIndex := pi]
    expect_error(standsFromInventory(bad, cd, L$pixelGroupMap), "pixelIndex value\\(s\\) outside 1..100",
                 info = pi)
    expect_error(standMapFromInventory(bad, L$pixelGroupMap), "outside 1..100", info = pi)
  }
  ## a leading species with no cohort in the pixel's pixel group
  bad <- data.table::copy(inv)[pixelIndex == 1L, leadingSpecies := "Abie_las"]
  expect_error(standsFromInventory(bad, cd, L$pixelGroupMap), "no cohort of their leadingSpecies")
  ## a pixel the pixel group map has no forest in
  pgm <- L$pixelGroupMap
  pgm[1] <- NA
  expect_error(standsFromInventory(inv, cd, pgm), "1 pixel\\(s\\) have no pixel group in pixelGroupMap")
  pgm[1] <- 0L
  expect_error(standsFromInventory(inv, cd, pgm), "no pixel group.*pixelIndex 1")
  ## a stand across two ecoregions
  bad <- data.table::copy(inv)[pixelIndex %in% 61:80, standID := 1L]   # pixel group 4 (E2) into stand 1
  bad[pixelIndex %in% 61:80, `:=`(leadingSpecies = "Pice_mar", age = 70)]
  expect_error(standsFromInventory(bad, cd, L$pixelGroupMap), "stand.*1.*ecoregion")
  ## a stand with two ages
  bad <- data.table::copy(inv)[pixelIndex == 1L, age := 71]
  expect_error(standsFromInventory(bad, cd, L$pixelGroupMap), "stand.*1.*more than one age")
})

test_that("positive standIDs are the block IDs unchanged, gaps included", {
  L <- richLandscape()
  cd <- richBinned(L)
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  inv[, standID := c(10L, 2L, 7L, 2147483647L, 40L)[standID]]   # pixel groups 1..5
  stands <- standsFromInventory(inv, cd, L$pixelGroupMap)
  expect_identical(attr(stands, "standLookup")[order(blockID)],
                   data.table::data.table(blockID = c(2L, 7L, 10L, 40L, 2147483647L),
                                          standID = c(2L, 7L, 10L, 40L, 2147483647L)))
  expect_identical(stands[pixelGroup == 2147483647L, list(speciesCode, ecoregionGroup)],
                   data.table::data.table(speciesCode = "Pice_mar", ecoregionGroup = "E2"))   # group 4
  sm <- terra::values(standMapFromInventory(inv, L$pixelGroupMap), mat = FALSE)
  expect_identical(sm, rep(c(10L, 2L, 7L, 2147483647L, 40L), each = 20))
})

test_that("with any standID <= 0, all get block IDs 1..n in standID order, the same in the stands and the map", {
  L <- richLandscape()
  cd <- richBinned(L)
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  inv[, standID := c(2147483647L, 0L, 3L, -3L, 5L)[standID]]   # pixel groups 1..5
  stands <- standsFromInventory(inv, cd, L$pixelGroupMap)
  lookup <- attr(stands, "standLookup")
  expect_identical(lookup[order(blockID)],
                   data.table::data.table(blockID = 1:5, standID = c(-3L, 0L, 3L, 5L, 2147483647L)))
  expect_identical(sort(stands$pixelGroup), 1:5)
  expect_identical(stands[pixelGroup == 5L, list(speciesCode, age)],
                   data.table::data.table(speciesCode = "Pice_mar", age = 70L))   # pixel group 1
  expect_identical(stands[pixelGroup == 2L, list(speciesCode, age)],
                   data.table::data.table(speciesCode = "Pice_gla", age = 90L))   # pixel group 2
  expect_identical(stands[pixelGroup == 1L, list(speciesCode, ecoregionGroup)],
                   data.table::data.table(speciesCode = "Pice_mar", ecoregionGroup = "E2"))   # group 4
  sm <- terra::values(standMapFromInventory(inv, L$pixelGroupMap), mat = FALSE)
  expect_identical(sm, rep(c(5L, 2L, 3L, 1L, 4L), each = 20))
  ## the plan's prepared pixels give the same as the raw inventory
  px <- inventoryPixels(inv, L$pixelGroupMap, year = 2011)
  expect_identical(standsFromInventory(px, cd, L$pixelGroupMap), stands)
  expect_identical(terra::values(standMapFromInventory(px, L$pixelGroupMap), mat = FALSE), sm)
})

test_that("non-whole pixelIndex or standID values stop instead of being truncated", {
  L <- richLandscape()
  cd <- richBinned(L)
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  ## whole numbers stored as double are fine
  invD <- data.table::copy(inv)[, `:=`(pixelIndex = as.numeric(pixelIndex), standID = as.numeric(standID))]
  expect_identical(standsFromInventory(invD, cd, L$pixelGroupMap), standsFromInventory(inv, cd, L$pixelGroupMap))
  bad <- data.table::copy(invD)[pixelIndex == 2, pixelIndex := 2.5]
  expect_error(standsFromInventory(bad, cd, L$pixelGroupMap),
               "1 pixelIndex value\\(s\\) are not whole numbers in the integer range, e.g. 2.5")
  bad <- data.table::copy(invD)[pixelIndex == 2, standID := 1.2]
  expect_error(standMapFromInventory(bad, L$pixelGroupMap), "standID value\\(s\\) are not whole numbers")
  bad <- data.table::copy(invD)[pixelIndex == 2, standID := 3e9]
  expect_error(standsFromInventory(bad, cd, L$pixelGroupMap), "standID value\\(s\\) are not whole numbers")
  bad <- data.table::copy(inv)[, standID := as.character(standID)]
  expect_error(standsFromInventory(bad, cd, L$pixelGroupMap), "standID must be whole numbers")
})

test_that("factor speciesCode and ecoregionGroup (as in LandR) give the same stands", {
  L <- richLandscape()
  cd <- richBinned(L)
  cdF <- data.table::copy(cd)[, `:=`(speciesCode = factor(speciesCode), ecoregionGroup = factor(ecoregionGroup))]
  for (rule in list(inventoryBwhRule, inventoryLandRRule)) {
    inv <- rule(L$cohortData, L$pixelGroupMap, 2011)
    s <- standsFromInventory(inv, cd, L$pixelGroupMap)
    sF <- standsFromInventory(inv, cdF, L$pixelGroupMap)
    expect_true(is.factor(sF$speciesCode) && is.factor(sF$ecoregionGroup))
    expect_identical(as.character(sF$speciesCode), s$speciesCode)
    expect_identical(as.character(sF$ecoregionGroup), s$ecoregionGroup)
    expect_identical(sF[, -c("speciesCode", "ecoregionGroup")], s[, -c("speciesCode", "ecoregionGroup")])
  }
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  sF <- standsFromInventory(inv, cdF, L$pixelGroupMap)
  data.table::setattr(sF, "standLookup", NULL)
  expect_identical(as.data.frame(sF), as.data.frame(dominantCohort(cdF)))
})

## A toy landscape on a Lambert conformal conic grid far from its standard parallels, where true
## cell areas are not (x resolution)^2 and vary across the grid
lccLandscape <- function() {
  L <- toyLandscape()
  crs <- "+proj=lcc +lat_0=0 +lon_0=-95 +lat_1=49 +lat_2=77 +x_0=0 +y_0=0 +datum=WGS84 +units=m"
  pgm <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1000, ymin = 2000000, ymax = 2001000,
                     crs = crs)
  L$pixelGroupMap <- terra::setValues(pgm, terra::values(L$pixelGroupMap, mat = FALSE))
  L
}

test_that("with the inventory, stand areas are true areas: the mean true cell area per cell", {
  L <- lccLandscape()
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  inv[pixelIndex %in% 1:10, age := NA_real_]   # not planned: not in the mean
  sm <- standMapFromInventory(inv, L$pixelGroupMap)
  area <- ws3StandArea(sm)
  trueArea <- terra::values(terra::cellSize(L$pixelGroupMap, unit = "ha", transform = TRUE), mat = FALSE)
  expect_gt(abs(mean(trueArea) - 1), 0.05)        # the grid is far from equal-area
  expect_gt(diff(range(trueArea)), 0)
  expect_equal(sum(area$area_ha), sum(trueArea[11:100]), tolerance = 1e-12)
  expect_equal(attr(area, "cellArea_ha"), mean(trueArea[11:100]), tolerance = 1e-12)
  expect_equal(area[order(pixelGroup), area_ha], c(15, 25, 25, 25) * mean(trueArea[11:100]),
               tolerance = 1e-12)
  ## exact on a grid over 100 rows and columns, where cellSize() interpolates by default: the
  ## per-cell sum of the true areas of each planned cell's polygon
  big <- terra::rast(nrows = 150, ncols = 120, xmin = 0, xmax = 12000, ymin = 2000000, ymax = 2015000,
                     crs = terra::crs(L$pixelGroupMap))
  big <- terra::setValues(big, rep(c(1L, NA_integer_, 2L), length.out = terra::ncell(big)))
  bigArea <- ws3StandArea(big)
  cellPolys <- terra::as.polygons(big, aggregate = FALSE, values = FALSE, na.rm = FALSE)
  exact <- terra::expanse(cellPolys, unit = "ha", transform = TRUE)[!is.na(terra::values(big, mat = FALSE))]
  expect_equal(sum(bigArea$area_ha), sum(exact), tolerance = 1e-12)   # interpolated: ~3e-10 off
  expect_equal(attr(bigArea, "cellArea_ha"), mean(exact), tolerance = 1e-12)
  ## nothing planned: no stands
  empty <- ws3StandArea(standMapFromInventory(inv[0], L$pixelGroupMap))
  expect_identical(nrow(empty), 0L)
})

## ── module (needs ws3) ──────────────────────────────────────────────────────

test_that("useStandInventory is declared, FALSE by default, and standInventory is an input", {
  skip_if_not_installed("SpaDES.core")
  md <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest", path = bwhModulePath())
  prm <- md$parameters
  expect_identical(prm$default[[match("useStandInventory", prm$paramName)]], FALSE)
  expect_match(prm$paramDesc[[match("useStandInventory", prm$paramName)]], "`standInventory`")
  inp <- md$inputObjects
  expect_true("standInventory" %in% inp$objectName)
  expect_match(inp$desc[match("standInventory", inp$objectName)], "^Optional.*`useStandInventory`")
})

test_that("defaults unchanged: an inventory is ignored unless useStandInventory is TRUE", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ref <- readRDS(file.path("fixtures", "defaultRun_base.rds"))
  L <- toyLandscape()
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 1999)[, age := 0]  # would stop or cut nothing
  for (prm in list(list(), list(useStandInventory = FALSE))) {
    run <- toyRun(prm, objects = list(standInventory = inv))
    st <- toyRunState(run)
    exact <- setdiff(names(ref), "ws3HarvestSchedule")
    expect_identical(st[exact], ref[exact])
    expect_equal(st$ws3HarvestSchedule$vol_harvested, ref$ws3HarvestSchedule$vol_harvested,
                 tolerance = 1e-6)
  }
})

test_that("an inventory built with the module's own rule gives the default plan and cut cells", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- richLandscape()
  ## both runs pause before the second plan; the inventory run gets that year's inventory there
  ref <- toyRun(objects = L, pauseAt = 2020)
  run <- toyRun(list(useStandInventory = TRUE),
                objects = c(L, list(standInventory = inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011))),
                pauseAt = 2020, between = function(sim) {
                  sim$standInventory <- inventoryBwhRule(sim$cohortData, sim$pixelGroupMap, 2021)
                  sim
                })
  st <- toyRunState(run)
  stRef <- toyRunState(ref)
  expect_gt(sum(lengths(stRef$cuts)), 0)
  expect_gt(length(stRef$cuts[["2021"]]), 0)   # the second plan cuts too
  ## the inventory counts true cell areas (about, not exactly, 1 ha on this equal-area grid): the
  ## same solution and cells, volumes equal to rounding
  expect_identical(st[names(st) != "ws3HarvestSchedule"], stRef[names(stRef) != "ws3HarvestSchedule"])
  expect_identical(st$ws3HarvestSchedule$period, stRef$ws3HarvestSchedule$period)
  expect_equal(st$ws3HarvestSchedule$vol_harvested, stRef$ws3HarvestSchedule$vol_harvested,
               tolerance = 1e-9)
  ## while an inventory built with another rule (the LandR builder's) gives another plan
  other <- toyRun(list(useStandInventory = TRUE),
                  objects = c(L, list(standInventory = inventoryLandRRule(L$cohortData, L$pixelGroupMap, 2011))),
                  end = 2020)
  expect_false(identical(toyRunState(other)$cuts, stRef$cuts[as.character(2011:2020)]))
})

test_that("the run reads the inventory's ages", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- richLandscape()
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  ## too young everywhere: nothing is cut, although the cohorts are old enough
  run <- toyRun(list(useStandInventory = TRUE), objects = c(L, list(standInventory = inv[, age := 10])),
                end = 2015)
  expect_identical(sum(lengths(run$cuts)), 0L)
  ref <- toyRun(objects = L, end = 2015)
  expect_gt(sum(lengths(ref$cuts)), 0)
})

test_that("an inventory for another year stops, naming both years", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- richLandscape()
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2010)
  expect_error(toyRun(list(useStandInventory = TRUE), objects = c(L, list(standInventory = inv)),
                      end = 2011),
               "standInventory is for year 2010 but the simulation year is 2011")
})

test_that("useStandInventory needs a standInventory with the required columns", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- richLandscape()
  expect_error(toyRun(list(useStandInventory = TRUE), objects = L, end = 2011),
               "useStandInventory is TRUE but standInventory is not supplied")
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)[, -c("year", "leadingSpecies")]
  expect_error(toyRun(list(useStandInventory = TRUE), objects = c(L, list(standInventory = inv)),
                      end = 2011),
               "standInventory is missing column\\(s\\): year, leadingSpecies")
})

test_that("an empty inventory plans no harvest that period, without an error", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- richLandscape()
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)[0]
  run <- toyRun(list(useStandInventory = TRUE), objects = c(L, list(standInventory = inv)),
                end = 2015)
  expect_identical(sum(lengths(run$cuts)), 0L)
  expect_null(run$sim$ws3HarvestSchedule)
  expect_identical(run$sim$cohortData, L$cohortData)
  expect_identical(run$warnings, character())
  expect_true(any(grepl("standInventory has no pixels to plan at year 2011", run$messages)))
})

## period-1 clearcut area of a solved ws3 model, and its period-0 forest area
lpCutArea <- function(fm) reticulate::py_to_r(reticulate::py_eval(
  "lambda fm: sum(v[0] for d in fm.applied_actions[1].get('clearcut', {}).values() for v in d.values())")(fm))
lpForestArea <- function(fm) reticulate::py_to_r(reticulate::py_eval(
  "lambda fm: sum(sum(dt._areas[0].values()) for dt in fm.dtypes.values())")(fm))

test_that("with the inventory on a non-equal-area grid, the LP and the allocation count true areas", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- lccLandscape()
  inv <- inventoryBwhRule(L$cohortData, L$pixelGroupMap, 2011)
  run <- toyRun(list(useStandInventory = TRUE), objects = c(L, list(standInventory = inv)), end = 2020)
  ref <- toyRun(objects = L, end = 2020)   # default: (x resolution)^2 = 1 ha per cell throughout
  trueArea <- terra::values(terra::cellSize(L$pixelGroupMap, unit = "ha", transform = TRUE), mat = FALSE)
  cellArea <- mean(trueArea)
  ## the LP's forest is the true forested area (the default counts 1 ha per cell)
  expect_equal(lpForestArea(run$sim$.ws3fm), sum(trueArea), tolerance = 1e-9)
  expect_equal(lpForestArea(ref$sim$.ws3fm), 100, tolerance = 1e-9)
  ## the same plan in cells: the LP cuts the same number of cells' worth ...
  expect_equal(lpCutArea(run$sim$.ws3fm) / cellArea, lpCutArea(ref$sim$.ws3fm), tolerance = 1e-6)
  ## ... and the allocation, counting each cell as cellArea too, cuts the same cells as the default,
  ## where LP and allocation agree by construction. (Left at ws3's 1 ha per cell, it would cut 15
  ## cells here instead of 28: the LP's hectares would be read as fewer cells.)
  expect_gt(sum(lengths(ref$cuts)), 0)
  expect_identical(run$cuts, ref$cuts)
})
