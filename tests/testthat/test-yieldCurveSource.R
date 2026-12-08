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

test_that("curveStandsFromInventory() builds the stands from the inventory alone, in the default path's order", {
  L <- toyLandscape()
  speciesMaxANPP <- L$speciesEcoregion[, list(globalMaxANPP = max(maxANPP)), by = speciesCode]
  cd <- binSiteQuality(L$cohortData, L$speciesEcoregion, speciesMaxANPP)
  inv <- ycInventory(L$cohortData, L$pixelGroupMap, 2011)
  plain <- standsFromInventory(inv, cd, L$pixelGroupMap)
  st <- curveStandsFromInventory(inv, L$pixelGroupMap,
                                 groupOrder = planGroupOrder(L$cohortData, L$speciesEcoregion))
  ## with the cohorts' order: the stands of the default path (2, 4, 1, 3), with their ages
  expect_identical(st$pixelGroup, plain$pixelGroup)
  expect_identical(st$pixelGroup, c(2L, 4L, 1L, 3L))
  expect_equal(st$age, plain$age)
  expect_identical(st$curveID, c("Pice_gla|high|E1", "Pice_gla|high|E1", "Pice_mar|high|E1",
                                 "Pice_mar|high|E1"))
  expect_identical(attr(st, "standLookup"), attr(plain, "standLookup")[match(st$pixelGroup, blockID)])
  ## no ecoregion or site quality: the key is the curveID
  expect_true(all(is.na(st$ecoregionGroup)) && all(is.na(st$site_quality)))
  ## without an order: by pixel group, then block ID
  expect_identical(curveStandsFromInventory(inv, L$pixelGroupMap)$pixelGroup, 1:4)
  ## no cohort is looked up: a leading species with no cohort, and a stand across pixel groups of
  ## different ecoregions, are fine
  odd <- data.table::copy(inv)[, leadingSpecies := "Abie_bal"][pixelIndex > 50L, standID := 1L]
  st2 <- curveStandsFromInventory(odd[pixelIndex <= 25L | pixelIndex > 50L & pixelIndex <= 75L][
    , `:=`(age = 60, curveID = "RSYC_1")], L$pixelGroupMap)
  expect_identical(nrow(st2), 1L)
  expect_identical(st2$curveID, "RSYC_1")
  ## a stand with two curveIDs, or two ages, stops, naming it (the plan splits stands by curveID
  ## first, splitStandsByCurve())
  two <- data.table::copy(inv)[pixelIndex %in% c(3L, 60L), curveID := "Pice_mar|med|E1"]
  expect_error(curveStandsFromInventory(two, L$pixelGroupMap), "stand\\(s\\) 1, 3 have more than one curveID")
  old <- data.table::copy(inv)[pixelIndex == 3L, age := 99]
  expect_error(curveStandsFromInventory(old, L$pixelGroupMap), "stand\\(s\\) 1 have more than one age")
  expect_error(curveStandsFromInventory(inv[, -"curveID"], L$pixelGroupMap), "no curveID column")
  expect_error(curveStandsFromInventory(data.table::copy(inv)[5L, curveID := NA], L$pixelGroupMap),
               "1 pixel\\(s\\) with age and leadingSpecies have no curveID")
  ## an empty inventory: no stands
  empty <- curveStandsFromInventory(inv[0], L$pixelGroupMap)
  expect_identical(nrow(empty), 0L)
  expect_true("curveID" %in% names(empty))
})

test_that("planGroupOrder() is the pixel-group order of the default path's binning", {
  set.seed(11)
  for (it in 1:50) {
    n <- sample(5:40, 1)
    eco <- sample(c("E2", "E1", "10_3", "9", NA), n, TRUE)
    sp <- sample(c("Pice_mar", "Abie_bal", "Betu_pap"), n, TRUE)
    cd <- data.table(pixelGroup = sample(1:15, n, TRUE), speciesCode = sp, ecoregionGroup = eco,
                     age = 10L, B = 1L)
    se <- unique(cd[!is.na(ecoregionGroup), list(speciesCode, ecoregionGroup)])[, maxANPP := runif(.N)]
    ## factors with levels out of alphabetical order on one side only
    if (it %% 2) cd[, `:=`(speciesCode = factor(speciesCode, levels = sample(unique(speciesCode))),
                           ecoregionGroup = factor(ecoregionGroup, levels = sample(unique(na.omit(ecoregionGroup)))))]
    if (it %% 3 == 0) se[, ecoregionGroup := factor(ecoregionGroup)]
    smax <- se[, list(globalMaxANPP = max(maxANPP)), by = speciesCode]
    ref <- unique(suppressWarnings(binSiteQuality(cd, se, smax, bins = c(0.33, 0.67)))$pixelGroup)
    expect_identical(planGroupOrder(cd, se), ref)
  }
  ## the two cases a re-implemented sort got wrong: NA ecoregion, and factor levels out of order
  L <- toyLandscape()
  cdNA <- rbind(L$cohortData, data.table(pixelGroup = c(1L, 3L), speciesCode = "Abie_bal",
                                         ecoregionGroup = c(NA, "E1"), age = 20L, B = 10L))
  expect_identical(planGroupOrder(cdNA, L$speciesEcoregion), c(1L, 3L, 2L, 4L))
  expect_false(identical(unique(cdNA[order(speciesCode, ecoregionGroup), pixelGroup]), c(1L, 3L, 2L, 4L)))
  cdF <- data.table::copy(L$cohortData)[, speciesCode := factor(speciesCode, levels = c("Pice_mar", "Pice_gla"))]
  expect_identical(planGroupOrder(cdF, L$speciesEcoregion), c(2L, 4L, 1L, 3L))
  expect_false(identical(unique(cdF[order(speciesCode, ecoregionGroup), pixelGroup]), c(2L, 4L, 1L, 3L)))
  ## only the keys reach the call: a maxANPP column in cohortData, or none in speciesEcoregion, is fine
  cdM <- data.table::copy(cdNA)[, maxANPP := 50]
  expect_identical(planGroupOrder(cdM, L$speciesEcoregion), c(1L, 3L, 2L, 4L))
  expect_identical(planGroupOrder(cdNA, L$speciesEcoregion[, -"maxANPP"]), c(1L, 3L, 2L, 4L))
  expect_null(planGroupOrder(cdNA[, -"ecoregionGroup"], L$speciesEcoregion))
  expect_null(planGroupOrder(NULL, L$speciesEcoregion))
  expect_null(planGroupOrder(L$cohortData, NULL))
})

test_that("planGroupOrder() with a multi-year speciesEcoregion: no row explosion, same order (0.3.2)", {
  L <- toyLandscape()
  ## 20 cohorts sharing keys, 10 parameter years: the merge without unique keys stopped
  cd <- data.table(pixelGroup = rep(1:10, 2), speciesCode = rep(c("Pice_mar", "Pice_gla"), each = 10),
                   ecoregionGroup = "E1", age = 50L, B = 100L)
  se1 <- L$speciesEcoregion
  se10 <- data.table::rbindlist(lapply(2011:2020, function(y)
    data.table::copy(se1)[, `:=`(year = y, maxANPP = maxANPP + y - 2011)]))
  expect_identical(nrow(se10), 20L)
  ref <- planGroupOrder(cd, se1)
  expect_identical(planGroupOrder(cd, se10), ref)
  expect_identical(planGroupOrder(L$cohortData, se10), planGroupOrder(L$cohortData, se1))
  ## the stand order on the slot path is the same as with the single-year table
  inv <- ycInventory(L$cohortData, L$pixelGroupMap, 2011)
  expect_identical(curveStandsFromInventory(inv, L$pixelGroupMap, planGroupOrder(L$cohortData, se10)),
                   curveStandsFromInventory(inv, L$pixelGroupMap, planGroupOrder(L$cohortData, se1)))
})

test_that("defaultCurveFallbacks(): the LandR rule for LandR keys, else no candidates (0.3.2)", {
  expect_identical(landrCurveIDs(c("Pice_mar|high|E1", "Pice_mar|med|10_3", "40|BWBS_AT+SW|M",
                                   "RSYC_1", "a|b", "Pice_mar|high|E1|x", "Pice_mar|_|_")),
                   c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))
  expect_identical(defaultCurveFallbacks(c("Pice_mar|high|E1", "Pice_gla|low|E1")),
                   integrationSchemas::curveFallbacksLandR)
  expect_identical(defaultCurveFallbacks(c("Pice_mar|high|E1", "40|BWBS_AT|M")), genericOnlyFallbacks)
  expect_identical(defaultCurveFallbacks("RSYC_1"), genericOnlyFallbacks)
  ## the default path keeps the LandR rule whatever the keys
  expect_identical(defaultCurveFallbacks("RSYC_1", curveKeys = FALSE), integrationSchemas::curveFallbacksLandR)
  expect_identical(genericOnlyFallbacks("40|BWBS_AT|M", c("40|BWBS_AT|H")),
                   structure(character(), reason = character()))
})

test_that("inventoryPixels(curveID = TRUE) plans pixels with age and curveID, leadingSpecies or not", {
  L <- toyLandscape()
  inv <- ycInventory(L$cohortData, L$pixelGroupMap, 2011)
  inv[pixelIndex %in% 1:5, leadingSpecies := NA]                         # classified, no species
  inv[pixelIndex %in% 6:7, `:=`(leadingSpecies = NA, curveID = NA)]      # unclassified, no species
  px <- inventoryPixels(inv, L$pixelGroupMap, curveID = TRUE)
  expect_identical(nrow(px), 98L)
  expect_true(all(1:5 %in% px$pixelIndex))
  ## the default path keeps its rule: no leading species, not planned
  expect_identical(nrow(inventoryPixels(inv, L$pixelGroupMap)), 93L)
  st <- curveStandsFromInventory(px, L$pixelGroupMap)
  expect_identical(nrow(st), 4L)
  ## a stand whose first pixel has no leading species: speciesCode NA, still resolved
  expect_true(is.na(st$speciesCode[st$pixelGroup == 1L]))
  st[, .standID := pixelGroup]
  res <- resolveStandCurves(st, data.table(pixelGroup = 1:4, area_ha = 25), list(), "skip", curveKeys = TRUE)
  expect_identical(sum(res$missing$nStands), 4L)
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

test_that("usableCurves() leaves out unused curves whose IDs ws3 cannot hold, with a warning", {
  cv <- function() data.frame(age = 0:1, vol_m3ha = 0:1)
  curves <- list("RSYC_1" = cv(), "bad id" = cv(), "RSYC_1|_|_" = cv(), "a|b" = cv(),
                 "cutNotRegenerated|none|none" = cv(), "RSYC_2" = cv())
  expect_warning(out <- usableCurves(curves, used = "RSYC_1"),
                 "4 curve\\(s\\) no stand uses left out.*bad id, RSYC_1\\|_\\|_, a\\|b, cutNotRegenerated")
  expect_identical(names(out), c("RSYC_1", "RSYC_2"))
  ## the used one of two IDs on one key is kept, whatever the table order
  expect_warning(out <- usableCurves(curves[c(3, 1)], used = "RSYC_1"), "RSYC_1\\|_\\|_")
  expect_identical(names(out), "RSYC_1")
  ## a used ID whose curve is missing still owns its key: an unused alias of it is left out
  expect_warning(out <- usableCurves(curves[c(3, 6)], used = c("RSYC_1", "RSYC_2")), "RSYC_1\\|_\\|_")
  expect_identical(names(out), "RSYC_2")
  expect_silent(out <- usableCurves(curves[c(1, 6)], used = character()))
  expect_identical(names(out), c("RSYC_1", "RSYC_2"))
})

test_that("ws3CurveKeys(): three-part IDs as they are, others (ID, _, _); stops on what ws3 cannot hold", {
  expect_identical(ws3CurveKeys(c("Pice_mar|high|E1", "40|BWBS_AT+SW|M", "RSYC_123", "a.b-c~d"), "x"),
                   c("Pice_mar|high|E1", "40|BWBS_AT+SW|M", "RSYC_123|_|_", "a.b-c~d|_|_"))
  expect_identical(ws3CurveKeys(character(), "x"), character())
  expect_error(ws3CurveKeys(c("a|b", "a||c", "a|b|c|d", "|b|c"), "yieldCurves"),
               "yieldCurves: curve ID\\(s\\) a\\|b, a\\|\\|c, a\\|b\\|c\\|d, \\|b\\|c contain '\\|'")
  expect_error(ws3CurveKeys(c("a b|c|d", "RSYC\t1"), "x"), "white space")
  expect_error(ws3CurveKeys(c("?|b|c", "?"), "x"), "'\\?'")
  expect_error(ws3CurveKeys(c("ok", NA), "x"), "empty or NA")
  expect_error(ws3CurveKeys("", "x"), "empty or NA")
  ## the cut-not-regenerated development type's first theme is reserved
  expect_error(ws3CurveKeys(c("cutNotRegenerated|none|none", "cutNotRegenerated"), "standInventory"),
               "reserved")
  expect_identical(ws3CurveKeys(cutNotRegeneratedKey(), "x", reserved = FALSE), cutNotRegeneratedKey())
  ## two IDs on one key stop
  expect_identical(ws3KeyMap(c("RSYC_1", "a|b|c")), c(RSYC_1 = "RSYC_1|_|_", "a|b|c" = "a|b|c"))
  expect_error(ws3KeyMap(c("X", "X|_|_")), "X and X\\|_\\|_ would both be ws3 key X\\|_\\|_")
})

test_that("resolveStandCurves() uses the fallbacks given, and with \"stop\" returns the report and the error", {
  st <- data.table(pixelGroup = 1:3, speciesCode = "x", ecoregionGroup = NA_character_,
                   site_quality = NA_character_, age = 60, B = 0, curveID = c("RSYC_1", "RSYC_2", "RSYC_9"),
                   .standID = 11:13)
  area <- data.table(pixelGroup = 1:3, area_ha = c(1, 2, 4))
  curves <- list(RSYC_1 = data.frame(age = 0:1, vol_m3ha = c(0, 1)),
                 RSYC_2 = data.frame(age = 0:1, vol_m3ha = c(0, 2)))
  mine <- function(curveID, available) structure("RSYC_1", reason = "mine")
  fb <- resolveStandCurves(st, area, curves, "fallback", curveKeys = TRUE, fallbacks = mine)
  expect_identical(fb$missing$usedCurveID, "RSYC_1")
  expect_identical(fb$missing$reason, "mine")
  expect_identical(fb$curves$RSYC_9, curves$RSYC_1)
  expect_null(fb$stopMessage)
  ## the default fallbacks (curveFallbacksLandR) find nothing for these IDs: the generic curve
  gen <- resolveStandCurves(st, area, curves, "fallback", curveKeys = TRUE)
  expect_identical(gen$missing$reason, "generic")
  stp <- resolveStandCurves(st, area, curves, "stop", curveKeys = TRUE)
  expect_identical(stp$missing$curveID, "RSYC_9")
  expect_identical(stp$missing$reason, "stopped")
  expect_identical(stp$missing$exampleStandIDs, "13")
  expect_match(stp$stopMessage, "yield curves missing for 1 curve ID\\(s\\): RSYC_9")
  expect_identical(stp$curves, curves)
  expect_null(resolveStandCurves(st[1:2], area, curves, "stop", curveKeys = TRUE)$stopMessage)
})

## ── module (needs ws3) ──────────────────────────────────────────────────────

test_that("curveSource and missingCurveAction are declared, with today's behaviour as defaults", {
  skip_if_not_installed("SpaDES.core")
  md <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest", path = bwhModulePath())
  prm <- md$parameters
  expect_identical(prm$default[[match("curveSource", prm$paramName)]], "ws3YieldCurves")
  expect_identical(prm$default[[match("missingCurveAction", prm$paramName)]], "skip")
  expect_true("yieldCurves" %in% md$inputObjects$objectName)
  expect_true(any(grepl("integrationSchemas@10e542c", unlist(md$reqdPkgs), fixed = TRUE)))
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

test_that("splitStandsByCurve() splits a stand by curveID, as zoneStands() splits by zone", {
  L <- toyLandscape()
  inv <- ycInventory(L$cohortData, L$pixelGroupMap, 2011)
  px <- inventoryPixels(inv, L$pixelGroupMap, curveID = TRUE)
  ## one curveID per stand: unchanged
  same <- splitStandsByCurve(px)
  expect_identical(same, px)
  expect_null(attr(same, "nSplit"))
  ## stand 2 (cells 26:50) with a second curveID on cells 41:50, stand 4 with a third on 76:80
  px2 <- inventoryPixels(data.table::copy(inv)[pixelIndex %in% 41:50, curveID := "B"][
    pixelIndex %in% 76:80, curveID := "C"], L$pixelGroupMap, curveID = TRUE)
  sp <- splitStandsByCurve(px2)
  expect_identical(attr(sp, "nSplit"), 2L)
  expect_identical(unique(sp[pixelIndex %in% 26:40, blockID]), 2L)   # the part with the first pixel
  expect_identical(unique(sp[pixelIndex %in% 41:50, blockID]), 5L)   # new IDs after the largest (4)
  expect_identical(unique(sp[pixelIndex %in% 76:80, blockID]), 4L)   # stand 4's first pixel is 76
  expect_identical(unique(sp[pixelIndex %in% 81:100, blockID]), 6L)
  expect_identical(sp$standID, px2$standID)                          # each part keeps its standID
  expect_null(attr(px2, "nSplit"))                                   # the argument is left alone
  expect_identical(unique(px2[pixelIndex %in% 41:50, blockID]), 2L)
  expect_identical(attr(sp, "pixelGroupMapCells"), attr(px2, "pixelGroupMapCells"))
  st <- curveStandsFromInventory(sp, L$pixelGroupMap)
  expect_identical(nrow(st), 6L)
  lookup <- attr(st, "standLookup")
  expect_identical(lookup$standID[match(c(5L, 6L), lookup$blockID)], c(2L, 4L))
  expect_identical(st$curveID[match(5L, st$pixelGroup)], "B")
  ## the stand map holds the parts
  sm <- terra::values(standMapFromInventory(sp, L$pixelGroupMap), mat = FALSE)
  expect_identical(unique(sm[41:50]), 5L)
  ## standIDs near the integer range: every block renumbered 1..n (standID, then first pixel)
  big <- data.table::copy(inv)[, standID := .Machine$integer.max - 4L + standID][pixelIndex %in% 41:50, curveID := "B"]
  pxB <- inventoryPixels(big, L$pixelGroupMap, curveID = TRUE)
  expect_identical(max(pxB$blockID), .Machine$integer.max)
  spB <- splitStandsByCurve(pxB)
  expect_identical(attr(spB, "nSplit"), 1L)
  expect_identical(sort(unique(spB$blockID)), 1:5)
  expect_identical(unique(spB[pixelIndex %in% 1:25, blockID]), 1L)
  expect_identical(unique(spB[pixelIndex %in% 26:40, blockID]), 2L)
  expect_identical(unique(spB[pixelIndex %in% 41:50, blockID]), 3L)
  expect_identical(unique(spB[pixelIndex %in% 76:100, blockID]), 5L)
  stB <- curveStandsFromInventory(spB, L$pixelGroupMap)
  lkB <- attr(stB, "standLookup")
  expect_identical(lkB$standID[match(1:5, lkB$blockID)], .Machine$integer.max - 4L + c(1L, 2L, 2L, 3L, 4L))
  ## the cut-not-regenerated stands' IDs come after the renumbered blocks
  smB <- standMapFromInventory(spB, L$pixelGroupMap)
  vals <- terra::values(smB, mat = FALSE); vals[c(1, 2)] <- NA
  cuts <- addCutStands(stB, terra::setValues(smB, vals),
                       recordCuts(recordCuts(NULL, 1L, 2005L), 2L, 2008L), 2011L)
  expect_identical(cuts$nCells, 2L)
  expect_identical(sort(tail(cuts$stands$pixelGroup, 2)), 6:7)
  expect_false(anyNA(terra::values(cuts$standMap, mat = FALSE)[1:2]))
  ## just below the range with room: the new ID comes after the largest
  mid <- data.table::copy(inv)[, standID := 1000L * standID][pixelIndex %in% 41:50, curveID := "B"]
  spM <- splitStandsByCurve(inventoryPixels(mid, L$pixelGroupMap, curveID = TRUE))
  expect_identical(unique(spM[pixelIndex %in% 41:50, blockID]), 4001L)
  ## a stand with two ages still stops (not split by age)
  px3 <- inventoryPixels(data.table::copy(inv)[pixelIndex %in% 41:50, `:=`(curveID = "B", age = 99)],
                         L$pixelGroupMap, curveID = TRUE)
  expect_error(splitStandsByCurve(px3), "stand\\(s\\) 2 have more than one age")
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

## ── provider-agnostic curveSource "yieldCurves" (plan 2, task 3) ────────────

## `inv` with its curveIDs renamed by `map` (named character: old ID -> new ID)
relabel <- function(inv, map) {
  inv <- data.table::copy(inv)
  inv[, curveID := unname(map[curveID])]
  inv
}
## `curves` (a ws3YieldCurves-style list) renamed by `map`
relabelCurves <- function(curves, map) stats::setNames(curves, unname(map[names(curves)]))

## a ycRun() whose inventories (2011 and 2021) carry curveIDs renamed by `map`, with the toy's curves
## under the new names, and neither ws3YieldCurves nor speciesEcoregion in the simulation
mappedRun <- function(map, moduleParams = list(), objects = list(), end = 2021, ...) {
  L <- toyLandscape()
  inv <- relabel(ycInventory(L$cohortData, L$pixelGroupMap, 2011), map)
  toyRun(modifyList(list(useStandInventory = TRUE, curveSource = "yieldCurves"), moduleParams),
         objects = c(list(standInventory = inv, yieldCurves = ycTable(relabelCurves(L$ws3YieldCurves, map)),
                          ws3YieldCurves = NULL, speciesEcoregion = NULL), objects),
         pauseAt = if (end > 2020) 2020 else NULL, end = end,
         between = function(sim) {
           sim$standInventory <- relabel(ycInventory(sim$cohortData, sim$pixelGroupMap, 2021), map)
           sim
         }, ...)
}

dtKeysOf <- function(fm) vapply(reticulate::py_to_r(reticulate::py_eval(
  "lambda fm: ['|'.join(k) for k in fm.dtypes.keys()]")(fm)), identity, "")

test_that("one-part curveIDs (RSYC_123 style) plan and harvest, as the same curves under LandR keys do", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  prm <- list(writeDisturbanceTable = TRUE)
  ref <- ycRun(c(prm, list(curveSource = "yieldCurves")), objects = list(yieldCurves = ycTable(L$ws3YieldCurves)))
  map <- c("Pice_mar|high|E1" = "RSYC_123", "Pice_gla|high|E1" = "RSYC_7")
  run <- mappedRun(map, prm)
  expect_gt(length(run$cuts[["2011"]]), 0)
  expect_gt(length(run$cuts[["2021"]]), 0)
  expect_setequal(dtKeysOf(run$sim$.ws3fm), c("RSYC_123|_|_", "RSYC_7|_|_"))
  expect_identical(toyRunState(run), toyRunState(ref))
  expect_identical(run$sim$disturbanceTable, ref$sim$disturbanceTable)
  expect_false(any(file.exists(missingCurvesFile(run$outputPath, c(2011, 2021)))))
})

test_that("FEMIC-style curveIDs plan with zones and cut-not-regenerated stands, as LandR keys do", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  v <- rep(NA_real_, 100); v[51:100] <- 1
  hc <- list(zones = terra::setValues(terra::rast(L$pixelGroupMap), v),
             rules = data.table(ruleID = "z:share", zoneLayer = "z", type = "maxShareBelowAge",
                                minAge = NA_real_, maxShare = 0.2, belowAge = 20, rotationAge = NA_real_))
  names(hc$zones) <- "z"
  prm <- list(useHarvestConstraints = TRUE, writeDisturbanceTable = TRUE)
  ref <- ycRun(c(prm, list(curveSource = "yieldCurves")),
               objects = list(harvestConstraints = hc, yieldCurves = ycTable(L$ws3YieldCurves)))
  map <- c("Pice_mar|high|E1" = "40|BWBS_AT+SW|M", "Pice_gla|high|E1" = "40|BWBS_SW|G")
  run <- mappedRun(map, prm, objects = list(harvestConstraints = hc))
  keys <- dtKeysOf(run$sim$.ws3fm)
  expect_true(all(c("40|BWBS_AT+SW|M|none", "40|BWBS_SW|G|z") %in% keys))
  expect_true(any(startsWith(keys, "cutNotRegenerated|none|none|")))
  expect_gt(length(run$cuts[["2021"]]), 0)
  expect_identical(toyRunState(run), toyRunState(ref))
  expect_identical(run$sim$disturbanceTable, ref$sim$disturbanceTable)
})

test_that("one curveID across pixel groups whose LandR site qualities differ plans", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  ## pixel group 3 (Pice_mar) in ecoregion E2, where Pice_mar's maxANPP gives site quality "low"
  cd <- data.table::copy(L$cohortData)[pixelGroup == 3L, ecoregionGroup := "E2"]
  se <- rbind(L$speciesEcoregion, data.table(speciesCode = "Pice_mar", ecoregionGroup = "E2", maxANPP = 10))
  ## one stand (1) over pixel groups 1 and 3, one age and one curveID
  inv <- ycInventory(cd, L$pixelGroupMap, 2011, speciesEcoregion = se)
  inv[pixelIndex > 50L & pixelIndex <= 75L, `:=`(standID = 1L)]
  inv[standID == 1L, `:=`(age = 60, curveID = "RSYC_1")]
  inv[standID != 1L, curveID := "RSYC_2"]
  curves <- list(RSYC_1 = L$ws3YieldCurves[["Pice_mar|high|E1"]], RSYC_2 = L$ws3YieldCurves[["Pice_gla|high|E1"]])
  run <- toyRun(list(useStandInventory = TRUE, curveSource = "yieldCurves"),
                objects = list(cohortData = cd, speciesEcoregion = se, standInventory = inv,
                               yieldCurves = ycTable(curves)), end = 2011)
  expect_equal(lpForestArea(run$sim$.ws3fm), 100 * toyCellArea(), tolerance = 1e-9)
  expect_gt(length(run$cuts[["2011"]]), 0)
  ## the cohort-keyed path stops on that stand, as before
  expect_error(toyRun(list(useStandInventory = TRUE),
                      objects = list(cohortData = cd, speciesEcoregion = se, standInventory = inv),
                      end = 2011),
               "stand\\(s\\) 1 have more than one ecoregionGroup")
})

test_that("a supplied curveFallbacks is the one used, and must be a function", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ## defined at the top level (as a package's or global.R's function is): SpaDES warns about a
  ## function in the simList that carries a local environment
  mine <- function(curveID, available) structure("Pice_mar|high|E1", reason = "provider rule")
  environment(mine) <- globalenv()
  run <- ycRun(list(curveSource = "yieldCurves", missingCurveAction = "fallback"),
               objects = list(yieldCurves = ycTable(renamedCurves()), curveFallbacks = mine), end = 2011)
  rep <- data.table::fread(missingCurvesFile(run$outputPath, 2011))
  expect_identical(rep$curveID, "Pice_gla|high|E1")
  expect_identical(rep$usedCurveID, "Pice_mar|high|E1")   # curveFallbacksLandR would give Pice_gla|med|E1
  expect_identical(rep$reason, "provider rule")
  expect_equal(modelVol(run$sim$.ws3fm, "Pice_gla|high|E1", 100),
               modelVol(run$sim$.ws3fm, "Pice_mar|high|E1", 100))
  ## with one-part IDs too
  map <- c("Pice_mar|high|E1" = "RSYC_1", "Pice_gla|high|E1" = "RSYC_2")
  L <- toyLandscape()
  pick1 <- function(curveID, available) structure("RSYC_1", reason = "same stratum")
  environment(pick1) <- globalenv()
  run2 <- mappedRun(map, list(missingCurveAction = "fallback"),
                    objects = list(yieldCurves = ycTable(list(RSYC_1 = L$ws3YieldCurves[["Pice_mar|high|E1"]])),
                                   curveFallbacks = pick1), end = 2011)
  rep2 <- data.table::fread(missingCurvesFile(run2$outputPath, 2011))
  expect_identical(rep2$curveID, "RSYC_2")
  expect_identical(rep2$usedCurveID, "RSYC_1")
  expect_identical(rep2$reason, "same stratum")
  expect_true("RSYC_2|_|_" %in% dtKeysOf(run2$sim$.ws3fm))
  ## not a function: the plan stops
  expect_error(ycRun(list(curveSource = "yieldCurves", missingCurveAction = "fallback"),
                     objects = list(yieldCurves = ycTable(renamedCurves()), curveFallbacks = "nearest"),
                     end = 2011),
               "curveFallbacks must be a function")
})

test_that("fallback without curveFallbacks: FEMIC-like IDs take the generic curve, with a message (0.3.2)", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  ## FEMIC-like three-part IDs; the LandR rule would read "40" as the species, "BWBS_SW" as the site
  ## quality and "M" as the ecoregion, and pick 40|BWBS_SW|H as "ecoregion"
  map <- c("Pice_mar|high|E1" = "40|BWBS_SB|M", "Pice_gla|high|E1" = "40|BWBS_SW|M")
  curves <- list("40|BWBS_SB|M" = L$ws3YieldCurves[["Pice_mar|high|E1"]],
                 "40|BWBS_SW|H" = L$ws3YieldCurves[["Pice_gla|high|E1"]])
  run <- mappedRun(map, list(missingCurveAction = "fallback"), objects = list(yieldCurves = ycTable(curves)),
                   end = 2011, allowWarnings = "no stand uses left out")
  expect_true(any(grepl("curve IDs are not LandR keys.*generic curve", run$messages)))
  rep <- data.table::fread(missingCurvesFile(run$outputPath, 2011))
  expect_identical(rep$curveID, "40|BWBS_SW|M")
  expect_identical(rep$usedCurveID, "40|BWBS_SB|M")   # the curve with the most requested area
  expect_identical(rep$reason, "generic")
  ## LandR keys keep the LandR rule, without the message
  lr <- ycRun(list(curveSource = "yieldCurves", missingCurveAction = "fallback"),
              objects = list(yieldCurves = ycTable(renamedCurves())), end = 2011)
  expect_false(any(grepl("not LandR keys", lr$messages)))
  rep2 <- data.table::fread(missingCurvesFile(lr$outputPath, 2011))
  expect_identical(rep2$usedCurveID, "Pice_gla|med|E1")
  expect_identical(rep2$reason, "site quality")
})

test_that("the slot path plans with a multi-year speciesEcoregion (0.3.2)", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  se10 <- data.table::rbindlist(lapply(2011:2020, function(y)
    data.table::copy(L$speciesEcoregion)[, year := y]))
  ref <- ycRun(list(curveSource = "yieldCurves"), objects = list(yieldCurves = ycTable(L$ws3YieldCurves)),
               end = 2011)
  run <- ycRun(list(curveSource = "yieldCurves"),
               objects = list(yieldCurves = ycTable(L$ws3YieldCurves), speciesEcoregion = se10), end = 2011)
  expect_identical(run$cuts, ref$cuts)
  expect_identical(toyRunState(run)$ws3HarvestSchedule, toyRunState(ref)$ws3HarvestSchedule)
})

test_that("missingCurveAction = \"stop\" writes the missing-curve report, then stops", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  out <- tempfile("bwhOut")
  expect_error(ycRun(list(curveSource = "yieldCurves", missingCurveAction = "stop"),
                     objects = list(yieldCurves = ycTable(renamedCurves())), end = 2011, outputPath = out),
               "year 2011: yield curves missing for 1 curve ID\\(s\\): Pice_gla\\|high\\|E1")
  rep <- data.table::fread(missingCurvesFile(out, 2011), colClasses = list(character = "exampleStandIDs"))
  expect_identical(rep$curveID, "Pice_gla|high|E1")
  expect_identical(rep$reason, "stopped")
  expect_identical(rep$exampleStandIDs, "2 4")
  ## and with ws3YieldCurves (keys from the cohorts)
  out2 <- tempfile("bwhOut")
  expect_error(toyRun(list(missingCurveAction = "stop"), objects = list(ws3YieldCurves = renamedCurves()),
                      end = 2011, outputPath = out2), "yield curves missing")
  expect_identical(data.table::fread(missingCurvesFile(out2, 2011))$curveID, "Pice_gla|high|E1")
})

test_that("curveIDs ws3 cannot hold stop the plan, naming them", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  map <- c("Pice_mar|high|E1" = "RSYC 1", "Pice_gla|high|E1" = "RSYC_2")
  expect_error(mappedRun(map, end = 2011), "standInventory: curve ID\\(s\\) RSYC 1 contain white space")
  map <- c("Pice_mar|high|E1" = "a|b", "Pice_gla|high|E1" = "RSYC_2")
  expect_error(mappedRun(map, end = 2011), "curve ID\\(s\\) a\\|b contain '\\|'")
})

## ── fix round 1 (task 3) ────────────────────────────────────────────────────

## band 3 (block IDs) of a run's inventory raster for `year`
blockBand <- function(run, year) terra::values(terra::rast(file.path(run$outputPath, "harvest",
  sprintf("inventory_%d.tif", year)))[[3]], mat = FALSE)

## with zones, cohorts whose binning order a plain sort gets wrong: the yieldCurves path numbers the
## zone blocks, and plans, as the ws3YieldCurves path does
for (case in c("NA ecoregion", "factor levels")) local({
  case <- case
  test_that(paste0("yieldCurves numbers zone blocks as the default path (", case, ")"), {
    skip_if_not_installed("SpaDES.core")
    skip_if_no_ws3_105()
    L <- toyLandscape()
    cd <- if (case == "NA ecoregion")
      rbind(L$cohortData, data.table(pixelGroup = c(1L, 3L), speciesCode = "Abie_bal",
                                     ecoregionGroup = c(NA, "E1"), age = 20L, B = 10L)) else
      data.table::copy(L$cohortData)[, speciesCode := factor(speciesCode, levels = c("Pice_mar", "Pice_gla"))]
    hc <- list(zones = terra::setValues(terra::rast(L$pixelGroupMap), 1),
               rules = data.table(ruleID = "z:share", zoneLayer = "z", type = "maxShareBelowAge",
                                  minAge = NA_real_, maxShare = 0.3, belowAge = 20, rotationAge = NA_real_))
    names(hc$zones) <- "z"
    inv <- suppressWarnings(ycInventory(cd, L$pixelGroupMap, 2011))   # the classifier's NA-ecoregion warning
    prm <- list(useStandInventory = TRUE, useHarvestConstraints = TRUE, writeDisturbanceTable = TRUE)
    allow <- "unrecognised ecoregion"
    ref <- toyRun(prm, objects = list(cohortData = cd, standInventory = inv, harvestConstraints = hc),
                  end = 2011, allowWarnings = allow)
    run <- toyRun(c(prm, list(curveSource = "yieldCurves")),
                  objects = list(cohortData = cd, standInventory = inv, harvestConstraints = hc,
                                 yieldCurves = ycTable(L$ws3YieldCurves)), end = 2011)
    expect_identical(blockBand(run, 2011), blockBand(ref, 2011))
    expect_gt(length(ref$cuts[["2011"]]), 0)
    expect_identical(toyRunState(run), toyRunState(ref))
    expect_identical(run$sim$disturbanceTable, ref$sim$disturbanceTable)
  })
})

test_that("a pixel with age and curveID but no leading species is planned", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  inv <- ycInventory(L$cohortData, L$pixelGroupMap, 2011)[standID == 4L, leadingSpecies := NA]
  run <- toyRun(list(useStandInventory = TRUE, curveSource = "yieldCurves"),
                objects = list(standInventory = inv, yieldCurves = ycTable(L$ws3YieldCurves)), end = 2011)
  expect_equal(lpForestArea(run$sim$.ws3fm), 100 * toyCellArea(), tolerance = 1e-9)
})

test_that("the default path stops when ws3YieldCurves is missing at a plan, rather than reuse old curves", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  expect_error(toyRun(objects = list(ws3YieldCurves = NULL), end = 2011),
               "year 2011: ws3YieldCurves is not supplied")
  expect_error(toyRun(end = 2021, pauseAt = 2020, between = function(sim) {
    sim$ws3YieldCurves <- NULL
    sim
  }), "year 2021: ws3YieldCurves is not supplied")
})

test_that("an unusable curve ID in yieldCurves that no stand uses is left out with a warning", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  map <- c("Pice_mar|high|E1" = "RSYC_1", "Pice_gla|high|E1" = "RSYC_2")
  L <- toyLandscape()
  extra <- list("odd id" = L$ws3YieldCurves[[1]], "RSYC_1|_|_" = L$ws3YieldCurves[[1]])
  run <- mappedRun(map, objects = list(yieldCurves = ycTable(c(relabelCurves(L$ws3YieldCurves, map), extra))),
                   end = 2011, allowWarnings = "no stand uses left out")
  expect_true(any(grepl("2 curve\\(s\\) no stand uses left out.*odd id, RSYC_1\\|_\\|_", run$warnings)))
  expect_setequal(dtKeysOf(run$sim$.ws3fm), c("RSYC_1|_|_", "RSYC_2|_|_"))
  expect_gt(length(run$cuts[["2011"]]), 0)
})

## ── fix round 2 (task 3) ────────────────────────────────────────────────────

test_that("a cohortData with a maxANPP column does not stop the yieldCurves path, nor change its plan", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  prm <- list(curveSource = "yieldCurves")
  ref <- ycRun(prm, objects = list(yieldCurves = ycTable(L$ws3YieldCurves)), end = 2011)
  cd <- data.table::copy(L$cohortData)[, maxANPP := 100]
  run <- ycRun(prm, objects = list(yieldCurves = ycTable(L$ws3YieldCurves), cohortData = cd), end = 2011)
  expect_gt(length(run$cuts[["2011"]]), 0)
  expect_identical(run$cuts, ref$cuts)
  expect_identical(toyRunState(run)$ws3HarvestSchedule, toyRunState(ref)$ws3HarvestSchedule)
})

test_that("an unused alias of a stand's missing curve ID does not stop skip or fallback", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  map <- c("Pice_mar|high|E1" = "RSYC_1", "Pice_gla|high|E1" = "RSYC_2")
  tab <- ycTable(list("RSYC_1|_|_" = L$ws3YieldCurves[["Pice_mar|high|E1"]],
                      RSYC_2 = L$ws3YieldCurves[["Pice_gla|high|E1"]]))
  skip <- mappedRun(map, objects = list(yieldCurves = tab), end = 2011,
                    allowWarnings = "no stand uses left out|left out of the plan")
  expect_true(any(grepl("no stand uses left out.*RSYC_1\\|_\\|_", skip$warnings)))
  expect_identical(data.table::fread(missingCurvesFile(skip$outputPath, 2011))$reason, "skipped")
  expect_identical(unname(dtKeysOf(skip$sim$.ws3fm)), "RSYC_2|_|_")
  fb <- mappedRun(map, list(missingCurveAction = "fallback"), objects = list(yieldCurves = tab), end = 2011,
                  allowWarnings = "no stand uses left out")
  rep <- data.table::fread(missingCurvesFile(fb$outputPath, 2011))
  expect_identical(rep$curveID, "RSYC_1")
  expect_identical(rep$usedCurveID, "RSYC_2")
  expect_setequal(dtKeysOf(fb$sim$.ws3fm), c("RSYC_1|_|_", "RSYC_2|_|_"))
  expect_equal(lpForestArea(fb$sim$.ws3fm), 100 * toyCellArea(), tolerance = 1e-9)
})

## ── stands with several curveIDs are split by curveID (0.3.1) ────────────────

## a run on the toy whose stand 2 (pixel group 2, cells 26:50) has curveID RSYC_B on cells 41:50
splitRun <- function(moduleParams = list(), objects = list(), curves = NULL, ...) {
  L <- toyLandscape()
  map <- c("Pice_mar|high|E1" = "RSYC_1", "Pice_gla|high|E1" = "RSYC_2")
  inv <- relabel(ycInventory(L$cohortData, L$pixelGroupMap, 2011), map)[pixelIndex %in% 41:50, curveID := "RSYC_B"]
  if (is.null(curves)) curves <- c(relabelCurves(L$ws3YieldCurves, map),
                                   list(RSYC_B = L$ws3YieldCurves[["Pice_gla|high|E1"]]))
  toyRun(modifyList(list(useStandInventory = TRUE, curveSource = "yieldCurves", writeDisturbanceTable = TRUE),
                    moduleParams),
         objects = c(list(standInventory = inv, yieldCurves = ycTable(curves)), objects), end = 2011, ...)
}

## area of development type `key` at `age` in period 0, and whether clearcut is operable there
dtAreaOper <- function(fm, key, age) {
  f <- reticulate::py_eval(paste0("lambda fm, k, a: [float(fm.dt(tuple(k.split('|'))).area(0, int(a))), ",
                                  "bool(fm.dt(tuple(k.split('|'))).is_operable('clearcut', 1, int(a)))]"))
  reticulate::py_to_r(f(fm, key, age))
}

test_that("a pixel group with two curveIDs plans as two stands, all its cells harvestable", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- splitRun()
  expect_true(any(grepl("1 stand\\(s\\) with more than one curveID split into one stand per curveID \\(5 stands",
                        run$messages)))
  fm <- run$sim$.ws3fm
  cellArea <- toyCellArea()
  expect_equal(lpForestArea(fm), 100 * cellArea, tolerance = 1e-9)
  ## both parts of stand 2 (age 80): their own development types, their areas, operable
  a <- dtAreaOper(fm, "RSYC_B|_|_", 80)
  expect_equal(a[[1]], 10 * cellArea, tolerance = 1e-9)
  expect_true(a[[2]])
  ## (RSYC_2 also holds stand 4, aged 100)
  a2 <- dtAreaOper(fm, "RSYC_2|_|_", 80)
  expect_equal(a2[[1]], 15 * cellArea, tolerance = 1e-9)
  expect_true(a2[[2]])
  ## the inventory raster maps the parts back to their cells: blocks 2 and 5, two development types
  inv <- terra::values(terra::rast(file.path(run$outputPath, "harvest", "inventory_2011.tif")), mat = TRUE)
  expect_identical(unique(inv[26:40, 3]), 2L)
  expect_identical(unique(inv[41:50, 3]), 5L)
  expect_false(unique(inv[26:40, 1]) == unique(inv[41:50, 1]))
  ## the cut cells and planned rows are cells of the inventory
  cut <- unlist(run$cuts)
  expect_gt(length(cut), 0)
  expect_true(all(run$sim$disturbanceTable$pixelIndex %in% 1:100))
  expect_setequal(run$sim$disturbanceTable$pixelIndex, cut)
})

test_that("a split stand's part is reported under its own standID (missing curve)", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  map <- c("Pice_mar|high|E1" = "RSYC_1", "Pice_gla|high|E1" = "RSYC_2")
  run <- splitRun(list(missingCurveAction = "fallback"), curves = relabelCurves(L$ws3YieldCurves, map))
  rep <- data.table::fread(missingCurvesFile(run$outputPath, 2011), colClasses = list(character = "exampleStandIDs"))
  expect_identical(rep$curveID, "RSYC_B")
  expect_identical(rep$nStands, 1L)
  expect_identical(rep$exampleStandIDs, "2")
  expect_equal(rep$area, 10 * toyCellArea(), tolerance = 1e-6)
})

test_that("with zones, a split stand is split by zone too, and plans", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  v <- rep(NA_real_, 100); v[46:100] <- 1    # the zone cuts across both parts of stand 2
  hc <- list(zones = terra::setValues(terra::rast(L$pixelGroupMap), v),
             rules = data.table(ruleID = "z:share", zoneLayer = "z", type = "maxShareBelowAge",
                                minAge = NA_real_, maxShare = 0.3, belowAge = 20, rotationAge = NA_real_))
  names(hc$zones) <- "z"
  run <- splitRun(list(useHarvestConstraints = TRUE), objects = list(harvestConstraints = hc))
  keys <- dtKeysOf(run$sim$.ws3fm)
  expect_true(all(c("RSYC_B|_|_|none", "RSYC_B|_|_|z", "RSYC_2|_|_|none") %in% keys))
  expect_equal(lpForestArea(run$sim$.ws3fm), 100 * toyCellArea(), tolerance = 1e-9)
  inv <- terra::values(terra::rast(file.path(run$outputPath, "harvest", "inventory_2011.tif")), mat = TRUE)
  ## stand 2: cells 26:40 (RSYC_2, no zone), 41:45 (RSYC_B, no zone), 46:50 (RSYC_B, zone): 3 blocks
  expect_identical(length(unique(inv[26:50, 3])), 3L)
  expect_identical(length(unique(inv[c(26:40, 41:45, 46:50)[c(1, 16, 21)], 3])), 3L)
  expect_identical(length(unique(inv[26:50, 1])), 3L)
  expect_gt(length(unlist(run$cuts)), 0)
  expect_setequal(run$sim$disturbanceTable$pixelIndex, unlist(run$cuts))
})
