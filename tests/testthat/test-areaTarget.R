# harvestAreaTarget: every period's harvested area at the target (ha per year x period length),
# volume maximised within it, no even-flow constraint. On the toy landscape of helper-toyRun.R
# (100 cells of 1 ha); the default plan cuts 28 cells in 2011-2020.

source("../../R/harvestBridge.R")

plannedArea <- function(run) unlist(reticulate::py_eval(
  "lambda fm: [float(fm.compile_product(t, '1.', acode='clearcut') or 0.) for t in fm.periods]")(run$sim$.ws3fm))

areaCut <- function(run, years = 2011:2020) length(unlist(run$cuts[as.character(years)], use.names = FALSE))

test_that("harvestAreaTarget and harvestAreaTolerance are declared, defaults NA and 0", {
  skip_if_not_installed("SpaDES.core")
  prm <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest", path = bwhModulePath())$parameters
  expect_identical(prm$default[[match("harvestAreaTarget", prm$paramName)]], NA_real_)
  expect_identical(prm$default[[match("harvestAreaTolerance", prm$paramName)]], 0)
})

test_that("checkAreaTarget accepts NA or one positive number, and a tolerance in [0, 1)", {
  expect_true(checkAreaTarget(NA_real_, 0))
  expect_true(checkAreaTarget(9850, 0.01))
  expect_error(checkAreaTarget(0, 0), "harvestAreaTarget")
  expect_error(checkAreaTarget(c(1, 2), 0), "harvestAreaTarget")
  expect_error(checkAreaTarget(-5, 0), "harvestAreaTarget")
  expect_error(checkAreaTarget(5, 1), "harvestAreaTolerance")
  expect_error(checkAreaTarget(5, -0.1), "harvestAreaTolerance")
})

test_that("defaults unchanged: harvestAreaTarget NA gives the base run exactly", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ref <- readRDS(file.path("fixtures", "defaultRun_base.rds"))
  for (prm in list(list(), list(harvestAreaTarget = NA_real_, harvestAreaTolerance = 0))) {
    st <- toyRunState(toyRun(prm))
    exact <- setdiff(names(ref), "ws3HarvestSchedule")
    expect_identical(st[exact], ref[exact])
    expect_equal(st$ws3HarvestSchedule$vol_harvested, ref$ws3HarvestSchedule$vol_harvested,
                 tolerance = 1e-6)
  }
})

test_that("a target sets every period's planned area, and the period's cut cells", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- toyRun(list(harvestAreaTarget = 2), end = 2020)
  ## the plan: 20 ha in each of the two periods
  expect_equal(plannedArea(run), c(20, 20), tolerance = 1e-6)
  ## the cut: 20 cells of 1 ha in 2011-2020, not the default 28. (ws3's allocation cuts whole
  ## cells, rounding each development type and age's yearly area: 2 ha a year is 2 cells exactly)
  expect_identical(areaCut(run), 20L)
  expect_gt(sum(run$sim$ws3HarvestSchedule$vol_harvested), 0)
})

test_that("with harvest constraints, the area rows and the share rows hold together", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  zone <- 51:100
  age <- L$cohortData$age[terra::values(L$pixelGroupMap, mat = FALSE)]
  hc <- list(zones = terra::setValues(terra::rast(L$pixelGroupMap),
                                      replace(rep(NA_real_, 100), zone, 1)),
             rules = data.table::data.table(ruleID = "z:share", zoneLayer = "z", type = "maxShareBelowAge",
                                            minAge = NA_real_, maxShare = 0.2, belowAge = 20,
                                            rotationAge = NA_real_, category = "test", source = "test"))
  names(hc$zones) <- "z"
  run <- toyRun(list(useHarvestConstraints = TRUE, harvestAreaTarget = 2), end = 2020,
                objects = list(harvestConstraints = hc))
  ## the plan: 20 ha in each period (areas in the mean true cell area)
  expect_equal(plannedArea(run), c(20, 20), tolerance = 1e-6)
  cut <- unlist(run$cuts, use.names = FALSE)
  expect_lte(sum(cut %in% zone), 0.2 * length(zone))   # the zone's young share stays at 20 %
})

test_that("a band (harvestAreaTolerance) bounds the planned area on both sides", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- toyRun(list(harvestAreaTarget = 1.5, harvestAreaTolerance = 0.2), end = 2011)
  planned <- plannedArea(run)
  expect_true(all(planned >= 12 - 1e-6 & planned <= 18 + 1e-6), info = paste(planned, collapse = " "))
})

test_that("an infeasible target plans no harvest that period, with a warning", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- toyRun(list(harvestAreaTarget = 50), end = 2011, allowWarnings = "solve status")
  expect_true(any(grepl("solve status", run$warnings)))
  expect_identical(areaCut(run, 2011), 0L)
})

test_that("an invalid target stops at init", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3()
  expect_error(toyRun(list(harvestAreaTarget = -1), end = 2011), "harvestAreaTarget")
})
