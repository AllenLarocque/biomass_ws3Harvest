# ws3PeriodLength: years per ws3 planning period, a declared module parameter

test_that("ws3PeriodLength is declared in the metadata, default 10", {
  skip_if_not_installed("SpaDES.core")
  prm <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest",
                                     path = bwhModulePath())$parameters
  expect_true("ws3PeriodLength" %in% prm$paramName)
  expect_identical(prm$default[[match("ws3PeriodLength", prm$paramName)]], 10L)
})

test_that("ws3PeriodLength takes the default, or a .globals value as before", {
  skip_if_not_installed("SpaDES.core")
  sim <- bwhSimInit()
  expect_identical(SpaDES.core::P(sim, module = "biomass_ws3Harvest")$ws3PeriodLength, 10L)
  ## projects that set it through .globals (WS3_LandR) get their value
  sim <- bwhSimInit(params = list(.globals = list(ws3PeriodLength = 5L)))
  expect_identical(SpaDES.core::P(sim, module = "biomass_ws3Harvest")$ws3PeriodLength, 5L)
})

test_that("the module reads the parameter, never .globals directly", {
  code <- readLines(file.path("..", "..", "biomass_ws3Harvest.R"))
  expect_false(any(grepl(".globals$ws3PeriodLength", code, fixed = TRUE)))
})

test_that("init builds the ForestModel with the parameter's period length", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3()
  mp <- bwhModulePath()
  for (case in list(list(params = list(), expect = 10L),
                    list(params = list(.globals = list(ws3PeriodLength = 5L)), expect = 5L))) {
    sim <- bwhSimInit(modulePath = mp, params = case$params)
    sim <- suppressMessages(SpaDES.core::spades(sim, events = "init"))
    expect_identical(reticulate::py_to_r(sim$.ws3fm$period_length), case$expect)
  }
})

## A short run that reaches planning and harvest: 100 cells of 1 ha in 4 pixel groups, two
## development types with yield curves, 2011-2021 (ws3Plan at 2011 and 2021, harvest every year)
toyPlanningRun <- function(params) {
  pgm <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000,
                     crs = "EPSG:3005")
  pgm <- terra::setValues(pgm, rep(1:4, each = 25))
  cohortData <- data.table(pixelGroup = 1:4, speciesCode = c("Pice_mar", "Pice_gla", "Pice_mar", "Pice_gla"),
                           ecoregionGroup = "E1", age = c(60L, 80L, 30L, 100L), B = 5000L)
  speciesEcoregion <- data.table(speciesCode = c("Pice_mar", "Pice_gla"), ecoregionGroup = "E1",
                                 maxANPP = 100)
  curve <- function(m) data.table(age = seq(0L, 300L, 10L),
                                  vol_m3ha = m * pmin(300, pmax(0, (seq(0, 300, 10) - 20) * 3)))
  ws3YieldCurves <- list("Pice_mar|high|E1" = curve(1), "Pice_gla|high|E1" = curve(1.2))

  withr::local_options(spades.useRequire = FALSE, spades.moduleCodeChecks = FALSE)
  params$biomass_ws3Harvest <- list(ws3Horizon = 2L, ws3BaseYear = 2011L)
  out <- tempfile("bwhOut")
  sim <- suppressMessages(SpaDES.core::simInit(
    times = list(start = 2011, end = 2021), modules = "biomass_ws3Harvest", params = params,
    objects = list(cohortData = cohortData, pixelGroupMap = pgm,
                   speciesEcoregion = speciesEcoregion, ws3YieldCurves = ws3YieldCurves),
    paths = list(modulePath = bwhModulePath(), outputPath = out,
                 inputPath = tempfile("bwhIn"), cachePath = tempfile("bwhCache"))
  ))
  reticulate::py_run_string("import numpy as _np, random as _r; _np.random.seed(1); _r.seed(1)")
  sim <- suppressWarnings(suppressMessages(SpaDES.core::spades(sim)))
  done <- SpaDES.core::completed(sim)
  cuts <- lapply(setNames(2011:2021, 2011:2021), function(y) {
    f <- file.path(out, "harvest", sprintf("clearcut_%d.tif", y))
    if (file.exists(f)) which(terra::values(terra::rast(f), mat = FALSE) %in% 1) else integer()
  })
  list(planTimes = as.numeric(done[eventType == "ws3Plan", eventTime]), cuts = cuts,
       pixelGroupMap = terra::values(sim$pixelGroupMap, mat = FALSE))
}

test_that("a run at the default plans and harvests as one with the .globals value 10", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3()
  byDefault <- toyPlanningRun(list())
  byGlobal  <- toyPlanningRun(list(.globals = list(ws3PeriodLength = 10L)))
  expect_identical(byDefault$planTimes, c(2011, 2021))
  expect_identical(byGlobal$planTimes, byDefault$planTimes)
  expect_gt(sum(lengths(byDefault$cuts)), 0)   # the run did cut something
  expect_identical(byGlobal$cuts, byDefault$cuts)
  expect_identical(byGlobal$pixelGroupMap, byDefault$pixelGroupMap)
})
