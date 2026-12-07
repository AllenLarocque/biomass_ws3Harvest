# helper-toyRun.R: a short planning-and-harvest run of this module on a toy landscape
#
# 100 cells of 1 ha in 4 pixel groups (25 cells each; oldest cohorts 60, 80, 30, 100 years), two
# development types with yield curves, ws3Plan at the start and every 10 years, harvest yearly.
# No growth module: between events only this module changes cohortData and pixelGroupMap.

toyLandscape <- function() {
  pgm <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 1000, ymin = 0, ymax = 1000,
                     crs = "EPSG:3005")
  pgm <- terra::setValues(pgm, rep(1:4, each = 25))
  cohortData <- data.table::data.table(
    pixelGroup = 1:4, speciesCode = c("Pice_mar", "Pice_gla", "Pice_mar", "Pice_gla"),
    ecoregionGroup = "E1", age = c(60L, 80L, 30L, 100L), B = 5000L)
  speciesEcoregion <- data.table::data.table(speciesCode = c("Pice_mar", "Pice_gla"),
                                             ecoregionGroup = "E1", maxANPP = 100)
  curve <- function(m) data.table::data.table(
    age = seq(0L, 300L, 10L), vol_m3ha = m * pmin(300, pmax(0, (seq(0, 300, 10) - 20) * 3)))
  list(cohortData = cohortData, pixelGroupMap = pgm, speciesEcoregion = speciesEcoregion,
       ws3YieldCurves = list("Pice_mar|high|E1" = curve(1), "Pice_gla|high|E1" = curve(1.2)))
}

## Run the module from 2011 to `end`. `moduleParams` are added to the module's parameters,
## `objects` to (or in place of) the toy objects. With `pauseAt` and `between`, the run stops after
## year `pauseAt`, `between(sim)` returns the simList to continue with, and the run goes on to `end`.
## Returns list(sim, outputPath, cuts, skipMessages, warnings, messages): cuts are the cells of each year's
## clearcut_<year>.tif; skipMessages the module's "planned cell(s) skipped" messages; warnings every
## warning the run gave; messages every message (not shown). A run that finishes expects no warning
## except those matching the regular expression `allowWarnings`. `outputPath` is the run's output
## folder (a new temporary one by default), so a test can read it after a run that stops.
toyRun <- function(moduleParams = list(), params = list(), objects = list(), end = 2021,
                   modulePath = bwhModulePath(), pauseAt = NULL, between = NULL,
                   allowWarnings = NULL, outputPath = tempfile("bwhOut")) {
  withr::local_options(spades.useRequire = FALSE, spades.moduleCodeChecks = FALSE)
  params$biomass_ws3Harvest <- modifyList(list(ws3Horizon = 2L, ws3BaseYear = 2011L), moduleParams)
  objs <- toyLandscape()
  objs[names(objects)] <- objects   # whole objects replaced, not merged element by element
  out <- outputPath
  skipMessages <- character()
  msgs <- character()
  warns <- character()
  collect <- function(expr) withCallingHandlers(expr,
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      if (grepl("planned cell\\(s\\) skipped", conditionMessage(m)))
        skipMessages <<- c(skipMessages, sub("^.*(biomass_ws3Harvest: year)", "\\1",
                                             trimws(conditionMessage(m))))   # drop SpaDES's prefix
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  sim <- collect(SpaDES.core::simInit(
    times = list(start = 2011, end = if (is.null(pauseAt)) end else pauseAt),
    modules = "biomass_ws3Harvest", params = params, objects = objs,
    paths = list(modulePath = modulePath, outputPath = out,
                 inputPath = tempfile("bwhIn"), cachePath = tempfile("bwhCache"))
  ))
  reticulate::py_run_string("import numpy as _np, random as _r; _np.random.seed(1); _r.seed(1)")
  sim <- collect(SpaDES.core::spades(sim))
  if (!is.null(pauseAt)) {
    if (!is.null(between)) sim <- between(sim)
    SpaDES.core::end(sim) <- end
    sim <- collect(SpaDES.core::spades(sim))
  }
  cuts <- lapply(setNames(2011:end, 2011:end), function(y) {
    f <- file.path(out, "harvest", sprintf("clearcut_%d.tif", y))
    if (file.exists(f)) which(terra::values(terra::rast(f), mat = FALSE) %in% 1) else integer()
  })
  unexpected <- if (is.null(allowWarnings)) warns else warns[!grepl(allowWarnings, warns)]
  testthat::expect_identical(unexpected, character(), label = "unexpected warnings of the toy run")
  list(sim = sim, outputPath = out, cuts = cuts, skipMessages = skipMessages, warnings = warns,
       messages = msgs)
}

## What a default run leaves: the objects the module changes, and the harvest rasters
toyRunState <- function(run) {
  sim <- run$sim
  list(cohortData = as.data.frame(sim$cohortData),
       pixelGroupMap = terra::values(sim$pixelGroupMap, mat = FALSE),
       rstCurrentHarvest = if (is.null(sim$rstCurrentHarvest)) NULL else
         terra::values(sim$rstCurrentHarvest, mat = FALSE),
       ws3HarvestSchedule = data.frame(period = as.integer(sim$ws3HarvestSchedule$period),
                                       vol_harvested = as.numeric(sim$ws3HarvestSchedule$vol_harvested)),
       cuts = run$cuts,
       events = as.data.frame(SpaDES.core::completed(sim))[, c("eventTime", "moduleName",
                                                               "eventType", "eventPriority")])
}
