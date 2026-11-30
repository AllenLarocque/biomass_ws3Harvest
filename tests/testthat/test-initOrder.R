## Init order with LandR-like modules. SpaDES.core runs during simInit() the init of a module that has
## a declared input no module of the simulation creates and no producer edge left once dependency
## cycles are pruned (with spades.allowInitDuringSimInit = TRUE, as WS3_LandR sets it); its topological
## load order also places such a module earlier. This module creates cohortData and pixelGroupMap, which
## the LandR modules also expect, so all its producer edges are pruned. Its event-time inputs
## (standInventory, thlb, harvestConstraints, appliedDisturbances) are therefore not declared, and the
## init sequence is that of the versions before they were added. The stubs stand for
## Biomass_borealDataPrep, Biomass_core and biomass_yieldTablesWS3.

writeStub <- function(modulePath, name, inputs, outputs) {
  dir.create(file.path(modulePath, name), recursive = TRUE, showWarnings = FALSE)
  io <- function(fn, objs) paste0(fn, '("', names(objs), '", "', objs, '", "")', collapse = ", ")
  writeLines(c(
    'defineModule(sim, list(',
    sprintf('  name = "%s", description = "test stub", keywords = "test",', name),
    sprintf('  authors = person("A", "B"), childModules = character(0), version = list(%s = "0.0.1"),', name),
    '  timeframe = as.POSIXlt(c(NA, NA)), timeunit = "year", citation = list(), documentation = list(),',
    '  reqdPkgs = list(), parameters = bindrows(defineParameter(".unused", "logical", FALSE, NA, NA, "")),',
    sprintf('  inputObjects = bindrows(%s),', io("expectsInput", inputs)),
    sprintf('  outputObjects = bindrows(%s)', io("createsOutput", outputs)),
    '))',
    sprintf('doEvent.%s <- function(sim, eventTime, eventType) invisible(sim)', name)),
    file.path(modulePath, name, paste0(name, ".R")))
}

## this module plus a data-prep, a growth and a yield stub, each in a dependency cycle with it
landrLikeModulePath <- function() {
  mp <- bwhModulePath()
  writeStub(mp, "dataPrepStub", c(studyArea = "sf", cohortData = "data.table"),
            c(cohortData = "data.table", pixelGroupMap = "SpatRaster", biomassMap = "SpatRaster",
              species = "data.table", speciesEcoregion = "data.table"))
  writeStub(mp, "coreStub", c(cohortData = "data.table", pixelGroupMap = "SpatRaster", studyArea = "sf"),
            c(cohortData = "data.table", pixelGroupMap = "SpatRaster"))
  writeStub(mp, "yieldStub", c(cohortData = "data.table", species = "data.table"), c(ws3YieldCurves = "list"))
  mp
}

landrLikeSimInit <- function(modulePath) {
  suppressMessages(SpaDES.core::simInit(
    times = list(start = 2011, end = 2011),
    modules = c("dataPrepStub", "coreStub", "yieldStub", "biomass_ws3Harvest"),
    paths = list(modulePath = modulePath, outputPath = tempfile("bwhOut"), inputPath = tempfile("bwhIn"),
                 cachePath = tempfile("bwhCache"))))
}

## the module inits in the order they ran (during simInit) and then are queued
initSequence <- function(sim) {
  cd <- SpaDES.core::completed(sim)
  ev <- SpaDES.core::events(sim)
  ran <- cd[cd$eventType == "init", ]$moduleName
  queued <- ev[ev$eventType == "init", ]$moduleName
  setdiff(c(ran, queued), c("checkpoint", "save", "progress", "load"))
}

## recorded with this fixture and the module at 850213e (before the event-time inputs were added),
## with the options below; ad441cb gave dataPrepStub, coreStub, biomass_ws3Harvest, yieldStub,
## running this module's init during simInit when allowed
oldSequence <- c("dataPrepStub", "coreStub", "yieldStub", "biomass_ws3Harvest")

test_that("SpaDES options at their defaults: the init sequence is that of earlier versions", {
  skip_if_not_installed("SpaDES.core")
  withr::local_options(spades.useRequire = FALSE)  # no package installation in tests
  sim <- landrLikeSimInit(landrLikeModulePath())
  cd <- SpaDES.core::completed(sim)
  expect_false("biomass_ws3Harvest" %in% cd[cd$eventType == "init", ]$moduleName)
  expect_identical(initSequence(sim), oldSequence)
})

test_that("with spades.allowInitDuringSimInit (as WS3_LandR): the init is not run during simInit", {
  skip_if_not_installed("SpaDES.core")
  withr::local_options(spades.useRequire = FALSE, spades.allowInitDuringSimInit = TRUE)
  sim <- landrLikeSimInit(landrLikeModulePath())
  cd <- SpaDES.core::completed(sim)
  expect_true(all(c("dataPrepStub", "coreStub") %in% cd[cd$eventType == "init", ]$moduleName))  # the rule is active
  expect_false("biomass_ws3Harvest" %in% cd[cd$eventType == "init", ]$moduleName)
  expect_identical(initSequence(sim), oldSequence)
})

test_that("diagnostic: no declared input of this module is left unresolved in that fixture", {
  skip_if_not_installed("SpaDES.core")
  ## .depsPruneEdges is internal to SpaDES.core: skip this diagnostic if it is gone or renamed
  pruneEdges <- tryCatch(utils::getFromNamespace(".depsPruneEdges", "SpaDES.core"), error = function(e) NULL)
  skip_if(!is.function(pruneEdges), "SpaDES.core has no internal .depsPruneEdges")
  withr::local_options(spades.useRequire = FALSE, spades.dotInputObjects = FALSE)
  sim <- landrLikeSimInit(landrLikeModulePath())
  ## the edge list SpaDES.core's resolveDepsRunInitIfPoss() uses
  el <- pruneEdges(SpaDES.core::depsEdgeList(sim, FALSE))
  expect_identical(el[el$from == "_INPUT_" & el$to == "biomass_ws3Harvest", ]$objName, character(0))
})

test_that("the declared inputs are those of the earlier versions plus disturbanceTable, which it creates", {
  skip_if_not_installed("SpaDES.core")
  md <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest", path = bwhModulePath())
  expect_setequal(md$inputObjects$objectName,
                  c("cohortData", "pixelGroupMap", "biomassMap", "species", "speciesEcoregion",
                    "ws3YieldCurves", "disturbanceTable"))
  expect_true("disturbanceTable" %in% md$outputObjects$objectName)
})
