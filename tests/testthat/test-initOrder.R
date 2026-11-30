## Init order at the defaults. SpaDES runs during simInit the init of every module that has an input
## no module of the simulation creates and no input from another module left after its cycles are
## pruned (spades.allowInitDuringSimInit). This module creates cohortData and pixelGroupMap, which
## the LandR modules also expect, so all its module edges are pruned; one undeclared-by-anyone input
## was then enough to move its init ahead of the LandR modules' inits. The stub below stands for the
## LandR modules and biomass_yieldTablesWS3: it creates every input this module declares except
## disturbanceTable (which this module creates itself) and, like them, expects cohortData.

writeLandrStub <- function(modulePath) {
  dir.create(file.path(modulePath, "landrStub"), recursive = TRUE)
  writeLines(c(
    'defineModule(sim, list(',
    '  name = "landrStub", description = "test stub", keywords = "test",',
    '  authors = person("A", "B"), childModules = character(0), version = list(landrStub = "0.0.1"),',
    '  timeframe = as.POSIXlt(c(NA, NA)), timeunit = "year", citation = list(), documentation = list(),',
    '  reqdPkgs = list(), parameters = bindrows(defineParameter(".unused", "logical", FALSE, NA, NA, "")),',
    '  inputObjects = bindrows(expectsInput("cohortData", "data.table", "")),',
    '  outputObjects = bindrows(',
    '    createsOutput("cohortData", "data.table", ""), createsOutput("pixelGroupMap", "SpatRaster", ""),',
    '    createsOutput("biomassMap", "SpatRaster", ""), createsOutput("species", "data.table", ""),',
    '    createsOutput("speciesEcoregion", "data.table", ""), createsOutput("ws3YieldCurves", "list", ""))',
    '))',
    'doEvent.landrStub <- function(sim, eventTime, eventType) invisible(sim)'),
    file.path(modulePath, "landrStub", "landrStub.R"))
}

test_that("with LandR-like modules, no input is left unresolved, so the init is not run early", {
  skip_if_not_installed("SpaDES.core")
  mp <- bwhModulePath()
  writeLandrStub(mp)
  withr::local_options(spades.useRequire = FALSE, spades.moduleCodeChecks = FALSE,
                       spades.dotInputObjects = FALSE)
  sim <- suppressMessages(SpaDES.core::simInit(
    times = list(start = 2011, end = 2011), modules = c("landrStub", "biomass_ws3Harvest"),
    paths = list(modulePath = mp, outputPath = tempfile("bwhOut"), inputPath = tempfile("bwhIn"),
                 cachePath = tempfile("bwhCache"))))
  ## the same edge list and test as SpaDES.core's resolveDepsRunInitIfPoss()
  el <- SpaDES.core:::.depsPruneEdges(SpaDES.core::depsEdgeList(sim, FALSE))
  unresolved <- el[el$from == "_INPUT_" & el$to == "biomass_ws3Harvest", ]$objName
  expect_identical(unresolved, character(0))
  canSafelyRunInit <- setdiff(unique(el[el$from == "_INPUT_", ]$to), unique(el[el$from != "_INPUT_", ]$to))
  expect_false("biomass_ws3Harvest" %in% canSafelyRunInit)
})

test_that("the declared inputs are those of the earlier versions plus disturbanceTable, which it creates", {
  skip_if_not_installed("SpaDES.core")
  md <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest", path = bwhModulePath())
  expect_setequal(md$inputObjects$objectName,
                  c("cohortData", "pixelGroupMap", "biomassMap", "species", "speciesEcoregion",
                    "ws3YieldCurves", "disturbanceTable"))
  expect_true("disturbanceTable" %in% md$outputObjects$objectName)
})
