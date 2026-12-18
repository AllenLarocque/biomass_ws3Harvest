## Init with LandR-like modules. SpaDES.core runs during simInit() the init of a module that has a
## declared input no module of the simulation creates and no producer edge left once dependency cycles
## are pruned, when spades.allowInitDuringSimInit is TRUE (as WS3_LandR sets it; SpaDES.core's default
## is FALSE), and its load order may place such a module earlier. This module declares four optional
## inputs no LandR module creates (standInventory, thlb, harvestConstraints, appliedDisturbances), so
## its init may run early. That is harmless because its init only checks parameters and schedules
## events: it reads no other module's objects and builds no Python object. The ws3 model is built at
## the first ws3Plan. The stubs stand for Biomass_borealDataPrep, Biomass_core and
## biomass_yieldTablesWS3.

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

## the names of the simList's objects that are Python objects, or hold one in a list
pythonObjects <- function(sim) {
  isPy <- function(x) inherits(x, "python.builtin.object") ||
    (is.list(x) && any(vapply(x, isPy, logical(1))))
  nms <- ls(SpaDES.core::envir(sim), all.names = TRUE)
  nms[vapply(nms, function(n) isPy(get(n, envir = SpaDES.core::envir(sim))), logical(1))]
}

## did this module's init run (during simInit, or since)?
initRan <- function(sim) {
  cd <- SpaDES.core::completed(sim)
  "biomass_ws3Harvest" %in% cd[cd$eventType == "init", ]$moduleName
}

for (allowEarly in c(FALSE, TRUE)) {
  test_that(paste0("allowInitDuringSimInit = ", allowEarly, ": simInit succeeds and init leaves no Python object"), {
    skip_if_not_installed("SpaDES.core")
    skip_if_no_ws3()   # the init checks that ws3 is available
    withr::local_options(spades.useRequire = FALSE, spades.allowInitDuringSimInit = allowEarly)
    sim <- landrLikeSimInit(landrLikeModulePath())
    expect_s4_class(sim, "simList")
    if (allowEarly)   # the inputs no module creates: the init runs during simInit
      expect_true(initRan(sim))
    if (!initRan(sim)) sim <- suppressMessages(SpaDES.core::spades(sim, events = "init"))
    expect_true(initRan(sim))
    expect_identical(pythonObjects(sim), character(0))
    expect_null(sim$.ws3fm)
    ev <- SpaDES.core::events(sim)
    ev <- ev[ev$moduleName == "biomass_ws3Harvest", ]
    expect_setequal(ev$eventType, c("ws3Plan", "harvest"))
    expect_identical(unique(ev$eventTime), 2011)
  })

  test_that(paste0("allowInitDuringSimInit = ", allowEarly, ": the first ws3Plan builds the model; cuts and schedule as the baseline"), {
    skip_if_not_installed("SpaDES.core")
    skip_if_no_ws3_105()
    withr::local_options(spades.allowInitDuringSimInit = allowEarly)
    ## made with the module at an earlier commit; see fixtures/make_defaultRun_base.R
    ref <- readRDS(file.path("fixtures", "defaultRun_base.rds"))
    run <- toyRun()
    expect_true(inherits(run$sim$.ws3fm, "python.builtin.object"))
    expect_identical(pythonObjects(run$sim), ".ws3fm")
    st <- toyRunState(run)
    expect_identical(st$cuts, ref$cuts)
    expect_identical(st$ws3HarvestSchedule$period, ref$ws3HarvestSchedule$period)
    expect_equal(st$ws3HarvestSchedule$vol_harvested, ref$ws3HarvestSchedule$vol_harvested,
                 tolerance = 1e-6)
    if (!allowEarly) {   # SpaDES defaults: the whole state, events included, as the baseline
      exact <- setdiff(names(ref), "ws3HarvestSchedule")
      expect_identical(st[exact], ref[exact])
    }
  })
}

test_that("init builds no ws3 model, even with ws3 available", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3()
  sim <- bwhSimInit(params = list(biomass_ws3Harvest = list(useThlb = TRUE, useHarvestConstraints = TRUE)))
  sim <- suppressMessages(SpaDES.core::spades(sim, events = "init"))
  expect_identical(pythonObjects(sim), character(0))
})

test_that("init stops when Python ws3 is not available, with the import message", {
  skip_if_not_installed("SpaDES.core")
  sim <- bwhSimInit()
  testthat::local_mocked_bindings(py_module_available = function(...) FALSE, .package = "reticulate")
  expect_error(suppressMessages(SpaDES.core::spades(sim, events = "init")),
               "biomass_ws3Harvest: cannot import Python 'ws3'. Run: pip install ws3", fixed = TRUE)
})

test_that("init stops when checking for ws3 errors, with the error in the message", {
  skip_if_not_installed("SpaDES.core")
  sim <- bwhSimInit()
  testthat::local_mocked_bindings(py_module_available = function(...) stop("no Python found"),
                                  .package = "reticulate")
  expect_error(suppressMessages(SpaDES.core::spades(sim, events = "init")),
               "cannot import Python 'ws3'.*no Python found")
})

test_that("the ws3 check at init imports nothing into the simList", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3()
  sim <- bwhSimInit()
  before <- ls(SpaDES.core::envir(sim), all.names = TRUE)
  sim <- suppressMessages(SpaDES.core::spades(sim, events = "init"))
  expect_identical(pythonObjects(sim), character(0))
  expect_null(sim$.ws3fm)
  after <- ls(SpaDES.core::envir(sim), all.names = TRUE)
  expect_identical(setdiff(grep("^\\._", after, value = TRUE, invert = TRUE), before), character(0))  # ._*: SpaDES's own
})

test_that("the declared inputs: the earlier six, disturbanceTable, and the seven optional ones", {
  skip_if_not_installed("SpaDES.core")
  md <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest", path = bwhModulePath())
  inp <- md$inputObjects
  expect_setequal(inp$objectName,
                  c("cohortData", "pixelGroupMap", "biomassMap", "species", "speciesEcoregion",
                    "ws3YieldCurves", "disturbanceTable",
                    "standInventory", "thlb", "harvestConstraints", "appliedDisturbances",
                    "yieldCurves", "regenCurveMap", "curveFallbacks"))
  opt <- c(standInventory = "useStandInventory", thlb = "useThlb", yieldCurves = "curveSource",
           regenCurveMap = "curveSource",
           curveFallbacks = "missingCurveAction",
           harvestConstraints = "useHarvestConstraints", appliedDisturbances = "writeDisturbanceTable")
  for (o in names(opt)) {
    d <- inp$desc[match(o, inp$objectName)]
    expect_match(d, "^Optional", info = o)
    expect_match(d, paste0("`", opt[[o]], "`"), fixed = TRUE, info = o)
    expect_true(is.na(inp$sourceURL[match(o, inp$objectName)]), info = o)
  }
  expect_true("disturbanceTable" %in% md$outputObjects$objectName)
})
