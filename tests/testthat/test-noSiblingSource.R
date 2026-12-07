# The module loads and initialises with no biomass_yieldTablesWS3 folder in its module path

test_that("the module's helper functions load from its own R/ folder", {
  skip_if_not_installed("SpaDES.core")
  sim <- bwhSimInit()   # module path holds this module only
  modEnv <- sim$.mods$biomass_ws3Harvest
  for (fn in c("binSiteQuality", "devTypeTupleKey", "buildWs3Inventory"))
    expect_true(exists(fn, envir = modEnv, inherits = FALSE), info = fn)
})

test_that("init and the first plan run with no sibling biomass_yieldTablesWS3 folder", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3()
  mp <- bwhModulePath()
  expect_false(dir.exists(file.path(mp, "biomass_yieldTablesWS3")))
  sim <- bwhSimInit(modulePath = mp, params = list(.globals = list(ws3PeriodLength = 10L)))
  sim <- suppressMessages(SpaDES.core::spades(sim, events = "init"))
  expect_null(sim$.ws3fm)   # init builds no ws3 model; the first ws3Plan does
  run <- toyRun(end = 2011, modulePath = mp)
  expect_true(inherits(run$sim$.ws3fm, "python.builtin.object"))
})

test_that("the copy of binSiteQuality() matches integrationSchemas::binSiteQuality()", {
  ## site quality is part of the dev type key, so this module must bin it as the shared
  ## classification rule (integrationSchemas::classifyStandsLandR(), and the curve providers) does
  skip_if_not_installed("integrationSchemas")
  theirs <- integrationSchemas::binSiteQuality
  expect_identical(formals(binSiteQuality), formals(theirs))
  expect_identical(deparse(body(binSiteQuality)), deparse(body(theirs)))
})

test_that("the copy of devTypeTupleKey() matches biomass_yieldTablesWS3's", {
  ## the dev type key must stay the one biomass_yieldTablesWS3 names its curves with
  sibling <- file.path("..", "..", "..", "biomass_yieldTablesWS3", "R")
  skip_if_not(dir.exists(sibling), "sibling biomass_yieldTablesWS3 folder not present")
  theirs <- new.env()
  sys.source(file.path(sibling, "curveCache.R"), envir = theirs)
  expect_identical(deparse(devTypeTupleKey), deparse(theirs$devTypeTupleKey))
})
