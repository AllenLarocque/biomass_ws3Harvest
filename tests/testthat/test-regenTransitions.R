# regenCurveMap: with curveSource = "yieldCurves", a clear-cut stand of a mapped curve regenerates
# onto another curve of `yieldCurves` (its regenCurveID) instead of returning to its own at age 0.
# Toy landscape of helper-toyRun.R: curves A = "Pice_gla|high|E1" (pixel groups 2 and 4, aged 80
# and 100: the plan cuts some in period 1) and "Pice_mar|high|E1" (pixel groups 1 and 3), plus
# R = "Regen", which no stand uses. ws3 holds an area cut in period t at age 0 of period t.

regenA   <- "Pice_gla|high|E1"
regenOther <- "Pice_mar|high|E1"
regenR   <- "Regen"
regenRKey <- "Regen|_|_"

## the toy's curves plus R (a faster-growing curve no stand uses)
regenCurves <- function() {
  L <- toyLandscape()
  r <- L$ws3YieldCurves[[regenA]]
  r$vol_m3ha <- r$vol_m3ha * 1.5
  c(L$ws3YieldCurves, stats::setNames(list(r), regenR))
}
regenMap <- function(curveID = regenA, regenCurveID = regenR)
  data.table(curveID = curveID, regenCurveID = regenCurveID)

## area of development type `key` ("a|b|c[|zone]") at ws3 age `age` in `period` (-1 when it does not exist)
dtArea <- function(fm, key, period, age) reticulate::py_to_r(reticulate::py_eval(
  "lambda fm, k, p, a: float(fm.dt(tuple(k.split('|'))).area(int(p), int(a))) if tuple(k.split('|')) in fm.dtypes else -1.0")(
    fm, key, as.integer(period), as.integer(age)))
## TRUE when development type `key` exists and holds a 'vol' curve
dtHasCurve <- function(fm, key) reticulate::py_to_r(reticulate::py_eval(
  "lambda fm, k: tuple(k.split('|')) in fm.dtypes and 'vol' in fm.dt(tuple(k.split('|'))).ycomps()")(fm, key))
## the target masks of development type `key`'s clearcut transitions (one string per entry)
cutTargets <- function(fm, key) unique(unlist(reticulate::py_to_r(reticulate::py_eval(
  "lambda fm, k: ['|'.join(v[0][0]) for (a, x), v in fm.dt(tuple(k.split('|'))).transitions.items() if a == 'clearcut']")(
    fm, key))))

## ── helpers: no ws3 needed ──────────────────────────────────────────────────

test_that("regenTargets() checks the map against the curves and gives the target IDs", {
  curves <- regenCurves()
  expect_identical(regenTargets(NULL, curves), character())
  expect_identical(regenTargets(regenMap()[0], curves), character())
  expect_identical(regenTargets(regenMap(), curves), regenR)
  ## two sources onto one target: the target once
  two <- regenMap(c(regenA, regenOther), c(regenR, regenR))
  expect_identical(regenTargets(two, curves), regenR)
  ## a regenCurveID not in yieldCurves stops, naming it
  expect_error(regenTargets(regenMap(regenCurveID = "Nowhere"), curves),
               "regenCurveMap: regenCurveID\\(s\\) not in yieldCurves: Nowhere")
  ## so does a curveID not in yieldCurves
  expect_error(regenTargets(regenMap(curveID = "Pice_gla|low|E1"), curves),
               "regenCurveMap: curveID\\(s\\) not in yieldCurves: Pice_gla\\|low\\|E1")
  ## one row per curveID; both columns; no NA
  expect_error(regenTargets(regenMap(c(regenA, regenA), c(regenR, regenOther)), curves),
               "more than one row for curveID\\(s\\) Pice_gla\\|high\\|E1")
  expect_error(regenTargets(regenMap()[, -"regenCurveID"], curves), "columns curveID and regenCurveID")
  expect_error(regenTargets(list(1), curves), "columns curveID and regenCurveID")
  expect_error(regenTargets(regenMap(regenCurveID = NA_character_), curves), "NA")
  ## a target ID ws3 cannot hold stops (even when the table has it)
  bad <- c(curves, list(`cutNotRegenerated` = curves[[1]]))
  expect_error(regenTargets(regenMap(regenCurveID = "cutNotRegenerated"), bad), "reserved")
})

test_that("regenCurveMap is declared as an optional input", {
  skip_if_not_installed("SpaDES.core")
  md <- SpaDES.core::moduleMetadata(module = "biomass_ws3Harvest", path = bwhModulePath())
  inp <- md$inputObjects
  expect_true("regenCurveMap" %in% inp$objectName)
  expect_match(inp$desc[match("regenCurveMap", inp$objectName)], "^Optional.*\"yieldCurves\"")
})

## ── module runs ─────────────────────────────────────────────────────────────

test_that("defaults: a regenCurveMap is not read on the default path; the plan is the snapshot's", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  ref <- readRDS(file.path("fixtures", "defaultRun_base.rds"))
  for (obj in list(list(), list(regenCurveMap = regenMap()))) {
    st <- toyRunState(toyRun(objects = obj))
    exact <- setdiff(names(ref), "ws3HarvestSchedule")
    expect_identical(st[exact], ref[exact])
    expect_equal(st$ws3HarvestSchedule$vol_harvested, ref$ws3HarvestSchedule$vol_harvested,
                 tolerance = 1e-6)
  }
})

test_that("yieldCurves: no map, or a map onto the curves' own IDs, gives the plan of ws3YieldCurves", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  prm <- list(writeDisturbanceTable = TRUE)
  ref <- ycRun(prm)
  for (obj in list(list(), list(regenCurveMap = regenMap(names(L$ws3YieldCurves), names(L$ws3YieldCurves))))) {
    run <- ycRun(c(prm, list(curveSource = "yieldCurves")),
                 objects = c(list(yieldCurves = ycTable(L$ws3YieldCurves)), obj))
    expect_identical(toyRunState(run), toyRunState(ref))
    expect_identical(run$sim$disturbanceTable, ref$sim$disturbanceTable)
  }
})

test_that("with the map, the cut area of A regenerates in R's development type at age 0, not A's", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- ycRun(list(curveSource = "yieldCurves"),
               objects = list(yieldCurves = ycTable(regenCurves()), regenCurveMap = regenMap()), end = 2020)
  fm <- run$sim$.ws3fm
  ## R has no stand and is still a development type with its curve
  expect_true(dtHasCurve(fm, regenRKey))
  expect_equal(modelVol(fm, regenRKey, 100), 1.5 * modelVol(fm, regenA, 100))
  ## A's clearcut goes to R (every age's entry, kept in the zone-less key), the other curve's to itself
  expect_identical(cutTargets(fm, regenA), "Regen|_|_")
  expect_identical(cutTargets(fm, regenOther), "?|?|?")
  expect_identical(cutTargets(fm, regenRKey), "?|?|?")
  ## A was cut in period 1 ...
  expect_gt(length(unlist(run$cuts[as.character(2011:2020)])), 0)
  cutA <- reticulate::py_to_r(reticulate::py_eval(
    "lambda fm: sum(sum(v[0] for v in d.values()) for k, d in fm.applied_actions[1]['clearcut'].items() if k[0] == 'Pice_gla')")(fm))
  expect_gt(cutA, 0)
  ## ... and that area is in R at age 0 in period 1, none in A; in period 2 it has grown on R
  expect_equal(dtArea(fm, regenRKey, 1, 0), cutA, tolerance = 1e-9)
  expect_equal(dtArea(fm, regenA, 1, 0), 0)
  expect_equal(dtArea(fm, regenRKey, 2, 10), cutA, tolerance = 1e-9)
})

test_that("with zones, R is created with its curve in every zone combination, and A's cut keeps its zone", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  L <- toyLandscape()
  v <- rep(NA_real_, 100); v[76:85] <- 1   # zone z: part of pixel group 4 (aged 100, cut in period 1)
  hc <- list(zones = terra::setValues(terra::rast(L$pixelGroupMap), v),
             rules = data.table(ruleID = "z:min", zoneLayer = "z", type = "minAge", minAge = 40,
                                maxShare = NA_real_, belowAge = NA_real_, rotationAge = NA_real_))
  names(hc$zones) <- "z"
  run <- ycRun(list(curveSource = "yieldCurves", useHarvestConstraints = TRUE),
               objects = list(yieldCurves = ycTable(regenCurves()), regenCurveMap = regenMap(),
                              harvestConstraints = hc), end = 2020)
  fm <- run$sim$.ws3fm
  for (z in c("none", "z")) {
    expect_true(dtHasCurve(fm, paste(regenRKey, z, sep = "|")))
    expect_identical(cutTargets(fm, paste(regenA, z, sep = "|")), "Regen|_|_|?")
  }
  cut <- reticulate::py_to_r(reticulate::py_eval(
    "lambda fm: {k[3]: sum(v[0] for v in d.values()) for k, d in fm.applied_actions[1]['clearcut'].items() if k[0] == 'Pice_gla'}")(fm))
  expect_setequal(names(cut), c("none", "z"))   # A is cut in both zone combinations
  expect_true(all(unlist(cut) > 0))
  for (z in names(cut)) {
    expect_equal(dtArea(fm, paste(regenRKey, z, sep = "|"), 1, 0), cut[[z]], tolerance = 1e-9)
    expect_equal(dtArea(fm, paste(regenA, z, sep = "|"), 1, 0), 0)
  }
})

test_that("over a longer horizon the map changes the plan: more volume, and R itself is cut later", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  prm <- list(curveSource = "yieldCurves", ws3Horizon = 8L)
  objs <- list(yieldCurves = ycTable(regenCurves()))
  ref <- ycRun(prm, objects = objs, end = 2020)
  run <- ycRun(prm, objects = c(objs, list(regenCurveMap = regenMap())), end = 2020)
  volRef <- ref$sim$ws3HarvestSchedule$vol_harvested
  vol    <- run$sim$ws3HarvestSchedule$vol_harvested
  expect_length(vol, 8L)
  ## the regenerated area grows on R's faster curve: the even-flow plan harvests more in every period
  expect_gt(vol[1], volRef[1])
  expect_true(all(vol > volRef))
  ## R's development type, which no stand started in, is itself clear-cut in a later period
  cutR <- unlist(reticulate::py_to_r(reticulate::py_eval(
    "lambda fm: [sum(sum(v[0] for v in d.values()) for k, d in fm.applied_actions[t]['clearcut'].items() if k[0] == 'Regen') for t in fm.periods]")(run$sim$.ws3fm)))
  expect_equal(cutR[1], 0)
  expect_gt(sum(cutR[-1]), 0)
})

test_that("a map removed at a later plan sends A's cut back to A", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  run <- ycRun(list(curveSource = "yieldCurves"),
               objects = list(yieldCurves = ycTable(regenCurves()), regenCurveMap = regenMap()),
               between = function(sim) {
                 sim$standInventory <- ycInventory(sim$cohortData, sim$pixelGroupMap, 2021)
                 sim$regenCurveMap <- NULL
                 sim
               })
  expect_identical(cutTargets(run$sim$.ws3fm, regenA), "?|?|?")
})

test_that("a map row whose regenCurveID is not in yieldCurves stops the plan, naming it", {
  skip_if_not_installed("SpaDES.core")
  skip_if_no_ws3_105()
  expect_error(ycRun(list(curveSource = "yieldCurves"),
                     objects = list(yieldCurves = ycTable(regenCurves()),
                                    regenCurveMap = regenMap(regenCurveID = "Nowhere")), end = 2011),
               "year 2011: regenCurveMap: regenCurveID\\(s\\) not in yieldCurves: Nowhere")
})
