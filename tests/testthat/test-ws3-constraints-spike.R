# Harvest-constraint rules enforced inside ws3 (toy model in helper-ws3.R):
# noHarvest and minimum ages through operability on a zone-combination theme, the young-area
# share through a coefficient function and cgen_data upper bounds.

# ── ws3ZoneThemes (no ws3 needed) ─────────────────────────────────────────────

test_that("ws3ZoneThemes gives one theme value per combination of zones", {
  st  <- toyStands()
  out <- ws3ZoneThemes(st, zones = st[, .(A, B)])
  expect_equal(out$zoneCombo, c("A", "A", "B", "B", "A+B", "none"))
  expect_false("zoneCombo" %in% names(st))   # input not modified
})

test_that("ws3ZoneThemes reads zone layers of a SpatRaster at each stand's pixelIndex", {
  r <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 2, ymin = 0, ymax = 2, nlyrs = 2,
                   crs = "EPSG:3005")
  names(r) <- c("A", "B")
  terra::values(r) <- cbind(c(1, NA, 1, NA), c(NA, 1, 1, NA))
  st  <- data.table(pixelIndex = 1:4)
  expect_equal(ws3ZoneThemes(st, zones = r)$zoneCombo, c("A", "B", "A+B", "none"))
})

test_that("ws3ZoneThemes refuses zone names that cannot be decoded", {
  st <- data.table(pixelIndex = 1L)
  expect_error(ws3ZoneThemes(st, zones = data.table(`a+b` = TRUE)), "\\+")
  expect_error(ws3ZoneThemes(st, zones = data.table(none = TRUE)), "none")
  expect_identical(ws3ZoneThemes(st, zones = data.table(`a~b` = TRUE))$zoneCombo, "a~b")   # '~' is allowed
})

# ── the four rule types on the toy model ──────────────────────────────────────

test_that("(a) noHarvest: no area of zone A is harvested", {
  skip_if_no_ws3_105()
  free <- toySolve(toyRules())
  expect_gt(sum(zoneHarvest(free$schedule, "A")), 0)          # control: A is cut when allowed

  res <- toySolve(toyRules(list(zoneLayer = "A", type = "noHarvest")))
  expect_equal(res$status, "optimal")
  expect_equal(zoneHarvest(res$schedule, "A"), c(0, 0, 0))     # includes the stand in A and B
  expect_gt(sum(zoneHarvest(res$schedule, "B")), 0)
})

test_that("(b) minAge: no stand in B is cut younger than 60", {
  skip_if_no_ws3_105()
  free <- toySolve(toyRules())
  inB <- function(s) grepl("(^|\\+)B($|\\+)", s$zoneCombo)
  expect_true(any(free$schedule[inB(free$schedule)]$age < 60))  # control: B is cut young

  res <- toySolve(toyRules(list(zoneLayer = "B", type = "minAge", minAge = 60)))
  expect_equal(res$status, "optimal")
  cutB <- res$schedule[inB(res$schedule)]
  expect_gt(nrow(cutB), 0)
  expect_true(all(cutB$age >= 60))
})

test_that("(c) a stand in A (minAge 40) and B (minAge 60) is not cut younger than 60", {
  skip_if_no_ws3_105()
  res <- toySolve(toyRules(list(zoneLayer = "A", type = "minAge", minAge = 40),
                           list(zoneLayer = "B", type = "minAge", minAge = 60)))
  expect_equal(res$status, "optimal")
  both <- res$schedule[zoneCombo == "A+B"]
  expect_gt(nrow(both), 0)
  expect_true(all(both$age >= 60))
  ## A's own stand of age 50 is still cut at 50: the 60 applies to the overlap only
  expect_true(any(res$schedule[zoneCombo == "A"]$age == 50))
})

test_that("(d) maxShareBelowAge: B's area younger than 20 stays within 25 % in every period", {
  skip_if_no_ws3_105()
  free <- toySolve(toyRules())
  expect_gt(max(free$young$young), 0.25 * 300)                 # control: unconstrained exceeds it

  res <- toySolve(toyRules(list(zoneLayer = "B", type = "maxShareBelowAge",
                                maxShare = 0.25, belowAge = 20)))
  expect_equal(res$status, "optimal")
  expect_equal(res$young$period, 1:3)
  expect_true(all(res$young$young <= 0.25 * 300 + 1e-6))
  expect_gt(sum(zoneHarvest(res$schedule, "B")), 0)            # B is still harvested, within the limit
})

test_that("(e) a zone over the limit at period 1 gets no harvest then; the plan stays feasible", {
  skip_if_no_ws3_105()
  st <- toyStands()
  st[standID == 4L, age := 0L]   # 100 of B's 300 ha younger than 20: 33 % > 25 %
  rules <- toyRules(list(zoneLayer = "B", type = "maxShareBelowAge", maxShare = 0.25, belowAge = 20))
  expect_message(res <- toySolve(rules, stands = st), "zone B is over its young-area limit.*1, 2")
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 1L), "B")
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 2L), "B")      # the young stand is 10 in period 2
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 3L), character(0))
  expect_equal(res$status, "optimal")
  hB <- zoneHarvest(res$schedule, "B")
  expect_equal(hB[1:2], c(0, 0))
  expect_gt(hB[3], 0)                                          # harvested once reopened
  expect_gt(zoneHarvest(res$schedule, "A")[1], 0)             # A is still harvested in period 1
  expect_true(res$young[period == 3L]$young <= 0.25 * 300 + 1e-6)  # the limit is back in period 3
})

test_that("(f) rotation 80 on A behaves like a minimum operable age of 80", {
  skip_if_no_ws3_105()
  rot <- toySolve(toyRules(list(zoneLayer = "A", type = "rotation", rotationAge = 80)))
  mna <- toySolve(toyRules(list(zoneLayer = "A", type = "minAge", minAge = 80)))
  expect_equal(rot$status, "optimal")
  inA <- grepl("(^|\\+)A($|\\+)", rot$schedule$zoneCombo)
  expect_gt(sum(inA), 0)
  expect_true(all(rot$schedule$age[inA] >= 80))
  data.table::setorder(rot$schedule, period, dev, zoneCombo, age)
  data.table::setorder(mna$schedule, period, dev, zoneCombo, age)
  expect_equal(rot$schedule, mna$schedule)
})

test_that("minimum ages are rounded up to the next age class", {
  skip_if_no_ws3_105()
  res <- toySolve(toyRules(list(zoneLayer = "B", type = "minAge", minAge = 55)))
  cutB <- res$schedule[grepl("B", zoneCombo)]
  expect_gt(nrow(cutB), 0)
  expect_true(all(cutB$age >= 60))   # class 50 holds ages 50-59, some younger than 55
})

test_that("passing period only filters the report: over-limit zones are found over the whole horizon", {
  skip_if_no_ws3_105()
  st <- toyStands()
  st[standID == 4L, age := 0L]   # B over its limit in periods 1 and 2
  rules <- toyRules(list(zoneLayer = "B", type = "maxShareBelowAge", maxShare = 0.25, belowAge = 20))
  res <- suppressMessages(toySolve(rules, stands = st, period = 1L))
  expect_equal(res$status, "optimal")
  expect_equal(res$cons$overLimit$period, 1L)                  # reported for period 1 only
  expect_equal(res$cons$operability[zoneCombo == "B"]$closedPeriods, "1,2")  # closed in both
  expect_equal(zoneHarvest(res$schedule, "B")[1:2], c(0, 0))
})

test_that("minAge and rotationAge are read only from rules of their own type", {
  skip_if_no_ws3_105()
  ## a share rule carrying a stray minAge must not raise B's minimum age
  rules <- toyRules(list(zoneLayer = "B", type = "maxShareBelowAge", maxShare = 1, belowAge = 20,
                         minAge = 90, rotationAge = 120))
  res <- toySolve(rules)
  expect_equal(res$cons$operability[zoneCombo == "B"]$minAge, 30)
  expect_true(any(res$schedule[zoneCombo == "B"]$age < 90))
})

test_that("a minimum age above the model's maximum age makes the zone unharvestable, not the solve fail", {
  skip_if_no_ws3_105()
  rules <- toyRules(list(zoneLayer = "A", type = "rotation", rotationAge = 500))  # toy max_age is 200
  expect_message(res <- toySolve(rules), "above the model's maximum age")
  expect_equal(res$status, "optimal")
  expect_equal(zoneHarvest(res$schedule, "A"), c(0, 0, 0))
  expect_gt(sum(zoneHarvest(res$schedule, "B")), 0)
})

test_that("a rule zone with no stand in the model is reported", {
  skip_if_no_ws3_105()
  expect_message(toySolve(toyRules(list(zoneLayer = "C", type = "noHarvest"))), "zone C has no stand")
})

test_that("ws3ZoneThemes refuses more than 30 zone layers", {
  zs <- as.data.table(setNames(as.list(rep(TRUE, 31)), paste0("z", 1:31)))
  expect_error(ws3ZoneThemes(data.table(pixelIndex = 1L), zones = zs), "at most 30")
})

test_that("a rule zone whose development types hold no area is reported", {
  skip_if_no_ws3_105()
  st <- toyStands()[, C := FALSE]
  st <- rbind(st, data.table(standID = 7L, dev = "d1", age = 50L, area_ha = 0, A = FALSE, B = FALSE, C = TRUE))
  expect_message(toySolve(toyRules(list(zoneLayer = "C", type = "noHarvest")), stands = st),
                 "zone C has no stand")
})

test_that("a minimum age above the maximum age is reported once per zone", {
  skip_if_no_ws3_105()
  msgs <- testthat::capture_messages(
    toySolve(toyRules(list(zoneLayer = "B", type = "minAge", minAge = 500))))  # combinations B and A+B
  expect_equal(sum(grepl("above the model's maximum age", msgs)), 1L)
})

test_that("zoneAreas without a share-rule zone stops with a clear message", {
  skip_if_no_ws3_105()
  rules <- toyRules(list(zoneLayer = "B", type = "maxShareBelowAge", maxShare = 0.25, belowAge = 20))
  expect_error(toySolve(rules, zoneAreas = c(A = 300)), "zoneAreas has no area for share-rule zone\\(s\\): B")
})

# ── young clock: stands younger by time since disturbance than by age ─────────

test_that("ws3YoungTheme appends a positive offset to the zone combination; ws3ComboZones reads the zones", {
  expect_identical(ws3YoungTheme(c("A", "A+B", "none", "B"), c(0L, 30L, 10L, NA)),
                   c("A", "A+B~30", "none~10", "B"))
  expect_identical(ws3YoungTheme(character(0), integer(0)), character(0))
  expect_identical(ws3ComboZones(c("A", "A+B~30", "none~10"), youngClock = TRUE),
                   list("A", c("A", "B"), character(0)))
  ## without the young clock, '~' is part of the zone name
  expect_identical(ws3ComboZones(c("riparian~east+B", "z~5")), list(c("riparian~east", "B"), "z~5"))
})

test_that("youngClockOffset: age class minus the age class of min(age, years since disturbance)", {
  ## cohort age 30, disturbed 5 years ago: young clock 0, offset 30 (10-year classes)
  expect_identical(youngClockOffset(c(30, 30, 30, 30, 45, 0), c(5L, NA, 30L, 200L, 15L, 0L), 10L),
                   c(30L, 0L, 0L, 0L, 30L, 0L))
  expect_identical(youngClockOffset(c(30, 30), c(5L, 25L), 5L), c(25L, 5L))
  expect_error(youngClockOffset(30, -1L, 10L), "negative")
})

test_that("a stand aged 70 with a young clock of 0 counts as young in the over-limit check", {
  skip_if_no_ws3_105()
  rules <- toyRules(list(zoneLayer = "B", type = "maxShareBelowAge", maxShare = 0.25, belowAge = 20))
  ctrl <- toySolve(rules)
  expect_equal(ws3ZonesOverLimit(ctrl$fm, rules, 1L), character(0))   # by age, B is not over
  st <- toyStands()
  st[, youngOffset := 0L][standID == 3L, youngOffset := 70L]   # stand 3 (B, age 70): disturbed < 10 years ago
  expect_message(res <- toySolve(rules, stands = st), "zone B is over its young-area limit.*1, 2")
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 1L, youngClock = TRUE), "B")       # 100 of B's 300 ha young
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 2L, youngClock = TRUE), "B")       # young clock 10
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 3L, youngClock = TRUE), character(0))
  expect_equal(ws3ZoneAreas(res$fm, "B", youngClock = TRUE), c(B = 300))
  ## growth keeps the age: the stand's development type holds its area at age 70
  a70 <- reticulate::py_eval("lambda fm: float(fm.dt(('d3', 'B~70'))._areas[0].get(70, 0.))")(res$fm)
  expect_equal(reticulate::py_to_r(a70), 100)
  expect_equal(res$status, "optimal")
  expect_equal(zoneHarvest(res$schedule, "B")[1:2], c(0, 0))
})

test_that("a share row counts a stand young by its young clock", {
  skip_if_no_ws3_105()
  ## stand 7: B only, aged 20 (not operable before period 2, as minHarvestAge is 30); B: 350 ha
  st <- rbind(toyStands(), data.table(standID = 7L, dev = "d1", age = 20L, area_ha = 50,
                                      A = FALSE, B = TRUE))
  rules <- toyRules(list(zoneLayer = "B", type = "maxShareBelowAge", maxShare = 0.25, belowAge = 20))
  ctrl <- toySolve(rules, stands = st)
  st[, youngOffset := 0L][standID == 7L, youngOffset := 20L]   # young clock 0 (by age it is not young)
  res <- toySolve(rules, stands = st)
  expect_equal(res$status, "optimal")
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 1L, youngClock = TRUE), character(0))   # 50 of 350 ha: not over
  hB <- zoneHarvest(res$schedule, "B")
  expect_gt(zoneHarvest(ctrl$schedule, "B")[1], 0.25 * 350 - 50 + 1e-6)   # the control cuts more
  expect_lte(hB[1], 0.25 * 350 - 50 + 1e-6)   # stand 7 takes 50 ha of the limit in period 1
})

test_that("the young clock offset no longer applies once the path has a harvest", {
  skip_if_no_ws3_105()
  main <- .ws3ConstraintsPy()
  reticulate::py_run_string("
class _FakeNode:
    def __init__(self, d): self._d = d
    def data(self): return self._d
class _FakeFm:
    def is_harvest(self, acode): return acode == 'clearcut'
def _fake_path(acodes, ages, dtk):
    return [_FakeNode({'acode': a, '_age': g, '_dtk': dtk, 'period': t + 1, 'area': 1.0})
            for t, (a, g) in enumerate(zip(acodes, ages))]
")
  fake <- reticulate::import_main(convert = FALSE)
  young <- function(acodes, ages, combo) reticulate::py_to_r(main$`_w3c_young`(
    fake$`_FakeFm`(), fake$`_fake_path`(as.list(acodes), as.list(as.integer(ages)),
                                        reticulate::tuple("d1", combo)),
    ti = 1L, combos = list(combo), below = 20, yc = TRUE))
  ## age 50, 60, 70 with offset 40: young clock 10, 20, 30: young in period 1 only
  expect_identical(sort(as.integer(names(young(rep("null", 3), c(50, 60, 70), "B~40")))), 1L)
  ## cut in period 1 (age 0 after it), then 10, 20: young in periods 1 and 2, as with no offset
  expect_identical(sort(as.integer(names(young(c("clearcut", "null", "null"), c(0, 10, 20), "B~40")))), 1:2)
  expect_identical(sort(as.integer(names(young(c("clearcut", "null", "null"), c(0, 10, 20), "B")))), 1:2)
})

test_that("without youngClock, a zone named with '~' and digits is a plain zone, not an offset", {
  skip_if_no_ws3_105()
  st <- toyStands()
  names(st)[names(st) == "B"] <- "B~70"
  rules <- toyRules(list(zoneLayer = "B~70", type = "maxShareBelowAge", maxShare = 0.25, belowAge = 20))
  res <- toySolve(rules, stands = st, youngZone = "B~70")
  expect_equal(res$status, "optimal")
  expect_equal(ws3ZoneAreas(res$fm, "B~70"), c(`B~70` = 300))
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 1L), character(0))   # read as an offset, it would be over
})
