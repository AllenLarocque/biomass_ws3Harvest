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
  res <- toySolve(rules, stands = st)
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 1L), "B")
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 2L), "B")      # the young stand is 10 in period 2
  expect_equal(ws3ZonesOverLimit(res$fm, rules, 3L), character(0))
  expect_equal(res$status, "optimal")
  hB <- zoneHarvest(res$schedule, "B")
  expect_equal(hB[1:2], c(0, 0))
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
  expect_true(all(cutB$age >= 60))   # class 50 holds ages 50-59, some younger than 55
})
