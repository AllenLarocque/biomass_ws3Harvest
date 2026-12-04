# Spatial allocation takes the theme count from the ws3 model (fm.nthemes()), not a fixed 3
# (toyThemesSolved(): helper-toyThemes.R)

## Allocate a solved toy with ws3AllocateSpatial() (numpy seeded, so runs are comparable) and
## return the cut cells of each year 2020-2029, a list of cell numbers named by year.
toyThemesCuts <- function(toy) {
  reticulate::py_run_string("import numpy as _np, random as _r; _np.random.seed(7); _r.seed(7)")
  ws3AllocateSpatial(toy$fm, toy$hdt, toy$invPath, toy$dir, baseYear = 2020L, periodLength = 10L)
  lapply(setNames(2020:2029, 2020:2029), function(y) {
    f <- file.path(toy$dir, sprintf("clearcut_%d.tif", y))
    stopifnot(file.exists(f))
    which(terra::values(terra::rast(f), mat = FALSE) %in% 1)
  })
}

landrThemes <- c("speciesCode", "site_quality", "ecoregionGroup")
keys3 <- list(c("Pice_mar", "med", "ECO_1"), c("Pice_gla", "low", "ECO_1"))
keys4 <- list(c("Pice_mar", "med", "ECO_1", "zoneA"), c("Pice_gla", "low", "ECO_1", "zoneB"))

test_that("the 3-theme layout of buildInventoryRaster() cuts each cell once, one per dev type a year", {
  skip_if_no_ws3_105()
  cuts <- toyThemesCuts(toyThemesSolved(keys3, landrThemes))
  ## 8 ha per dev type cut in the period, at most one 1 ha cell per dev type a year: 8 years
  expect_identical(sort(unlist(cuts, use.names = FALSE)), 1:16)
  expect_true(all(vapply(cuts, function(x) sum(x <= 8) <= 1 && sum(x > 8) <= 1, logical(1))))
})

test_that("a 4-theme model cuts the same cells, year by year, as its 3-theme equivalent", {
  skip_if_no_ws3_105()
  cuts3 <- toyThemesCuts(toyThemesSolved(keys3, landrThemes))
  cuts4 <- toyThemesCuts(toyThemesSolved(keys4, c(landrThemes, "zone")))
  expect_identical(sort(unlist(cuts4, use.names = FALSE)), 1:16)
  expect_identical(cuts4, cuts3)
})

test_that("an inventory table whose theme count differs from the model's is refused, model untouched", {
  skip_if_no_ws3_105()
  toy <- toyThemesSolved(keys4, c(landrThemes, "zone"))
  toy$hdt[, zone := NULL]
  nTransitions <- reticulate::py_eval("lambda fm: sum(len(dt.transitions) for dt in fm.dtypes.values())")
  before <- nTransitions(toy$fm)
  expect_error(toyThemesCuts(toy), "3 theme columns .* 4 themes")
  ## refused before the transition-table workaround changes the model
  expect_identical(nTransitions(toy$fm), before)
})
