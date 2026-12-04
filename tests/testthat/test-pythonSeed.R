# pythonSeed: ws3's spatial allocation (ForestRaster.allocate_schedule(), block mode) draws cells
# and shuffles blocks with numpy's global RandomState, which the R seed does not reach. The
# 'pythonSeed' parameter seeds it (and Python's random) from (pythonSeed, year) before each plan's
# allocation; its default (NA) seeds nothing. (toyThemesSolved(): helper-toyThemes.R)

moduleFile <- normalizePath(file.path("..", "..", "biomass_ws3Harvest.R"))

## The cut cells of each year 2020-2029 of a solved toy, allocated with ws3AllocateSpatial(seed = ),
## after numpy's and Python's generators were put in the state of `priorSeed`
seededCuts <- function(toy, seed, priorSeed) {
  reticulate::py_run_string(sprintf(
    "import numpy as _np, random as _r; _np.random.seed(%d); _r.seed(%d)", priorSeed, priorSeed))
  ws3AllocateSpatial(toy$fm, toy$hdt, toy$invPath, toy$dir, baseYear = 2020L, periodLength = 10L,
                     seed = seed)
  lapply(setNames(2020:2029, 2020:2029), function(y) {
    which(terra::values(terra::rast(file.path(toy$dir, sprintf("clearcut_%d.tif", y))), mat = FALSE) %in% 1)
  })
}

## numpy and Python random draws after seedWs3Rngs(seed, year)
draws <- function(seed, year) {
  seedWs3Rngs(seed, year)
  list(np = reticulate::py_eval("__import__('numpy').random.random_sample(5).tolist()"),
       py = reticulate::py_eval("[__import__('random').random() for _ in range(5)]"))
}

keys <- list(c("Pice_mar", "med", "ECO_1"), c("Pice_gla", "low", "ECO_1"))
themes <- c("speciesCode", "site_quality", "ecoregionGroup")

test_that("the module declares pythonSeed with default NA", {
  src <- readLines(moduleFile)
  expect_length(grep('defineParameter\\("pythonSeed", "integer", NA_integer_', src), 1)
  ## the plan passes it to the spatial allocation through pythonSeedArg()
  expect_length(grep("seed *= *pythonSeedArg\\(P\\(sim\\)\\$pythonSeed\\)", src), 1)
})

test_that("at defaults the module's pythonSeed is NA, which seeds nothing (NULL)", {
  skip_if_not_installed("SpaDES.core")
  sim <- bwhSimInit()
  expect_true(is.na(SpaDES.core::P(sim, module = "biomass_ws3Harvest")$pythonSeed))
  expect_null(pythonSeedArg(SpaDES.core::P(sim, module = "biomass_ws3Harvest")$pythonSeed))
})

test_that("pythonSeedArg() maps NA to NULL and refuses bad values", {
  expect_null(pythonSeedArg(NA_integer_))
  expect_null(pythonSeedArg(NA))
  expect_null(pythonSeedArg(integer(0)))
  expect_identical(pythonSeedArg(7), 7L)
  expect_identical(pythonSeedArg(0L), 0L)
  expect_error(pythonSeedArg(-1), "non-negative")
  expect_error(pythonSeedArg(1.5), "non-negative integer")
  expect_error(pythonSeedArg(c(1, 2)), "one non-negative")
})

test_that("seedWs3Rngs(): the same (seed, year) repeats the draws; another year or seed differs", {
  skip_if_no_ws3()
  a <- draws(1L, 2025L)
  expect_identical(draws(1L, 2025L), a)
  b <- draws(1L, 2026L)
  c <- draws(2L, 2025L)
  expect_false(identical(a$np, b$np)); expect_false(identical(a$py, b$py))
  expect_false(identical(a$np, c$np)); expect_false(identical(a$py, c$py))
  expect_error(seedWs3Rngs(NA, 2025L), "non-negative integer")
  expect_error(seedWs3Rngs(1L, -1L), "year")
})

test_that("ws3AllocateSpatial() with seed = NULL (the default) seeds nothing", {
  skip_if_no_ws3_105()
  ## seedWs3Rngs() is not called ...
  env <- environment(ws3AllocateSpatial)
  orig <- get("seedWs3Rngs", envir = env)
  assign("seedWs3Rngs", function(...) stop("seedWs3Rngs called"), envir = env)
  withr::defer(assign("seedWs3Rngs", orig, envir = env))
  toy <- toyThemesSolved(keys, themes)
  expect_no_error(cutsA <- seededCuts(toy, seed = NULL, priorSeed = 7L))
  ## ... so the cut follows the generators' prior state: the same prior state, the same cut
  expect_identical(seededCuts(toyThemesSolved(keys, themes), seed = NULL, priorSeed = 7L), cutsA)
  expect_identical(sort(unlist(cutsA, use.names = FALSE)), 1:16)
})

test_that("ws3AllocateSpatial() with a seed gives the same cut whatever the prior state; another seed differs", {
  skip_if_no_ws3_105()
  cuts1 <- seededCuts(toyThemesSolved(keys, themes), seed = 1L, priorSeed = 7L)
  expect_identical(seededCuts(toyThemesSolved(keys, themes), seed = 1L, priorSeed = 99L), cuts1)
  expect_identical(sort(unlist(cuts1, use.names = FALSE)), 1:16)
  cuts2 <- seededCuts(toyThemesSolved(keys, themes), seed = 2L, priorSeed = 7L)
  expect_false(identical(cuts2, cuts1))
  ## unseeded, two prior states give two cuts (so the seed is what makes the cuts repeat)
  expect_false(identical(seededCuts(toyThemesSolved(keys, themes), seed = NULL, priorSeed = 7L),
                         seededCuts(toyThemesSolved(keys, themes), seed = NULL, priorSeed = 99L)))
})
