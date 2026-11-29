# Spatial allocation takes the theme count from the ws3 model (fm.nthemes()), not a fixed 3

.toyThemesPython <- "
import ws3.forest as _w3f, ws3.core as _w3core

def _toy_themes_model(model_path, dtkeys, areas, period_length):
    # one theme per element of the dev type keys; every stand is age 60, operable from 40
    n = len(dtkeys[0])
    fm = _w3f.ForestModel(model_name='toyThemes', model_path=model_path, base_year=2020,
                          horizon=1, period_length=int(period_length), max_age=200)
    for i in range(n):
        fm.add_theme('theme%d' % i, basecodes=sorted(set(k[i] for k in dtkeys)))
    mask = tuple(['?'] * n)
    fm.actions['clearcut'] = _w3f.Action('clearcut', targetage=0, is_harvest=True)
    fm.oper_expr['clearcut'] = {mask: '_age >= 40 and _age <= %d' % fm.max_age}
    fm.transitions['clearcut'] = {mask: {'': [(mask, 1.0, None, None, None, None, None)]}}
    fm.add_null_action()
    for dtk, area in zip(dtkeys, areas):
        dt = fm.create_dtype_fromkey(tuple(dtk))
        pts = [(0, 0.), (20, 0.), (40, 150.), (80, 250.), (120, 300.)]
        dt.add_ycomp('a', 'vol', _w3core.Curve('vol', points=pts, type='a',
                     period_length=fm.period_length, xmax=fm.max_age))
        dt.area(0, 60, float(area))
    fm.ynames.add('vol')
    return fm

def _toy_themes_z(fm, path):
    z = 0.
    for n in path:
        d = n.data()
        if fm.is_harvest(d['acode']):
            z += fm.dt(d['dtk']).ycomp('vol')[d['age']] * d['area']
    return z
"

## Build the toy model on a 4 x 4 raster of 1 ha cells (cells 1-8 the first dev type, 9-16 the
## second, all age 60) and solve it: everything operable is cut in period 1.
## Returns list(fm, hdt, invPath, dir), hdt with one theme column per element of the dev type keys.
toyThemesSolved <- function(dtkeys, hdtThemes) {
  reticulate::py_run_string(.toyThemesPython)
  main <- reticulate::import_main(convert = FALSE)
  ws3c <- reticulate::import("ws3.common")
  hdt <- data.table::rbindlist(lapply(dtkeys, function(k) as.list(k)))
  data.table::setnames(hdt, hdtThemes)
  hdt[, hash_val := vapply(dtkeys, function(k) {
    as.integer(reticulate::py_to_r(ws3c$hash_dt(do.call(reticulate::tuple, as.list(k)))))
  }, integer(1))]
  data.table::setcolorder(hdt, "hash_val")

  dir <- tempfile("toyThemes"); dir.create(dir)
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 400,
                   crs = "EPSG:3005")   # 100 m cells = 1 ha, the area ForestRaster assumes
  inv <- c(terra::setValues(r, rep(hdt$hash_val, each = 8)),
           terra::setValues(r, 60L),
           terra::setValues(r, 1:16))   # one block per cell
  invPath <- file.path(dir, "inventory_2020.tif")
  terra::writeRaster(inv, invPath, datatype = "INT4S", NAflag = 0L, overwrite = TRUE)

  fm <- main$`_toy_themes_model`(file.path(dir, "ws3"), lapply(dtkeys, as.list),
                                 as.list(rep(8, length(dtkeys))), 10L)
  fm$compile_actions()
  fm$reset()
  ws3opt <- reticulate::import("ws3.opt")
  p <- fm$add_problem("toy", coeff_funcs = reticulate::py_dict(list("z"), list(main$`_toy_themes_z`)),
                      acodes = reticulate::r_to_py(list("null", "clearcut")),
                      sense = ws3opt$SENSE_MAXIMIZE, solver = "highs")
  p$solve()
  stopifnot(identical(reticulate::py_to_r(p$status()), "optimal"))
  applyWs3Solution(fm, p)
  list(fm = fm, hdt = hdt, invPath = invPath, dir = dir)
}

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
