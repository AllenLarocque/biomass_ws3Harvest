# helper-toyThemes.R: a toy ws3 model, solved, for the spatial allocation tests (test-nthemes.R,
# test-pythonSeed.R)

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
