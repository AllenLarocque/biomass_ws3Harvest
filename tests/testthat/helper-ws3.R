# helper-ws3.R: a toy ws3 model for the harvest-constraint translation tests
#
# Two zones (A, B), three development types (d1, d2, d3), three 10-year periods. Each stand is
# one row of the stand table; its zone memberships become one zone-combination theme.

source("../../R/ws3Constraints.R")

## declare the pinned Python requirements before Python starts (a no-op once it has started)
if (requireNamespace("reticulate", quietly = TRUE) && !reticulate::py_available(initialize = FALSE)) {
  try(reticulate::py_require(c("ws3==1.0.5", "pulp")), silent = TRUE)
}

ws3Version <- function() {
  if (!requireNamespace("reticulate", quietly = TRUE)) return(NA_character_)
  if (!isTRUE(tryCatch(reticulate::py_module_available("ws3"), error = function(e) FALSE)))
    return(NA_character_)
  tryCatch(reticulate::py_eval("__import__('importlib.metadata').metadata.version('ws3')"),
           error = function(e) NA_character_)
}

skip_if_no_ws3_105 <- function() {
  v <- ws3Version()
  testthat::skip_if(is.na(v), "ws3 Python package not available")
  testthat::skip_if_not(identical(v, "1.0.5"), paste("needs ws3 1.0.5, found", v))
}

## The toy stand table. Zone memberships are logical columns A and B.
toyStands <- function() {
  data.table(
    standID = 1:6,
    dev     = c("d1", "d2", "d3", "d1", "d2", "d3"),
    age     = c(80L,  50L,  70L,  40L,  50L,  90L),
    area_ha = 100,
    A       = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE),
    B       = c(FALSE, FALSE, TRUE, TRUE, TRUE, FALSE)
  )
}

toyRules <- function(...) {
  rows <- list(...)
  if (!length(rows))
    return(data.table(ruleID = character(), zoneLayer = character(), type = character(),
                      minAge = numeric(), maxShare = numeric(), belowAge = numeric(),
                      rotationAge = numeric()))
  out <- data.table::rbindlist(lapply(rows, function(r) {
    data.table(ruleID = paste(r$zoneLayer, r$type, sep = ":"), zoneLayer = r$zoneLayer, type = r$type,
               minAge = r$minAge %||% NA_real_, maxShare = r$maxShare %||% NA_real_,
               belowAge = r$belowAge %||% NA_real_, rotationAge = r$rotationAge %||% NA_real_)
  }))
  out
}
`%||%` <- function(a, b) if (is.null(a)) b else a

.toyPython <- "
import ws3.forest as _w3f, ws3.core as _w3core

def _toy_build(model_path, devs, combos, ages, areas, min_age, horizon, period_length):
    fm = _w3f.ForestModel(model_name='toy', model_path=model_path, base_year=2020,
                          horizon=int(horizon), period_length=int(period_length), max_age=200)
    fm.add_theme('dev', basecodes=sorted(set(devs)))
    fm.add_theme('zoneCombo', basecodes=sorted(set(combos)))
    mask = ('?', '?')
    fm.actions['clearcut'] = _w3f.Action('clearcut', targetage=0, is_harvest=True)
    fm.oper_expr['clearcut'] = {mask: '_age >= %d and _age <= %d' % (int(min_age), fm.max_age)}
    fm.transitions['clearcut'] = {mask: {'': [(mask, 1.0, None, None, None, None, None)]}}
    fm.add_null_action()
    mult = {'d1': 1.0, 'd2': 0.8, 'd3': 1.2}
    for dev, combo, age, area in zip(devs, combos, ages, areas):
        dtk = (dev, combo)
        if dtk not in fm.dtypes:
            dt = fm.create_dtype_fromkey(dtk)
            pts = [(0, 0.), (20, 0.), (40, 150. * mult[dev]), (80, 250. * mult[dev]), (120, 300. * mult[dev])]
            dt.add_ycomp('a', 'vol', _w3core.Curve('vol', points=pts, type='a',
                         period_length=fm.period_length, xmax=fm.max_age))
        fm.dt(dtk).area(0, int(age), float(area))
    fm.ynames.add('vol')
    return fm

def _toy_z(fm, path):
    # discounted harvested volume: the toy prefers to cut early, so the constraints bind
    z = 0.
    for n in path:
        d = n.data()
        if fm.is_harvest(d['acode']):
            z += fm.dt(d['dtk']).ycomp('vol')[d['age']] * d['area'] * 0.5 ** (d['period'] - 1)
    return z

def _toy_merge(a, b):
    out = dict(a)
    out.update(b)
    return out

def _toy_schedule(fm):
    rows = []
    for dtk, age, area, acode, period, etype in fm.compile_schedule():
        if acode == 'clearcut' and area > 0:
            rows.append({'dev': dtk[0], 'zoneCombo': dtk[1], 'age': int(age),
                         'area': float(area), 'period': int(period)})
    return rows

def _toy_young(fm, zone, below, yc=False):
    # area of the zone younger than `below` in each period, after that period's actions, by AGE
    # ONLY: young-clock offsets ('B~70') are dropped from the zone value, not applied to the ages
    out = {}
    for t in fm.periods:
        out[t] = sum(a for dtk, dt in fm.dtypes.items() if zone in _w3c_split(dtk[1], yc)[0]
                     for age, a in dt._areas[t].items() if age < below)
    return [{'period': int(t), 'young': float(v)} for t, v in out.items()]
"

## Build, constrain, solve and apply the toy model. Returns list(fm, status, cons, schedule, young).
toySolve <- function(rules, stands = toyStands(), minHarvestAge = 30L, youngZone = "B",
                     youngBelow = 20, period = NULL, zoneAreas = NULL) {
  reticulate::py_run_string(.toyPython)
  main <- reticulate::import_main(convert = FALSE)
  zoneCols <- setdiff(names(stands), c("standID", "dev", "age", "area_ha", "youngOffset"))
  st <- ws3ZoneThemes(stands, zones = stands[, ..zoneCols])
  if ("youngOffset" %in% names(st))   # each stand's young-clock offset in its zone theme value
    st[, zoneCombo := ws3YoungTheme(zoneCombo, youngOffset)]
  fm <- main$`_toy_build`(file.path(tempdir(), "ws3toy"), as.list(st$dev), as.list(st$zoneCombo),
                         as.list(as.integer(st$age)), as.list(st$area_ha),
                         as.integer(minHarvestAge), 3L, 10L)
  cons <- ws3AddConstraintRules(fm, rules, zoneAreas = zoneAreas, period = period, minHarvestAge = minHarvestAge,
                                youngClock = "youngOffset" %in% names(stands))
  fm$compile_actions()
  fm$reset()
  ws3opt <- reticulate::import("ws3.opt")
  coeff <- main$`_toy_merge`(reticulate::py_dict(list("z"), list(main$`_toy_z`), convert = FALSE),
                             cons$coeffFuncs)
  p <- fm$add_problem("toy", coeff_funcs = coeff, cgen_data = cons$cgenData,
                      acodes = reticulate::r_to_py(list("null", "clearcut")),
                      sense = ws3opt$SENSE_MAXIMIZE, solver = "highs")
  p$solve()
  status <- reticulate::py_to_r(p$status())
  schedule <- data.table(dev = character(), zoneCombo = character(), age = integer(),
                         area = numeric(), period = integer())
  young <- NULL
  if (identical(status, "optimal")) {
    fm$apply_schedule(fm$compile_schedule(p), force_integral_area = FALSE, fuzzy_age = FALSE,
                      recourse_enabled = FALSE, compile_c_ycomps = TRUE)
    rows <- reticulate::py_to_r(main$`_toy_schedule`(fm))
    if (length(rows)) schedule <- data.table::rbindlist(rows)
    young <- data.table::rbindlist(reticulate::py_to_r(main$`_toy_young`(fm, youngZone, youngBelow,
                                                                          "youngOffset" %in% names(stands))))
  }
  list(fm = fm, status = status, cons = cons, schedule = schedule, young = young)
}

## harvested area of the stands in `zone` (by zone combination), per period 1..3
zoneHarvest <- function(schedule, zone) {
  inZone <- vapply(strsplit(sub("~.*$", "", schedule$zoneCombo), "+", fixed = TRUE),
                   function(z) zone %in% z, logical(1))
  vapply(1:3, function(t) sum(schedule$area[inZone & schedule$period == t]), numeric(1))
}
