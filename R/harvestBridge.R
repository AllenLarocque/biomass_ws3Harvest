# Apply the WS3 harvest schedule to LandR cohortData and pixelGroupMap

# ws3FlowConstraints(): the cflw_e argument of ForestModel.add_problem(), holding the output
# within `epsilon` of its period-1 value. Returned unconverted: through R, the integer period
# keys become strings, ws3 finds none of its periods in them, and adds no constraint.
ws3FlowConstraints <- function(name, horizon, epsilon) {
  reticulate::py_run_string("
def _ws3_cflw(name, horizon, epsilon):
    return {name: ({t: epsilon for t in range(1, int(horizon) + 1)}, 1)}
")
  reticulate::py_eval("_ws3_cflw", convert = FALSE)(name, as.integer(horizon), epsilon)
}

# checkAreaTarget(): stops unless `target` is NA or one positive finite number (ha per year) and
# `tolerance` one number in [0, 1).
checkAreaTarget <- function(target, tolerance) {
  if (length(target) != 1L || (!is.na(target) && !(is.numeric(target) && is.finite(target) && target > 0)))
    stop("harvestAreaTarget must be NA or one positive number (ha per year)")
  if (length(tolerance) != 1L || !is.numeric(tolerance) || !is.finite(tolerance) ||
      tolerance < 0 || tolerance >= 1)
    stop("harvestAreaTolerance must be one number in [0, 1)")
  invisible(TRUE)
}

# ws3AreaTargetRows(): the harvested-area rows of ForestModel.add_problem(), one general
# constraint per period 1..horizon: the area harvested in the period between
# periodArea * (1 - tolerance) and periodArea * (1 + tolerance) (equal to periodArea when tolerance
# is 0). Returns list(coeffFuncs, cgenData), Python dicts kept unconverted (so the integer period
# keys stay integers) to merge into add_problem()'s coeff_funcs and cgen_data. The coefficient of a
# path is the area of its stand in each period where the path harvests.
ws3AreaTargetRows <- function(name, horizon, periodArea, tolerance = 0) {
  reticulate::py_run_string("
def _ws3_harvest_area(fm, path):
    out = {}
    for n in path:
        d = n.data()
        if fm.is_harvest(d['acode']):
            out[d['period']] = out.get(d['period'], 0.) + d['area']
    return out

def _ws3_area_rows(name, horizon, area, tol):
    periods = range(1, int(horizon) + 1)
    cgen = {name: {'lb': {t: float(area) * (1. - tol) for t in periods},
                   'ub': {t: float(area) * (1. + tol) for t in periods}}}
    return ({name: _ws3_harvest_area}, cgen)
")
  rows <- reticulate::py_eval("_ws3_area_rows", convert = FALSE)(name, as.integer(horizon),
                                                                 as.numeric(periodArea), as.numeric(tolerance))
  list(coeffFuncs = reticulate::py_get_item(rows, 0L), cgenData = reticulate::py_get_item(rows, 1L))
}

# applyWs3Solution(): make a solved ws3 problem the model's schedule. add_problem() resets the
# model for each stand type it enumerates, so after solve() applied_actions holds only the last
# one built; the solution has to be compiled and applied before anything reads it.
# Done in Python: through R, the schedule's development type tuples would become lists.
applyWs3Solution <- function(fm, problem) {
  reticulate::py_run_string("
def _ws3_apply_solution(fm, problem):
    return fm.apply_schedule(fm.compile_schedule(problem), force_integral_area=False,
                             fuzzy_age=False, recourse_enabled=False, compile_c_ycomps=True)
")
  missing <- reticulate::py_to_r(reticulate::py_eval("_ws3_apply_solution")(fm, problem))
  if (isTRUE(missing > 0)) {
    warning("applyWs3Solution: ", round(missing, 2), " ha of the solved schedule could not be applied")
  }
  invisible(fm)
}

# applyClearcut(): remove the forest from the cut cells only. Cut cells get pixelGroup 0, LandR's
# code for forest with no cohorts (seed dispersal can recolonise them); cohorts of pixel groups
# left with no cells are dropped. Pixel groups are not contiguous, and regenerated stands share
# one across thousands of pixels, so clearing whole groups removed far more than ws3 allocated.
# Returns list(cohortData, pixelGroupMap).
# `harvestRast` may also be the raster's values vector (one per cell of pixelGroupMap).
applyClearcut <- function(harvestRast, cohortData, pixelGroupMap) {
  stopifnot(
    inherits(harvestRast, "SpatRaster") || (is.numeric(harvestRast) &&
                                              length(harvestRast) == terra::ncell(pixelGroupMap)),
    inherits(pixelGroupMap, "SpatRaster"),
    is.data.table(cohortData),
    "pixelGroup" %in% names(cohortData)
  )
  harvestVals <- if (inherits(harvestRast, "SpatRaster")) terra::values(harvestRast, mat = FALSE) else
    harvestRast
  pgVals      <- terra::values(pixelGroupMap, mat = FALSE)
  cut <- which(!is.na(harvestVals) & harvestVals == 1L & !is.na(pgVals) & pgVals != 0L)
  if (length(cut) == 0L) return(list(cohortData = cohortData, pixelGroupMap = pixelGroupMap))

  pgVals[cut] <- 0L
  pixelGroupMap <- terra::setValues(pixelGroupMap, pgVals)   # a new raster: the input is unchanged
  list(cohortData = cohortData[pixelGroup %in% pgVals], pixelGroupMap = pixelGroupMap)
}

# readHarvestYear(): the clearcut raster ws3 allocated to `year`, or NULL when there is none
readHarvestYear <- function(year, harvestPath) {
  tifPath <- file.path(harvestPath, sprintf("clearcut_%d.tif", as.integer(year)))
  if (!file.exists(tifPath)) return(NULL)
  terra::rast(tifPath)
}

# applyHarvestYear(): apply the clearcut raster ws3 allocated to `year`, if there is one.
# Returns list(cohortData, pixelGroupMap, harvestRast), or NULL when there is no raster.
applyHarvestYear <- function(year, harvestPath, cohortData, pixelGroupMap) {
  harvestRast <- readHarvestYear(year, harvestPath)
  if (is.null(harvestRast)) return(NULL)
  out <- applyHarvestAction("clearcut", harvestRast, cohortData, pixelGroupMap)
  out$harvestRast <- harvestRast
  out
}
