# helper-yieldCurves.R: toy runs on curveSource = "yieldCurves" (test-yieldCurveSource.R,
# test-regenTransitions.R), on the toy landscape of helper-toyRun.R

## the toy landscape's inventory for `year` (each pixel group a stand, one cohort each; cells with no
## cohort left out), curveID filled by the shared LandR classifier with `bins`
ycInventory <- function(cohortData, pixelGroupMap, year, bins = c(0.33, 0.67),
                        speciesEcoregion = toyLandscape()$speciesEcoregion) {
  pg <- terra::values(pixelGroupMap, mat = FALSE)
  i <- match(pg, cohortData$pixelGroup)
  inv <- data.table(pixelIndex = seq_along(pg), standID = as.integer(pg), year = as.integer(year),
                    age = as.numeric(cohortData$age[i]), yearsSinceDisturbance = NA_integer_,
                    leadingSpecies = as.character(cohortData$speciesCode[i]),
                    stratum = NA_character_, curveID = NA_character_, volume = NA_real_)[!is.na(i)]
  integrationSchemas::classifyStandsLandR(inv, cohortData, speciesEcoregion, pixelGroupMap, bins = bins)
}

## a ws3YieldCurves list as the shared yieldCurves table (columns of biomass_yieldTablesWS3 0.3.0:
## the schema's plus lowConfidence), rows in the list's order, then age
ycTable <- function(curves) {
  data.table::rbindlist(lapply(names(curves), function(k) data.table(
    curveID = k, age = as.integer(curves[[k]]$age), volume = as.numeric(curves[[k]]$vol_m3ha),
    biomass = NA_real_, source = "test", volumeTotal = NA_real_, native = "volume",
    conversion = "none", utilisation = "12.5/10/30", volumeBasis = "gross", lowConfidence = FALSE)))
}

## the toy's curves with "Pice_gla|high|E1" renamed "Pice_gla|med|E1"
renamedCurves <- function(curves = toyLandscape()$ws3YieldCurves) {
  names(curves)[names(curves) == "Pice_gla|high|E1"] <- "Pice_gla|med|E1"
  curves
}

## a toy run with the inventory; the inventory is rebuilt for the second plan (2021)
## (or `between(sim)` does, when given)
ycRun <- function(moduleParams = list(), objects = list(), bins = c(0.33, 0.67), end = 2021,
                  between = NULL, ...) {
  L <- toyLandscape()
  inv <- ycInventory(L$cohortData, L$pixelGroupMap, 2011, bins = bins)
  if (is.null(between)) between <- function(sim) {
    sim$standInventory <- ycInventory(sim$cohortData, sim$pixelGroupMap, 2021, bins = bins)
    sim
  }
  toyRun(modifyList(list(useStandInventory = TRUE), moduleParams),
         objects = c(list(standInventory = inv), objects),
         pauseAt = if (end > 2020) 2020 else NULL, end = end, between = between, ...)
}

## the curve ws3 holds for development type `key` ("a|b|c"), at `ages`
modelVol <- function(fm, key, ages) {
  f <- reticulate::py_eval("lambda fm, k, a: [float(fm.dt(tuple(k.split('|'))).ycomp('vol')[int(x)]) for x in a]")
  unlist(reticulate::py_to_r(f(fm, key, as.list(as.integer(ages)))))
}

dtKeysOf <- function(fm) vapply(reticulate::py_to_r(reticulate::py_eval(
  "lambda fm: ['|'.join(k) for k in fm.dtypes.keys()]")(fm)), identity, "")
