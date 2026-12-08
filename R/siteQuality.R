# binSiteQuality(): bin cohort maxANPP ratio into low/med/high site quality classes
#
# The same function as integrationSchemas::binSiteQuality() (the shared LandR classification rule,
# integrationSchemas 0.4.1), kept here while curveSource "ws3YieldCurves" is the default. Site
# quality is part of the dev type key the curve providers name their yield curves with, so every
# consumer must bin it the same way; tests/testthat/test-noSiblingSource.R checks that this copy's
# formals and body are identical to the package's.

# binPlanCohorts(): the cohorts as the plan bins them (curveSource "ws3YieldCurves"): site quality
# from each cohort's maxANPP over its species' largest maxANPP across ecoregions, in bins 0.33 and
# 0.67. The pixel groups' order in the result is also the stands' order on the "yieldCurves" path
# (planGroupOrder()), so both paths call this one function.
binPlanCohorts <- function(cohortData, speciesEcoregion) {
  speciesMaxANPP <- speciesEcoregion[, list(globalMaxANPP = max(maxANPP, na.rm = TRUE)),
                                     by = speciesCode]
  binSiteQuality(cohortData, speciesEcoregion, speciesMaxANPP, bins = c(0.33, 0.67))
}

binSiteQuality <- function(cohortData, speciesEcoregion, speciesMaxANPP,
                           bins = c(0.33, 0.67)) {
  cd <- copy(cohortData)

  # join local maxANPP from speciesEcoregion
  cd <- merge(cd, speciesEcoregion[, .(speciesCode, ecoregionGroup, maxANPP)],
              by = c("speciesCode", "ecoregionGroup"), all.x = TRUE)

  # identify unmatched rows before any imputation
  cd[, .missing_eco := is.na(maxANPP)]

  # warn on unmatched rows and assign fallback for ratio computation
  n_missing <- sum(cd$.missing_eco)
  if (n_missing > 0) {
    warning("binSiteQuality: ", n_missing,
            " cohorts have unrecognised ecoregion — assigned 'low'")
    cd[(.missing_eco), maxANPP := 0]
  }

  # join species-level ceiling maxANPP
  cd <- merge(cd, speciesMaxANPP[, .(speciesCode, globalMaxANPP)],
              by = "speciesCode", all.x = TRUE)
  cd[is.na(globalMaxANPP), globalMaxANPP := 1]  # avoid div/0

  cd[, ratio := maxANPP / globalMaxANPP]
  cd[, site_quality := fcase(
    ratio < bins[1], "low",
    ratio < bins[2], "med",
    default         = "high"
  )]

  # overwrite with "low" for missing-ecoregion rows regardless of bins
  cd[(.missing_eco), site_quality := "low"]

  cd[, c("maxANPP", "globalMaxANPP", "ratio", ".missing_eco") := NULL]
  cd[]
}
