# devTypeTupleKey(): the dev type key "speciesCode|site_quality|ecoregion"
#
# The same function as in biomass_yieldTablesWS3's R/curveCache.R (biomass_yieldTablesWS3@5b58b70),
# kept here so this module does not depend on that module's folder. The key must match the names of
# the ws3YieldCurves list that module builds; tests/testthat/test-noSiblingSource.R checks that the
# two copies are identical whenever that module's folder is present next to this one.

devTypeTupleKey <- function(speciesCode, site_quality, ecoregion) {
  stopifnot(
    length(speciesCode) == 1L, !is.na(speciesCode),
    length(site_quality) == 1L, !is.na(site_quality),
    length(ecoregion) == 1L, !is.na(ecoregion)
  )
  paste(speciesCode, site_quality, ecoregion, sep = "|")
}
