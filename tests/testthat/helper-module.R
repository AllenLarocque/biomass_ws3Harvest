# helper-module.R: a copy of this module in a temporary module path, for simInit() tests
#
# bwhModulePath() copies biomass_ws3Harvest.R and R/ (nothing else) into a new temporary folder
# and returns that folder, to pass as paths$modulePath. Unless `sibling` names a module folder to
# copy next to it, no other module is present there.

bwhModulePath <- function(sibling = NULL) {
  root <- normalizePath(file.path("..", ".."))
  mp <- tempfile("bwhModules")
  dest <- file.path(mp, "biomass_ws3Harvest")
  dir.create(file.path(dest, "R"), recursive = TRUE)
  file.copy(file.path(root, "biomass_ws3Harvest.R"), dest)
  file.copy(list.files(file.path(root, "R"), full.names = TRUE), file.path(dest, "R"))
  if (!is.null(sibling)) file.copy(sibling, mp, recursive = TRUE)
  mp
}

## simInit() of this module alone, from the copy above, with no inputs
bwhSimInit <- function(modulePath = bwhModulePath(), params = list(), start = 2011, end = 2011) {
  withr::local_options(spades.useRequire = FALSE, spades.moduleCodeChecks = FALSE)
  suppressMessages(SpaDES.core::simInit(
    times   = list(start = start, end = end),
    modules = "biomass_ws3Harvest",
    params  = params,
    paths   = list(modulePath = modulePath, outputPath = tempfile("bwhOut"),
                   inputPath = tempfile("bwhIn"), cachePath = tempfile("bwhCache"))
  ))
}
