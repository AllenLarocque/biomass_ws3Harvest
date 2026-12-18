# modules/biomass_ws3Harvest/biomass_ws3Harvest.R
defineModule(sim, list(
  name        = "biomass_ws3Harvest",
  description = "Couple LandR with WS3: inventory bridge, WS3 solve, harvest application",
  keywords    = c("LandR", "WS3", "harvest", "wood supply"),
  authors     = person("Allen", "Larocque"),
  childModules = character(0),
  version     = list(biomass_ws3Harvest = "0.4.0"),
  timeframe   = as.POSIXlt(c(NA, NA)),
  timeunit    = "year",
  citation    = list(),
  documentation = list(),
  reqdPkgs    = list("data.table", "terra", "reticulate",
                     "AllenLarocque/disturbanceTable@1c7e598250e005df4d21762e9a79dccfc18b04e6 (>= 0.2.0)",
                     "AllenLarocque/integrationSchemas@10e542c34c326820d4dd20d374f117730c82744a (>= 0.5.0)"),
  parameters  = bindrows(
    defineParameter("ws3Horizon",       "integer", 10L,   1L, 50L,
                    "Number of WS3 planning periods"),
    defineParameter("ws3BaseYear",      "integer", 2011L, 1900L, 2100L,
                    "Calendar year for WS3 period 0"),
    defineParameter("ws3MinHarvestAge", "integer", 40L,   0L, 300L,
                    "Minimum stand age eligible for harvest"),
    defineParameter("ws3Solver",        "character", "highs", NA, NA,
                    "WS3 solver backend: highs, gurobi, or pulp"),
    defineParameter("harvestAreaTarget", "numeric", NA_real_, 0, NA,
                    paste("Harvested area per year, in ha. NA (default): the plan maximises harvested",
                          "volume with the volume of every period within 5 % of the first period's",
                          "(even flow). A number: the harvested area of every period of the plan is",
                          "this target times `ws3PeriodLength` (between (1 - `harvestAreaTolerance`) and",
                          "(1 + `harvestAreaTolerance`) times it), volume is still maximised within",
                          "that, and there is no even-flow constraint (the area target sets the flow).",
                          "Areas are those of ws3's model: (x resolution)^2 per cell, or the mean true",
                          "cell area with `useStandInventory`, `useThlb` or `useHarvestConstraints`.",
                          "A plan that cannot meet it is infeasible: no harvest that period (with a",
                          "warning), as for any solve that is not optimal")),
    defineParameter("harvestAreaTolerance", "numeric", 0, 0, 1,
                    paste("With `harvestAreaTarget`: the relative band around each period's target",
                          "area (0, the default: equality). Not used otherwise")),
    defineParameter("ws3PeriodLength",  "integer", 10L,   1L, 100L,
                    paste("Years per WS3 planning period, and between WS3 solves.",
                          "A `.globals` value of the same name sets it, as for any parameter;",
                          "use `.globals` when other modules (e.g. ws3Verify) read it too")),
    defineParameter("writeDisturbanceTable", "logical", FALSE, NA, NA,
                    paste("If TRUE, the `harvest` event appends the year's clearcut cells to",
                          "`disturbanceTable` as planned rows (the planned columns of",
                          "`disturbanceTable::disturbanceTableColumns()`): one whole-pixel clearcut",
                          "per cell (speciesCode, ageMin and ageMax NA, severity 1, type 'clearcut',",
                          "source 'biomass_ws3Harvest'). A planned cell gets no row only on evidence of",
                          "a disturbance since the plan: it has no cohorts now, another source's",
                          "`appliedDisturbances` rows hit it since the plan year, or another source has",
                          "planned a whole-cell row for it this year in `disturbanceTable`. The number",
                          "skipped is reported by message(). FALSE writes nothing and creates no",
                          "`disturbanceTable`. `appliedDisturbances` (optional, e.g. from",
                          "disturbanceApply_LandR; read only then) holds the latest year's applied",
                          "disturbance rows.")),
    defineParameter("applyHarvest", "logical", TRUE, NA, NA,
                    paste("If TRUE, the `harvest` event clears the year's clearcut cells itself",
                          "(pixelGroup 0, cohorts of emptied pixel groups dropped). FALSE leaves",
                          "`cohortData` and `pixelGroupMap` alone, for a module that applies the",
                          "planned rows of `disturbanceTable` (use with `writeDisturbanceTable = TRUE`).",
                          "The module's own cut is the whole year's raster: it is not limited by the cells",
                          "the planned rows skip")),
    defineParameter("harvestPrescription", "character", NA_character_, NA, NA,
                    paste("Value of the `prescription` column of the planned rows. Only used when",
                          "`writeDisturbanceTable` is TRUE")),
    defineParameter("useStandInventory", "logical", FALSE, NA, NA,
                    paste("If TRUE, `ws3Plan` builds the stands from `standInventory` instead of from",
                          "the largest cohort of each pixel group: the stand is the inventory's",
                          "`standID`, its age and species are the inventory's `age` and",
                          "`leadingSpecies`. Ecoregion and site quality still come from `cohortData`",
                          "(the leading species' cohorts in the pixel's pixel group), except with",
                          "`curveSource = \"yieldCurves\"`, where the stand's key is its `curveID` and",
                          "no cohort is looked up (see `curveSource`). The inventory's",
                          "`year` must be the year of the plan, so `planPriority` must be after the",
                          "module that builds it. Pixels with NA `age` or `leadingSpecies`, or absent",
                          "from it, are not planned; an inventory with nothing to plan plans no harvest",
                          "(with a message). Stricter than simpleHarvestPlanning in two ways: every",
                          "pixel of a stand must have the same age, leading species, ecoregion and site",
                          "quality, and an inventory pixel with no cohort of its leading species (or no",
                          "pixel group) stops the run (with `curveSource = \"yieldCurves\"`: the same age",
                          "only, a stand with several curveIDs being split by curveID, and a pixel needs a",
                          "pixel group but no cohort). standIDs may be any integers (positive ones are ws3's block IDs; if any is <= 0, all get block IDs 1..n).",
                          "Areas: every planned cell counts as the mean true cell area of the planned",
                          "cells (terra::cellSize(transform = TRUE)), in the LP and in the spatial",
                          "allocation alike; FALSE keeps ws3's (x resolution)^2 per cell.",
                          "`standInventory` (a data.table, read only then): one row per forested pixel",
                          "for one year: pixelIndex, standID, year, age, leadingSpecies (other columns,",
                          "e.g. stratum, curveID and volume, are not used, except yearsSinceDisturbance:",
                          "see `useHarvestConstraints`, and curveID with `curveSource = \"yieldCurves\"`)")),
    defineParameter("curveSource", "character", "ws3YieldCurves", NA, NA,
                    paste("Where each stand's development type key and its yield curve come from.",
                          "\"ws3YieldCurves\" (default): the key is speciesCode|site_quality|ecoregion of",
                          "the stand's cohort (site quality binned from maxANPP) and the curves are the",
                          "named list `ws3YieldCurves`, as before. \"yieldCurves\" (needs",
                          "`useStandInventory = TRUE`; checked at init): the key is `standInventory`'s",
                          "`curveID`, from any curve provider, and the curves are the shared",
                          "`yieldCurves` table (column `volume` by `curveID` and `age`), whose curves",
                          "become ws3 development types in the order of first appearance of curveID;",
                          "`ws3YieldCurves` is not read. The stands come from the inventory alone",
                          "(standID, pixelIndex, age, curveID; pixelGroupMap for their",
                          "cells): no site quality and no cohort lookup, so a stand may span",
                          "pixel groups of different ecoregions or site qualities, and its leading",
                          "species need not have a cohort or be given (planned pixels: age and curveID",
                          "given); only the stands' order is read from `cohortData` and",
                          "`speciesEcoregion` when both are present (the pixel-group order of the default",
                          "path's binning call, run on their key columns only, so LandR-keyed plans are",
                          "unchanged). Every pixel of a stand must have the same age (otherwise the plan",
                          "stops, naming the stands); a stand whose pixels carry more than one curveID",
                          "is split into one stand per curveID (new block IDs, its standID kept for the",
                          "report; a message counts them), and a pixel with",
                          "age and leadingSpecies but NA curveID stops. ws3 keys: a curveID of three non-empty '|'-separated parts",
                          "(e.g. integrationSchemas::classifyStandsLandR()'s Pice_mar|high|E1, or",
                          "40|BWBS_AT+SW|M) is the key's three development-type themes; any other",
                          "curveID is the first theme, with '_' for the other two (RSYC_123 becomes",
                          "RSYC_123|_|_). The plan stops on stands' curveIDs ws3 cannot hold: empty, '|'",
                          "in an ID that is not three parts, white space, a part '?', a first theme",
                          "'cutNotRegenerated' (reserved), or two IDs on one key; curves in `yieldCurves`",
                          "that no stand uses whose IDs are such, or whose key is a stand's curveID's",
                          "(present or missing), are left out with a warning. The",
                          "cut-not-regenerated development type of `useHarvestConstraints` is added as",
                          "before")),
    defineParameter("missingCurveAction", "character", "skip", NA, NA,
                    paste("What the plan does with a stand whose key has no yield curve. \"skip\"",
                          "(default): its area is left out of the plan, with a warning, as before.",
                          "\"fallback\": integrationSchemas::resolveCurves() picks a curve from the",
                          "candidates of the `curveFallbacks` input (NULL, the default:",
                          "curveFallbacksLandR(): same species and ecoregion with another site quality,",
                          "then same species and site quality in another ecoregion, then same species;",
                          "on curveSource \"yieldCurves\" only when every stand's curveID is a LandR key,",
                          "otherwise no candidates, with a message),",
                          "else the curve with the most requested area, and that curve is added under",
                          "the missing key, so the stand keeps its own development type; no area is",
                          "lost (a message says how much area took a fallback). \"stop\": the plan",
                          "writes the report below, then stops, naming the missing keys and their areas.",
                          "Unless both `curveSource` and `missingCurveAction` are at their defaults,",
                          "every plan with a missing key writes missingCurves_year<YYYY>.csv to the output",
                          "path: curveID (as the provider names it), usedCurveID (empty when skipped or",
                          "stopped), reason (\"site quality\", \"ecoregion\", \"species\" or the reason a",
                          "supplied `curveFallbacks` gives, \"generic\", \"skipped\" or \"stopped\"), area",
                          "(ha), nStands and exampleStandIDs (up to 10). With the defaults no file is",
                          "written")),
    defineParameter("useThlb", "logical", FALSE, NA, NA,
                    paste("If TRUE, `ws3Plan` reads `thlb`: only cells where it is 1 can be harvested",
                          "(NA, 0 and fractions below 1 are outside the timber harvesting land base).",
                          "Stands outside it stay in the ws3 model, never harvested, and count in",
                          "their zones' areas for `maxShareBelowAge` rules. Stand areas are true cell",
                          "areas, as with `useStandInventory`. `thlb` (a SpatRaster, read only then) is on the",
                          "grid of pixelGroupMap: 1 inside (operable), NA outside")),
    defineParameter("useHarvestConstraints", "logical", FALSE, NA, NA,
                    paste("If TRUE, `ws3Plan` applies the rules of `harvestConstraints` in the ws3 model:",
                          "`noHarvest` (no harvest in the zone), `minAge` and `rotation` (minimum",
                          "operable age; a stand in several zones takes the largest, and never less",
                          "than `ws3MinHarvestAge`), and `maxShareBelowAge` (in every period, the",
                          "zone's area younger than `belowAge` right after that period's harvest is",
                          "at most `maxShare` of the zone's area; ages in classes of the period length,",
                          "so `belowAge` is in effect rounded up to a multiple of it). A zone whose",
                          "young area exceeds its limit at the start of a period even with no harvest",
                          "gets no harvest in that period and no share constraint for it (with a",
                          "message). Each stand is split by the combination of zones its cells are in",
                          "(one more ws3 theme). Stand areas are true cell areas, as with",
                          "`useStandInventory`: every cell counts as the mean true cell area, so zone",
                          "shares are in effect cell-count shares; on grids whose cell areas vary",
                          "strongly they are approximate. The spatial allocation cuts whole cells, one",
                          "development type and age at a time, so a year's young area can exceed a",
                          "binding share cap: typically by under one cell per zone per year, not a",
                          "guaranteed bound (measure it with a zone-share check of the yearly cuts).",
                          "Across plans, the module keeps the cells it cut (its own cut, or its planned",
                          "rows) and the year: a cut cell with no stand at a later plan (no cohorts, or",
                          "no inventory row) enters the model in its zones as a never-harvested stand",
                          "aged the years since the cut, so it counts in the zone areas, the young",
                          "areas and the over-the-limit check. With `useStandInventory` and an inventory",
                          "column `yearsSinceDisturbance` (NA = none recorded), a pixel is young for",
                          "`maxShareBelowAge` (share rows and the over-the-limit check) by",
                          "min(age, yearsSinceDisturbance) until ws3 harvests it; its age (growth, yields,",
                          "operability) stays the inventory's age. That young clock is in age classes of the",
                          "period length, as ws3's ages (10-year periods: aged 34, disturbed 7 years ago:",
                          "young clock 0); zone names may then not contain '~'.",
                          "Zone layers must be 1 or NA; at most 30",
                          "zone layers (rule zones, plus the THLB with `useThlb`).",
                          "`harvestConstraints` (read only then) is list(zones, rules): `zones` a",
                          "SpatRaster on the grid of pixelGroupMap, one named layer per zone (1 inside,",
                          "NA outside; NULL with no rules), `rules` a data.table, one row per rule",
                          "(ruleID, zoneLayer, type, minAge, maxShare, belowAge, rotationAge; other",
                          "columns such as category and source are not used). Read by column name")),
    defineParameter("skipUnsupportedConstraints", "logical", FALSE, NA, NA,
                    paste("With `useHarvestConstraints`, a rule of another type than noHarvest, minAge,",
                          "rotation or maxShareBelowAge stops the run; if TRUE such rules are dropped",
                          "with a warning instead")),
    defineParameter("planPriority", "numeric", 2, NA, NA,
                    paste("Event priority of `ws3Plan` (lower runs earlier within a year). The default",
                          "runs after biomass_yieldTablesWS3's curve update (priority 1); set it after",
                          "any module whose output the plan reads in the same year")),
    defineParameter("harvestPriority", "numeric", 2.5, NA, NA,
                    paste("Event priority of the yearly `harvest` event. Must be above `planPriority`,",
                          "and before the module that applies `disturbanceTable` when",
                          "`writeDisturbanceTable` is TRUE")),
    defineParameter("pythonSeed", "integer", NA_integer_, 0L, NA,
                    paste("Seed for the random number generators ws3's spatial allocation uses in Python,",
                          "which the R seed does not reach: it picks cells and shuffles blocks with numpy's",
                          "global RandomState. NA (default): nothing is seeded, as before. Set (a",
                          "non-negative integer): just before each plan's spatial allocation, numpy's",
                          "global RandomState and Python's 'random' are seeded from (pythonSeed, year),",
                          "so each plan draws differently and a run with the same R seed and pythonSeed",
                          "repeats exactly"))
  ),
  inputObjects = bindrows(
    expectsInput("cohortData",       "data.table", "LandR cohort data",          "Biomass_core"),
    expectsInput("pixelGroupMap",    "SpatRaster", "Pixel group raster",         "Biomass_core"),
    expectsInput("biomassMap",       "SpatRaster", "Total biomass raster",       "Biomass_core"),
    expectsInput("species",          "data.table", "Species parameters",         "Biomass_borealDataPrep"),
    expectsInput("speciesEcoregion", "data.table",
                 paste("Species x ecoregion params (maxANPP, for site quality). With `curveSource`",
                       "\"yieldCurves\", optional: read with cohortData only for the order of the",
                       "stands"), "Biomass_borealDataPrep"),
    expectsInput("ws3YieldCurves",   "list",
                 paste("Yield curves per dev type: a list named by speciesCode|site_quality|ecoregion,",
                       "each a table of age and vol_m3ha. Read when `curveSource` is",
                       "\"ws3YieldCurves\" (the default), at every plan with stands to plan (it stops",
                       "without it rather than plan on the curves held from an earlier plan);",
                       "with \"yieldCurves\" it is not needed"),
                 "biomass_yieldTablesWS3"),
    expectsInput("yieldCurves",      "data.table",
                 paste("Optional; used only when `curveSource` is \"yieldCurves\". The shared yield",
                       "curves (integrationSchemas::yieldCurvesColumns(), validated): one row per",
                       "curveID and age; the plan reads curveID, age and volume (m3/ha)"), NA),
    expectsInput("regenCurveMap",    "data.table",
                 paste("Optional; used only when `curveSource` is \"yieldCurves\". The curve a",
                       "clear-cut stand regenerates on: data.table(curveID, regenCurveID), one row per",
                       "curve whose stands regenerate on another curve, both IDs in `yieldCurves` (the",
                       "plan stops, naming them, otherwise, or on more than one row per curveID). A",
                       "stand of a mapped curve cut by the plan enters the development type of its",
                       "regenCurveID at age 0, in its own zone combination; the regenCurveID's curve is",
                       "kept in the plan even when no stand uses it yet. NULL (absent, the default) or",
                       "unmapped curves: a cut stand returns to its own curve at age 0, as before"), NA),
    expectsInput("curveFallbacks",   "function",
                 paste("Optional; used only when `missingCurveAction` is \"fallback\". A",
                       "function(curveID, available) giving, for one missing curveID, the candidate",
                       "curve IDs in order of preference (a character vector, possibly empty, with an",
                       "optional attribute \"reason\" of the same length), as",
                       "integrationSchemas::resolveCurves() takes it; the first available candidate is",
                       "used, else the curve with the most requested area. NULL (absent):",
                       "integrationSchemas::curveFallbacksLandR, for LandR keys",
                       "(speciesCode|site_quality|ecoregion, site quality low/med/high); on curveSource",
                       "\"yieldCurves\" with any curveID that is not such a key, no candidates (every",
                       "missing curve takes the generic curve), with a message. Use a package's function or one defined",
                       "at the top level: SpaDES warns about a function that carries a local environment"), NA),
    ## The optional inputs (yieldCurves, regenCurveMap, curveFallbacks and the four below) are read at event time only, so no module needs to create them
    ## before this module's init: the init only checks parameters and schedules events. When no module
    ## creates them, SpaDES may run this init early (with spades.allowInitDuringSimInit); that is harmless.
    expectsInput("standInventory",   "data.table",
                 paste("Optional; used only when `useStandInventory` is TRUE. One row per forested",
                       "pixel for one year: pixelIndex, standID, year, age, leadingSpecies (other",
                       "columns, e.g. stratum and volume, are not used). curveID is read when",
                       "`curveSource` is \"yieldCurves\" (the stand's development type key). An optional",
                       "yearsSinceDisturbance column is used for `maxShareBelowAge` rules (see",
                       "`useHarvestConstraints`)"), NA),
    expectsInput("thlb",             "SpatRaster",
                 paste("Optional; used only when `useThlb` is TRUE. Timber harvesting land base, on",
                       "the grid of pixelGroupMap: 1 inside (operable), NA outside"), NA),
    expectsInput("harvestConstraints", "list",
                 paste("Optional; used only when `useHarvestConstraints` is TRUE. list(zones, rules):",
                       "`zones` a SpatRaster on the grid of pixelGroupMap, one named layer per zone",
                       "(1 inside, NA outside; NULL with no rules), `rules` a data.table, one row per",
                       "rule (ruleID, zoneLayer, type, minAge, maxShare, belowAge, rotationAge; other",
                       "columns such as category and source are not used). Read by column name"), NA),
    expectsInput("disturbanceTable", "data.table",
                 paste("Optional. Table of disturbance rows shared between modules. Planned rows are",
                       "appended to it when `writeDisturbanceTable` is TRUE; created if absent"), NA),
    expectsInput("appliedDisturbances", "data.table",
                 paste("Optional (e.g. from disturbanceApply_LandR); used only when",
                       "`writeDisturbanceTable` is TRUE. The latest year's applied disturbance rows;",
                       "cells another source hit since the plan get no planned row"), NA)
  ),
  outputObjects = bindrows(
    createsOutput("rstCurrentHarvest",  "SpatRaster", paste("The year's planned clearcut raster (1 where ws3 allocated",
                                                            "the cut to this year, NA elsewhere), or NULL in a year with",
                                                            "none. This module cuts it only when `applyHarvest` is TRUE")),
    createsOutput("cohortData",         "data.table", paste("Cohorts of pixel groups left with no cells after harvest are removed",
                                                            "(unchanged when `applyHarvest` is FALSE)")),
    createsOutput("pixelGroupMap",      "SpatRaster", paste("Harvested cells set to 0 (forest with no cohorts);",
                                                            "unchanged when `applyHarvest` is FALSE")),
    createsOutput("ws3HarvestSchedule", "data.table", "WS3 harvest schedule for reporting"),
    createsOutput("disturbanceTable",   "data.table",
                  paste("Only when `writeDisturbanceTable` is TRUE: each year's planned rows (one per",
                        "clearcut cell) appended to the shared disturbance table"))
  )
))

doEvent.biomass_ws3Harvest <- function(sim, eventTime, eventType) {
  switch(eventType,
    init = {
      ## Only checks that Python ws3 is available, checks parameters and schedules events. It reads
      ## no other module's objects and puts no Python object in the simList, so it may run before the
      ## other modules' inits (SpaDES runs it during simInit with spades.allowInitDuringSimInit, as it
      ## has inputs no module creates). The ws3 model is built at the first ws3Plan (.ws3BuildModel()).
      .ws3CheckAvailable()   # every run plans with ws3: fail now, not at the first plan
      if (isTRUE(P(sim)$writeDisturbanceTable) && length(P(sim)$harvestPrescription) != 1L)
        stop("harvestPrescription must be a single string (or NA_character_)")
      checkAreaTarget(P(sim)$harvestAreaTarget, P(sim)$harvestAreaTolerance)
      checkCurveSource(P(sim)$curveSource, P(sim)$missingCurveAction, P(sim)$useStandInventory)
      prio <- c(P(sim)$planPriority, P(sim)$harvestPriority)
      if (length(P(sim)$planPriority) != 1L || length(P(sim)$harvestPriority) != 1L ||
          !is.numeric(prio) || !all(is.finite(prio)) || prio[1] >= prio[2])
        stop("planPriority and harvestPriority must be single finite numbers, ",
             "planPriority below harvestPriority")

      sim <- scheduleEvent(sim, start(sim), "biomass_ws3Harvest", "ws3Plan",
                           eventPriority = P(sim)$planPriority)    # default: after updateCurves (1)
      sim <- scheduleEvent(sim, start(sim), "biomass_ws3Harvest", "harvest",
                           eventPriority = P(sim)$harvestPriority) # default: after ws3Plan, before growth
    },
    ws3Plan = {
      ## a new plan: start collecting the cells other sources disturb from this year on
      if (isTRUE(P(sim)$writeDisturbanceTable)) {
        sim$.ws3PlanYear <- as.integer(time(sim))
        sim$.ws3DisturbedSincePlan <- integer()
        ## the applied rows already there: the plan sees their effect, so they do not count as
        ## "since the plan". The apply step replaces the object each year, so while it is still
        ## this one, nothing new has been applied.
        sim$.ws3AppliedAtPlan <- sim$appliedDisturbances
      }
      if (is.null(sim$.ws3fm)) sim <- .ws3BuildModel(sim)   # the first plan builds the ws3 model
      sim <- .ws3Plan(sim)
      sim <- scheduleEvent(sim, time(sim) + P(sim)$ws3PeriodLength,
                           "biomass_ws3Harvest", "ws3Plan", eventPriority = P(sim)$planPriority)
    },
    harvest = {
      ## the cut ws3Plan allocated to this year
      clearcut <- readHarvestYear(time(sim), file.path(outputPath(sim), "harvest"))
      clearcutVals <- if (is.null(clearcut)) NULL else terra::values(clearcut, mat = FALSE)
      ## the year's planned rows, from the state before this module's own cut
      if (isTRUE(P(sim)$writeDisturbanceTable)) {
        if (!is.null(sim$.ws3PlanYear) &&
            !identical(sim$appliedDisturbances, sim$.ws3AppliedAtPlan))
          sim$.ws3DisturbedSincePlan <- union(sim$.ws3DisturbedSincePlan,
            disturbedByOtherSources(sim$appliedDisturbances, sim$.ws3PlanYear))
        skips <- plannedSkips(clearcutCells(clearcutVals), sim$cohortData, sim$pixelGroupMap,
                              disturbedSincePlan = sim$.ws3DisturbedSincePlan,
                              disturbanceTable = sim$disturbanceTable, year = time(sim))
        msg <- skipMessage(skips, time(sim))
        if (!is.null(msg)) message(msg)
        planned <- plannedRowsFromAllocation(clearcutVals, time(sim), P(sim)$harvestPrescription,
                                             skipCells = skips$pixelIndex)
        sim$disturbanceTable <- if (is.null(sim$disturbanceTable)) planned else
          rbind(sim$disturbanceTable, planned, fill = TRUE)
      }
      if (!is.null(clearcut)) {
        ## with applyHarvest FALSE, cohorts are left for a module that applies the planned rows
        if (isTRUE(P(sim)$applyHarvest)) {
          res <- applyHarvestAction("clearcut", clearcutVals, sim$cohortData, sim$pixelGroupMap)
          sim$cohortData    <- res$cohortData
          sim$pixelGroupMap <- res$pixelGroupMap
        }
        sim$rstCurrentHarvest <- clearcut
      } else {
        sim$rstCurrentHarvest <- NULL   # no cut this year: do not leave last year's showing
      }
      ## with harvest constraints, keep this module's cuts (its own, and its planned rows) for the
      ## later plans' zone shares (R/cutHistory.R)
      if (isTRUE(P(sim)$useHarvestConstraints)) {
        cutNow <- integer()
        if (isTRUE(P(sim)$applyHarvest)) cutNow <- clearcutCells(clearcutVals)
        if (isTRUE(P(sim)$writeDisturbanceTable)) cutNow <- union(cutNow, planned$pixelIndex)
        sim$.ws3CutHistory <- recordCuts(sim$.ws3CutHistory, cutNow, time(sim))
      }
      sim <- scheduleEvent(sim, time(sim) + 1, "biomass_ws3Harvest", "harvest",
                           eventPriority = P(sim)$harvestPriority)
    }
  )
  invisible(sim)
}

## Stops, with the message .ws3BuildModel() gives when the import fails, if Python ws3 is not
## available. Called by init, so a missing ws3 is reported before the other modules' inits and the
## first plan run. Nothing is put in the simList.
.ws3CheckAvailable <- function() {
  ok <- tryCatch(isTRUE(reticulate::py_module_available("ws3")),
                 error = function(e) structure(FALSE, msg = conditionMessage(e)))
  if (!isTRUE(ok))
    stop("biomass_ws3Harvest: cannot import Python 'ws3'. ",
         "Run: pip install ws3\nOriginal error: ",
         if (is.null(attr(ok, "msg"))) "Python module 'ws3' is not available" else attr(ok, "msg"))
  invisible(TRUE)
}

## Builds the ws3 ForestModel (sim$.ws3fm) in the Python session: an empty model with the period
## length, horizon and base year of the parameters, 3 placeholder themes (4 with zones), and the
## clearcut and null actions. Called by the first ws3Plan event, not by init, so that no Python
## object is in the simList before the first plan (e.g. while other modules' inits run, or are cached).
.ws3BuildModel <- function(sim) {
  # verify Python ws3 is importable
  ws3 <- tryCatch(
    reticulate::import("ws3"),
    error = function(e) stop(
      "biomass_ws3Harvest: cannot import Python 'ws3'. ",
      "Run: pip install ws3\nOriginal error: ", e$message
    )
  )

  ws3ModelPath <- file.path(outputPath(sim), "ws3")
  if (!dir.exists(ws3ModelPath)) dir.create(ws3ModelPath, recursive = TRUE)
  sim$.ws3fm <- ws3$forest$ForestModel(
    model_name    = "LandR_WS3",
    model_path    = ws3ModelPath,
    base_year     = as.integer(P(sim)$ws3BaseYear),
    horizon       = as.integer(P(sim)$ws3Horizon),
    period_length = as.integer(P(sim)$ws3PeriodLength)
  )
  # Register 3 placeholder themes (speciesCode, site_quality, ecoregion) before
  # adding any actions. nthemes() must equal len(dtype_key) = 3 or ws3 will
  # raise IndexError: tuple index out of range when applying actions.
  # With the THLB or harvest constraints, a 4th theme holds each stand's zone combination.
  sim$.ws3fm$`_themes` <- reticulate::py_eval(if (.ws3UseZones(sim)) "[{}, {}, {}, {}]" else "[{}, {}, {}]")

  # Register "clearcut" as a harvest action (is_harvest=True) with a minimum
  # age operability constraint, following the spades_ws3 bootstrap_actions pattern.
  # Also register "null" as the grow-in-place action via add_null_action().
  # acodes passed to add_problem must include both.
  py_main <- reticulate::import_main()
  py_main$`_ws3fm_init`          <- sim$.ws3fm
  py_main$`_ws3_min_harvest_age` <- as.integer(P(sim)$ws3MinHarvestAge)
  reticulate::py_run_string("
import ws3.forest as _ws3f_mod
_fm   = _ws3fm_init
_mask = tuple(['?'] * _fm.nthemes())
_oe   = '_age >= %d and _age <= %d' % (_ws3_min_harvest_age, _fm.max_age)
_tgt  = [(_mask, 1.0, None, None, None, None, None)]
_fm.actions['clearcut']     = _ws3f_mod.Action('clearcut', targetage=0, is_harvest=True)
_fm.oper_expr['clearcut']   = {_mask: _oe}
_fm.transitions['clearcut'] = {_mask: {'': _tgt}}
_fm.add_null_action()   # registers 'null' grow-in-place action
del _fm, _ws3fm_init
")
  sim
}

.ws3Plan <- function(sim) {
  # Clear this period's clearcut rasters first, so a failed solve leaves no stale ones from an
  # earlier run for the harvest event to apply
  harvestPath <- file.path(outputPath(sim), "harvest")
  unlink(file.path(harvestPath, sprintf("clearcut_%d.tif",
                                        time(sim) + seq_len(P(sim)$ws3PeriodLength) - 1)))
  # nor a stale missing-curve report, on the paths that write one (the defaults touch no such file)
  if (identical(P(sim)$curveSource, "yieldCurves") || !identical(P(sim)$missingCurveAction, "skip"))
    unlink(missingCurvesFile(outputPath(sim), time(sim)))

  ws3 <- reticulate::import("ws3")
  fm  <- sim$.ws3fm

  useCurveID     <- identical(P(sim)$curveSource, "yieldCurves")
  resolveMissing <- useCurveID || !identical(P(sim)$missingCurveAction, "skip")

  # ── 1. Bin site quality (use max maxANPP across ecoregions per species as ceiling) ──
  # Not with curveSource "yieldCurves": the stands' keys are the inventory's curveIDs, from any curve
  # provider, and the stands come from the inventory alone (no binning, no cohort lookup)
  cd <- NULL
  if (!useCurveID) cd <- binPlanCohorts(sim$cohortData, sim$speciesEcoregion)   # R/siteQuality.R

  # ── 2. Stands and the map of their cells ────────────────────────────────────
  # By default the cohorts and pixel groups: buildWs3Inventory() and buildInventoryRaster() take
  # each pixel group's largest cohort. With useStandInventory, one row per inventory stand (a
  # largest-cohort row already) and a map of standIDs in place of the pixel group map.
  # With the inventory, every cell counts as the mean true cell area (cellArea), in the LP and in
  # the spatial allocation; by default ws3's (x resolution)^2 (cellArea NULL).
  # With useThlb or useHarvestConstraints, each stand is then split by the zone combination of its
  # cells (zoneStands()), and every cell counts as the mean true cell area, as with the inventory.
  # With curveSource "yieldCurves" (always with the inventory), each stand is built from the
  # inventory alone and carries its curveID, its development type key (curveStandsFromInventory());
  # only the stands' order is taken from the cohorts (binned as the default path bins them, when
  # cohortData and speciesEcoregion are there), so that LandR-keyed plans are unchanged. Unless
  # curveSource and missingCurveAction are both at their defaults, missing curves are resolved
  # below (R/yieldCurveSource.R); `.standID` keeps each stand's ID for that report.
  stands   <- cd
  standMap <- sim$pixelGroupMap
  cellArea <- NULL
  useZones <- .ws3UseZones(sim)
  if (resolveMissing && !is.null(stands)) stands[, .standID := pixelGroup]
  if (isTRUE(P(sim)$useStandInventory)) {
    if (is.null(sim$standInventory))
      stop("useStandInventory is TRUE but standInventory is not supplied")
    px <- inventoryPixels(sim$standInventory, sim$pixelGroupMap, year = time(sim), curveID = useCurveID)
    if (nrow(px) == 0L) {
      message("biomass_ws3Harvest: standInventory has no pixels to plan at year ", time(sim),
              " — no harvest this period")
      sim$ws3HarvestSchedule <- NULL
      return(sim)
    }
    ## with curveSource "yieldCurves", a stand whose pixels carry several curveIDs becomes one stand
    ## per curveID (new block IDs; R/standsFromInventory.R)
    if (useCurveID) {
      px <- splitStandsByCurve(px)
      if (!is.null(attr(px, "nSplit")))
        message("biomass_ws3Harvest: year ", time(sim), ": ", attr(px, "nSplit"), " stand(s) with ",
                "more than one curveID split into one stand per curveID (", data.table::uniqueN(px$blockID),
                " stands planned)")
    }
    stands    <- if (useCurveID)
      curveStandsFromInventory(px, sim$pixelGroupMap,
                               groupOrder = planGroupOrder(sim$cohortData, sim$speciesEcoregion)) else
      standsFromInventory(px, cd, sim$pixelGroupMap)
    standMap  <- standMapFromInventory(px, sim$pixelGroupMap)
    if (useCurveID) ws3CurveKeys(unique(stands$curveID), "standInventory")   # stops on IDs ws3 cannot hold
    if (resolveMissing) {
      lookup <- attr(stands, "standLookup")
      stands[, .standID := lookup$standID[match(pixelGroup, lookup$blockID)]]
    }
  }
  ## with harvest constraints, cells this module cut that have no stand now count in their zones as
  ## young, aging, never-harvested stands (R/cutHistory.R)
  nCut <- 0L
  if (isTRUE(P(sim)$useHarvestConstraints)) {
    withCuts <- addCutStands(stands, standMap, sim$.ws3CutHistory, time(sim))
    stands   <- withCuts$stands
    standMap <- withCuts$standMap
    sim$.ws3CutHistory <- withCuts$history
    nCut     <- withCuts$nCells
  }
  zoneRules <- NULL
  if (useZones) {
    zoneIn <- .ws3ZoneInputs(sim)
    zoneRules <- zoneIn$rules
    ## with the inventory's yearsSinceDisturbance and a share rule, a pixel is young by
    ## min(age, yearsSinceDisturbance): its young-clock offset goes into its zone theme value
    youngOffset <- NULL
    if (isTRUE(P(sim)$useStandInventory) && "yearsSinceDisturbance" %in% names(sim$standInventory) &&
        any(zoneRules$type == "maxShareBelowAge")) {
      share <- zoneRules[type == "maxShareBelowAge"]
      shareZones <- intersect(unique(share$zoneLayer), names(zoneIn$member))
      inShare <- if (length(shareZones))
        rowSums(as.matrix(zoneIn$member[, shareZones, drop = FALSE])) > 0 else
        rep(FALSE, nrow(zoneIn$member))
      youngOffset <- inventoryYoungOffset(sim$standInventory, px, P(sim)$ws3PeriodLength,
                                          inShareZone = inShare,
                                          maxBelowAge = max(as.numeric(share$belowAge)))
    }
    split    <- zoneStands(stands, standMap, zoneIn$member, youngOffset = youngOffset)
    stands   <- split$stands
    standMap <- split$standMap
  }
  if (isTRUE(P(sim)$useStandInventory) || useZones) {
    pixelArea <- ws3StandArea(standMap)
    cellArea  <- attr(pixelArea, "cellArea_ha")
  } else {
    pixelArea <- ws3PixelArea(standMap)
  }
  extraThemes <- if (useZones) "zoneCombo" else character(0)

  # The plan's yield curves, by development type key (without the zone combination)
  if (useCurveID) {
    if (is.null(sim$yieldCurves))
      stop("curveSource is \"yieldCurves\" but yieldCurves is not supplied")
    curves <- yieldCurvesToWs3(sim$yieldCurves)
    ## with regenCurveMap, both IDs of each row count as used in usableCurves(): a valid unused curve
    ## is kept anyway, but a key clash with them stops (ws3KeyMap()) instead of dropping the map's
    ## curve. regenTargets() stops on a map that does not fit (R/regenTransitions.R)
    regenMap <- sim$regenCurveMap
    regenKeep <- tryCatch(regenTargets(regenMap, curves),
                          error = function(e) stop("biomass_ws3Harvest: year ", time(sim), ": ",
                                                   conditionMessage(e), call. = FALSE))
    if (length(regenKeep)) regenKeep <- unique(c(as.character(regenMap$curveID), regenKeep))
    ## curves no stand uses whose IDs ws3 cannot hold are dropped, with a warning (the stands' own
    ## IDs were checked above)
    curves <- usableCurves(curves, c(stands$curveID[!stands$speciesCode %in% cutNotRegeneratedCode],
                                     regenKeep))
  } else {
    ## the ws3 model lives across plans: without this plan's curves it would plan on old ones
    if (is.null(sim$ws3YieldCurves))
      stop("biomass_ws3Harvest: year ", time(sim), ": ws3YieldCurves is not supplied; with ",
           "curveSource = \"ws3YieldCurves\" (the default) every plan needs it", call. = FALSE)
    curves <- sim$ws3YieldCurves
  }
  if (nCut > 0L)   # the cut cells' development type: no volume
    curves[[cutNotRegeneratedKey()]] <- cutNotRegeneratedCurve(reticulate::py_to_r(fm$max_age))
  if (resolveMissing) {
    ## with "fallback", the candidates come from `curveFallbacks`; NULL: curveFallbacksLandR for LandR
    ## keys, else none (the generic curve) (defaultCurveFallbacks(), R/yieldCurveSource.R)
    fallbacks <- integrationSchemas::curveFallbacksLandR
    if (identical(P(sim)$missingCurveAction, "fallback")) {
      if (!is.null(sim$curveFallbacks)) {
        if (!is.function(sim$curveFallbacks))
          stop("biomass_ws3Harvest: curveFallbacks must be a function(curveID, available) or NULL, not ",
               class(sim$curveFallbacks)[1], call. = FALSE)
        fallbacks <- sim$curveFallbacks
      } else {
        fallbacks <- defaultCurveFallbacks(stands$curveID[!stands$speciesCode %in% cutNotRegeneratedCode],
                                           curveKeys = useCurveID)
        if (identical(fallbacks, genericOnlyFallbacks))
          message("biomass_ws3Harvest: year ", time(sim), ": no curveFallbacks supplied and the curve IDs ",
                  "are not LandR keys (speciesCode|site_quality|ecoregion): a missing curve takes the ",
                  "generic curve (the one with the most requested area), not the LandR fallback rule")
      }
    }
    resolved <- tryCatch(resolveStandCurves(stands, pixelArea, curves, P(sim)$missingCurveAction,
                                            curveKeys = useCurveID, fallbacks = fallbacks),
                         error = function(e) stop("biomass_ws3Harvest: year ", time(sim), ": ",
                                                  conditionMessage(e), call. = FALSE))
    curves <- resolved$curves
    if (nrow(resolved$missing)) {
      f <- missingCurvesFile(outputPath(sim), time(sim))
      dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
      data.table::fwrite(resolved$missing, f)
      if (identical(P(sim)$missingCurveAction, "fallback"))
        message("biomass_ws3Harvest: year ", time(sim), ": ", nrow(resolved$missing),
                " curve ID(s) have no yield curve; ", round(sum(resolved$missing$area), 2),
                " ha planned on fallback curves (", basename(f), ")")
    }
    if (!is.null(resolved$stopMessage))   # "stop": after the report is written
      stop("biomass_ws3Harvest: year ", time(sim), ": ", resolved$stopMessage, call. = FALSE)
  }
  ## with curveSource "yieldCurves", the curve IDs (resolved above as the provider names them)
  ## become ws3 keys: three-part IDs as they are, others (ID, "_", "_") (ws3KeyMap())
  if (useCurveID) {
    keyOf <- tryCatch(ws3KeyMap(c(names(curves), stands$curveID)),
                      error = function(e) stop("biomass_ws3Harvest: year ", time(sim), ": ",
                                               conditionMessage(e), call. = FALSE))
    names(curves) <- unname(keyOf[names(curves)])
    stands[, curveID := unname(keyOf[curveID])]
  }

  # ── 3. Build inventory table ────────────────────────────────────────────────
  inv <- buildWs3Inventory(stands, pixelArea,
    periodLength  = P(sim)$ws3PeriodLength,
    minHarvestAge = P(sim)$ws3MinHarvestAge,
    extraThemes   = extraThemes,
    curveKeys     = useCurveID
  )

  if (sum(inv$area_ha) <= 0) {
    warning("biomass_ws3Harvest: no forest to plan at year ", time(sim), " — no harvest this period")
    sim$ws3HarvestSchedule <- NULL
    return(sim)
  }

  # ── 4. Load inventory and yield curves into WS3 ─────────────────────────────
  core      <- reticulate::import("ws3.core")
  zip_lists <- reticulate::py_eval("lambda a, v: list(zip(a, v))")
  # ws3 dtype keys are tuples of theme strings, not flat pipe-joined strings.
  # match_mask() uses key[ti] integer indexing, which requires a tuple.
  # reticulate::tuple(...) requires individual args, not a vector — use do.call
  to_dtkey <- function(key) do.call(reticulate::tuple, as.list(strsplit(key, "|", fixed = TRUE)[[1]]))

  # Python-side dtype guard: keeps the 'key in dict' check entirely in Python to
  # avoid reticulate bool-conversion issues. Returns True only for newly created
  # dtypes so the caller knows whether to attach a yield curve.
  reticulate::py_run_string("
def _ws3_ensure_dtype(fm, dtkey):
    if dtkey not in fm.dtypes:
        fm.create_dtype_fromkey(dtkey)
        return True   # newly created — caller should add ycomp
    return False      # already existed
")
  ensure_dtype <- reticulate::py_eval("_ws3_ensure_dtype")

  # With zones, one development type per curve and zone combination of this plan's stands
  dtKeys <- names(curves)
  curveOf <- dtKeys
  if (useZones) {
    combos  <- unique(stands$zoneCombo)
    curveOf <- rep(dtKeys, each = length(combos))
    dtKeys  <- paste(curveOf, rep(combos, times = length(names(curves))), sep = "|")
  }
  # The ws3 model lives across plans. By default a development type gets its curve when it is
  # created and keeps it (as before). Unless curveSource and missingCurveAction are both at their
  # defaults, the curve a development type holds is recorded (sim$.ws3AttachedCurves, by full key)
  # and replaced at each plan where this plan's curve differs (a fallback whose real curve has
  # arrived, or another fallback), and stands whose key has no curve this plan are left out even if
  # an earlier plan created their development type, so the model uses what this plan's report says.
  attached <- if (resolveMissing && !is.null(sim$.ws3AttachedCurves)) sim$.ws3AttachedCurves else list()
  for (k in seq_along(dtKeys)) {
    key        <- curveOf[k]
    curve_data <- curves[[key]]
    dtkey      <- to_dtkey(dtKeys[k])   # Python tuple e.g. ('Pice_mar', 'med', 'ECO_1')
    ages       <- as.integer(curve_data$age)
    vols       <- as.numeric(curve_data$vol_m3ha)

    # Create dtype and attach yield curve on first encounter (by default, only then)
    created <- reticulate::py_to_r(ensure_dtype(fm, dtkey))
    replace <- !created && resolveMissing && !identical(attached[[dtKeys[k]]], list(ages, vols))
    if (created || replace) {
      pts      <- zip_lists(reticulate::r_to_py(ages), reticulate::r_to_py(vols))
      ws3_curve <- core$Curve(key,
        points        = pts,
        type          = "a",
        period_length = fm$period_length,
        xmax          = fm$max_age)
      if (created) fm$dt(dtkey)$add_ycomp("a", "vol", ws3_curve) else
        fm$dt(dtkey)$add_ycomp("a", "vol", ws3_curve, first_match = FALSE)   # replaces the curve
    }
    if (resolveMissing) attached[[dtKeys[k]]] <- list(ages, vols)
  }
  if (resolveMissing) sim$.ws3AttachedCurves <- attached

  loadWs3Inventory(fm, inv, keys = if (resolveMissing) dtKeys else NULL)
  ## on the curve-slot paths, every stand may have lost its curve since an earlier plan (skip): then
  ## nothing is left to plan, as with no forest (the defaults keep earlier types and never get here)
  if (resolveMissing && sum(inv$area_ha[inv$devTypeKey %in% dtKeys]) <= 0) {
    warning("biomass_ws3Harvest: no stand with a yield curve to plan at year ", time(sim),
            " — no harvest this period")
    sim$ws3HarvestSchedule <- NULL
    return(sim)
  }

  ## regenCurveMap (curveSource "yieldCurves"): the clearcut of a mapped curve's development types
  ## goes to its regenCurveID's, in the same zone combination; every target type was created above
  ## with its curve. Set at every plan with a map, and once more to reset them after the map is gone
  ## (R/regenTransitions.R). With no map ever, nothing here runs.
  if (useCurveID && (length(regenKeep) || isTRUE(sim$.ws3RegenSet))) {
    tryCatch(ws3SetRegenTransitions(fm, if (length(regenKeep)) regenMap else NULL, keyOf,
                                    zoneCombos = if (useZones) unique(stands$zoneCombo) else NULL),
             error = function(e) stop("biomass_ws3Harvest: year ", time(sim), ": ",
                                      conditionMessage(e), call. = FALSE))
    sim$.ws3RegenSet <- length(regenKeep) > 0L
  }

  # Register 'vol' in fm$ynames so compile_product() can substitute it.
  # add_ycomp() on a dtype does NOT update fm$ynames; compile_product() checks
  # fm$ynames before doing the token substitution, so without this line it
  # eval()s the literal string 'vol' and raises NameError.
  fm$ynames$add("vol")

  # Harvest constraints: the harvest operability of every development type from its zone
  # combination, and the young-area share rows, merged into add_problem() below. After every
  # development type exists and the inventory is loaded, before compile_actions().
  zoneCons <- NULL
  if (useZones) {
    zoneCons <- ws3AddConstraintRules(fm, zoneRules, minHarvestAge = P(sim)$ws3MinHarvestAge,
                                      youngClock = !is.null(youngOffset),
                                      acode = "clearcut", zoneTheme = 4L)
    ## cut cells with no stand are never harvested (they have no cohorts)
    if (isTRUE(P(sim)$useHarvestConstraints))
      ws3SetInoperable(fm, cutNotRegeneratedCode, theme = 1L, acode = "clearcut")
  }

  # Propagate actions/transitions to all dtypes, then reset simulation state
  # so initialize_areas() builds the period-0 area accounting from current inventory.
  # Both steps mirror the spades_ws3 bootstrap_forestmodel + simulate_harvest pattern.
  fm$compile_actions()
  fm$reset()

  # ── 5. Solve ────────────────────────────────────────────────────────────────
  ws3solver <- tolower(P(sim)$ws3Solver)

  # Objective (z): maximise total harvested volume using fm.is_harvest() so the
  # check respects ws3's action registry (is_harvest=True on 'clearcut').
  # fm.compile_product() evaluates the named ycomp expression at the correct age,
  # matching the spades_ws3 cmp_c_z pattern.
  reticulate::py_run_string("
from functools import partial as _partial

def _lndr_z(fm, path, expr='vol'):
    result = 0.
    for t, n in enumerate(path, start=1):
        d = n.data()
        if fm.is_harvest(d['acode']):
            result += fm.compile_product(t, expr, d['acode'], [d['dtk']], d['age'], coeff=False)
    return result

def _lndr_cflw(fm, path, expr='vol', mask=None):
    result = {}
    for t, n in enumerate(path, start=1):
        d = n.data()
        if mask and not fm.match_mask(mask, d['dtk']): continue
        if fm.is_harvest(d['acode']):
            result[t] = fm.compile_product(t, expr, d['acode'], [d['dtk']], d['age'], coeff=False)
    return result
")
  z_fn    <- reticulate::py_eval("_partial(_lndr_z,    expr='vol')")
  cflw_fn <- reticulate::py_eval("_partial(_lndr_cflw, expr='vol')")

  # By default, even flow: every period's volume within 5% of the period-1 harvest. With
  # harvestAreaTarget, instead every period's harvested area at the target (R/harvestBridge.R).
  acodes_py <- reticulate::r_to_py(list("null", "clearcut"))
  ws3opt    <- reticulate::import("ws3.opt")
  areaRows  <- NULL
  if (is.na(P(sim)$harvestAreaTarget)) {
    cflw_e_py <- ws3FlowConstraints("cflw_vol", P(sim)$ws3Horizon, 0.05)
    coeff_py  <- reticulate::r_to_py(list(z = z_fn, cflw_vol = cflw_fn))
  } else {
    cflw_e_py <- NULL
    coeff_py  <- reticulate::r_to_py(list(z = z_fn))
    areaRows  <- ws3AreaTargetRows("harvestArea", P(sim)$ws3Horizon,
                                   P(sim)$harvestAreaTarget * P(sim)$ws3PeriodLength,
                                   P(sim)$harvestAreaTolerance)
    coeff_py$update(areaRows$coeffFuncs)
  }
  cgen_py  <- if (is.null(areaRows)) NULL else areaRows$cgenData
  if (!is.null(zoneCons)) {
    coeff_py$update(zoneCons$coeffFuncs)
    if (is.null(cgen_py)) cgen_py <- zoneCons$cgenData else cgen_py$update(zoneCons$cgenData)
  }

  ws3LogPath <- file.path(outputPath(sim), "ws3_python_error.log")
  p <- tryCatch(
    fm$add_problem(
      name        = "harvest",
      coeff_funcs = coeff_py,
      cflw_e      = cflw_e_py,
      cgen_data   = cgen_py,
      acodes      = acodes_py,
      sense       = ws3opt$SENSE_MAXIMIZE,
      solver      = ws3solver,
      verbose     = TRUE
    ),
    error = function(e) {
      reticulate::py_run_string(sprintf("
import traceback as _tb, os
_ws3_tb = ''.join(_tb.format_exc())
os.makedirs('%s', exist_ok=True)
with open('%s', 'w') as _f:
    _f.write('add_problem error\\n' + _ws3_tb)
", outputPath(sim), ws3LogPath))
      message("Python traceback from add_problem:\n",
              reticulate::py_eval("_ws3_tb"))
      stop(e)
    }
  )
  tryCatch(
    p$solve(),
    error = function(e) {
      reticulate::py_run_string(sprintf("
import traceback as _tb, os
_ws3_tb = ''.join(_tb.format_exc())
os.makedirs('%s', exist_ok=True)
with open('%s', 'w') as _f:
    _f.write('solve error\\n' + _ws3_tb)
", outputPath(sim), ws3LogPath))
      message("Python traceback from solve:\n",
              reticulate::py_eval("_ws3_tb"))
      stop(e)
    }
  )

  if (p$status() != "optimal") {
    warning("biomass_ws3Harvest: WS3 solve status '", p$status(),
            "' at year ", time(sim), " — skipping harvest this period")
    sim$ws3HarvestSchedule <- NULL   # so the previous period's schedule is not reported again
    return(sim)
  }

  applyWs3Solution(fm, p)

  # ── 6. Build inventory raster and allocate spatial harvest schedule ──────────
  # ForestRaster is re-initialised each period from current forest state so the
  # inventory always reflects Biomass_core's growth model rather than ws3 age tracking.
  # horizon=1 allocates the current period only; allocate_schedule writes one
  # clearcut_{year}.tif per annual sub-step consumed by step 8 below.
  outDir <- file.path(outputPath(sim), "harvest")
  dir.create(outDir, showWarnings = FALSE, recursive = TRUE)

  invRast <- buildInventoryRaster(
    cohortData    = stands,
    pixelGroupMap = standMap,
    period_length = as.integer(P(sim)$ws3PeriodLength),
    base_year     = as.integer(time(sim)),
    out_dir       = outDir,
    extraThemes   = extraThemes,
    curveKeys     = useCurveID
  )

  ws3AllocateSpatial(fm, invRast$hdt_table, invRast$path, outDir,
                     baseYear     = as.integer(time(sim)),
                     periodLength = as.integer(P(sim)$ws3PeriodLength),
                     cellArea     = cellArea,
                     seed         = pythonSeedArg(P(sim)$pythonSeed)) # NULL when NA: nothing seeded

  # ── 7. Record schedule for reporting ────────────────────────────────────────
  # compile_product(t, 'vol', acode='clearcut') reads fm.applied_actions[t]
  # (populated by p$solve()) and returns sum(vol * area) across all dev types
  # and ages — giving us the true per-period harvested volume.
  py_main <- reticulate::import_main()
  py_main$`_ws3fm_sched` <- fm
  reticulate::py_run_string("
import pandas as _pd
_sched_df = _pd.DataFrame(
    [(int(_t), float(_ws3fm_sched.compile_product(_t, 'vol', acode='clearcut') or 0.0))
     for _t in _ws3fm_sched.periods],
    columns=['period', 'vol_harvested']
)
")
  sim$ws3HarvestSchedule <- data.table::as.data.table(reticulate::py_eval("_sched_df"))

  # The harvest event applies the clearcut rasters, one year at a time
  sim
}

## TRUE when the plan splits stands by zone (useThlb or useHarvestConstraints)
.ws3UseZones <- function(sim) isTRUE(P(sim)$useThlb) || isTRUE(P(sim)$useHarvestConstraints)

## The zones of the plan: list(member, rules). `member` is zoneMembership() of pixelGroupMap's
## cells (the rule zones, then "notThlb" with useThlb); `rules` the rules to apply, with a
## noHarvest rule on "notThlb" with useThlb.
.ws3ZoneInputs <- function(sim) {
  template <- sim$pixelGroupMap
  hc <- list(zones = NULL, rules = data.table(ruleID = character(), zoneLayer = character(),
                                              type = character()))
  if (isTRUE(P(sim)$useHarvestConstraints)) {
    if (is.null(sim$harvestConstraints))
      stop("useHarvestConstraints is TRUE but harvestConstraints is not supplied")
    hc <- readHarvestConstraints(sim$harvestConstraints, template,
                                 skipUnsupported = P(sim)$skipUnsupportedConstraints,
                                 useThlb = isTRUE(P(sim)$useThlb))
  }
  operable <- if (isTRUE(P(sim)$useThlb)) readThlb(sim$thlb, template) else NULL
  rules <- hc$rules
  if (!is.null(operable))
    rules <- rbind(rules, data.table(ruleID = notThlbZone, zoneLayer = notThlbZone, type = "noHarvest"),
                   fill = TRUE)
  list(member = zoneMembership(template, hc$zones, operable), rules = rules)
}
