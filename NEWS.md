# biomass_ws3Harvest (development version)

## Regenerated-stand curves: `regenCurveMap` (0.4.0)

* New optional input `regenCurveMap` (`data.table(curveID, regenCurveID)`), read only with
  `curveSource = "yieldCurves"`: a stand of a mapped curve that the plan clear-cuts regenerates on the
  `regenCurveID`'s curve at age 0, in its own zone combination, instead of on its own curve. Both IDs must
  be in `yieldCurves` (the plan stops, naming them, otherwise, or on more than one row per `curveID`); a
  target curve no stand uses yet is kept and gets its development types, with its curve, in every zone
  combination before the actions are compiled (`regenTargets()`, `ws3SetRegenTransitions()`,
  `R/regenTransitions.R`). The transitions are set on the ws3 development types at every plan with a map,
  and set back when a later plan has none.

| Setting | Before | Now |
|---|---|---|
| defaults (`"ws3YieldCurves"`), with or without `regenCurveMap` | as 0.3.2 | unchanged (map not read) |
| `"yieldCurves"`, no `regenCurveMap` (or no rows) | as 0.3.2 | unchanged |
| `"yieldCurves"`, `regenCurveMap` | (input did not exist) | cut stands of mapped curves regenerate on their `regenCurveID` |
| `"yieldCurves"`, `regenCurveMap` naming an ID not in `yieldCurves` | (input did not exist) | stops, naming it |

## Fixes on the `"yieldCurves"` path (0.3.2)

* A multi-year `speciesEcoregion` (one row per species, ecoregion and year) no longer stops the plan on
  `curveSource = "yieldCurves"`. The stand order there comes from `planGroupOrder()`, which merged every
  `speciesEcoregion` row with the cohorts; with several years per key the merge multiplied the rows and
  data.table stopped. Only the unique (`speciesCode`, `ecoregionGroup`) keys go into that merge now, so a
  single-year table gives the same order as before and a multi-year one plans. The rule for choosing a
  year when LandR site quality is computed is unchanged (a separate item).
* With `missingCurveAction = "fallback"` and no `curveFallbacks`, on `curveSource = "yieldCurves"`, the
  LandR fallback rule (`curveFallbacksLandR()`) is used only when every stand's curveID is a LandR key
  (`speciesCode|site_quality|ecoregion`, site quality `low`/`med`/`high`). Otherwise
  (`defaultCurveFallbacks()`) there are no candidates, every missing curve takes the generic curve
  (reason `generic`), and a message says so: the LandR rule read another provider's IDs (e.g.
  `40|BWBS_AT+SW|M`) as LandR parts and reported wrong candidates that looked valid.

| Setting | Before | Now |
|---|---|---|
| defaults (`"ws3YieldCurves"`, `"skip"`) | as 0.3.1 | unchanged |
| `"yieldCurves"`, single-year `speciesEcoregion` | as 0.3.1 | unchanged (same stand order) |
| `"yieldCurves"`, multi-year `speciesEcoregion` | stops (join error) | plans |
| `"fallback"`, LandR curveIDs, no `curveFallbacks` | LandR rule | unchanged |
| `"fallback"`, other curveIDs, no `curveFallbacks` | LandR rule on misread IDs | generic curve, with a message |
| `"fallback"` with `curveFallbacks` supplied | that function | unchanged |

## A stand with several curveIDs is split by curveID (0.3.1)

* On `curveSource = "yieldCurves"`, a stand whose pixels carry more than one `curveID` no longer stops
  the plan ("have more than one curveID"): it is split into one stand per (`standID`, `curveID`)
  (`splitStandsByCurve()`, `R/standsFromInventory.R`), as `zoneStands()` splits stands by zone. The part
  holding the stand's first pixel keeps its block ID; the other parts get new block IDs after the
  largest, in order of standID, then first pixel. Each part keeps its `standID` (stand lookup, missing-curve
  report), and a message gives the number of stands split. Cause: with harvestIntegration the inventory's
  standID is the LandR pixel group, and FEMIC classifies per pixel (BEC zone, site index), so one pixel
  group can carry several curves (first TSA 40 run with FEMIC curves).
* When the new block IDs would come within 100,000 of the integer range (very large standIDs; the room
  is for the cut-not-regenerated stands' IDs), all planned blocks are renumbered 1..n instead, in order of
  standID, then first pixel. Split parts' block IDs are not stable between plans.
* A stand with more than one age still stops (stands are not split by age).
* Stands with one `curveID` keep their block IDs, so LandR-keyed plans and the defaults are unchanged.

| Setting | Before | Now |
|---|---|---|
| defaults; `"yieldCurves"` with one curveID per stand | as 0.3.0 | unchanged |
| `"yieldCurves"`, stand with several curveIDs | stops | one stand per curveID |

## `curveSource = "yieldCurves"` for any curve provider (0.3.0)

Defaults (`curveSource = "ws3YieldCurves"`, `missingCurveAction = "skip"`) are unchanged: same code path,
same plans, no report file. One exception, a fix: a plan without `ws3YieldCurves` now stops, naming it,
instead of planning on the curves the ws3 model holds from an earlier plan.

* On the `"yieldCurves"` path the stands come from the inventory alone (`curveStandsFromInventory()`,
  `R/standsFromInventory.R`): `standID`, `pixelIndex`, `age`, `curveID`, with `pixelGroupMap` for the cells.
  No site quality, no leading-species cohort lookup, no ecoregion or site-quality consistency
  checks; a stand with more than one age or `curveID` still stops. Planned pixels are those with `age`
  and `curveID` (`leadingSpecies` may be NA). `ws3YieldCurves` is not read on this path (a setup without
  `biomass_yieldTablesWS3` works). Only the stands' order comes from the cohorts: `planGroupOrder()` takes
  the pixel-group order of the default path's own binning call (`binPlanCohorts()`, now shared by both
  paths), run on the key columns of `cohortData` and `speciesEcoregion` only (so other cohort columns,
  e.g. `maxANPP`, cannot collide, and maxANPP values do not matter), when both are present, so zone block IDs, and hence LandR-keyed
  plans, are unchanged; without them, stands are ordered by pixel group.
* ws3 keys from any curve ID (`ws3CurveKeys()`, `ws3KeyMap()`, `R/yieldCurveSource.R`): three non-empty
  `|`-separated parts stay the key's three themes (LandR keys, FEMIC's `40|BWBS_AT+SW|M`); any other ID
  becomes `(ID, "_", "_")`. The plan stops, naming the IDs, on what ws3 cannot hold (empty, `|` outside
  the three-part form, white space, a part `?`, the reserved first theme `cutNotRegenerated`, two IDs on
  one key) in the stands' curve IDs; curves in `yieldCurves` that no stand uses with such IDs, or whose
  key is a stand's curve ID's (present or missing), are left out with a warning. `buildInventoryRaster(curveKeys = TRUE)` stops on two development types with one
  `hash_dt()` value. `checkCurveThemes()` (three parts required) is removed.
* New input `curveFallbacks` (function, optional): the candidates `integrationSchemas::resolveCurves()`
  uses with `missingCurveAction = "fallback"`; absent, `integrationSchemas::curveFallbacksLandR` as before.
  `resolveStandCurves()` gains `fallbacks`.
* `missingCurveAction = "stop"` now writes `missingCurves_year<YYYY>.csv` (reason `"stopped"`) before
  it stops, on either curve source; the error message is unchanged.
* `standsFromInventory()` loses its `curveID` argument (the `"yieldCurves"` path uses
  `curveStandsFromInventory()`).
* integrationSchemas pinned at 0.5.0 (`10e542c`), which validates `fallbacks`.

### Behaviour changes

| Setting | Before | Now |
|---|---|---|
| defaults | as 0.2.0 | unchanged (but see the last row) |
| `"yieldCurves"`, curve ID not three parts (e.g. `RSYC_123`) | stops | plans, key `RSYC_123\|_\|_` |
| `"yieldCurves"`, one stand over pixel groups of different ecoregion or site quality | stops | plans |
| `"yieldCurves"`, leading species with no cohort in its pixel group | stops | plans |
| `"yieldCurves"`, stand with more than one leading species | stops | plans (the key is `curveID`) |
| `"yieldCurves"`: `speciesEcoregion` | required (site-quality binning) | optional (stand order only) |
| `"yieldCurves"`, pixel with age and curveID but NA leadingSpecies | left out of the plan | planned |
| `"yieldCurves"`, unusable curve ID in `yieldCurves` that no stand uses | stopped if not three parts | left out with a warning |
| defaults, `ws3YieldCurves` absent at a later plan | planned on the curves held from earlier plans | stops, naming it |
| `"yieldCurves"`, curve ID with white space or a part `?` | ran | stops, naming it |
| `"fallback"` | `curveFallbacksLandR` | `curveFallbacks` if supplied, else `curveFallbacksLandR` |
| `"stop"` with a missing key | stops, no report | writes the report, then stops (same message) |

## Yield curves from the shared stand inventory and `yieldCurves` (0.2.0)

* New parameter `curveSource` (`"ws3YieldCurves"`, the default: no change). With `"yieldCurves"` (needs
  `useStandInventory = TRUE`, checked at init), each stand's development type key is
  `standInventory$curveID` and its yield curve comes from the shared `yieldCurves` table
  (`yieldCurvesToWs3()`, `R/yieldCurveSource.R`), with development types created in first-appearance
  order of `curveID`. A stand whose pixels carry more than one `curveID` stops the plan, naming it.
  With an inventory classified by `integrationSchemas::classifyStandsLandR()` and a table in the
  order of `ws3YieldCurves`, the plan is identical to the default's.
* New parameter `missingCurveAction` (`"skip"`, the default: the stand's area is left out with a
  warning, as before; `"fallback"`: `integrationSchemas::resolveCurves()` names a curve, added under the
  missing key; `"stop"`). Unless both parameters are at their defaults, a plan with missing keys writes
  `missingCurves_year<YYYY>.csv` to the output path.
* Unless both parameters are at their defaults, each plan re-attaches a development type's curve
  where this plan's curve differs from the one it holds (e.g. a fallback whose real curve has
  arrived), and leaves out stands whose key has no curve this plan even when an earlier plan created
  their development type, so the model uses what the plan's report says. At the defaults a
  development type keeps the curve it got when created, as before.
* `standsFromInventory()`, `inventoryPixels()` gain `curveID = FALSE`; `buildWs3Inventory()` and
  `buildInventoryRaster()` gain `curveKeys = FALSE` (key development types by the stand table's
  `curveID`); at the defaults a `curveID` column in `cohortData` is ignored.
* New dependency: `integrationSchemas` (>= 0.4.1). `R/siteQuality.R` is now checked against
  `integrationSchemas::binSiteQuality()` (`test-noSiblingSource.R`); the copies of `binSiteQuality()`
  and `devTypeTupleKey()` stay while `"ws3YieldCurves"` is the default.

## Seeding ws3's Python random number generators

* New parameter `pythonSeed` (`NA`, a no-op). ws3's spatial allocation
  (`ws3.spatial.ForestRaster.allocate_schedule()`, block mode) picks cells and shuffles blocks with
  numpy's global RandomState, which the R seed does not reach. When set, numpy's global
  RandomState and Python's `random` are seeded from (`pythonSeed`, year) just before each plan's
  allocation (`seedWs3Rngs()`, `R/spatialBridge.R`), so runs with the same seeds repeat exactly.

## Harvested-area target

* New parameters `harvestAreaTarget` (`NA`, a no-op) and `harvestAreaTolerance` (`0`). With a
  target (ha per year), every period of the plan harvests target x `ws3PeriodLength` ha (within the
  tolerance band; equality at 0), as general constraints of ws3's `add_problem()` (`cgen_data`);
  the objective is still the harvested volume, and the even-flow constraint is dropped (the area
  target sets the flow). An infeasible target gives no harvest that period, with a warning, as any
  non-optimal solve. Helpers `checkAreaTarget()` and `ws3AreaTargetRows()` (`R/harvestBridge.R`).
* ws3's spatial allocation cuts whole cells and rounds each development type and age's yearly area
  to whole cells, so the cells cut in a year can differ from the planned area.

## Young area by time since disturbance

* With `useStandInventory` and `useHarvestConstraints`, when `standInventory` has a
  `yearsSinceDisturbance` column, `maxShareBelowAge` counts a pixel as young by
  `min(age, yearsSinceDisturbance)` (NA: the age), in the share rows and in the check for zones over
  their limit, until ws3 harvests it. Growth, yields and operability keep the inventory's age.
* In the ws3 model, the zone theme value then carries a young-clock offset (`"A~30"`), and stands
  are split by it, only where the offset can matter (in a share-rule zone, and young clock below the
  largest `belowAge`). The young clock is in age classes of the period length, as ws3's ages are
  (10-year periods: aged 34, disturbed 7 years ago: young clock 0).
* Only while this is active may zone names not contain `~`; otherwise they may, as before.

| Behaviour | Before | Now |
|---|---|---|
| Inventory without `yearsSinceDisturbance`, or no `maxShareBelowAge` rule | | unchanged |
| Pixel aged 30, disturbed 5 years ago, `belowAge` 20 | not young | young |
| `yearsSinceDisturbance` NA or not below the age | | the age, as before |
| Default parameters | | unchanged |
| Zone names containing `~` | allowed | allowed, except with the column and a `maxShareBelowAge` rule |

## The ws3 model is built at the first plan; the optional inputs are declared

* The init builds nothing: it checks that Python ws3 is available (`reticulate::py_module_available()`,
  stopping with the import message if not, so a missing ws3 is still reported at init), checks the
  parameters and schedules the `ws3Plan` and `harvest` events.
  The first `ws3Plan` imports Python ws3 and builds the ForestModel (`sim$.ws3fm`). Plans, cuts and
  schedules are unchanged.
* `standInventory`, `thlb`, `harvestConstraints` and `appliedDisturbances` are declared in
  `inputObjects` again, as optional inputs used only when `useStandInventory`, `useThlb`,
  `useHarvestConstraints` or `writeDisturbanceTable` is TRUE.
* No LandR module creates these four, so with `spades.allowInitDuringSimInit = TRUE` SpaDES runs this
  module's init during `simInit()`, and the load order may place it earlier. That is now harmless: the
  init reads no other module's objects and creates no Python object.
* The init no longer `source()`s the module's R files (into the global environment); SpaDES already
  loads them into the module's environment.

| Behaviour | Before | Now |
|---|---|---|
| What init does | imports ws3, builds the ForestModel, sources the R files | checks ws3 is available and the parameters, schedules events |
| Missing ws3 reported | at init | at init (same message) |
| Python objects in the simList after init | `.ws3fm` | none |
| Declared inputs | 7 | 11 (the four optional ones again) |
| Init order with LandR modules | after Biomass_core and biomass_yieldTablesWS3 | may come before biomass_yieldTablesWS3 (SpaDES load order), and runs during `simInit()` with `spades.allowInitDuringSimInit = TRUE` |
| Plans, cuts, schedules | unchanged | unchanged |

Projects that cache other modules' inits may see those caches missed once, since the init order
(and so the simList those inits see) can change.

## New parameters (defaults keep the previous behaviour)

* `useThlb` (FALSE): only cells where `thlb` is 1 are harvested; the others stay in the ws3 model
  and count in their zones' areas.
* `useHarvestConstraints` (FALSE): the rules of `harvestConstraints` (noHarvest, minAge, rotation,
  maxShareBelowAge) become native ws3 operability rules and LP rows; a zone over its young-area
  limit at the start of a period gets no harvest in that period (with a message).
* `skipUnsupportedConstraints` (FALSE): rules of other types are dropped with a warning instead of
  stopping the run.
* With `useThlb` or `useHarvestConstraints`, stand areas are the mean true cell area per cell, as
  with `useStandInventory`.

| Behaviour | At the defaults | With `useThlb` / `useHarvestConstraints` |
|---|---|---|
| ws3 themes | 3 (species, site quality, ecoregion) | 4 (plus the zone combination) |
| Operability | `ws3MinHarvestAge` everywhere | per zone combination; none outside the THLB or in `noHarvest` zones |
| LP rows | objective, even flow | plus one young-area row per `maxShareBelowAge` rule and period |
| Area per cell | (x resolution)^2 (or true area with `useStandInventory`) | mean true cell area |

* `writeDisturbanceTable` (FALSE): the `harvest` event appends the year's clearcut cells to the
  shared `disturbanceTable` as planned rows (package disturbanceTable): whole-pixel clearcuts with
  `speciesCode`, `ageMin`, `ageMax` NA, `severity` 1, `type` "clearcut", `source`
  "biomass_ws3Harvest". A planned cell gets no row only on evidence of a disturbance since the
  plan: no cohorts now, another source's `appliedDisturbances` rows since the plan year, or another
  source's planned whole-cell row this year. Skips are reported by message(). A year with no cut
  adds no row.
* `applyHarvest` (TRUE): FALSE turns the module's own clearcut off, leaving `cohortData` and
  `pixelGroupMap` for the module that applies the planned rows.
* `harvestPrescription` (NA): the planned rows' `prescription`.
* `planPriority` (2) and `harvestPriority` (2.5): the priorities of the `ws3Plan` and `harvest`
  events, previously fixed at these values; init stops unless planPriority < harvestPriority.
* disturbanceTable is now a required package.

| Behaviour | Before | At the defaults | With the new parameters |
|---|---|---|---|
| Own clearcut each year | yes | yes | no with `applyHarvest = FALSE` |
| `disturbanceTable` | not touched | not touched | planned rows appended |
| Event priorities | 2 / 2.5 | 2 / 2.5 | `planPriority` / `harvestPriority` |
