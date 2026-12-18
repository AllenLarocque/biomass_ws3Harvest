# biomass_ws3Harvest

A [SpaDES](https://spades.predictiveecology.org/) module that couples [LandR](https://github.com/PredictiveEcology/Biomass_core) forest succession with [WS3](https://github.com/UBC-FRESH/ws3) wood supply optimization. At each planning event it translates the LandR forest inventory into WS3 development type areas, solves an optimal harvest schedule, and applies the resulting disturbance back to LandR cohorts.

Designed to be paired with [`biomass_yieldTablesWS3`](https://github.com/AllenLarocque/biomass_yieldTablesWS3), which generates the m³/ha yield curves that WS3 requires.

## Overview

At each `ws3Plan` event (every `ws3PeriodLength` years):

1. **Inventory bridge** — bins cohort site quality, maps cohorts to `(speciesCode, site_quality, ecoregion)` development type tuples, and aggregates pixel area by dev type × age class
2. **Load into WS3** — pushes area and yield curve data into the `ForestModel` via `reticulate`
3. **Solve** — calls `p.solve()` with the configured solver (default: HiGHS); if the solution is non-optimal, logs a warning and skips harvest for the period
4. **Allocate** — writes per-year clearcut GeoTIFFs via `ForestRaster.allocate_schedule()` (requires ForestRaster initialization — see [open work](#open-work))
5. **Apply harvest** — reads each year's GeoTIFF, identifies harvested pixel groups via `pixelGroupMap`, zeros `B` and sets `mortality` in `cohortData`

## SpaDES Metadata

### Input Objects

| Object | Class | Source |
|---|---|---|
| `cohortData` | `data.table` | `Biomass_core` |
| `pixelGroupMap` | `SpatRaster` | `Biomass_core` |
| `biomassMap` | `SpatRaster` | `Biomass_core` |
| `species` | `data.table` | `Biomass_borealDataPrep` |
| `speciesEcoregion` | `data.table` | `Biomass_borealDataPrep`; with `curveSource = "yieldCurves"` optional, read with `cohortData` only for the stands' order |
| `ws3YieldCurves` | named list | `biomass_yieldTablesWS3`; read when `curveSource = "ws3YieldCurves"` (the default), at every plan (the plan stops without it); not needed with `"yieldCurves"` |
| `yieldCurves` | `data.table` | Optional; used only when `curveSource = "yieldCurves"`: the shared yield curves (`integrationSchemas` schema), one row per `curveID` and `age` |
| `regenCurveMap` | `data.table` | Optional; used only when `curveSource = "yieldCurves"`: `data.table(curveID, regenCurveID)`, the curve a clear-cut stand of `curveID` regenerates on (see below). Absent (`NULL`): a cut stand returns to its own curve at age 0 |
| `curveFallbacks` | `function` | Optional; used only when `missingCurveAction = "fallback"`: `function(curveID, available)` giving a missing curve's candidates in order (with an optional `"reason"` attribute), as `integrationSchemas::resolveCurves()` takes it. Absent (`NULL`): `integrationSchemas::curveFallbacksLandR` for LandR keys; on `curveSource = "yieldCurves"` with curveIDs that are not LandR keys, no candidates (the generic curve), with a message |
| `disturbanceTable` | `data.table` | Optional; the shared disturbance table, appended to when `writeDisturbanceTable = TRUE` |
| `standInventory` | `data.table` | Optional; used only when `useStandInventory = TRUE` |
| `thlb` | `SpatRaster` | Optional; used only when `useThlb = TRUE`. 1 = in the timber harvesting land base |
| `harvestConstraints` | `list` | Optional; used only when `useHarvestConstraints = TRUE`. `list(zones, rules)`, see below |
| `appliedDisturbances` | `data.table` | Optional; used only when `writeDisturbanceTable = TRUE`: the latest year's applied disturbance rows (`disturbanceApply_LandR`) |

The optional inputs (`yieldCurves`, `regenCurveMap`, `curveFallbacks`, `standInventory`, `thlb`, `harvestConstraints`, `appliedDisturbances`) are read at event time only. The init builds nothing: it checks that Python
ws3 is available (stopping if not), checks the parameters and schedules the `ws3Plan` and `harvest`
events, reads no other module's objects and puts no Python object in the simList. The ws3 model is built at the first `ws3Plan`.

No LandR module creates these, so SpaDES may run this module's init early: with
`spades.allowInitDuringSimInit = TRUE` (SpaDES.core's default is `FALSE`) it runs during `simInit()`, and
the load order may place it before the LandR modules. That is harmless, since the init depends on nothing
the other modules make, and no Python object sits in the simList while their inits run (or are cached).

### Output Objects

| Object | Class | Description |
|---|---|---|
| `rstCurrentHarvest` | `SpatRaster` | The year's planned clearcut raster (1/NA), or NULL; cut by this module only when `applyHarvest = TRUE` |
| `cohortData` | `data.table` | Harvested cohorts zeroed (`B = 0`, `mortality = original B`) |
| `ws3HarvestSchedule` | `data.table` | Full WS3 solution for the period (for reporting) |
| `disturbanceTable` | `data.table` | Only with `writeDisturbanceTable = TRUE`: each year's planned rows appended |

### Parameters

| Parameter | Default | Description |
|---|---|---|
| `ws3PeriodLength` | `10` | Years per WS3 planning period and between solves; a `.globals` value of the same name sets it |
| `ws3Horizon` | `10` | Number of WS3 planning periods |
| `ws3BaseYear` | `2011` | Calendar year for WS3 period 0 |
| `ws3MinHarvestAge` | `40` | Minimum stand age eligible for harvest |
| `ws3Solver` | `"highs"` | WS3 solver backend (`"highs"`, `"gurobi"`, or `"pulp"`) |
| `writeDisturbanceTable` | `FALSE` | Append each year's clearcut cells to `disturbanceTable` as planned rows |
| `applyHarvest` | `TRUE` | Clear the year's clearcut cells in `cohortData`/`pixelGroupMap`; `FALSE` leaves them to the module that applies `disturbanceTable` |
| `harvestPrescription` | `NA` | `prescription` value of the planned rows |
| `useThlb` | `FALSE` | Harvest only cells where `thlb` is 1; the others stay in the model, unharvested |
| `useHarvestConstraints` | `FALSE` | Apply the rules of `harvestConstraints` in the ws3 model |
| `skipUnsupportedConstraints` | `FALSE` | Drop rules of unsupported types with a warning instead of stopping |
| `planPriority` | `2` | Event priority of `ws3Plan` |
| `harvestPriority` | `2.5` | Event priority of `harvest` |
| `pythonSeed` | `NA` | Seed of the Python random number generators ws3's spatial allocation draws from (numpy's global RandomState, Python's `random`), set from (pythonSeed, year) before each plan's allocation; NA seeds nothing |
| `curveSource` | `"ws3YieldCurves"` | Where development type keys and yield curves come from: `"ws3YieldCurves"` (keys from the cohorts, curves from `ws3YieldCurves`) or `"yieldCurves"` (keys from `standInventory$curveID` of any curve provider, curves from `yieldCurves`, stands from the inventory alone; needs `useStandInventory = TRUE`). See below |
| `missingCurveAction` | `"skip"` | A stand whose key has no curve: `"skip"` (left out, with a warning), `"fallback"` (another curve, from `curveFallbacks`, under its own key) or `"stop"` (after writing the report). See below |

When other ws3 modules in the simulation read the period length too (e.g. `ws3Verify`, which reads `.globals$ws3PeriodLength`), set `ws3PeriodLength` through `.globals` so they all use the same value.

### Events

| Event | Priority | Timing |
|---|---|---|
| `init` | — | Once at sim start: checks parameters, schedules `ws3Plan` and `harvest`; builds nothing |
| `ws3Plan` | `planPriority` (2) | Every `ws3PeriodLength` years (after `updateCurves` at priority 1); the first one imports ws3 and builds the ForestModel |
| `harvest` | `harvestPriority` (2.5) | Every year: the cut allocated to that year (applied, written as planned rows, or both) |

### Planned rows (`writeDisturbanceTable = TRUE`)

Each year's `harvest` event reads that year's `clearcut_<year>.tif` and appends one row per cut cell to
`disturbanceTable` (columns of `disturbanceTable::disturbanceTableColumns("planned")`): a whole-pixel
clearcut, with `speciesCode`, `ageMin` and `ageMax` NA (every cohort), `severity = 1`,
`severityBasis = "biomass"`, `type = "clearcut"`, `source = "biomass_ws3Harvest"`, `stage = "planned"` and
`prescription = harvestPrescription`. A year with no cut appends nothing; the table exists, with every column.

The period is planned at once but written one year at a time. A planned cell gets no row only on evidence of a
disturbance since the plan, never because the stand changed by growth or senescence:

| Reason | Evidence |
|---|---|
| no cohorts | the cell has no cohorts now (NA, pixel group 0, or a pixel group without cohorts) |
| disturbed by another source since the plan | a row of `appliedDisturbances` (e.g. from `disturbanceApply_LandR`) from another source, dated the plan year or later, hit the cell. Rows count only once the object differs from the one present when `ws3Plan` ran (the plan saw those); then all its rows count. Collected at each `harvest` event, restarted at each `ws3Plan` |
| planned by another source this year | another source has a planned whole-cell row (severity 1, `speciesCode`, `ageMin`, `ageMax` NA) for the cell this year in `disturbanceTable` |

What this relies on:
- `appliedDisturbances` being replaced by each year's applied rows, and holding them until at least this
  module's next `harvest` event (as `disturbanceApply_LandR` does: its rows of year t-1 are there at
  year t's `harvest`). An object identical to the one present at `ws3Plan` is taken as nothing new. A
  disturbance applied and cleared without leaving rows there is not seen; the cell is still planned
  unless it has no cohorts.
- `harvestPriority` running after the other planners whose planned whole-cell rows should take the cell:
  rows another source writes later in the year are not seen.

Each year with skips, a message gives their number by reason. The skips limit only the planned rows: with
`applyHarvest = TRUE` the module's own cut is the whole year's raster.

To have another module apply the plan (e.g. `disturbanceApply_LandR`), set `writeDisturbanceTable = TRUE`,
`applyHarvest = FALSE`, and `harvestPriority` below that module's apply priority.

Fire and other disturbances are seen only through `appliedDisturbances` (or through the cell having no
cohorts). A burn applied outside the disturbance table, e.g. by LandR's legacy burn-map path, leaves no
row there: a burned cell that has cohorts again by its scheduled year is still planned. To skip such
cells, the fire module must record its burns as applied rows of the disturbance table.

### Preconditions for a project

- **Live Python session.** The ws3 model lives in the Python session (`sim$.ws3fm`, a Python object, built
  at the first `ws3Plan`), and the plan and the constraint helpers call into it. Do not cache this
  module's events: a simList restored from the cache holds a dead Python reference. Leave `.useCache` unset
  or `FALSE` for this module. Its init builds nothing, so other modules' cached inits never hold a Python
  object of this module.
- **Event-time inputs after their producers.** `standInventory`, `thlb`, `harvestConstraints` and
  `appliedDisturbances` are read at event time only, so their producers' inits need not run first, but their
  events must. Set `planPriority` after the event that builds `standInventory` in the plan year (and after
  the curve update), and `harvestPriority` after the other planners' planned rows and before the module that
  applies `disturbanceTable`.
- **Fire through the disturbance table.** For the planned-row skips to see a fire, the fire must be
  recorded as applied rows (`appliedDisturbances`); see above.

### Yield curve source (`curveSource`, `missingCurveAction`)

At the defaults nothing changes: each stand's development type key is
`speciesCode|site_quality|ecoregion` of its cohort, the curves are the named list `ws3YieldCurves`, and a
stand whose key has no curve is left out of the plan with a warning.

- `curveSource = "yieldCurves"` (needs `useStandInventory = TRUE`; the init stops otherwise): each stand's
  key is `standInventory$curveID`, from any curve provider (the LandR classifier, FEMIC, ...), and the curves
  come from the shared `yieldCurves` table (`volume` by `curveID` and `age`, `yieldCurvesToWs3()`).
  `ws3YieldCurves` is not read, so the curve module that makes `ws3YieldCurves` can
  be left out. The ws3 development types are created in the order of first appearance of `curveID` in the
  table, so a table written in the order of a `ws3YieldCurves` list, with an inventory classified by
  `integrationSchemas::classifyStandsLandR()`, gives the identical plan.
  - **Stands from the inventory alone** (`curveStandsFromInventory()`): `standID`, `pixelIndex`, `age` and
    `curveID`, with `pixelGroupMap` for the cells. The planned pixels are those with `age` and `curveID`
    (`leadingSpecies` may be NA; a pixel with age and leading species but no `curveID` stops). No site
    quality is used and no cohort is looked up, so a stand may span pixel groups of different ecoregions or
    site qualities, and its leading species need not have a cohort. Every pixel of a stand must have one
    age (the plan stops, naming the stands). A stand whose pixels carry more than one `curveID` (a provider
    that classifies pixels, such as FEMIC by BEC zone and site index, within a LandR pixel group) is split
    into one stand per `curveID` (`splitStandsByCurve()`): the part with the stand's first pixel keeps its
    block ID, the others get new ones after the largest, and each part keeps its `standID` for the
    missing-curve report; with zones the parts are then split by zone as any stand. With very large standIDs
    (new IDs near the integer range) all planned blocks are renumbered 1..n instead. A split part's block
    ID is not stable between plans (it depends on that plan's splits), so band 3 of `inventory_<year>.tif`
    is not comparable between years. Only the stands' order is read from
    `cohortData` and `speciesEcoregion` when both are present (`planGroupOrder()`: the pixel-group order of
    the default path's own binning call, run on their key columns only, which sets the zone stands' block IDs the spatial allocation
    shuffles), so LandR-keyed plans are unchanged; without them, stands are ordered by pixel group.
  - **ws3 keys** (`ws3CurveKeys()`): a `curveID` of three non-empty `|`-separated parts is the key's three
    development-type themes, as today (`Pice_mar|high|E1`, FEMIC's `40|BWBS_AT+SW|M`); any other `curveID`
    is the first theme with `_` for the other two (`RSYC_123` becomes `RSYC_123|_|_`). The zone theme is
    added after these as before. The plan stops, naming them, on stands' curve IDs ws3 cannot hold: empty or NA,
    `|` in an ID that is not three parts, white space, a part `?` (ws3's mask wildcard), a first theme
    `cutNotRegenerated` (reserved), two IDs on one key (`X` and `X|_|_`), or two development types on one
    `ws3.common.hash_dt()` value. A curve of `yieldCurves` that no stand uses and whose ID ws3 cannot hold
    (or whose key another ID has, including a stand's curve ID whose curve is missing) is left out with a
    warning, and never stops the plan. Characters such as `+`, `.`, `-` and `~` are
    fine.
- `missingCurveAction = "fallback"`: `integrationSchemas::resolveCurves()` picks a curve for each missing
  key from the candidates of the `curveFallbacks` input (absent: `curveFallbacksLandR()`: another site
  quality, another ecoregion, the same species), else the curve with the most requested area, and the plan
  adds that curve under the missing key, so the stands keep their own development type and no area is lost.
  A curve provider whose IDs are not LandR keys supplies its own `curveFallbacks`. Without one, on
  `curveSource = "yieldCurves"`, the LandR rule is used only when every stand's curveID is a LandR key
  (`speciesCode|site_quality|ecoregion`, site quality `low`, `med` or `high`); otherwise a message says so
  and every missing curve takes the generic curve (reason `generic`). `"stop"` writes the
  report (below), then stops, naming the missing keys and their areas.
- Unless both parameters are at their defaults, a plan with a missing key writes
  `missingCurves_year<YYYY>.csv` to the output path: `curveID` (as the provider names it), `usedCurveID`
  (empty when skipped or stopped), `reason` (`site quality`, `ecoregion`, `species` or the reason a supplied
  `curveFallbacks` gives, `generic`, `skipped` or `stopped`), `area` (ha), `nStands` and `exampleStandIDs`
  (up to 10).
- The cut-not-regenerated development type of `useHarvestConstraints` is added as before, and is never a
  fallback.
- On these non-default settings the curves are refreshed at every plan: a development type whose curve
  differs from this plan's (a fallback whose real curve has arrived, say) gets this plan's curve, and a key
  with no curve this plan is left out even if an earlier plan created it (when that leaves nothing to
  plan, the plan gives no harvest, with a warning, as with no forest). At the defaults a development type
  keeps the curve it got when first created, and no report file is created or removed.

### Regenerated-stand curves (`regenCurveMap`)

With `curveSource = "yieldCurves"`, the optional input `regenCurveMap` (`data.table(curveID,
regenCurveID)`, one row per curve whose stands regenerate on another curve) changes what the plan's
clearcut does: a stand of a mapped `curveID` cut by the plan enters the development type of its
`regenCurveID` at age 0, in its own zone combination, and grows on that curve for the rest of the
plan. Unmapped curves, and every curve when `regenCurveMap` is absent (`NULL`, the default) or has no
rows, behave as before: a cut stand returns to its own development type at age 0.

- Both IDs of every row must be curves of `yieldCurves`; the plan stops, naming them, on an ID that is
  not, on more than one row for a `curveID`, on NA, or on an ID ws3 cannot hold (as for stands' IDs).
- A `regenCurveID` is kept in the plan even when no stand uses it yet: its development type is created
  with its curve in every zone combination of the plan, before the actions are compiled, so the
  regenerated area always has a curve.
- The transitions are set on the ws3 development types at every plan with a map, and set back to the
  stands' own development types at the next plan after the map is removed.
- The map shapes the plan only. The stands of later plans come from `standInventory` (their
  `curveID`), so the provider that makes the inventory and `yieldCurves` (e.g. `yieldCurves_LandR`) gives
  the cut cells their regenerated curve there.
- With `curveSource = "ws3YieldCurves"` (the default) `regenCurveMap` is not read.

### THLB and harvest constraints (`useThlb`, `useHarvestConstraints`)

`harvestConstraints` is `list(zones, rules)`: `zones` a SpatRaster on the grid of `pixelGroupMap`, one named
layer per zone (1 inside, NA outside), and `rules` a data.table with one row per rule (`ruleID`, `zoneLayer`,
`type`, `minAge`, `maxShare`, `belowAge`, `rotationAge`; other columns are not used), read by column name.
`thlb` is a SpatRaster on the same grid: cells where it is 1 are operable; NA, 0 and fractions below 1 are not.

Each stand is split by the combination of zones its cells are in, which becomes a 4th ws3 theme. Cells outside
the THLB are in the reserved zone `notThlb` (a rule zone may not use that name). The rules become native ws3
constraints:

| Rule type | In the ws3 model |
|---|---|
| `noHarvest` | the zone's stands are never operable for clearcut; they stay in the model and count in their zones' areas (as do stands outside the THLB) |
| `minAge` | minimum operable age: the largest of `ws3MinHarvestAge` and the `minAge`/`rotationAge` of the stand's zones |
| `rotation` | `rotationAge` counts as a minimum operable age, as `minAge` |
| `maxShareBelowAge` | one LP row per rule and period: the zone's area younger than `belowAge` right after that period's harvest is at most `maxShare` × the zone's area (every stand of the zone in the model, harvestable or not) |
| other types | stop the run, unless `skipUnsupportedConstraints = TRUE` drops them with a warning |

- A zone whose young area is over its limit at the start of a period even with no harvest gets no harvest in
  that period, and its share row is dropped for that period, so the problem stays feasible; a message says so.
- Ages are in classes of the period length (floored): a minimum age is in effect rounded up to the next class,
  and `belowAge` up to a multiple of the period length.
- The share is measured at the start of each period, right after its harvest. Within the period it holds
  for a zone whose rows are enforced in that period and the one before, as long as the allocation spreads
  each period's cut evenly over its years.
- With either parameter (as with `useStandInventory`) every planned cell counts as the mean true cell area
  of the planned cells (`terra::cellSize(transform = TRUE)`), in the LP and in the spatial allocation, so the
  two agree. Zone shares are therefore in effect cell-count shares × the mean true cell area: per-cell
  variation is ignored, and on grids whose cell areas vary strongly the shares are approximate.
- Across plans (with `useHarvestConstraints`), the module keeps its own clearcut history: each cell it cut
  (its own cut with `applyHarvest = TRUE`, its planned rows with `writeDisturbanceTable = TRUE`) and the year
  of that cut. At each plan, a cut cell that has no stand now (no cohorts, or no inventory row with age and
  leading species) enters the model as a stand of its own development type: first theme
  `cutNotRegenerated`, site quality and ecoregion `none`, a zero-volume curve, no clearcut operability, aged
  the years since its cut (one stand per cut year), split by zone combination like any other stand. It
  therefore counts in its zones' areas, in each share row's young area while younger than `belowAge`, and
  in the over-the-limit check above, so the share caps hold across plans when nothing regenerates. A cut
  cell that has a stand again is planned from that stand and leaves the history.
- **Time since disturbance.** With `useStandInventory`, when `standInventory` has a `yearsSinceDisturbance`
  column (e.g. from standInventory_LandR; NA = none recorded), a pixel counts as young for `maxShareBelowAge`
  (the share rows and the over-the-limit check) by `min(age, yearsSinceDisturbance)`, not by its age: LandR
  regenerates cohorts in batches at one age, so cohort age can understate how recently a stand was cut. Its
  age still drives growth, yields and operability. In the model, the pixel's zone theme value carries the
  difference as an offset (`"A+B~30"`: age class minus the age class of the time since disturbance), and
  stands are split by it; once ws3 harvests the stratum, the offset no longer applies. NA, or a value not
  below the age, means the age is used. Without the column, or without a `maxShareBelowAge` rule, nothing
  changes. A cut cell back in the inventory is young by `min(age, yearsSinceDisturbance)` like any other
  pixel; one with no inventory row is still aged from this module's cut (above).
  - The young clock is in age classes of the period length, as ws3 treats every age (floored): with
    10-year periods, a stand aged 34 disturbed 7 years ago has age class 30 and young clock 0 (offset 30);
    one disturbed 15 years ago has young clock 10. It is exact when `belowAge` is a multiple of the period
    length; otherwise `belowAge` is in effect rounded up to one, as for ages.
  - Pixels outside every share-rule zone, and pixels whose young clock is already at least the largest
    `belowAge`, get no offset (it could not change any result), so they add no development types.
  - While this is active (the column, `useStandInventory` and a `maxShareBelowAge` rule), zone names may
    not contain `~`, which marks the offset; otherwise they may.
- ws3's spatial allocation cuts whole cells and allocates each development type and age separately, so
  several strata in one zone can round up in the same year. A year's young area in a zone whose cap binds
  can therefore exceed the cap: typically by under one cell per zone per year, but this is not a guaranteed
  bound. Measure it with an independent zone-share check of the yearly cuts.
- Zone layers must hold only 1 and NA (other values stop the run, naming the layer). Zone names may not be
  `none` or contain `+` or `|` (nor `~` with the young clock, above); `notThlb` is reserved when `useThlb = TRUE`. At most 30 zone layers (the
  rule zones, plus `notThlb` with `useThlb`), a limit of the zone-combination encoding.
- A rule zone with no stand in the model, or whose minimum age is above the model's maximum age, is
  reported by message.

## File Structure

```
biomass_ws3Harvest/
├── biomass_ws3Harvest.R     # SpaDES module definition + doEvent dispatcher
└── R/
    ├── inventoryBridge.R    # buildWs3Inventory(): cohortData → WS3 area table
    ├── harvestBridge.R      # applyClearcut(), applyHarvestYear()
    ├── plannedRows.R        # planned rows for disturbanceTable, and which planned cells to skip
    ├── constraintInputs.R   # reads thlb and harvestConstraints; splits stands by zone combination
    ├── cutHistory.R         # this module's cut cells, kept across plans for the zone shares
    ├── yieldCurveSource.R   # curveSource / missingCurveAction: yieldCurves table, missing curves
    ├── regenTransitions.R   # regenCurveMap: the curve a clear-cut stand regenerates on
    ├── ws3Constraints.R     # harvest-constraint rules inside the ws3 model
    └── actionDispatch.R     # extensible action registry (clearcut; partial cut slot ready)
```

## Usage

Use as part of the LandR–WS3 coupled system. See [`global.R`](https://github.com/AllenLarocque/WS3_LandR) for a complete setup using `SpaDES.project::setupProject()`.

```r
modules = c(
  "PredictiveEcology/Biomass_borealDataPrep@main",
  "PredictiveEcology/Biomass_core@main",
  "AllenLarocque/biomass_yieldTablesWS3@main",
  "AllenLarocque/biomass_ws3Harvest@main"
)

params = list(
  .globals = list(ws3PeriodLength = 10L),
  biomass_ws3Harvest = list(
    ws3Horizon       = 10L,
    ws3BaseYear      = 2011L,
    ws3MinHarvestAge = 40L,
    ws3Solver        = "highs"
  )
)
```

## Dependencies

- R: `SpaDES.core`, `data.table`, `terra`, `reticulate`, `disturbanceTable`, `integrationSchemas` (>= 0.4.1)
- Python: `ws3` — install with `pip install ws3`
- [`biomass_yieldTablesWS3`](https://github.com/AllenLarocque/biomass_yieldTablesWS3) — must run before this module each period (ensured by event priority)

## Extensibility

Harvest actions are registered in `R/actionDispatch.R` via a named list (`.ACTION_REGISTRY`). A clearcut handler is implemented; a slot for `partial_cut` is present and ready for integration with a `partialDisturbance` module:

```r
.ACTION_REGISTRY <- list(
  clearcut   = function(harvestRast, cohortData, pixelGroupMap) { ... },
  partial_cut = function(...) { ... }   # plug in your partialDisturbance module here
)
```

## Open Work

**ForestRaster spatial allocation** — `ws3$spatial$ForestRaster` requires a 3-layer rasterized inventory GeoTIFF (theme hash / age / block ID) plus `hdt_map` and `hdt_func` encoding dev type tuples as integer hash values. Building this rasterized inventory from LandR's `pixelGroupMap` + `cohortData` is the primary remaining integration step. Until it is wired up, the module solves the WS3 problem aspatially and logs a warning; harvest is applied if GeoTIFFs are provided externally.

## Related Modules

- [`biomass_yieldTablesWS3`](https://github.com/AllenLarocque/biomass_yieldTablesWS3) — generates `ws3YieldCurves` consumed by this module
- [`Biomass_core`](https://github.com/PredictiveEcology/Biomass_core) — provides `cohortData` and `pixelGroupMap`
- [`Biomass_borealDataPrep`](https://github.com/PredictiveEcology/Biomass_borealDataPrep) — provides species and ecoregion parameters

## References

- Nelson, J. (2003). *Forest-level models and challenging policy.* UBC Faculty of Forestry. (WS3)
- Scheller, R. M., & Mladenoff, D. J. (2004). LANDIS-II / LandR Biomass model.
- [WS3 source](https://github.com/UBC-FRESH/ws3) — UBC FRESH
