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
| `speciesEcoregion` | `data.table` | `Biomass_borealDataPrep` |
| `ws3YieldCurves` | named list | `biomass_yieldTablesWS3` |
| `disturbanceTable` | `data.table` | Optional; the shared disturbance table, appended to when `writeDisturbanceTable = TRUE` |

Also read, but not declared in the metadata (see below):

| Object | Class | Read when |
|---|---|---|
| `standInventory` | `data.table` | `useStandInventory = TRUE` |
| `thlb` | `SpatRaster` | `useThlb = TRUE`. 1 = in the timber harvesting land base |
| `harvestConstraints` | `list` | `useHarvestConstraints = TRUE`. `list(zones, rules)`, see below |
| `appliedDisturbances` | `data.table` | `writeDisturbanceTable = TRUE`, if present: the latest year's applied disturbance rows (`disturbanceApply_LandR`) |

These four are left out of `inputObjects` on purpose, as a workaround for SpaDES.core's run-early rule:
a module that has declared inputs no module of the simulation creates, and no producer edge left once
dependency cycles are pruned, runs its init during `simInit()` (with `spades.allowInitDuringSimInit`)
and is placed earlier in the load order. All this module's other inputs come from modules in a
dependency cycle with it, so declaring these four moved its init ahead of the LandR modules' inits even
at the defaults, which changed the init order and the cache keys of the inits after it. They will be
declared again once SpaDES.core no longer does this.

- With `spades.moduleCodeChecks = TRUE`, SpaDES reports the four as used but not declared. That is
  intended.
- A project that supplies them must time this module's events after the events that produce them
  (`planPriority`, `harvestPriority`). The init order does not matter for them: the init reads none of
  them.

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

When other ws3 modules in the simulation read the period length too (e.g. `ws3Verify`, which reads `.globals$ws3PeriodLength`), set `ws3PeriodLength` through `.globals` so they all use the same value.

### Events

| Event | Priority | Timing |
|---|---|---|
| `init` | — | Once at sim start — import ws3, initialise ForestModel |
| `ws3Plan` | `planPriority` (2) | Every `ws3PeriodLength` years (after `updateCurves` at priority 1) |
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

- **Live Python session.** The ws3 model lives in the Python session (`sim$.ws3fm`, a Python object), and
  the plan, the yearly `harvest` event and the constraint helpers call into it. Do not cache this module's
  `init` (or any event): an init restored from the cache returns a dead Python reference. Leave
  `.useCache` unset or `FALSE` for this module.
- **Event-time inputs after their producers.** `standInventory`, `thlb`, `harvestConstraints` and
  `appliedDisturbances` are read at event time, not declared (see Input Objects), so SpaDES does not order
  events by them. Set `planPriority` after the event that builds `standInventory` in the plan year (and
  after the curve update), and `harvestPriority` after the other planners' planned rows and before the
  module that applies `disturbanceTable`.
- **Fire through the disturbance table.** For the planned-row skips to see a fire, the fire must be
  recorded as applied rows (`appliedDisturbances`); see above.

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
- ws3's spatial allocation cuts whole cells and allocates each development type and age separately, so
  several strata in one zone can round up in the same year. A year's young area in a zone whose cap binds
  can therefore exceed the cap: typically by under one cell per zone per year, but this is not a guaranteed
  bound. Measure it with an independent zone-share check of the yearly cuts.
- Zone layers must hold only 1 and NA (other values stop the run, naming the layer). Zone names may not be
  `none` or contain `+` or `|`; `notThlb` is reserved when `useThlb = TRUE`. At most 30 zone layers (the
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

- R: `SpaDES.core`, `data.table`, `terra`, `reticulate`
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
