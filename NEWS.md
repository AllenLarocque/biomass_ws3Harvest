# biomass_ws3Harvest (development version)

## Init order

* `standInventory`, `thlb`, `harvestConstraints` and `appliedDisturbances` are no longer declared
  in `inputObjects` (they are described in the parameters that read them). Declared, and created by
  no module of a LandR simulation, they made SpaDES run this module's init during `simInit()`,
  before the LandR modules' inits, so the init order at the defaults differed from earlier versions
  (and the cached inits after it were not reused). The init order is again that of earlier versions.

| Behaviour | Before | Now |
|---|---|---|
| Init order with LandR modules, at the defaults | this module's init during `simInit()`, before Biomass_borealDataPrep | as in earlier versions: after Biomass_core and biomass_yieldTablesWS3 |
| Declared inputs | 11 | 7 (the earlier six plus `disturbanceTable`) |
| What the module reads | unchanged | unchanged |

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
