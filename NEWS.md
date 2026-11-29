# biomass_ws3Harvest (development version)

## New parameters (defaults keep the previous behaviour)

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
