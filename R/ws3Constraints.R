# Harvest-constraint rules (noHarvest, minAge, rotation, maxShareBelowAge) inside a ws3 model.
#
# Zones are layers of a harvest-constraints zone raster (one named layer per zone, non-NA inside),
# and rules are rows of a rules table (zoneLayer, type, minAge, maxShare, belowAge, rotationAge),
# as in the harvestConstraints object of integrationSchemas.
#
# Translation:
# - every stand carries one zone-combination theme value ("none", "A", "A+B", ...), so one
#   operability rule per value can be exact: ws3 keeps the last of several matching masks;
# - noHarvest: stands of a combination with a noHarvest zone get no harvest operability; they
#   stay in the model under the null action, and still count toward their zones' areas;
# - minAge and rotation: the minimum operable age of a combination is the largest of the global
#   minimum harvest age and the minAge / rotationAge of its zones (rotation = harvest at or after
#   rotationAge);
# - maxShareBelowAge: one constraint row per rule and period, the zone's area younger than
#   belowAge right after that period's actions, at most maxShare x the zone's area. A zone whose
#   initial stands alone (with no harvest) are over the limit at the start of a period gets no
#   harvest in that period, and that row is dropped for that period, so the problem stays feasible.
# - young clock (only with `youngClock = TRUE`; otherwise theme values are read as plain zone
#   combinations, so zone names may contain "~"): a zone theme value may end in "~<offset>"
#   ("A+B~30"): the stand counts as young
#   in the share rows and the over-limit check while its age minus the offset is below belowAge,
#   until it is harvested (then by its age again). The offset (years, a multiple of the period
#   length) is age class minus the age class of the time since the stand's last disturbance
#   (youngClockOffset()); the age itself, which drives growth and yields, is unchanged.

.ws3ConstraintsPython <- "
import functools as _w3c_ft

def _w3c_split(value, yc=False):
    # (zones, young-clock offset) of a zone theme value: 'A+B' -> (['A', 'B'], 0); with yc,
    # 'A~30' -> (['A'], 30). Without yc the value is a plain combination ('~' may be in zone names).
    if yc:
        combo, sep, off = value.rpartition('~')
        if sep and off.isdigit():
            return combo.split('+'), int(off)
    return value.split('+'), 0

def _w3c_combos(fm, ti):
    return sorted(set(dtk[ti] for dtk in fm.dtypes))

def _w3c_zone_area(fm, ti, zone, period=0, yc=False):
    return float(sum(a for dtk, dt in fm.dtypes.items() if zone in _w3c_split(dtk[ti], yc)[0]
                     for a in dt._areas[period].values()))

def _w3c_young_unharvested(fm, ti, zone, below, period, yc=False):
    # area of the zone younger than `below` (by its young clock: age minus offset) at the start of
    # `period` (1 = the inventory), with no harvest
    shift = (int(period) - 1) * fm.period_length
    total = 0.
    for dtk, dt in fm.dtypes.items():
        zones, off = _w3c_split(dtk[ti], yc)
        if zone in zones:
            total += sum(a for age, a in dt._areas[0].items() if age + shift - off < below)
    return float(total)

def _w3c_set_operability(fm, ti, combo, minage, open_periods, acode):
    # register the theme value, so masks can name it
    fm._themes[ti].setdefault(combo, combo)
    if minage is None or not open_periods:
        exprs = []
    elif len(open_periods) == len(fm.periods):
        exprs = ['_age >= %d and _age <= %d' % (int(minage), fm.max_age)]
    else:
        # ws3 1.0.5 compiles '_cp = p' (not '_cp >= p'): one expression per open period
        exprs = ['_cp = %d and _age >= %d and _age <= %d' % (int(p), int(minage), fm.max_age)
                 for p in open_periods]
    for dtk, dt in fm.dtypes.items():
        if dtk[ti] != combo:
            continue
        dt.operability.pop(acode, None)   # drop the compiled ranges, or the old ones stay in use
        if exprs:
            dt.oper_expr[acode] = list(exprs)
        else:
            dt.oper_expr.pop(acode, None)
    return len(exprs)

def _w3c_set_inoperable(fm, ti, value, acode):
    # no `acode` operability for the dtypes whose theme ti is `value`; returns their number
    n = 0
    for dtk, dt in fm.dtypes.items():
        if dtk[ti] == value:
            dt.operability.pop(acode, None)
            dt.oper_expr.pop(acode, None)
            n += 1
    return n

def _w3c_young(fm, path, ti, combos, below, yc=False):
    # {period: area of the path's stratum if it is in the zone and younger than `below` after the
    # action}; by the young clock (age minus the theme value's offset) until the path's first harvest
    out = {}
    cut = False
    for n in path:
        d = n.data()
        if fm.is_harvest(d['acode']):
            cut = True
        value = d['_dtk'][ti]
        if value in combos:
            off = 0 if (cut or not yc) else _w3c_split(value, True)[1]
            if d['_age'] - off < below:
                out[d['period']] = out.get(d['period'], 0.) + d['area']
    return out

def _w3c_share_rows(names, tis, combos, belows, ubs, yc=False):
    # coefficient functions and cgen_data for the share rows; ubs: list of {period: bound}
    coeff, cgen = {}, {}
    for name, ti, cs, below, ub in zip(names, tis, combos, belows, ubs):
        coeff[name] = _w3c_ft.partial(_w3c_young, ti=int(ti), combos=frozenset(cs), below=float(below),
                                      yc=bool(yc))
        cgen[name] = {'lb': None, 'ub': {int(t): float(v) for t, v in ub.items()}}
    return coeff, cgen
"

.ws3ConstraintsPy <- function() {
  main <- reticulate::import_main(convert = FALSE)
  if (!reticulate::py_has_attr(main, "_w3c_share_rows"))
    reticulate::py_run_string(.ws3ConstraintsPython)
  main
}

.ws3RuleParams <- list(noHarvest = character(0), minAge = "minAge", rotation = "rotationAge",
                       maxShareBelowAge = c("maxShare", "belowAge"))

.ws3CheckRules <- function(rules) {
  rules <- data.table::copy(data.table::as.data.table(rules))
  miss <- setdiff(c("zoneLayer", "type"), names(rules))
  if (length(miss)) stop("rules is missing column(s): ", paste(miss, collapse = ", "))
  for (col in c("zoneLayer", "type")) data.table::set(rules, j = col, value = as.character(rules[[col]]))
  bad <- setdiff(rules$type, names(.ws3RuleParams))
  if (length(bad)) stop("rule type(s) not supported in ws3: ", paste(bad, collapse = ", "))
  for (p in unique(unlist(.ws3RuleParams))) if (!p %in% names(rules)) rules[, (p) := NA_real_]
  for (i in seq_len(nrow(rules))) for (p in .ws3RuleParams[[rules$type[i]]]) {
    v <- rules[[p]][i]
    if (is.na(v) || v <= 0 || (p == "maxShare" && v > 1))
      stop("rule ", i, " (", rules$zoneLayer[i], ", ", rules$type[i], "): bad or missing ", p)
  }
  rules
}

.ws3CheckZoneAreas <- function(zoneAreas, zones) {
  miss <- setdiff(zones, names(zoneAreas))
  if (length(miss)) stop("zoneAreas has no area for share-rule zone(s): ", paste(miss, collapse = ", "))
  invisible(zoneAreas)
}

.ws3ZoneThemeIndex <- function(fm, zoneTheme) {
  n <- reticulate::py_to_r(fm$nthemes())
  ti <- if (is.null(zoneTheme)) n else as.integer(zoneTheme)
  if (ti < 1L || ti > n) stop("zoneTheme must be a theme number in 1..", n)
  ti - 1L   # Python index
}

#' Zone-combination theme for a ws3 stand table
#'
#' @param standTable data.table, one row per stand (or pixel). Needs `pixelIndex` when `zones`
#'   is a SpatRaster.
#' @param zones either a SpatRaster with one named layer per zone (non-NA and non-zero inside),
#'   read at `standTable$pixelIndex`, or a data.frame/matrix with one named logical (or 1/NA)
#'   column per zone and one row per row of `standTable`.
#' @param column name of the new column.
#' @return a copy of `standTable` with `column`: the names of the zones the stand is in, joined
#'   by "+" in the zones' order, or "none".
ws3ZoneThemes <- function(standTable, zones, column = "zoneCombo") {
  if (inherits(zones, "SpatRaster")) {
    if (!"pixelIndex" %in% names(standTable)) stop("standTable needs pixelIndex to read zone layers")
    m <- terra::values(zones, mat = TRUE)[standTable$pixelIndex, , drop = FALSE]
    zoneNames <- names(zones)
  } else {
    m <- as.matrix(as.data.frame(zones))
    zoneNames <- colnames(m)
    if (nrow(m) != nrow(standTable)) stop("zones must have one row per row of standTable")
  }
  if (is.null(zoneNames) || anyNA(zoneNames) || any(!nzchar(zoneNames)) || anyDuplicated(zoneNames))
    stop("zones must have unique, non-empty names")
  if (any(grepl("+", zoneNames, fixed = TRUE)) || "none" %in% zoneNames)
    stop("zone names must not contain '+' or be 'none'")
  if (length(zoneNames) > 30L)
    stop("ws3ZoneThemes handles at most 30 zone layers, not ", length(zoneNames))
  member <- matrix(!is.na(m) & m != 0, nrow = nrow(m))
  ## one integer key per combination, then one string per distinct key
  key <- as.vector(member %*% (2^(seq_along(zoneNames) - 1)))
  ukey <- unique(key)
  ustr <- vapply(ukey, function(k) {
    z <- zoneNames[bitwAnd(as.integer(k), as.integer(2^(seq_along(zoneNames) - 1))) > 0]
    if (length(z)) paste(z, collapse = "+") else "none"
  }, character(1))
  out <- data.table::copy(data.table::as.data.table(standTable))
  data.table::set(out, j = column, value = ustr[match(key, ukey)])
  out
}

#' Zone theme values with a young-clock offset
#'
#' @param zoneCombo zone combination values ("A", "A+B", "none").
#' @param offset integer young-clock offsets in years (youngClockOffset()); 0 or NA leaves the value
#'   unchanged.
#' @return `zoneCombo` with "~<offset>" appended where the offset is positive.
ws3YoungTheme <- function(zoneCombo, offset) {
  stopifnot(length(offset) == length(zoneCombo))
  pos <- !is.na(offset) & offset > 0
  out <- as.character(zoneCombo)
  out[pos] <- paste0(out[pos], "~", as.integer(offset[pos]))
  out
}

#' The zones of zone theme values
#'
#' @param youngClock if TRUE, a trailing young-clock offset ("~30") is dropped first; if FALSE the
#'   value is a plain combination (zone names may contain "~").
#' @return list, one character vector of zone names per value ("none" has none).
ws3ComboZones <- function(value, youngClock = FALSE) {
  if (isTRUE(youngClock)) value <- sub("~[0-9]+$", "", value)
  lapply(value, function(v) if (v == "none") character(0) else strsplit(v, "+", fixed = TRUE)[[1]])
}

#' Young-clock offset: how much older a stand is than the time since its last disturbance
#'
#' @param age stand age (years).
#' @param ysd years since the stand's last disturbance; NA = none recorded (the age is used).
#' @param periodLength ws3 period length (ages are in classes of it, as ws3AgeClass()).
#' @return integer, `ws3AgeClass(age) - ws3AgeClass(min(age, ysd))`: 0 when ysd is NA or not below
#'   the age.
youngClockOffset <- function(age, ysd, periodLength) {
  if (any(ysd < 0, na.rm = TRUE)) stop("yearsSinceDisturbance has negative values")
  young <- ifelse(is.na(ysd), age, pmin(age, ysd))
  as.integer(ws3AgeClass(age, periodLength) - ws3AgeClass(young, periodLength))
}

#' Zone areas in a ws3 model
#'
#' @param youngClock as for ws3ZonesOverLimit().
#' @return named numeric: each zone's area in the period-0 inventory (every stand in the
#'   zone, harvestable or not).
ws3ZoneAreas <- function(fm, zones, zoneTheme = NULL, youngClock = FALSE) {
  main <- .ws3ConstraintsPy()
  ti <- .ws3ZoneThemeIndex(fm, zoneTheme)
  vapply(zones, function(z) reticulate::py_to_r(main$`_w3c_zone_area`(fm, ti, z, 0L, isTRUE(youngClock))),
         numeric(1))
}

#' Zones over their young-area limit at the start of a period
#'
#' @param fm ws3 ForestModel with the period-0 inventory loaded and a zone-combination theme.
#' @param rules rules table; only `maxShareBelowAge` rules are checked.
#' @param period ws3 period (1 = the loaded inventory). For later periods the inventory is aged
#'   with no harvest: the young area that no plan can change.
#' @param zoneAreas named numeric, zone areas; NULL computes them from `fm`.
#' @param zoneTheme theme number holding the zone combination (default: the last theme).
#' @param youngClock TRUE when zone theme values may carry a young-clock offset ("A~30",
#'   ws3YoungTheme()); FALSE reads them as plain zone combinations.
#' @return character vector of the zones (zoneLayer) whose area younger than belowAge exceeds
#'   maxShare x the zone's area.
ws3ZonesOverLimit <- function(fm, rules, period, zoneAreas = NULL, zoneTheme = NULL, youngClock = FALSE) {
  rules <- .ws3CheckRules(rules)
  share <- rules[type == "maxShareBelowAge"]
  if (!nrow(share)) return(character(0))
  main <- .ws3ConstraintsPy()
  ti <- .ws3ZoneThemeIndex(fm, zoneTheme)
  if (is.null(zoneAreas)) zoneAreas <- ws3ZoneAreas(fm, unique(share$zoneLayer), zoneTheme, youngClock)
  .ws3CheckZoneAreas(zoneAreas, unique(share$zoneLayer))
  over <- vapply(seq_len(nrow(share)), function(i) {
    young <- reticulate::py_to_r(main$`_w3c_young_unharvested`(fm, ti, share$zoneLayer[i],
                                                              share$belowAge[i], as.integer(period),
                                                              isTRUE(youngClock)))
    limit <- share$maxShare[i] * zoneAreas[[share$zoneLayer[i]]]
    young > limit * (1 + 1e-9) + 1e-9
  }, logical(1))
  unique(share$zoneLayer[over])
}

#' Take an action's operability away from some development types
#'
#' Call after `ws3AddConstraintRules()` (which sets the operability of every development type from
#' its zone combination) and before `compile_actions()`.
#'
#' @param fm ws3 ForestModel.
#' @param value theme value: the development types whose theme `theme` is `value` lose `acode`.
#' @param theme theme number (default 1).
#' @param acode the action.
#' @return the number of development types changed, invisibly.
ws3SetInoperable <- function(fm, value, theme = 1L, acode = "clearcut") {
  main <- .ws3ConstraintsPy()
  ti <- .ws3ZoneThemeIndex(fm, theme)
  invisible(reticulate::py_to_r(main$`_w3c_set_inoperable`(fm, ti, as.character(value), acode)))
}

#' Add harvest-constraint rules to a ws3 model
#'
#' Call after every development type exists and the period-0 inventory is loaded, and before
#' `compile_actions()` / `add_problem()`. Sets the harvest action's operability of every
#' development type from its zone combination, and returns the coefficient functions and
#' `cgen_data` of the young-area share rows, to merge into `add_problem()`'s arguments.
#'
#' @param fm ws3 ForestModel.
#' @param rules rules table (zoneLayer, type, minAge, maxShare, belowAge, rotationAge).
#' @param zoneAreas named numeric, zone areas in ha (all stands, harvestable or not); NULL
#'   computes them from `fm`.
#' @param period ws3 periods to report in `overLimit`; NULL = all. Zones over their young-area
#'   limit are always found, closed to harvest and their share rows dropped over the whole
#'   horizon (see `ws3ZonesOverLimit()`), or the other periods' rows could make the problem
#'   infeasible.
#' @param minHarvestAge global minimum harvest age (years).
#' @param acode the harvest action.
#' @param zoneTheme theme number holding the zone combination (default: the last theme).
#' @param youngClock TRUE when zone theme values may carry a young-clock offset ("A~30",
#'   ws3YoungTheme()); FALSE reads them as plain zone combinations.
#' @return list: `coeffFuncs` and `cgenData` (Python dicts, unconverted, so period keys stay
#'   integers), `operability` (data.table: zoneCombo, minAge (NA = never), closedPeriods) and
#'   `overLimit` (data.table: zoneLayer, period).
ws3AddConstraintRules <- function(fm, rules, zoneAreas = NULL, period = NULL, minHarvestAge = 0L,
                                  acode = "clearcut", zoneTheme = NULL, youngClock = FALSE) {
  rules <- .ws3CheckRules(rules)
  main <- .ws3ConstraintsPy()
  ti <- .ws3ZoneThemeIndex(fm, zoneTheme)
  horizon <- reticulate::py_to_r(fm$horizon)
  maxAge <- reticulate::py_to_r(fm$max_age)
  combos <- unlist(reticulate::py_to_r(main$`_w3c_combos`(fm, ti)))
  zonesIn <- function(combo) ws3ComboZones(combo, youngClock)[[1]]

  share <- rules[type == "maxShareBelowAge"]
  if (is.null(zoneAreas) && nrow(share)) zoneAreas <- ws3ZoneAreas(fm, unique(share$zoneLayer), zoneTheme, youngClock)
  if (nrow(share)) .ws3CheckZoneAreas(zoneAreas, unique(share$zoneLayer))

  ## rule zones with no inventory area in the model (no stand, or only empty development types)
  ruleZoneArea <- ws3ZoneAreas(fm, unique(rules$zoneLayer), zoneTheme, youngClock)
  for (z in names(ruleZoneArea)[ruleZoneArea <= 0])
    message("ws3AddConstraintRules: zone ", z, " has no stand in the model; its rules have no effect")

  ## zones whose own minimum age is above the model's maximum age: not harvested (one message each)
  zoneMinAge <- rules[type %in% c("minAge", "rotation"),
                      .(m = ceiling(max(c(-Inf, minAge[type == "minAge"], rotationAge[type == "rotation"]),
                                        na.rm = TRUE))), by = zoneLayer]
  for (z in zoneMinAge[m > maxAge]$zoneLayer)
    message("ws3AddConstraintRules: zone ", z, " has a minimum harvest age of ", zoneMinAge[zoneLayer == z]$m,
            ", above the model's maximum age (", maxAge, "): not harvested")
  if (minHarvestAge > maxAge)
    message("ws3AddConstraintRules: minHarvestAge ", minHarvestAge, " is above the model's maximum age (",
            maxAge, "): nothing is harvested")

  ## zones over their limit, per period: always over the whole horizon, because the share rows
  ## of every period depend on it (`period` only filters what is returned)
  overLimit <- data.table::rbindlist(lapply(seq_len(horizon), function(t) {
    z <- ws3ZonesOverLimit(fm, share, t, zoneAreas, zoneTheme, youngClock)
    data.table(zoneLayer = as.character(z), period = rep(as.integer(t), length(z)))
  }))
  if (!nrow(overLimit)) overLimit <- data.table(zoneLayer = character(), period = integer())
  for (z in unique(overLimit$zoneLayer))
    message("ws3AddConstraintRules: zone ", z, " is over its young-area limit with no harvest in period(s) ",
            paste(overLimit[zoneLayer == z]$period, collapse = ", "),
            ": no harvest there in those periods, and its share constraint is dropped for them")

  ## operability per zone combination
  oper <- data.table::rbindlist(lapply(combos, function(combo) {
    zs <- zonesIn(combo)
    zr <- rules[zoneLayer %in% zs]
    minAge <- if (any(zr$type == "noHarvest")) NA_real_ else
      ceiling(max(c(minHarvestAge, zr[type == "minAge"]$minAge, zr[type == "rotation"]$rotationAge),
                  na.rm = TRUE))
    if (!is.na(minAge) && minAge > maxAge) minAge <- NA_real_   # reported once per zone above
    closed <- sort(unique(overLimit[zoneLayer %in% zs]$period))
    open <- setdiff(seq_len(horizon), closed)
    main$`_w3c_set_operability`(fm, ti, combo, if (is.na(minAge)) NULL else as.integer(minAge),
                                reticulate::r_to_py(as.list(as.integer(open))), acode)
    data.table(zoneCombo = combo, minAge = minAge, closedPeriods = paste(closed, collapse = ","))
  }))

  ## young-area share rows
  names <- character(0); tis <- list(); cs <- list(); belows <- list(); ubs <- list()
  for (i in seq_len(nrow(share))) {
    z <- share$zoneLayer[i]
    inZ <- combos[vapply(combos, function(cb) z %in% zonesIn(cb), logical(1))]
    if (!length(inZ)) next
    tOpen <- setdiff(seq_len(horizon), overLimit[zoneLayer == z]$period)
    names <- c(names, sprintf("share%02d_%s", i, gsub("[^A-Za-z0-9_]", "_", z)))
    tis[[length(tis) + 1]] <- ti
    cs[[length(cs) + 1]] <- as.list(inZ)
    belows[[length(belows) + 1]] <- share$belowAge[i]
    ub <- reticulate::py_dict(as.list(as.integer(tOpen)),
                              as.list(rep(share$maxShare[i] * zoneAreas[[z]], length(tOpen))),
                              convert = FALSE)
    ubs[[length(ubs) + 1]] <- ub
  }
  rows <- main$`_w3c_share_rows`(as.list(names), tis, cs, belows, ubs, isTRUE(youngClock))
  if (!is.null(period)) {
    keep <- overLimit$period %in% as.integer(period)   # outside `[`: there `period` is the column
    overLimit <- overLimit[keep]
  }
  list(coeffFuncs = reticulate::py_get_item(rows, 0L), cgenData = reticulate::py_get_item(rows, 1L),
       operability = oper[], overLimit = overLimit[])
}
