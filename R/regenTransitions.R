# regenCurveMap (curveSource "yieldCurves" only): a clear-cut stand of a mapped curve regenerates on
# another curve of `yieldCurves` instead of its own.
#
# `regenCurveMap` is data.table(curveID, regenCurveID): one row per existing curve that regenerates
# elsewhere, both IDs in `yieldCurves`. NULL (the default) or no rows: nothing changes, every
# clear-cut stand returns to its own development type at age 0 (the transition .ws3BuildModel() sets).
# With rows, the plan:
#   - keeps both IDs of every row among the curves (usableCurves(); regenTargets() checks the map),
#     so each target has its development types, with its curve, in every zone combination of the
#     plan, even when no stand uses it yet (the plan creates a development type for every curve);
#   - then, before compile_actions(), points every clearcut transition of every development type of
#     a mapped curve to the target (ws3SetRegenTransitions()). The zone theme is kept: the target
#     mask is (target's three themes, '?').
# ws3 copies a model-level transition into a development type only when the type is created, and the
# ws3 model lives across plans, so the transitions are set on the development types themselves, at
# every plan with a map, and reset to their own type when a later plan has none.

# regenTargets(): the target curve IDs (regenCurveID, unique) of `regenCurveMap`, after checking it
# against `curves` (yieldCurvesToWs3(), named by curve ID). Stops, naming the IDs, when the map is not
# a table with columns curveID and regenCurveID, has NA or more than one row for a curveID, names a
# curveID or a regenCurveID that is not in `curves`, or an ID ws3 cannot hold (ws3CurveKeys(), the
# cut-not-regenerated name reserved). NULL or no rows: character().
regenTargets <- function(regenCurveMap, curves) {
  if (is.null(regenCurveMap)) return(character())
  if (!is.data.frame(regenCurveMap) || !all(c("curveID", "regenCurveID") %in% names(regenCurveMap)))
    stop("regenCurveMap must be a data.table with columns curveID and regenCurveID", call. = FALSE)
  if (!nrow(regenCurveMap)) return(character())
  from <- as.character(regenCurveMap$curveID)
  to   <- as.character(regenCurveMap$regenCurveID)
  if (anyNA(from) || anyNA(to)) stop("regenCurveMap: curveID and regenCurveID may not be NA", call. = FALSE)
  dup <- unique(from[duplicated(from)])
  if (length(dup))
    stop("regenCurveMap: more than one row for curveID(s) ", paste(head(dup, 5), collapse = ", "),
         call. = FALSE)
  for (col in c("curveID", "regenCurveID")) {
    ids <- if (col == "curveID") from else to
    out <- unique(ids[!ids %in% names(curves)])
    if (length(out))
      stop("regenCurveMap: ", col, "(s) not in yieldCurves: ", paste(head(out, 5), collapse = ", "),
           call. = FALSE)
  }
  ws3CurveKeys(unique(c(from, to)), "regenCurveMap")   # stops on IDs ws3 cannot hold
  unique(to)
}

# ws3SetRegenTransitions(): set the clearcut transitions of every development type of `fm` from
# `regenCurveMap` (as regenTargets() checked it; NULL or no rows: every type back to its own).
# `keyOf` names each curve ID's ws3 key (ws3KeyMap()); `zoneCombos` the zone combinations of the
# plan (NULL without zones). For a development type whose three curve themes are a mapped curveID's
# key, every ('clearcut', age) entry becomes the target mask (the regenCurveID's three themes, then
# '?' for the zone theme); for any other type, its own type ('?' for every theme, as
# .ws3BuildModel() sets). Stops unless the target's development type exists with a 'vol' curve in
# every zone combination of the plan (a type created during the solve would have no curve).
# Returns the number of development types sent to another curve, invisibly.
ws3SetRegenTransitions <- function(fm, regenCurveMap, keyOf, zoneCombos = NULL, acode = "clearcut") {
  from <- to <- character()
  if (!is.null(regenCurveMap) && nrow(regenCurveMap)) {
    from <- unname(keyOf[as.character(regenCurveMap$curveID)])
    to   <- unname(keyOf[as.character(regenCurveMap$regenCurveID)])
    if (anyNA(from) || anyNA(to)) stop("ws3SetRegenTransitions: a curve ID of regenCurveMap has no ws3 key")
  }
  reticulate::py_run_string("
def _ws3_regen_transitions(fm, acode, froms, tos, combos):
    n = fm.nthemes()
    regen = {tuple(f.split('|')): tuple(t.split('|')) for f, t in zip(froms, tos)}
    combos = [tuple()] if not combos else [(c,) for c in combos]
    missing = [ '|'.join(t + c) for t in set(regen.values()) for c in combos
                if t + c not in fm.dtypes or 'vol' not in fm.dt(t + c).ycomps() ]
    if missing:
        return missing, 0
    nset = 0
    for dtk, dt in fm.dtypes.items():
        t = regen.get(tuple(dtk[:3]))
        mask = tuple(t) + ('?',) * (n - 3) if t is not None else ('?',) * n
        target = [(mask, 1.0, None, None, None, None, None)]
        for k in [k for k in dt.transitions if k[0] == acode]:
            dt.transitions[k] = target
        if t is not None and t != tuple(dtk[:3]):
            nset += 1
    return [], nset
")
  res <- reticulate::py_eval("_ws3_regen_transitions")(fm, acode, as.list(from), as.list(to),
                                                       as.list(as.character(zoneCombos)))
  res <- reticulate::py_to_r(res)
  missing <- unlist(res[[1]])
  if (length(missing))
    stop("ws3SetRegenTransitions: regeneration target development type(s) with no yield curve: ",
         paste(head(missing, 5), collapse = ", "), call. = FALSE)
  invisible(as.integer(res[[2]]))
}
