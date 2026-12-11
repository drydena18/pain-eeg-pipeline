# =============================================================================
# laterality_helpers.R
# -----------------------------------------------------------------------------
# Stimulated hand per trial, and contralateral / ipsilateral unit rows.
#
# The spectral stage names lateral clusters by HEMISPHERE (S1_left = C3/CP1/
# CP5, S1_right = C4/CP2/CP6). Which hemisphere is contralateral depends on
# the stimulated hand, which differs between experiments (Zhao et al. 2025,
# Sci Data, Table 1), between subjects (29ByBP: left, except sub-013 right)
# and within a subject (95ByBP: rated trials 1-40 left hand, 41-80 right;
# block order fixed in the shared dataset, confirmed by the corresponding
# author).
# So contra / ipsi are assigned here, per trial, from one table:
# stim_laterality.csv.
#
#   read_laterality_file()   stim_laterality.csv -> validated tibble
#   assign_stim_side()       adds stim_side to behaviour rows (+ coverage report)
#   derive_contra_ipsi()     writes <Region>_contra / <Region>_ipsi rows into
#                            a trial-level table and its subject-level table
#
# Trial-level rule (per trial):  right hand -> contra = left hemisphere
#                                left hand  -> contra = right hemisphere
#
# Subject-level rows (TVI, FOOOF, trial-mean summaries) are derived only for
# subjects stimulated on ONE hand. For a subject stimulated on both hands,
# the hemisphere unit's trial mean pools contra and ipsi trials, so there is
# no subject-level contra value; those subjects keep their S1_left/S1_right
# subject rows and get no S1_contra/S1_ipsi subject rows (logged).
#
# The trial-level join uses trials.trial = EEG epoch index, which is the
# behaviour row's `trial` (merge_core.R only ingests a subject whose epoch
# count matches its behavioural row count; alignment_helpers.R). The hand
# itself is looked up on `rated_trial` (see assign_stim_side()).
#
# V1.2 (Dec 2026): ranges refer to rated_trial (95ByBP epoch-level behaviour);
#   unrated epochs get no hand and are reported, not counted as missing.
# V1.1 (Dec 2026): optional subjid column (per-subject hand).
# =============================================================================

library(DBI)
library(dplyr)
library(readr)
library(stringr)

LAT_SIDES <- c("left", "right")

# =============================================================================
# read_laterality_file()
# -----------------------------------------------------------------------------
# Columns: experiment_name, [subjid,] trial_from, trial_to, stim_side [, note]
#   - subjid blank                 -> applies to every subject of the experiment
#   - subjid set                   -> applies to that subject only and REPLACES
#                                     the experiment rows for it (29ByBP: left
#                                     hand except sub-013, right)
#   - trial_from / trial_to blank  -> the row covers all of that scope's trials
#   - stim_side blank              -> hand not known (no contra/ipsi rows)
# Within one scope (experiment, or experiment + subject): EITHER one row with
# a blank range OR one or more trial ranges, which must not overlap.
# =============================================================================
read_laterality_file <- function(file_path, experiment_lookup) {
  if (!file.exists(file_path)) stop("Laterality file not found: ", file_path)

  df <- read_csv(file_path, show_col_types = FALSE,
                 col_types = cols(.default = col_character()))
  required <- c("experiment_name", "trial_from", "trial_to", "stim_side")
  miss <- setdiff(required, names(df))
  if (length(miss) > 0) stop("Laterality file missing column(s): ", paste(miss, collapse = ", "))
  if (!"subjid" %in% names(df)) df$subjid <- NA_character_

  bad_id <- !is.na(df$subjid) & str_trim(df$subjid) != "" &
    is.na(suppressWarnings(as.integer(str_remove(str_trim(df$subjid), "^sub-"))))

  df <- df %>%
    transmute(
      experiment_name = str_trim(experiment_name),
      subjid          = suppressWarnings(as.integer(str_remove(str_trim(subjid), "^sub-"))),
      trial_from      = suppressWarnings(as.integer(trial_from)),
      trial_to        = suppressWarnings(as.integer(trial_to)),
      stim_side       = na_if(str_to_lower(str_trim(stim_side)), "")
    )

  scope <- function(i) if (is.na(df$subjid[i])) df$experiment_name[i] else
    sprintf("%s sub %d", df$experiment_name[i], df$subjid[i])
  errs <- character(0)
  if (any(bad_id)) errs <- c(errs, "subjid must be a number (or sub-NNN)")

  unknown_exp <- setdiff(df$experiment_name, experiment_lookup$experiment_name)
  if (length(unknown_exp) > 0)
    errs <- c(errs, paste0("unknown experiment_name: ", paste(unknown_exp, collapse = ", ")))

  bad_side <- unique(df$stim_side[!is.na(df$stim_side) & !df$stim_side %in% LAT_SIDES])
  if (length(bad_side) > 0)
    errs <- c(errs, paste0("stim_side must be left, right or blank; got: ", paste(bad_side, collapse = ", ")))

  half <- which(xor(is.na(df$trial_from), is.na(df$trial_to)))
  if (length(half) > 0)
    errs <- c(errs, paste0("trial_from and trial_to must both be set or both blank (",
                           paste(unique(vapply(half, scope, "")), collapse = ", "), ")"))

  rev <- which(!is.na(df$trial_from) & !is.na(df$trial_to) & df$trial_from > df$trial_to)
  if (length(rev) > 0)
    errs <- c(errs, paste0("trial_from > trial_to (", paste(unique(vapply(rev, scope, "")), collapse = ", "), ")"))

  df$.scope <- vapply(seq_len(nrow(df)), scope, "")
  for (sc in unique(df$.scope)) {
    d <- df[df$.scope == sc, ]
    if (any(is.na(d$trial_from)) && nrow(d) > 1)
      errs <- c(errs, paste0(sc, ": a row with a blank range must be the only row for its scope"))
    r <- d[!is.na(d$trial_from), ]
    if (nrow(r) > 1) {
      r <- r[order(r$trial_from), ]
      if (any(r$trial_from[-1] <= r$trial_to[-nrow(r)]))
        errs <- c(errs, paste0(sc, ": trial ranges overlap"))
    }
  }

  if (length(errs) > 0) stop("Invalid laterality file ", file_path, ":\n  ", paste(errs, collapse = "\n  "))
  df %>% select(-.scope)
}

# =============================================================================
# assign_stim_side()
# -----------------------------------------------------------------------------
# behaviour : rows with experiment_name, subjid, trial [, rated_trial]
# lat       : read_laterality_file() output
#
# Trial ranges in stim_laterality.csv refer to `rated_trial` when the
# behaviour has that column, else to `trial`. read_behavioural_file() always
# provides it (= trial unless the file has its own rated_trial column).
# 95ByBP's behaviour file is epoch-level (tests/build_95ByBP_epoch_behaviour.R):
# trial = epoch index (all laser epochs, incl. unrated calibration ones),
# rated_trial = the authors' 1..80 rated-trial index the 1-40 / 41-80 hand
# blocks refer to, NA on unrated epochs. Using the epoch index there puts
# ~24% of rated trials on the wrong hand.
#
# Rows in a trial-range scope with rated_trial NA (unrated epochs) get no hand
# and are reported, not treated as a problem: they carry no rating, so the
# GAMMs never use them. Rows in a whole-scope row (blank range) always get
# that scope's hand.
#
# Returns behaviour with a stim_side column ("left" / "right" / NA), and
# prints a coverage report. on_missing = "warn" | "stop" decides what happens
# when an indexed trial has no known hand (no row, blank stim_side, or outside
# every range).
# =============================================================================
assign_stim_side <- function(behaviour, lat, on_missing = c("warn", "stop")) {
  on_missing <- match.arg(on_missing)
  if (!"subjid" %in% names(lat)) lat$subjid <- NA_integer_
  idx <- if ("rated_trial" %in% names(behaviour)) behaviour$rated_trial else behaviour$trial
  side    <- rep(NA_character_, nrow(behaviour))
  covered <- rep(FALSE, nrow(behaviour))

  # Subjects with their own rows ignore the experiment rows.
  subj_keys <- with(lat[!is.na(lat$subjid), ], paste(experiment_name, subjid))
  own_rows  <- paste(behaviour$experiment_name, behaviour$subjid) %in% subj_keys

  for (k in seq_len(nrow(lat))) {
    in_scope <- behaviour$experiment_name == lat$experiment_name[k] &
      (if (is.na(lat$subjid[k])) !own_rows else behaviour$subjid == lat$subjid[k])
    hit <- if (is.na(lat$trial_from[k])) in_scope else
      in_scope & !is.na(idx) & idx >= lat$trial_from[k] & idx <= lat$trial_to[k]
    side[hit]    <- lat$stim_side[k]
    covered[hit] <- TRUE
  }
  behaviour$stim_side <- side
  in_lat    <- behaviour$experiment_name %in% lat$experiment_name
  unindexed <- !covered & is.na(idx) & in_lat

  # -- Report ----
  rep_tab <- behaviour %>%
    mutate(stim_side = coalesce(stim_side, ifelse(unindexed, "unrated", "unknown"))) %>%
    count(experiment_name, stim_side) %>%
    tidyr::pivot_wider(names_from = stim_side, values_from = n, values_fill = 0)
  message("  Stimulated hand (trial counts):")
  print(as.data.frame(rep_tab), row.names = FALSE)
  if (any(unindexed)) {
    u <- table(behaviour$experiment_name[unindexed])
    message("  No rated-trial index (unrated epochs, no hand, no rating): ",
            paste(sprintf("%s %d", names(u), as.integer(u)), collapse = ", "))
  }

  ov <- lat[!is.na(lat$subjid), ]
  if (nrow(ov) > 0) {
    found <- paste(ov$experiment_name, ov$subjid) %in% paste(behaviour$experiment_name, behaviour$subjid)
    message("  Subject-specific hand: ", paste(sprintf("%s sub %d = %s%s", ov$experiment_name, ov$subjid,
            coalesce(ov$stim_side, "unknown"), ifelse(found, "", " [NOT IN BEHAVIOUR]")), collapse = "; "))
  }

  problems <- character(0)
  no_row <- setdiff(unique(behaviour$experiment_name), lat$experiment_name)
  if (length(no_row) > 0)
    problems <- c(problems, paste0("no laterality row: ", paste(no_row, collapse = ", ")))
  unk <- behaviour[covered & is.na(side), ]
  if (nrow(unk) > 0)
    problems <- c(problems, paste0("hand not known yet: ", paste(unique(unk$experiment_name), collapse = ", ")))
  gap_i <- which(!covered & !is.na(idx) & in_lat)
  if (length(gap_i) > 0)
    problems <- c(problems, sprintf("%d trial(s) outside every range (e.g. %s sub %d trial %d)",
                                    length(gap_i), behaviour$experiment_name[gap_i[1]],
                                    behaviour$subjid[gap_i[1]], idx[gap_i[1]]))

  if (length(problems) > 0) {
    msg <- paste0("Laterality incomplete; these trials get NO contra/ipsi rows:\n    ",
                  paste(problems, collapse = "\n    "))
    if (on_missing == "stop") stop(msg) else message("  [WARN] ", msg)
  }
  behaviour
}

# =============================================================================
# SQL builders (pure: they only quote with `con`, so they can be tested
# against any DBI connection, including DBI::ANSI()).
# =============================================================================
lat_q <- function(con, x) as.character(dbQuoteString(con, x))
lat_id <- function(con, x) as.character(dbQuoteIdentifier(con, x))
lat_in <- function(con, x) paste(vapply(x, function(v) lat_q(con, v), character(1)), collapse = ", ")

# CASE expression: hemisphere unit + hand -> contra / ipsi name.
lat_case_sql <- function(con, unit_expr, side_expr, left_unit, right_unit, contra, ipsi) {
  sprintf(
    "CASE WHEN (%1$s = %2$s AND %3$s = 'right') OR (%1$s = %4$s AND %3$s = 'left')
          THEN %5$s ELSE %6$s END",
    unit_expr, lat_q(con, left_unit), side_expr, lat_q(con, right_unit),
    lat_q(con, contra), lat_q(con, ipsi))
}

# Subjects stimulated on exactly one known hand across all their trials.
lat_single_side_sql <- function() {
  "SELECT global_subjid, MIN(stim_side) AS stim_side
   FROM trials
   GROUP BY global_subjid
   HAVING COUNT(DISTINCT stim_side) = 1 AND COUNT(stim_side) = COUNT(*)"
}

lat_insert_trial_sql <- function(con, table, unit_col, left_unit, right_unit, contra, ipsi) {
  u <- lat_id(con, unit_col)
  sprintf("
    INSERT INTO %1$s (global_subjid, trial, %2$s, metric_name, metric_value)
    SELECT m.global_subjid, m.trial, %3$s, m.metric_name, m.metric_value
    FROM %1$s m
    JOIN trials t ON t.global_subjid = m.global_subjid AND t.trial = m.trial
    WHERE m.%2$s IN (%4$s) AND t.stim_side IN ('left', 'right')",
    table, u,
    lat_case_sql(con, paste0("m.", u), "t.stim_side", left_unit, right_unit, contra, ipsi),
    lat_in(con, c(left_unit, right_unit)))
}

lat_insert_subject_sql <- function(con, table, unit_col, left_unit, right_unit, contra, ipsi) {
  u <- lat_id(con, unit_col)
  sprintf("
    INSERT INTO %1$s (global_subjid, %2$s, metric_name, metric_value)
    SELECT m.global_subjid, %3$s, m.metric_name, m.metric_value
    FROM %1$s m
    JOIN (%4$s) s ON s.global_subjid = m.global_subjid
    WHERE m.%2$s IN (%5$s) AND s.stim_side IN ('left', 'right')",
    table, u,
    lat_case_sql(con, paste0("m.", u), "s.stim_side", left_unit, right_unit, contra, ipsi),
    lat_single_side_sql(), lat_in(con, c(left_unit, right_unit)))
}

lat_delete_sql <- function(con, table, unit_col, units) {
  sprintf("DELETE FROM %s WHERE %s IN (%s)", table, lat_id(con, unit_col), lat_in(con, units))
}

# Subjects that have contra/ipsi rows but no hemisphere rows: spectral was run
# with the old lateral (stim_side) clusters.
lat_legacy_subjects_sql <- function(con, table, unit_col, hemi_units, derived_units) {
  u <- lat_id(con, unit_col)
  sprintf("
    SELECT DISTINCT global_subjid FROM %1$s WHERE %2$s IN (%3$s)
    EXCEPT
    SELECT DISTINCT global_subjid FROM %1$s WHERE %2$s IN (%4$s)",
    table, u, lat_in(con, derived_units), lat_in(con, hemi_units))
}

# Copy old contra/ipsi rows under hemisphere names for the given subjects
# (the old rows are then removed by the general contra/ipsi DELETE; copying
# avoids updating a primary-key column).
lat_legacy_rename_sql <- function(con, table, unit_col, from, to, ids, has_trial) {
  u <- lat_id(con, unit_col)
  tcol <- if (has_trial) "trial, " else ""
  sprintf("
    INSERT INTO %1$s (global_subjid, %2$s%3$s, metric_name, metric_value)
    SELECT global_subjid, %2$s%4$s, metric_name, metric_value
    FROM %1$s
    WHERE %3$s = %5$s AND global_subjid IN (%6$s)",
    table, tcol, u, lat_q(con, to), lat_q(con, from), lat_in(con, ids))
}

# =============================================================================
# derive_contra_ipsi()
# -----------------------------------------------------------------------------
# con           : writable data.duckdb connection (trials.stim_side filled)
# trial_table   : "spectral_metrics" | "source_metrics"
# subject_table : "spectral_subject_metrics" | "source_subject_metrics"
# unit_col      : "channel" | "roi"
# units         : list(S1 = c(left = "S1_left", right = "S1_right"), ...)
#                 -> derives S1_contra / S1_ipsi
# legacy_names  : NULL, or e.g. c(S1_contra = "S1_left", S1_ipsi = "S1_right")
#                 to reuse spectral outputs made with the OLD stim_side =
#                 "right" clusters (only correct if every experiment was run
#                 with stim_side = "right", the default).
#
# Deletes every existing <Region>_contra/_ipsi row in both tables, then
# re-derives them (two transactions: delete, then insert). Returns one row
# per region: hemi_trial_rows (input), trial_rows, subject_rows (derived),
# subject_level_skipped.
# =============================================================================
derive_contra_ipsi <- function(con, trial_table, subject_table, unit_col, units,
                               legacy_names = NULL) {
  if (length(units) == 0) return(invisible(tibble()))
  tables <- c(trial_table, subject_table)
  hemi_units    <- unlist(lapply(units, unname))
  derived_units <- unlist(lapply(names(units), function(r) paste0(r, c("_contra", "_ipsi"))))

  # Each phase is its own transaction, rolled back on error.
  in_txn <- function(label, expr) {
    dbBegin(con)
    tryCatch({ r <- force(expr); dbCommit(con); r }, error = function(e) {
      try(dbRollback(con), silent = TRUE)
      stop("derive_contra_ipsi (", trial_table, ", ", label, "): ", conditionMessage(e), call. = FALSE)
    })
  }

  # -- Phase 1: legacy check, then delete old contra/ipsi rows ----
  # Committed BEFORE the inserts: DuckDB <= 1.1 raises a false duplicate-key
  # error when a key is deleted and re-inserted in one transaction. If phase
  # 2 then fails, the merge stops with no contra/ipsi rows; re-run it.
  in_txn("delete", for (tb in tables) {
      if (!is.null(legacy_names)) {
        # Subject list taken once, before any copy, so a subject copied for
        # the first name still counts as legacy for the second.
        ids <- dbGetQuery(con, lat_legacy_subjects_sql(con, tb, unit_col, hemi_units, derived_units))$global_subjid
        if (length(ids) > 0) {
          for (from in names(legacy_names))
            dbExecute(con, lat_legacy_rename_sql(con, tb, unit_col, from, legacy_names[[from]],
                                                 ids, has_trial = tb == trial_table))
          message(sprintf("  [legacy] %s: %d subject(s) copied %s", tb, length(ids),
                          paste(names(legacy_names), legacy_names, sep = " -> ", collapse = ", ")))
        }
      }
      legacy <- dbGetQuery(con, lat_legacy_subjects_sql(con, tb, unit_col, hemi_units, derived_units))
      if (nrow(legacy) > 0) {
        stop(sprintf(paste0(
          "%d subject(s) in %s have %s rows but no %s rows (e.g. %s): their spectral outputs use the\n",
          "  old stim_side-named clusters. Re-run spectral with hemisphere clusters\n",
          "  (tools/set_hemisphere_clusters.py), or set merge_cfg$legacy_lateral_names if every\n",
          "  experiment was run with stim_side = \"right\"."),
          nrow(legacy), tb, paste(derived_units, collapse = "/"),
          paste(hemi_units, collapse = "/"), legacy$global_subjid[1]))
      }
      dbExecute(con, lat_delete_sql(con, tb, unit_col, derived_units))
  })

  # -- Phase 2: derive ----
  in_txn("insert", {
    res <- lapply(names(units), function(region) {
      lu <- units[[region]][["left"]]; ru <- units[[region]][["right"]]
      if (is.null(lu) || is.null(ru)) stop("lateral unit '", region, "' needs left and right names")
      contra <- paste0(region, "_contra"); ipsi <- paste0(region, "_ipsi")
      n_tr <- dbExecute(con, lat_insert_trial_sql(con, trial_table, unit_col, lu, ru, contra, ipsi))
      n_su <- dbExecute(con, lat_insert_subject_sql(con, subject_table, unit_col, lu, ru, contra, ipsi))
      n_hemi <- dbGetQuery(con, sprintf("SELECT COUNT(*) AS n FROM %s WHERE %s IN (%s)",
                                        trial_table, lat_id(con, unit_col), lat_in(con, c(lu, ru))))$n
      tibble(region = region, left = lu, right = ru, hemi_trial_rows = as.numeric(n_hemi),
             trial_rows = n_tr, subject_rows = n_su)
    }) %>% bind_rows()

    # Subjects with hemisphere subject rows that could not be assigned
    # (stimulated on both hands, or hand unknown).
    skipped <- dbGetQuery(con, sprintf("
      SELECT COUNT(DISTINCT m.global_subjid) AS n
      FROM %s m
      WHERE m.%s IN (%s)
        AND m.global_subjid NOT IN (SELECT global_subjid FROM (%s) s WHERE s.stim_side IN ('left','right'))",
      subject_table, lat_id(con, unit_col), lat_in(con, hemi_units), lat_single_side_sql()))$n
    res$subject_level_skipped <- as.integer(skipped)
    res
  })
}