# =============================================================================
# diagnose_train_attrition.R
# -----------------------------------------------------------------------------
# Where do subjects go between subject_split ("TOTAL train = 508") and the
# GAMM screen's "Training subjects after QC: N" for each cluster?
#
# Read-only. Mirrors the screen's drop order (run_gamm_screen in
# helpers/gamm_screen.R) and assigns every split subject x cluster to the
# FIRST stage that removes it:
#   1 alignment     alignment_qc status is not "ok" (or the subject is missing
#                   from alignment_qc) -> no EEG rows were ever written
#   2 cluster rows  no rows in spectral_metrics for this cluster
#   3 trials        no trial with pain_rating, laser_power and trial_index
#   4 covariates    missing sex or cap_size (and age, if drop_missing_age)
#   kept            should equal the screen's "Training subjects after QC"
# Also flags kept subjects whose cluster values are all NaN/NULL: they count
# in the screen's N but bam() drops their rows when it fits.
#
# Run from R/gamm/:
#   Rscript ../validate/diagnose_train_attrition.R            # train
#   Rscript ../validate/diagnose_train_attrition.R holdout    # held-out set
#
# Writes <out_dir>/attrition/attrition_<split>_by_stage.csv
#        <out_dir>/attrition/attrition_<split>_subjects.csv
# If "kept" differs from the screen log by a few subjects, the remainder is
# trial-join mismatches or the optional p5_flag / FOOOF filters.
# =============================================================================
suppressMessages({
  library(DBI); library(duckdb); library(dplyr); library(tidyr)
})
source("gamm_defaults.R")
source("helpers/db_helpers.R")

`%||%` <- function(a, b) if (is.null(a)) b else a

args  <- commandArgs(trailingOnly = TRUE)
split <- if (length(args) > 0) args[1] else "train"
stopifnot(split %in% c("train", "holdout"))

cfg   <- gamm_cfg
units <- cfg$cluster_names %||% c("S1_contra", "S1_ipsi", "SM_furman")
drop_missing_age <- FALSE   # TRUE only if your screen still drops missing age

sp  <- level_spec("channel")          # spectral_metrics + its unit column
con <- connect_data_db(cfg$data_db_path, read_only = TRUE)
q   <- function(sql) as_tibble(dbGetQuery(con, sql))

# -- Per-subject inputs ----
subj <- q(sprintf(
  "SELECT global_subjid FROM subject_split WHERE split_group = %s",
  as.character(dbQuoteString(con, split))))

meta <- q("SELECT global_subjid, experiment_name, age, sex, cap_size FROM subjects")

align <- if (dbExistsTable(con, "alignment_qc")) {
  q("SELECT global_subjid, status AS align_status FROM alignment_qc")
} else {
  message("[WARN] no alignment_qc table; stage 1 cannot be checked.")
  tibble(global_subjid = character(), align_status = character())
}

trials_ok <- q("
  SELECT global_subjid,
         SUM(CASE WHEN pain_rating IS NOT NULL AND laser_power IS NOT NULL
                   AND trial_index IS NOT NULL THEN 1 ELSE 0 END) AS n_trials_complete
  FROM trials
  GROUP BY global_subjid")

unit_rows <- q(sprintf("
  SELECT global_subjid, %1$s AS unit,
         COUNT(DISTINCT trial) AS n_unit_trials,
         SUM(CASE WHEN metric_value IS NOT NULL AND NOT isnan(metric_value)
                  THEN 1 ELSE 0 END) AS n_values
  FROM %2$s
  WHERE %1$s IN (%3$s)
  GROUP BY global_subjid, %1$s",
  sp$unit_col, sp$table, sql_in(con, units)))

disconnect_db(con)

# -- First stage that removes each subject x cluster ----
base <- subj %>%
  left_join(meta,      by = "global_subjid") %>%
  left_join(align,     by = "global_subjid") %>%
  left_join(trials_ok, by = "global_subjid") %>%
  # E02_S019 -> E02 when the subject never reached the subjects table
  mutate(experiment = coalesce(experiment_name, sub("_.*$", "", global_subjid)))

grid <- tidyr::crossing(base, unit = units) %>%
  left_join(unit_rows, by = c("global_subjid", "unit")) %>%
  mutate(
    lost_at = case_when(
      is.na(align_status) | align_status != "ok" ~
        paste0("1 alignment: ", coalesce(align_status, "not in alignment_qc")),
      coalesce(n_unit_trials, 0) == 0     ~ "2 no rows for this cluster",
      coalesce(n_trials_complete, 0) == 0 ~ "3 no complete trial",
      is.na(sex) | is.na(cap_size) | (drop_missing_age & is.na(age)) ~
        "4 missing sex / cap size",
      TRUE ~ "kept"),
    all_nan = lost_at == "kept" & coalesce(n_values, 0) == 0
  )

# -- Summaries ----
overall <- grid %>%
  count(unit, lost_at) %>%
  pivot_wider(names_from = unit, values_from = n, values_fill = 0) %>%
  arrange(lost_at)

by_exp <- grid %>%
  count(unit, experiment, lost_at) %>%
  pivot_wider(names_from = lost_at, values_from = n, values_fill = 0) %>%
  arrange(unit, experiment)

message(sprintf("\n== %s subjects in subject_split: %d ==", split, nrow(subj)))
message("\nStage at which each subject leaves, per cluster ('kept' = screen N):")
print(overall, n = Inf, width = Inf)
message("\nBy experiment:")
print(by_exp, n = Inf, width = Inf)

nan_kept <- grid %>% filter(all_nan) %>% count(unit, experiment)
if (nrow(nan_kept) > 0) {
  message("\nKept but every cluster value NaN (counted in the screen N, dropped by bam):")
  print(nan_kept, n = Inf)
}

out <- file.path(cfg$out_dir, "attrition")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write.csv(by_exp, file.path(out, sprintf("attrition_%s_by_stage.csv", split)), row.names = FALSE)
write.csv(grid %>% select(global_subjid, experiment, unit, align_status, lost_at, all_nan,
                          n_unit_trials, n_values, n_trials_complete, sex, cap_size, age),
          file.path(out, sprintf("attrition_%s_subjects.csv", split)), row.names = FALSE)
message("\nWritten: ", out)