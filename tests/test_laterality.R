# =============================================================================
# test_laterality.R
# -----------------------------------------------------------------------------
# Tests for R/merge/helpers/laterality_helpers.R. Run from R/merge/:
#   Rscript ../../tests/test_laterality.R
# The real-data section runs when ../data/behaviour/ holds all 9 behaviour
# files and ../analysis/stim_laterality.csv exists.
# Uses an in-memory DuckDB (falls back to SQLite if duckdb is not installed;
# the helper SQL is standard and runs on both).
# =============================================================================

suppressPackageStartupMessages({
  library(DBI); library(dplyr); library(tibble); library(readr)
})
source("helpers/laterality_helpers.R")

n_fail <- 0
check <- function(ok, what) {
  if (isTRUE(ok)) cat("  PASS ", what, "\n") else { cat("  FAIL ", what, "\n"); n_fail <<- n_fail + 1 }
}
expect_error <- function(expr, pattern, what) {
  msg <- tryCatch({ force(expr); "" }, error = function(e) conditionMessage(e))
  check(grepl(pattern, msg), what)
}

exp_lookup <- tibble(
  experiment_name = c("26ByBiosemi", "29ByANT", "39ByBP", "30ByANT", "65ByANT", "95ByBP",
                      "142ByBiosemi", "223ByBP", "29ByBP"),
  experiment_id = 1:9)

write_lat <- function(lines) { f <- tempfile(fileext = ".csv"); writeLines(lines, f); f }
HDR <- "experiment_name,trial_from,trial_to,stim_side"

# =============================================================================
cat("\n== read_laterality_file ==\n")
# =============================================================================
lat <- read_laterality_file(write_lat(c(HDR,
  "95ByBP,1,40,left", "95ByBP,41,80,RIGHT ", "26ByBiosemi,,,right", "29ByBP,,,")), exp_lookup)
check(nrow(lat) == 4, "valid file reads")
check(identical(lat$stim_side, c("left", "right", "right", NA)), "stim_side trimmed / lower-cased / blank = NA")

expect_error(read_laterality_file(write_lat(c(HDR, "95ByBP,1,40,left", "95ByBP,40,80,right")), exp_lookup),
             "overlap", "overlapping ranges rejected")
expect_error(read_laterality_file(write_lat(c(HDR, "95ByBP,1,,left")), exp_lookup),
             "both be set", "half-open range rejected")
expect_error(read_laterality_file(write_lat(c(HDR, "95ByBP,1,80,both")), exp_lookup),
             "left, right or blank", "invalid side rejected")
expect_error(read_laterality_file(write_lat(c(HDR, "NoSuchExp,,,left")), exp_lookup),
             "unknown experiment_name", "unknown experiment rejected")
expect_error(read_laterality_file(write_lat(c(HDR, "95ByBP,,,left", "95ByBP,41,80,right")), exp_lookup),
             "only row", "whole-experiment row mixed with ranges rejected")
expect_error(read_laterality_file(write_lat(c(HDR, "95ByBP,50,10,left")), exp_lookup),
             "trial_from > trial_to", "reversed range rejected")

# Shipped file parses
shipped <- "../analysis/stim_laterality.csv"
if (file.exists(shipped)) {
  s <- read_laterality_file(shipped, exp_lookup)
  check(all(s$stim_side[s$experiment_name == "95ByBP"] == c("left", "right")), "shipped stim_laterality.csv parses")
}

# =============================================================================
cat("\n== assign_stim_side ==\n")
# =============================================================================
behav <- bind_rows(
  tibble(experiment_name = "95ByBP",      subjid = 1L, trial = 1:80),
  tibble(experiment_name = "26ByBiosemi", subjid = 1L, trial = 1:20),
  tibble(experiment_name = "29ByBP",      subjid = 1L, trial = 1:10))
b <- suppressMessages(assign_stim_side(behav, lat, on_missing = "warn"))
check(all(b$stim_side[b$experiment_name == "95ByBP" & b$trial <= 40] == "left"),  "95ByBP trials 1-40 = left")
check(all(b$stim_side[b$experiment_name == "95ByBP" & b$trial >= 41] == "right"), "95ByBP trials 41-80 = right")
check(all(b$stim_side[b$experiment_name == "26ByBiosemi"] == "right"), "whole-experiment row applies to all trials")
check(all(is.na(b$stim_side[b$experiment_name == "29ByBP"])), "unknown hand -> NA")
expect_error(suppressMessages(assign_stim_side(behav, lat, on_missing = "stop")),
             "hand not known", "on_missing = 'stop' stops on unknown hand")
extra <- bind_rows(behav, tibble(experiment_name = "95ByBP", subjid = 2L, trial = 81L))
msgs <- capture.output(invisible(assign_stim_side(extra, lat)), type = "message")
check(any(grepl("outside every range", msgs)), "trial outside the ranges is reported")

# -- rated_trial: ranges use it, unrated epochs (NA) get no hand ----
ep <- tibble(experiment_name = "95ByBP", subjid = 1L, trial = 1:6,
             rated_trial = c(NA, 20L, 40L, NA, 41L, 80L))
ep <- suppressMessages(assign_stim_side(ep, lat, on_missing = "stop"))
check(identical(ep$stim_side, c(NA, "left", "left", NA, "right", "right")),
      "ranges use rated_trial, not the epoch index (epoch 5 = rated trial 41 = right)")
msgs <- capture.output(invisible(assign_stim_side(ep %>% select(-stim_side), lat, on_missing = "stop")),
                       type = "message")
check(any(grepl("No rated-trial index.*95ByBP 2", msgs)), "unrated epochs reported, and 'stop' does not fire")
ep2 <- tibble(experiment_name = c("26ByBiosemi", "95ByBP"), subjid = 1L, trial = 1L, rated_trial = NA_integer_)
ep2 <- suppressMessages(assign_stim_side(ep2, lat))
check(identical(ep2$stim_side, c("right", NA)), "whole-scope row assigns a hand even without rated_trial")

# -- Per-subject rows ----
lat_s <- read_laterality_file(write_lat(c("experiment_name,subjid,trial_from,trial_to,stim_side",
  "29ByBP,,,,left", "29ByBP,sub-013,,,right", "95ByBP,,1,40,left", "95ByBP,,41,80,right",
  "95ByBP,7,1,80,right")), exp_lookup)
check(identical(lat_s$subjid, c(NA, 13L, NA, NA, 7L)), "subjid parsed (sub-013 -> 13)")
bs <- bind_rows(tibble(experiment_name = "29ByBP", subjid = c(12L, 13L, 14L), trial = 1L),
                tibble(experiment_name = "95ByBP", subjid = 7L, trial = c(10L, 50L)),
                tibble(experiment_name = "95ByBP", subjid = 8L, trial = c(10L, 50L)))
bs <- suppressMessages(assign_stim_side(bs, lat_s))
check(identical(bs$stim_side[bs$experiment_name == "29ByBP"], c("left", "right", "left")),
      "subject row overrides the experiment row (29ByBP sub-013 = right)")
check(identical(bs$stim_side[bs$subjid == 7], c("right", "right")) &&
      identical(bs$stim_side[bs$subjid == 8], c("left", "right")),
      "subject row replaces experiment ranges for that subject only")
expect_error(read_laterality_file(write_lat(c("experiment_name,subjid,trial_from,trial_to,stim_side",
  "29ByBP,13,,,right", "29ByBP,13,1,10,left")), exp_lookup), "only row", "subject scope: blank range + range rejected")
expect_error(read_laterality_file(write_lat(c("experiment_name,subjid,trial_from,trial_to,stim_side",
  "29ByBP,abc,,,right")), exp_lookup), "subjid must be a number", "non-numeric subjid rejected")
msgs <- capture.output(invisible(assign_stim_side(bs %>% select(-stim_side),
  bind_rows(lat_s, tibble(experiment_name = "29ByBP", subjid = 99L, trial_from = NA_integer_,
                          trial_to = NA_integer_, stim_side = "right")))), type = "message")
check(any(grepl("sub 99 = right \\[NOT IN BEHAVIOUR\\]", msgs)), "subject row with no behaviour is flagged")

# -- Shipped table against the real behaviour files (when present) ----
bdir <- "../data/behaviour"
if (file.exists(shipped) && dir.exists(bdir) && length(list.files(bdir, "_behaviour\\.csv$")) == 9) {
  read_b <- function(f) {
    d <- read_csv(f, show_col_types = FALSE)
    nm <- tolower(names(d))
    tr <- as.integer(d[[which(nm %in% c("trial_num", "trial"))[1]]])
    tibble(experiment_name = sub("_behaviour\\.csv$", "", basename(f)),
           subjid = as.integer(d[[which(nm %in% c("id", "subjid"))[1]]]),
           trial = tr,
           rated_trial = if ("rated_trial" %in% nm) as.integer(d[[which(nm == "rated_trial")]]) else tr,
           laser_power = as.numeric(d[[which(startsWith(nm, "laser"))[1]]]))
  }
  real <- bind_rows(lapply(list.files(bdir, "_behaviour\\.csv$", full.names = TRUE), read_b))
  ra <- suppressMessages(assign_stim_side(real, read_laterality_file(shipped, exp_lookup), on_missing = "stop"))
  rated <- ra %>% filter(!is.na(rated_trial))
  check(!anyNA(rated$stim_side), "real data: every rated trial of all 9 experiments has a hand")
  check(all(is.na(ra$stim_side[ra$experiment_name == "95ByBP" & is.na(ra$rated_trial)])),
        "real data: 95ByBP unrated epochs have no hand")
  hand <- rated %>% group_by(experiment_name) %>% summarise(h = paste(sort(unique(stim_side)), collapse = "+"))
  exp_hand <- c(`26ByBiosemi` = "left", `29ByANT` = "left", `39ByBP` = "left", `30ByANT` = "right",
                `65ByANT` = "right", `95ByBP` = "left+right", `142ByBiosemi` = "left",
                `223ByBP` = "left", `29ByBP` = "left+right")
  check(all(hand$h == exp_hand[hand$experiment_name]), "real data: hands per experiment match Table 1")
  check(all(ra$stim_side[ra$experiment_name == "29ByBP" & ra$subjid == 13] == "right") &&
        all(ra$stim_side[ra$experiment_name == "29ByBP" & ra$subjid != 13] == "left"), "real data: 29ByBP sub-013 only is right")
  # Author: each hand got 10 trials at each of 4 intensities. Holds for >= 95%
  # of 95ByBP subject x hand blocks only if the hand follows rated_trial.
  b95 <- rated %>% filter(experiment_name == "95ByBP") %>%
    group_by(subjid, stim_side) %>% summarise(ok = identical(sort(as.vector(table(laser_power))), rep(10L, 4)),
                                              .groups = "drop")
  check(mean(b95$ok) >= 0.95, sprintf("real data: 95ByBP blocks with 10 trials x 4 intensities per hand: %d / %d",
                                     sum(b95$ok), nrow(b95)))
}

# =============================================================================
cat("\n== derive_contra_ipsi ==\n")
# =============================================================================
con <- if (requireNamespace("duckdb", quietly = TRUE)) {
  cat("  (backend: duckdb)\n"); dbConnect(duckdb::duckdb())
} else {
  cat("  (backend: RSQLite; duckdb not installed)\n"); dbConnect(RSQLite::SQLite(), ":memory:")
}

invisible(dbExecute(con, "CREATE TABLE trials (global_subjid VARCHAR, trial INTEGER, trial_index INTEGER,
  laser_power DOUBLE, pain_rating DOUBLE, stim_side VARCHAR, PRIMARY KEY (global_subjid, trial))"))
invisible(dbExecute(con, "CREATE TABLE spectral_metrics (global_subjid VARCHAR, trial INTEGER, channel VARCHAR,
  metric_name VARCHAR, metric_value DOUBLE, PRIMARY KEY (global_subjid, trial, channel, metric_name))"))
invisible(dbExecute(con, "CREATE TABLE spectral_subject_metrics (global_subjid VARCHAR, channel VARCHAR,
  metric_name VARCHAR, metric_value DOUBLE, PRIMARY KEY (global_subjid, channel, metric_name))"))

# E06_S001: 95ByBP, both hands. E01_S001: 26ByBiosemi, right hand.
# E09_S001: 29ByBP, hand unknown.
tr <- b %>% mutate(global_subjid = case_when(
    experiment_name == "95ByBP" ~ "E06_S001", experiment_name == "26ByBiosemi" ~ "E01_S001",
    TRUE ~ "E09_S001"), trial_index = trial, laser_power = 1, pain_rating = 1) %>%
  select(global_subjid, trial, trial_index, laser_power, pain_rating, stim_side)
invisible(dbAppendTable(con, "trials", as.data.frame(tr)))

# Metric x: S1_left = trial, S1_right = 1000 + trial, SM_furman = -trial
mk <- function(g, trials) bind_rows(
  tibble(global_subjid = g, trial = trials, channel = "S1_left",   metric_name = "x", metric_value = trials),
  tibble(global_subjid = g, trial = trials, channel = "S1_right",  metric_name = "x", metric_value = 1000 + trials),
  tibble(global_subjid = g, trial = trials, channel = "SM_furman", metric_name = "x", metric_value = -trials))
invisible(dbAppendTable(con, "spectral_metrics", as.data.frame(bind_rows(
  mk("E06_S001", 1:80), mk("E01_S001", 1:20), mk("E09_S001", 1:10)))))
subj <- expand.grid(global_subjid = c("E06_S001", "E01_S001", "E09_S001"),
                    channel = c("S1_left", "S1_right", "SM_furman"), stringsAsFactors = FALSE) %>%
  mutate(metric_name = "tvi", metric_value = ifelse(channel == "S1_left", 1, ifelse(channel == "S1_right", 2, 3)))
invisible(dbAppendTable(con, "spectral_subject_metrics", subj))

UNITS <- list(S1 = c(left = "S1_left", right = "S1_right"))
res <- derive_contra_ipsi(con, "spectral_metrics", "spectral_subject_metrics", "channel", UNITS)

get <- function(g, t, ch) dbGetQuery(con, sprintf(
  "SELECT metric_value FROM spectral_metrics WHERE global_subjid='%s' AND trial=%d AND channel='%s'", g, t, ch))$metric_value
getS <- function(g, ch) dbGetQuery(con, sprintf(
  "SELECT metric_value FROM spectral_subject_metrics WHERE global_subjid='%s' AND channel='%s'", g, ch))$metric_value

check(identical(get("E06_S001", 10, "S1_contra"), 1010), "95ByBP left-hand trial: contra = right hemisphere")
check(identical(get("E06_S001", 10, "S1_ipsi"),   10),   "95ByBP left-hand trial: ipsi = left hemisphere")
check(identical(get("E06_S001", 50, "S1_contra"), 50),   "95ByBP right-hand trial: contra = left hemisphere")
check(identical(get("E06_S001", 50, "S1_ipsi"),   1050), "95ByBP right-hand trial: ipsi = right hemisphere")
check(identical(get("E06_S001", 40, "S1_contra"), 1040) && identical(get("E06_S001", 41, "S1_contra"), 41),
      "boundary trials 40 / 41")
check(identical(get("E01_S001", 7, "S1_contra"), 7), "single-hand (right) experiment: contra = left")
check(length(get("E09_S001", 3, "S1_contra")) == 0, "unknown hand: no contra rows")
check(length(get("E06_S001", 3, "S1_left")) == 1 && length(get("E06_S001", 3, "SM_furman")) == 1,
      "hemisphere and fixed units kept")
check(identical(getS("E01_S001", "S1_contra"), 1) && identical(getS("E01_S001", "S1_ipsi"), 2),
      "subject level, single hand: derived")
check(length(getS("E06_S001", "S1_contra")) == 0, "subject level, both hands: not derived")
check(res$trial_rows == 2 * (80 + 20), "trial row count")
check(res$subject_rows == 2, "subject row count")
check(res$subject_level_skipped == 2, "subject-level skipped count (both hands + unknown)")

res2 <- derive_contra_ipsi(con, "spectral_metrics", "spectral_subject_metrics", "channel", UNITS)
check(identical(res, res2), "re-running is idempotent (old contra/ipsi rows replaced)")

# -- Legacy (stim_side-named) spectral outputs ----
invisible(dbExecute(con, "DELETE FROM spectral_metrics WHERE global_subjid = 'E01_S001'"))
invisible(dbExecute(con, "DELETE FROM spectral_subject_metrics WHERE global_subjid = 'E01_S001'"))
invisible(dbAppendTable(con, "spectral_metrics", as.data.frame(bind_rows(
  tibble(global_subjid = "E01_S001", trial = 1:20, channel = "S1_contra", metric_name = "x", metric_value = 1:20),
  tibble(global_subjid = "E01_S001", trial = 1:20, channel = "S1_ipsi",   metric_name = "x", metric_value = 1000 + 1:20)))))
invisible(dbAppendTable(con, "spectral_subject_metrics", data.frame(
  global_subjid = "E01_S001", channel = c("S1_contra", "S1_ipsi"), metric_name = "tvi", metric_value = c(1, 2))))

expect_error(derive_contra_ipsi(con, "spectral_metrics", "spectral_subject_metrics", "channel", UNITS),
             "old stim_side-named clusters", "legacy outputs stop the merge without legacy_lateral_names")
check(identical(get("E01_S001", 7, "S1_contra"), 7), "failed run rolled back (legacy rows intact)")

invisible(capture.output(invisible(
  derive_contra_ipsi(con, "spectral_metrics", "spectral_subject_metrics", "channel", UNITS,
                     legacy_names = c(S1_contra = "S1_left", S1_ipsi = "S1_right"))), type = "message"))
check(identical(get("E01_S001", 7, "S1_left"), 7) && identical(get("E01_S001", 7, "S1_right"), 1007),
      "legacy: contra/ipsi copied to left/right")
check(identical(get("E01_S001", 7, "S1_contra"), 7) && identical(get("E01_S001", 7, "S1_ipsi"), 1007),
      "legacy: contra/ipsi re-derived from hand")
check(identical(getS("E01_S001", "S1_left"), 1), "legacy: subject level copied")

dbDisconnect(con)
cat(sprintf("\n%s (%d failure%s)\n", if (n_fail == 0) "ALL PASSED" else "FAILED", n_fail, if (n_fail == 1) "" else "s"))
if (n_fail > 0) quit(status = 1)