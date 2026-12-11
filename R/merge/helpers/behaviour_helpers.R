# =============================================================================
# behaviour_helpers.R
# -----------------------------------------------------------------------------
# Clean-up of behavioural rows before they become the `trials` table.
#
#   drop_padding_trials()   removes trailing laser_power == 0 rows
#
# 95ByBP's behaviour file has a fixed 80-row grid per participant. 56 of 95
# participants received fewer than 80 laser stimuli, and the missing rows are
# filled with laser_power = 0 and rating = 0. These are not catch trials:
#   - every zero row is in a single run that ends at the last trial
#     (1 to 37 rows per participant; none before trial 41);
#   - 0 is not one of the four intensities; the rating is always 0;
#   - each participant's non-zero right-hand rows + zero rows = exactly 40.
# They are padding for trials that never happened, so they have no laser
# event and no EEG epoch. Left in, they make the behavioural count (80)
# disagree with the epoch count, and alignment_helpers.R excludes the
# subject ("count_mismatch").
#
# Only TRAILING zeros are removed, so trial numbers stay 1..n (the
# alignment check requires that). A zero-power row with a real trial after
# it would be a different thing (e.g. a catch trial with its own trigger);
# that stops the merge rather than being dropped silently.
#
# V1 (Dec 2026).
# =============================================================================

library(dplyr)

drop_padding_trials <- function(behaviour, pad_value = 0) {
  b <- behaviour %>%
    arrange(experiment_id, subjid, trial) %>%
    group_by(experiment_id, subjid) %>%
    mutate(.is_pad   = !is.na(laser_power) & laser_power == pad_value,
           # TRUE from the last non-padding row onwards -> trailing run
           .trailing = rev(cumall(rev(.is_pad)))) %>%
    ungroup()

  interior <- b %>% filter(.is_pad & !.trailing)
  if (nrow(interior) > 0) {
    ex <- interior %>% distinct(experiment_name, subjid) %>% head(5)
    stop(sprintf(paste0(
      "%d laser_power == %g row(s) are followed by real trials (e.g. %s): these are not\n",
      "  end-of-session padding. Check how those trials were triggered before dropping them."),
      nrow(interior), pad_value,
      paste(sprintf("%s sub %d", ex$experiment_name, ex$subjid), collapse = ", ")))
  }

  dropped <- b %>% filter(.is_pad)
  if (nrow(dropped) > 0) {
    s <- dropped %>% count(experiment_name, subjid) %>%
      group_by(experiment_name) %>%
      summarise(subjects = n(), rows = sum(n), max_per_subject = max(n), .groups = "drop")
    message("  Dropped trailing laser_power == ", pad_value, " rows (padding, no stimulus delivered):")
    print(as.data.frame(s), row.names = FALSE)
  }

  b %>% filter(!.is_pad) %>% select(-.is_pad, -.trailing)
}
