# =============================================================================
# test_behaviour_helpers.R — run from R/merge/:  Rscript ../tests/test_behaviour_helpers.R
# Uses ../analysis/experiment/95ByBP_behaviour.csv when it is present.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(readr) })
source("helpers/behaviour_helpers.R")

n_fail <- 0
check <- function(ok, what) {
  if (isTRUE(ok)) cat("  PASS ", what, "\n") else { cat("  FAIL ", what, "\n"); n_fail <<- n_fail + 1 }
}
mk <- function(subjid, power) tibble(experiment_name = "X", experiment_id = 1L, subjid = subjid,
                                     trial = seq_along(power), laser_power = power, pain_rating = 1)

cat("\n== synthetic ==\n")
b <- bind_rows(mk(1L, c(3, 4, 3, 0, 0)), mk(2L, c(3, 4, 3, 4)), mk(3L, c(3, NA, 0)))
out <- suppressMessages(drop_padding_trials(b))
check(identical(out$trial[out$subjid == 1], 1:3), "trailing zeros dropped, trials stay 1..n")
check(nrow(out[out$subjid == 2, ]) == 4, "subject without zeros untouched")
check(identical(out$trial[out$subjid == 3], 1:2), "NA power is not padding (kept); zero after it dropped")
msg <- tryCatch({ drop_padding_trials(mk(4L, c(3, 0, 4))); "" }, error = function(e) conditionMessage(e))
check(grepl("followed by real trials", msg), "interior zero stops")
check(all(!c(".is_pad", ".trailing") %in% names(out)), "helper columns removed")

real <- "../analysis/experiment/95ByBP_behaviour.csv"
if (file.exists(real)) {
  cat("\n== 95ByBP ==\n")
  d <- read_csv(real, show_col_types = FALSE) %>%
    transmute(experiment_name = "95ByBP", experiment_id = 6L, subjid = as.integer(ID),
              trial = as.integer(Trial_Num), laser_power = laser_power, pain_rating = Painrating)
  o <- suppressMessages(drop_padding_trials(d))
  check(nrow(d) - nrow(o) == 309, "309 padding rows dropped")
  check(n_distinct(d$subjid[!(paste(d$subjid, d$trial) %in% paste(o$subjid, o$trial))]) == 56, "from 56 participants")
  check(all(o$laser_power > 0), "no zero-power rows left")
  contig <- o %>% group_by(subjid) %>% summarise(ok = identical(sort(trial), seq_len(n())))
  check(all(contig$ok), "every participant's trials are 1..n")
  check(all((o %>% filter(trial <= 40) %>% count(subjid))$n == 40), "left hand (trials 1-40) untouched: 40 each")
}

cat(sprintf("\n%s (%d failure%s)\n", if (n_fail == 0) "ALL PASSED" else "FAILED", n_fail, if (n_fail == 1) "" else "s"))
if (n_fail > 0) quit(status = 1)
