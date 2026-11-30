# =============================================================================
# plot_holdout_summary.R
# =============================================================================
# Which GAMM hits were validated on held-out subjects, how well do they
# predict, and how much do they add? Run from R/gamm/ after
# holdout_replicate.R (and, for the validation matrix, after
# ../robustness/robustness_core.R). Reads results.duckdb only (read-only);
# refits nothing.
#
# Two accuracy measures, both out of sample (held-out subjects, population-
# level predictions, as in holdout_replicate.R):
#   R^2 of each model   = 1 - MSE / variance of the held-out outcome.
#                         How much of the held-out variance the model
#                         explains. The baseline (laser power, age, sex, cap
#                         size, experiment) already explains a lot, so the
#                         absolute value says little about the metric.
#   Gain from the metric = -(change in MSE, %) = (MSE_base - MSE_metric) /
#                         MSE_base: the out-of-sample PARTIAL R^2 of the
#                         metric, i.e. the share of the baseline's remaining
#                         error the metric removes. This is the replication
#                         criterion (>= holdout_min_pct with BH p <
#                         holdout_alpha). Negative = the metric hurts.
# Do NOT set either next to gamm_fitted$r_sq: that is in-sample and includes
# each training subject's own random intercept, so it is not comparable.
#
# Figures, per level (source / channel), into <fig_dir>/holdout/:
#   1. holdout_summary_<level>.png
#        One row per evaluated hit (all replicated hits + the best others,
#        up to holdout_plot$max_rows). Panels: screen evidence (training,
#        -log10 p) | gain at the primary level, 95% CI, replicated or not |
#        R^2 baseline -> with metric at the primary level | gain at the
#        secondary level | robustness tests passed (if run).
#   2. holdout_validation_matrix_<level>.png   (needs the robustness table)
#        Hit x test grid: held-out replication, LOEO, grouped k-fold,
#        subject permutation, split-half stability, FOOOF-fit filters.
#        Filled = passed; the number in each cell is the test's headline
#        value (gain %, permutation p, or curve r).
#   3. holdout_obs_pred_<level>.png            (needs holdout_predictions)
#        Replicated hits (best holdout_plot$n_scatter): each held-out
#        subject's mean observed rating vs mean predicted rating, baseline
#        (grey) and with the metric (blue), joined per subject. Points that
#        move toward the diagonal are subjects the metric predicts better.
# Table: <out_dir>/holdout/holdout_summary.csv (every hit, every status)
# All file names get a _pooled suffix for the pooled decomposition.
#
# Pass rules for the matrix (gamm_cfg$holdout_plot):
#   held-out     replicated in holdout_replication
#   loeo, kfold, fooof_sensitivity
#                gain >= holdout_min_pct and bootstrap p < robust_alpha
#                (pooled "all" variant for loeo / kfold)
#   permutation  p < robust_alpha
#   split_half   median curve correlation >= robust_min_r
#
# V1 (Nov 2026).
# =============================================================================

library(DBI)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(patchwork)

source("gamm_defaults.R")
source("helpers/hit_helpers.R")

cfg     <- gamm_cfg
# Optional gamm_cfg$holdout_plot block overrides these defaults
hp      <- modifyList(list(max_rows     = 40L,   # rows per summary figure (replicated hits always kept)
                           n_scatter    = 6L,    # replicated hits in the observed-vs-predicted figure
                           robust_alpha = 0.05,  # p for a pass (prediction tests, permutation)
                           robust_min_r = 0.7,   # split-half curve correlation for a pass
                           robust_tests = c("loeo", "kfold", "permutation", "split_half",
                                            "fooof_sensitivity")),
                      if (is.null(cfg$holdout_plot)) list() else cfg$holdout_plot)
decomp  <- cfg$metric_decomposition
primary <- match.arg(cfg$holdout_primary, c("subject", "trial"))
sfx     <- if (decomp == "pooled") "_pooled" else ""

fig_dir <- file.path(cfg$fig_dir, "holdout")
tab_dir <- file.path(cfg$out_dir, "holdout")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# Read
# -----------------------------------------------------------------------------
if (!file.exists(cfg$results_db_path)) stop("results.duckdb not found: ", cfg$results_db_path)
con <- dbConnect(duckdb::duckdb(), dbdir = cfg$results_db_path, read_only = TRUE)
read_tbl <- function(tb) {
  if (!dbExistsTable(con, tb)) return(NULL)
  dbGetQuery(con, sprintf("SELECT * FROM %s WHERE feature_set = ? AND decomposition = ?", tb),
             params = list(cfg$feature_set, decomp)) %>% as_tibble()
}
hr <- read_tbl("holdout_replication")
pr <- read_tbl("holdout_predictions")
rb <- read_tbl("robustness")
dbDisconnect(con, shutdown = TRUE)

if (is.null(hr) || nrow(hr) == 0)
  stop("No holdout_replication rows for feature_set ", cfg$feature_set, ", decomposition ",
       decomp, ". Run holdout_replicate.R first.")
if (!"subj_r2_metric" %in% names(hr))
  stop("holdout_replication has no R^2 columns (written before V4). Re-run holdout_replicate.R.")

# -----------------------------------------------------------------------------
# Derived columns
# -----------------------------------------------------------------------------
P <- if (primary == "subject") "subj" else "trial"   # primary level prefix
S <- if (primary == "subject") "trial" else "subj"   # secondary
LEVEL_NAME <- c(subj = "subject", trial = "trial")

# gain = -(change in MSE %) with its 95% CI (signs swap: lo <- -hi)
add_gain <- function(df, pfx) {
  mse <- df[[paste0(pfx, "_mse_base")]]
  df[[paste0(pfx, "_gain")]]    <- -df[[paste0(pfx, "_pct")]]
  df[[paste0(pfx, "_gain_lo")]] <- -100 * df[[paste0(pfx, "_dmse_hi")]] / mse
  df[[paste0(pfx, "_gain_hi")]] <- -100 * df[[paste0(pfx, "_dmse_lo")]] / mse
  df
}
hr <- hr %>%
  mutate(replicated = as.logical(replicated),
         lab = sprintf("%s, %s", metric_label(metric), unit_label(group_value))) %>%
  add_gain("subj") %>% add_gain("trial")

# -----------------------------------------------------------------------------
# Robustness: one row per hit x displayed test, with pass / value
# -----------------------------------------------------------------------------
TEST_LABELS <- c(holdout     = "Held-out\nreplication",
                 loeo        = "Leave one\nexperiment out",
                 kfold       = "Grouped k-fold\n(training set)",
                 permutation = "Subject-level\npermutation",
                 split_half  = "Split-half\ncurve stability")
KEYS <- c("level", "group_value", "metric")

score_robustness <- function(rb) {
  if (is.null(rb) || nrow(rb) == 0) return(NULL)
  rb %>%
    filter(test %in% hp$robust_tests, !(test %in% c("loeo", "kfold") & variant != "all")) %>%
    mutate(kind = case_when(test == "permutation" ~ "perm",
                            test == "split_half"  ~ "half",
                            TRUE                  ~ "pred"),
           ran = status == "ok" & !is.na(stat),
           pass = case_when(!ran           ~ NA,
                            kind == "pred" ~ -stat >= cfg$holdout_min_pct & p_value < hp$robust_alpha,
                            kind == "perm" ~ p_value < hp$robust_alpha,
                            kind == "half" ~ stat >= hp$robust_min_r),
           value = case_when(!ran           ~ "n/a",
                             kind == "pred" ~ sprintf("%+.1f%%", -stat),
                             kind == "perm" ~ paste("p", fmt_p(p_value)),
                             kind == "half" ~ sprintf("r = %.2f", stat)),
           col = case_when(
             test == "fooof_sensitivity" ~ sprintf("FOOOF R2\n>= %s", sub("^fooof_r2_", "", variant)),
             test %in% names(TEST_LABELS) ~ unname(TEST_LABELS[test]),
             TRUE ~ paste(test, variant)),
           order = match(test, c("loeo", "kfold", "permutation", "split_half", "fooof_sensitivity"))) %>%
    select(all_of(KEYS), test, variant, col, order, ran, pass, value)
}
rs <- score_robustness(rb)

if (!is.null(rs)) {
  rob_count <- rs %>% group_by(across(all_of(KEYS))) %>%
    summarise(rob_pass = sum(pass %in% TRUE), rob_run = sum(ran), .groups = "drop")
  hr <- hr %>% left_join(rob_count, by = KEYS)
} else {
  hr <- hr %>% mutate(rob_pass = NA_integer_, rob_run = NA_integer_)
}

# -----------------------------------------------------------------------------
# Table (every hit, every status)
# -----------------------------------------------------------------------------
tab <- hr %>%
  transmute(level, unit = group_value, metric, metric_label = metric_label(metric), status,
            n_holdout_subj, n_holdout_trials, screen_p, replicated, primary_level, primary_p_fdr,
            subj_gain_pct = subj_gain, subj_gain_lo = subj_gain_lo, subj_gain_hi = subj_gain_hi,
            subj_p, subj_r2_base, subj_r2_metric, subj_r_base, subj_r_metric,
            trial_gain_pct = trial_gain, trial_gain_lo = trial_gain_lo, trial_gain_hi = trial_gain_hi,
            trial_p, trial_r2_base, trial_r2_metric,
            robustness_passed = rob_pass, robustness_run = rob_run) %>%
  arrange(level, desc(replicated %in% TRUE), desc(.data[[paste0(P, "_gain_pct")]]))
write.csv(tab, file.path(tab_dir, sprintf("holdout_summary%s.csv", sfx)), row.names = FALSE)

# -----------------------------------------------------------------------------
# Figure helpers
# -----------------------------------------------------------------------------
REP_COLS <- c("Replicated" = cfg$col_main, "Not replicated" = INK_3)
panel_theme <- function(first = FALSE) {
  t <- theme_gamm(base_size = 10) +
    theme(plot.title = element_text(size = 9.5, face = "bold"),
          panel.grid.major.y = element_blank(),
          legend.position = "top", legend.justification = "left")
  if (!first) t <- t + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                             axis.line.y = element_blank())
  t
}
gain_panel <- function(fd, pfx, title, first = FALSE, faded = FALSE) {
  g <- paste0(pfx, "_gain")
  ggplot(fd, aes(x = .data[[g]], y = lab, colour = grp)) +
    geom_vline(xintercept = 0, colour = INK_3, linewidth = 0.4, linetype = "dashed") +
    geom_vline(xintercept = cfg$holdout_min_pct, colour = INK_3, linewidth = 0.3, linetype = "dotted") +
    geom_linerange(aes(xmin = .data[[paste0(g, "_lo")]], xmax = .data[[paste0(g, "_hi")]]),
                   linewidth = 0.6, alpha = if (faded) 0.6 else 1) +
    geom_point(size = 2.2, alpha = if (faded) 0.6 else 1) +
    scale_colour_manual(values = REP_COLS, name = NULL, drop = FALSE) +
    labs(title = title, x = "Error removed by the metric (%)", y = NULL) +
    panel_theme(first)
}

# =============================================================================
# Figure 1: summary per level
# =============================================================================
ok_rows <- hr %>% filter(status == "ok", !is.na(.data[[paste0(P, "_gain")]]))
for (lv in unique(ok_rows$level)) {
  all_lv <- ok_rows %>% filter(level == lv)
  n_rep  <- sum(all_lv$replicated %in% TRUE)
  fd <- all_lv %>%
    arrange(desc(replicated %in% TRUE), desc(.data[[paste0(P, "_gain")]])) %>%
    slice_head(n = max(hp$max_rows, n_rep)) %>%
    arrange(.data[[paste0(P, "_gain")]]) %>%                # best at the top
    mutate(lab = factor(lab, levels = unique(lab)),
           grp = factor(ifelse(replicated %in% TRUE, "Replicated", "Not replicated"),
                        levels = names(REP_COLS)),
           screen_lp = -log10(pmax(screen_p, 1e-16)))

  pA <- ggplot(fd, aes(x = screen_lp, y = lab)) +
    geom_vline(xintercept = -log10(cfg$hits_p_sig), colour = INK_3, linewidth = 0.3, linetype = "dotted") +
    geom_point(size = 2, colour = INK_2) +
    labs(title = "Screen (training)", x = "-log10 p", y = NULL) +
    panel_theme(first = TRUE)

  pB <- gain_panel(fd, P, sprintf("Held-out gain, %s level (primary)", LEVEL_NAME[[P]]))

  r2b <- paste0(P, "_r2_base"); r2m <- paste0(P, "_r2_metric")
  pC <- ggplot(fd, aes(y = lab)) +
    geom_segment(aes(x = .data[[r2b]], xend = .data[[r2m]], yend = lab), colour = INK_3, linewidth = 0.5) +
    geom_point(aes(x = .data[[r2b]]), shape = 21, fill = "white", colour = INK_2, size = 2.2) +
    geom_point(aes(x = .data[[r2m]], colour = grp), size = 2.2) +
    scale_colour_manual(values = REP_COLS, guide = "none") +
    labs(title = sprintf("Held-out R^2, %s level\n(open = baseline, filled = with metric)", LEVEL_NAME[[P]]),
         x = "R^2", y = NULL) +
    panel_theme()

  pD <- gain_panel(fd, S, sprintf("Held-out gain, %s level", LEVEL_NAME[[S]]), faded = TRUE) +
    guides(colour = "none")

  panels <- list(pA, pB, pC, pD); widths <- c(0.6, 1.3, 1.1, 1.1)
  if (!all(is.na(fd$rob_run))) {
    pE <- ggplot(fd, aes(x = 0, y = lab)) +
      geom_text(aes(label = ifelse(is.na(rob_run) | rob_run == 0, "-",
                                   sprintf("%d / %d", rob_pass, rob_run))),
                size = 3.2, colour = INK_2) +
      scale_x_continuous(limits = c(-1, 1)) +
      labs(title = "Robustness\npassed", x = NULL, y = NULL) +
      panel_theme() +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            axis.line.x = element_blank(), panel.grid.major = element_blank())
    panels <- c(panels, list(pE)); widths <- c(widths, 0.35)
  }

  p <- wrap_plots(panels, nrow = 1, widths = widths) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title = sprintf("Held-out validation, %s level: %d of %d evaluated hits replicate",
                      lv, n_rep, nrow(all_lv)),
      subtitle = paste0("Models fit on training subjects, scored on held-out subjects (population-level ",
                        "predictions).\nGain = share of the baseline model's prediction error removed by ",
                        "adding the metric (out-of-sample partial R^2)."),
      caption = paste0(
        if (nrow(fd) < nrow(all_lv)) sprintf("Showing all replicated hits and the best others: %d of %d. ",
                                             nrow(fd), nrow(all_lv)) else "",
        "95% CI from resampling held-out subjects. Dotted line = ", cfg$holdout_min_pct,
        "% replication floor.\nReplicated = gain >= ", cfg$holdout_min_pct, "% at the ", LEVEL_NAME[[P]],
        " level with BH-adjusted p < ", cfg$holdout_alpha, ". Baseline = laser power, age, sex, cap size, ",
        "trial index, experiment."),
      theme = theme_gamm()) &
    theme(legend.position = "top", legend.justification = "left")

  ggsave(file.path(fig_dir, sprintf("holdout_summary_%s%s.png", lv, sfx)), p,
         width = cfg$fig_width * 2.1, height = max(3.8, 2.4 + 0.3 * nrow(fd)),
         dpi = cfg$fig_dpi, bg = "white", limitsize = FALSE)
}

# =============================================================================
# Figure 2: validation matrix (hits in the robustness table)
# =============================================================================
if (!is.null(rs) && nrow(rs) > 0) {
  ho_cells <- hr %>%
    filter(status == "ok") %>%
    transmute(level, group_value, metric, test = "holdout", variant = "all",
              col = unname(TEST_LABELS["holdout"]), order = 0L, ran = TRUE,
              pass = replicated %in% TRUE, value = sprintf("%+.1f%%", .data[[paste0(P, "_gain")]]))
  cells <- bind_rows(ho_cells %>% semi_join(rs, by = KEYS), rs) %>%
    left_join(hr %>% select(all_of(KEYS), lab, gain = all_of(paste0(P, "_gain"))), by = KEYS) %>%
    mutate(state = factor(case_when(is.na(pass) ~ "Not run / failed to fit",
                                    pass        ~ "Passed",
                                    TRUE        ~ "Did not pass"),
                          levels = c("Passed", "Did not pass", "Not run / failed to fit")))
  col_levels <- cells %>% distinct(col, order, variant) %>% arrange(order, variant) %>% pull(col)
  cells$col <- factor(cells$col, levels = unique(col_levels))

  for (lv in unique(cells$level)) {
    cd <- cells %>% filter(level == lv)
    row_order <- cd %>% distinct(lab, gain) %>% arrange(gain) %>% pull(lab)
    cd$lab <- factor(cd$lab, levels = unique(row_order))
    p <- ggplot(cd, aes(x = col, y = lab)) +
      geom_tile(aes(fill = state), colour = "white", linewidth = 1.2) +
      geom_text(aes(label = value, colour = state), size = 3) +
      scale_fill_manual(values = c("Passed" = cfg$col_main, "Did not pass" = "#e9e8e4",
                                   "Not run / failed to fit" = "#fafaf8"),
                        name = NULL, drop = FALSE) +
      scale_colour_manual(values = c("Passed" = "white", "Did not pass" = INK,
                                     "Not run / failed to fit" = INK_3), guide = "none") +
      scale_x_discrete(position = "top") +
      labs(title = sprintf("Validation of replicated hits, %s level", lv),
           subtitle = paste0("Prediction tests show the gain (% of baseline error removed, ",
                             LEVEL_NAME[[P]], " level); permutation shows p; split-half shows curve r."),
           x = NULL, y = NULL,
           caption = paste0("Pass: held-out = replicated (BH); LOEO / k-fold / FOOOF filter = gain >= ",
                            cfg$holdout_min_pct, "% with p < ", hp$robust_alpha,
                            "; permutation p < ", hp$robust_alpha, "; split-half r >= ", hp$robust_min_r,
                            ".\nLOEO and k-fold are pooled over folds. LOEO caveat: training subjects of ",
                            "the left-out experiment helped select the hit.")) +
      theme_gamm() +
      theme(legend.position = "top", legend.justification = "left",
            panel.grid.major = element_blank(), axis.line = element_blank(),
            axis.ticks = element_blank(), axis.text.x.top = element_text(colour = INK, size = 8.5))
    ggsave(file.path(fig_dir, sprintf("holdout_validation_matrix_%s%s.png", lv, sfx)), p,
           width = max(cfg$fig_width * 1.6, 5 + 1.15 * nlevels(droplevels(cd$col))),
           height = max(3.5, 2.6 + 0.38 * nlevels(droplevels(cd$lab))),
           dpi = cfg$fig_dpi, bg = "white", limitsize = FALSE)
  }
} else {
  message("No robustness rows: validation matrix skipped (run ../robustness/robustness_core.R).")
}

# =============================================================================
# Figure 3: observed vs predicted, held-out subjects, replicated hits
# =============================================================================
if (!is.null(pr) && nrow(pr) > 0) {
  top <- hr %>% filter(replicated %in% TRUE) %>%
    group_by(level) %>% arrange(desc(.data[[paste0(P, "_gain")]]), .by_group = TRUE) %>%
    slice_head(n = hp$n_scatter) %>% ungroup()
  for (lv in unique(top$level)) {
    tl <- top %>% filter(level == lv) %>%
      mutate(facet = sprintf("%s\n%s", metric_label(metric), unit_label(group_value)))
    sd <- pr %>% inner_join(tl %>% select(all_of(KEYS), facet), by = KEYS) %>%
      mutate(facet = factor(facet, levels = tl$facet))
    if (nrow(sd) == 0) next
    ann <- tl %>% mutate(facet = factor(facet, levels = tl$facet),
                         txt = sprintf("R^2 == '%.2f' ~~ '(baseline %.2f)'", subj_r2_metric, subj_r2_base))
    long <- sd %>%
      pivot_longer(c(pred_base, pred_metric), names_to = "model", values_to = "pred") %>%
      mutate(model = factor(ifelse(model == "pred_base", "Baseline", "With metric"),
                            levels = c("Baseline", "With metric")))
    p <- ggplot() +
      geom_abline(slope = 1, intercept = 0, colour = INK_3, linewidth = 0.4, linetype = "dashed") +
      geom_segment(data = sd, aes(x = pred_base, xend = pred_metric, y = obs, yend = obs),
                   colour = GRIDLINE, linewidth = 0.4) +
      geom_point(data = long %>% arrange(model), aes(x = pred, y = obs, colour = model, shape = model),
                 size = 1.6, alpha = 0.85) +
      geom_text(data = ann, aes(label = txt), x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3,
                parse = TRUE, size = 3, colour = INK_2) +
      scale_colour_manual(values = c("Baseline" = INK_3, "With metric" = cfg$col_main), name = NULL) +
      scale_shape_manual(values = c("Baseline" = 1, "With metric" = 16), name = NULL) +
      facet_wrap(~facet, ncol = min(3, nlevels(sd$facet))) +
      labs(title = sprintf("Held-out subjects, %s level: observed vs predicted mean pain rating", lv),
           subtitle = "One pair of points per held-out subject; the grey line joins the baseline and with-metric predictions.",
           x = "Predicted mean rating", y = "Observed mean rating",
           caption = paste0("Population-level predictions (no subject random effect). Dashed line = perfect ",
                            "prediction. R^2 = 1 - MSE / variance of held-out subject means.")) +
      theme_gamm() +
      theme(legend.position = "top", legend.justification = "left",
            strip.text = element_text(colour = INK, size = 8.5, hjust = 0))
    n_f <- nlevels(sd$facet); n_c <- min(3, n_f)
    ggsave(file.path(fig_dir, sprintf("holdout_obs_pred_%s%s.png", lv, sfx)), p,
           width = 2.2 + 3.2 * n_c, height = 1.8 + 3.1 * ceiling(n_f / n_c),
           dpi = cfg$fig_dpi, bg = "white")
  }
} else {
  message("No holdout_predictions rows: observed-vs-predicted figure skipped (re-run holdout_replicate.R V4).")
}

# -----------------------------------------------------------------------------
# Console summary
# -----------------------------------------------------------------------------
message(sprintf("\nHeld-out summary (%s, %s): %d hits, %d evaluated, %d replicated",
                cfg$feature_set, decomp, nrow(hr), nrow(ok_rows), sum(ok_rows$replicated %in% TRUE)))
message("Figures: ", fig_dir)
message("Table:   ", file.path(tab_dir, sprintf("holdout_summary%s.csv", sfx)))