# =============================================================================
# plot_effect_report.R
# =============================================================================
# Readable figures from report_effects.R's table - no refits, runs in seconds.
# Run from R/gamm/ after report_effects.R:   Rscript plot_effect_report.R
#
# Reads:  <out_dir>/effect_report/effect_report.csv
# Writes: <fig_dir>/effect_report/
#   effect_matrix_<level>.png        metric x cluster grid, between | within:
#                                    how far each effect got (training ->
#                                    held-out association -> replicated)
#   effect_counts_<level>.png        how many effects reached each stage,
#                                    per cluster and term type
#   forest_<level>_<unit>_<part>.png one per cluster x term type: the effects
#                                    significant in training, held-out error
#                                    reduction | held-out association
#   <out_dir>/effect_report/effect_counts.csv
#
# Stages (a cell shows the furthest one reached):
#   Not significant in training   training p >= hits_p_sig (or not in the table:
#                                 neither term of that model was significant)
#   Training only                 training p < hits_p_sig, nothing held out
#   Held-out association          ... and held-out association BH p < alpha
#   Replicated                    ... and held-out error reduction >=
#                                 holdout_min_pct with BH p < alpha
#
# V1 (Dec 2026).
# =============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

source("gamm_defaults.R")
source("helpers/hit_helpers.R")

cfg   <- gamm_cfg
alpha <- cfg$holdout_alpha
sig   <- cfg$hits_p_sig
tab_dir <- file.path(cfg$out_dir, "effect_report")
fig_dir <- file.path(cfg$fig_dir, "effect_report")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

csv <- file.path(tab_dir, "effect_report.csv")
if (!file.exists(csv)) stop("Not found: ", csv, " - run report_effects.R first.")
er <- read.csv(csv, stringsAsFactors = FALSE)

PART_LAB <- c(between = "Between-person (person's mean)",
              within  = "Within-person (trial vs own mean)")
STAGES <- c("Not significant in training", "Training only", "Held-out association", "Replicated")
STAGE_COLS <- setNames(c("#f4f3f0", "#cfcdc7", "#9cc3ee", cfg$col_main), STAGES)
STAGE_TEXT <- setNames(c(INK_3, INK, INK, "white"), STAGES)
WINDOWS <- c(pre = "Pre-stimulus", post = "Post-stimulus", whole = "Whole epoch",
             delta = "Change (post - pre)", erd = "ERD")

# Short row label: the metric family, with the window as a row group
family_label <- function(m) {
  m <- sub("_z$", "", m)
  out <- ifelse(grepl("^erd_", m), unname(METRIC_ERD_LABELS[m]),
                unname(METRIC_FAMILY_LABELS[sub("^[a-z]+_", "", m)]))
  ifelse(is.na(out), m, out)
}
window_of <- function(m) {
  w <- sub("_.*$", "", sub("_z$", "", m))
  factor(unname(WINDOWS[ifelse(w %in% names(WINDOWS), w, "erd")]), levels = WINDOWS)
}

er <- er %>%
  mutate(replicated = as.logical(replicated),
         assoc_sig  = !is.na(assoc_p_fdr) & assoc_p_fdr < alpha,
         train_sig  = !is.na(train_p) & train_p < sig,
         stage = case_when(!train_sig                 ~ STAGES[1],
                           replicated %in% TRUE       ~ STAGES[4],
                           assoc_sig                  ~ STAGES[3],
                           TRUE                       ~ STAGES[2]),
         stage = factor(stage, levels = STAGES),
         part_lab = factor(PART_LAB[part], levels = PART_LAB),
         family = family_label(metric), window = window_of(metric),
         unit_lab = unit_label(unit))

theme_rep <- function() theme_gamm(base_size = 12) +
  theme(legend.position = "top", legend.justification = "left",
        strip.text = element_text(colour = INK, face = "bold", hjust = 0, size = 11),
        plot.caption = element_text(size = 9))

counts_all <- list()
for (lv in unique(er$level)) {
  d <- er %>% filter(level == lv)
  units <- sort(unique(d$unit))

  # ---------------------------------------------------------------------------
  # 1. Matrix: every metric that appears, x every cluster, per term type.
  #    Combinations missing from the table = neither term was significant.
  # ---------------------------------------------------------------------------
  grid <- expand_grid(metric = unique(d$metric), unit = units, part = names(PART_LAB)) %>%
    left_join(d %>% select(metric, unit, part, stage, train_p, gain_pct, assoc_r),
              by = c("metric", "unit", "part")) %>%
    mutate(stage = factor(ifelse(is.na(stage), STAGES[1], as.character(stage)), levels = STAGES),
           part_lab = factor(PART_LAB[part], levels = PART_LAB),
           family = family_label(metric), window = window_of(metric),
           unit_lab = factor(unit_label(unit), levels = unit_label(units)),
           mark = case_when(stage == STAGES[4] ~ sprintf("%+.0f%%", gain_pct),
                            stage == STAGES[3] ~ sprintf("r %.2f", assoc_r),
                            stage == STAGES[2] ~ "*",
                            TRUE ~ ""))
  fam_order <- grid %>% distinct(window, family) %>% arrange(window, family)
  grid$family <- factor(grid$family, levels = rev(unique(fam_order$family)))

  p_mat <- ggplot(grid, aes(x = unit_lab, y = family)) +
    geom_tile(aes(fill = stage), colour = "white", linewidth = 1.2) +
    geom_text(aes(label = mark, colour = stage), size = 3.3) +
    scale_fill_manual(values = STAGE_COLS, name = NULL, drop = FALSE) +
    scale_colour_manual(values = STAGE_TEXT, guide = "none") +
    scale_x_discrete(position = "top") +
    facet_grid(window ~ part_lab, scales = "free_y", space = "free_y", switch = "y") +
    labs(title = sprintf("How far each effect got, %s level", lv),
         subtitle = "Each cell: one metric at one cluster, between- or within-person term",
         x = NULL, y = NULL,
         caption = paste0("* = significant in training (p < ", sig, ") only. Held-out association: BH p < ", alpha,
                          " (cell shows r). Replicated: held-out error reduction >= ", cfg$holdout_min_pct,
                          "% with BH p < ", alpha, " (cell shows the reduction).\n",
                          "Metrics with no significant term at any cluster are not shown.")) +
    theme_rep() +
    theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x.top = element_text(colour = INK, size = 11),
          strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold", colour = INK_2, size = 10),
          panel.spacing.y = unit(6, "pt"), panel.spacing.x = unit(18, "pt"))
  n_rows <- nlevels(droplevels(grid$family)) + nlevels(droplevels(grid$window))
  ggsave(file.path(fig_dir, sprintf("effect_matrix_%s.png", lv)), p_mat,
         width = 4.5 + 2.2 * length(units), height = 2.6 + 0.32 * n_rows,
         dpi = cfg$fig_dpi, bg = "white", limitsize = FALSE)

  # ---------------------------------------------------------------------------
  # 2. Counts per cluster x term type
  # ---------------------------------------------------------------------------
  cnt <- d %>% group_by(unit, part) %>%
    summarise(tested = n(),
              `Significant in training` = sum(train_sig),
              `Held-out association`    = sum(train_sig & assoc_sig),
              Replicated                = sum(train_sig & replicated %in% TRUE),
              .groups = "drop") %>%
    mutate(level = lv)
  counts_all[[lv]] <- cnt
  cl <- cnt %>%
    pivot_longer(c(`Significant in training`, `Held-out association`, Replicated),
                 names_to = "stage", values_to = "n") %>%
    mutate(stage = factor(stage, levels = c("Significant in training", "Held-out association", "Replicated")),
           part_lab = factor(PART_LAB[part], levels = PART_LAB),
           unit_lab = factor(unit_label(unit), levels = unit_label(units)),
           share = n / pmax(tested, 1),
           txt = sprintf("%d / %d", n, tested))
  p_cnt <- ggplot(cl, aes(x = unit_lab, y = stage)) +
    geom_tile(aes(fill = share), colour = "white", linewidth = 1.5) +
    geom_text(aes(label = txt, colour = share > 0.6), size = 4.2) +
    scale_fill_gradient(low = "#f4f3f0", high = cfg$col_main, limits = c(0, 1), guide = "none") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = INK), guide = "none") +
    scale_y_discrete(limits = rev) +
    scale_x_discrete(position = "top") +
    facet_wrap(~part_lab, nrow = 1) +
    labs(title = sprintf("Effects reaching each stage, %s level", lv),
         subtitle = "Count / number of metrics evaluated at that cluster",
         x = NULL, y = NULL,
         caption = paste0("Evaluated = models where either term was significant in training (both terms are evaluated). ",
                          "Held-out association and replicated\ncount only effects significant in training. ",
                          "Association: BH p < ", alpha, "; replicated: error reduction >= ", cfg$holdout_min_pct,
                          "% with BH p < ", alpha, ".")) +
    theme_rep() +
    theme(panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x.top = element_text(colour = INK, size = 11), axis.text.y = element_text(colour = INK, size = 11),
          strip.placement = "outside", panel.spacing.x = unit(18, "pt"))
  ggsave(file.path(fig_dir, sprintf("effect_counts_%s.png", lv)), p_cnt,
         width = 4 + 2.6 * length(units), height = 3.6, dpi = cfg$fig_dpi, bg = "white")

  # ---------------------------------------------------------------------------
  # 3. One forest per cluster x term type: training-significant effects only
  # ---------------------------------------------------------------------------
  for (u in units) for (pt in names(PART_LAB)) {
    fd <- d %>% filter(unit == u, part == pt, train_sig, status == "ok")
    if (nrow(fd) == 0) next
    fd <- fd %>% mutate(lab = paste0(window, ": ", family)) %>%
      arrange(gain_pct) %>% mutate(lab = factor(lab, levels = unique(lab)))
    pa <- ggplot(fd, aes(x = gain_pct, y = lab, colour = stage)) +
      geom_vline(xintercept = 0, colour = INK_3, linetype = "dashed", linewidth = 0.4) +
      geom_vline(xintercept = cfg$holdout_min_pct, colour = INK_3, linetype = "dotted", linewidth = 0.3) +
      geom_linerange(aes(xmin = gain_lo, xmax = gain_hi), linewidth = 0.7) +
      geom_point(size = 2.6) +
      scale_colour_manual(values = STAGE_COLS[-1], name = NULL, drop = FALSE) +
      labs(subtitle = "Held-out error reduction (%)", x = "Error removed (%), 95% CI", y = NULL) +
      theme_rep() + theme(panel.grid.major.y = element_blank())
    pb <- ggplot(fd, aes(x = assoc_r, y = lab, colour = stage)) +
      geom_vline(xintercept = 0, colour = INK_3, linetype = "dashed", linewidth = 0.4) +
      geom_linerange(aes(xmin = assoc_lo, xmax = assoc_hi), linewidth = 0.7) +
      geom_point(size = 2.6) +
      scale_colour_manual(values = STAGE_COLS[-1], name = NULL, drop = FALSE) +
      labs(subtitle = "Held-out association", x = "Association r, 95% CI", y = NULL) +
      theme_rep() +
      theme(panel.grid.major.y = element_blank(), axis.text.y = element_blank(),
            axis.ticks.y = element_blank(), axis.line.y = element_blank())
    p <- (pa | pb) + plot_layout(guides = "collect", widths = c(1.2, 1)) +
      plot_annotation(
        title = sprintf("%s, %s: %d effect(s) significant in training", unit_label(u), PART_LAB[[pt]], nrow(fd)),
        caption = paste0(if (pt == "between") "Between: error in held-out people's mean ratings. " else
                           "Within: error in trial-to-trial deviations from each person's own mean. ",
                         "95% CI from resampling held-out people. Dotted line = ", cfg$holdout_min_pct,
                         "% replication floor."),
        theme = theme_rep()) &
      theme(legend.position = "top", legend.justification = "left")
    ggsave(file.path(fig_dir, sprintf("forest_%s_%s_%s.png", lv, u, pt)), p,
           width = 11, height = max(3.6, 2.2 + 0.34 * nrow(fd)), dpi = cfg$fig_dpi, bg = "white")
  }
}

counts <- bind_rows(counts_all) %>% select(level, unit, part, everything())
write.csv(counts, file.path(tab_dir, "effect_counts.csv"), row.names = FALSE)
print(as.data.frame(counts), row.names = FALSE)
message("Figures: ", fig_dir)