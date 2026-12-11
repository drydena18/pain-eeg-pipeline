# =============================================================================
# report_effects.R
# =============================================================================
# Between- and within-person effects of each screened metric, and whether
# each replicates in held-out people. Figures and tables for the thesis,
# committee and paper. Run from R/gamm/ after channel_core.R (and
# source_core.R), with OPENBLAS_NUM_THREADS=1:
#   Rscript report_effects.R
#
# This reads the held-out set. Run it on the LOCKED model configuration, for
# reporting - not to choose between model variants (use grouped k-fold in
# ../robustness/robustness_core.R for that).
#
# Each single-metric model enters the metric as two terms:
#   between : s(<metric>_between_z)  the person's mean over their trials -
#             do people with higher values report more / less pain?
#   within  : s(<metric>_within_z)   this trial vs the person's own mean -
#             on trials where the metric is higher than usual for that
#             person, is pain higher / lower?
#
# Per model and part:
#   1. Training effect: edf, F, p of the term in the screen model (gamm_fitted)
#      and its fitted curve with 95% CI (population level, other covariates at
#      their mean, curve centred).
#   2. Held-out prediction (PRIMARY replication criterion, as in
#      holdout_replicate.R): the screen model vs the same model refit on the
#      same training rows WITHOUT that part. Both predict held-out people at
#      the population level.
#        between : error in each held-out person's MEAN rating
#        within  : error in trial-to-trial deviations from each person's own
#                  mean (observed and predicted values centred within person,
#                  so the person's level - unknowable for a new person - does
#                  not count for or against the within term)
#      Gain = share of the reduced model's error removed by the part (%), 95%
#      CI and one-sided p from resampling held-out PEOPLE; BH across all
#      models within each part. Replicated = gain >= holdout_min_pct and
#      BH p < holdout_alpha.
#      Association (SECONDARY, more sensitive): correlation between what the
#      part predicts (full - reduced) and what the reduced model missed
#      (observed - reduced), per person (between) or per trial within person
#      (within); 95% CI and one-sided p from resampling held-out people, BH
#      within part. The squared-error gain is noisy at the person level (a few
#      hard-to-predict people dominate); in simulation a strong trait effect
#      (held-out refit p ~ 1e-7) failed the gain criterion with ~100 held-out
#      people but was clear on the association.
#   3. Held-out refit (SECONDARY, descriptive): the same model fitted on the
#      held-out people alone; the term's p and the correlation of its curve
#      with the training curve over their shared range (same shape?).
#
# Which models (gamm_cfg$effect_report$scope):
#   "either"  (default) either part p < hits_p_sig in training
#   "between" / "within"  that part significant;  "all"  every model
#
# Writes: results.duckdb  effect_report (one row per model x part)
#         <out_dir>/effect_report/effect_report.csv
#         <fig_dir>/<level>/<unit>/<metric>_effects.png      (per model)
#         <fig_dir>/effect_report/effect_replication_<level>.png
#         <fig_dir>/effect_report/screen_vs_holdout_<level>.png
#
# V1 (Dec 2026).
# =============================================================================

library(DBI)
library(dplyr)
library(tidyr)
library(tibble)
library(mgcv)
library(ggplot2)
library(patchwork)

source("gamm_defaults.R")
source("helpers/db_helpers.R")
source("helpers/gamm_combo_core.R")
source("helpers/hit_helpers.R")
source("../robustness/helpers/robustness_helpers.R")

cfg <- gamm_cfg
rc <- modifyList(list(levels        = "channel",   # source fits are secondary
                      scope         = "either",
                      n_boot        = cfg$holdout_n_boot,
                      refit_holdout = TRUE,
                      grid_n        = 100L,
                      max_rows      = 60L),        # rows in the summary figure
                 if (is.null(cfg$effect_report)) list() else cfg$effect_report)
decomp <- cfg$metric_decomposition
if (!identical(decomp, "between_within"))
  stop("report_effects.R needs metric_decomposition = 'between_within'.")
set.seed(cfg$holdout_seed)

PARTS <- c(between = "Between-person: the person's mean",
           within  = "Within-person: trial vs the person's own mean")
COL_HO <- "#eb6834"                      # held-out refit curve (validated pair with col_main)
tab_dir <- file.path(cfg$out_dir, "effect_report")
sum_dir <- file.path(cfg$fig_dir, "effect_report")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(sum_dir, recursive = TRUE, showWarnings = FALSE)

data_con    <- connect_data_db(cfg$data_db_path, read_only = TRUE)
results_con <- init_results_db(cfg$results_db_path)

ensure_derived_table(results_con, "effect_report", c("curve_r", "part", "assoc_r"), "
  CREATE TABLE IF NOT EXISTS effect_report (
    fitted_at      VARCHAR,
    feature_set    VARCHAR,
    decomposition  VARCHAR,
    level          VARCHAR,
    group_value    VARCHAR,
    metric         VARCHAR,
    part           VARCHAR,
    status         VARCHAR,
    train_edf      DOUBLE,
    train_f        DOUBLE,
    train_p        DOUBLE,
    n_train_subj   INTEGER,
    n_holdout_subj INTEGER,
    n_holdout_trials INTEGER,
    mse_reduced    DOUBLE,
    mse_full       DOUBLE,
    gain_pct       DOUBLE,
    gain_lo        DOUBLE,
    gain_hi        DOUBLE,
    gain_p         DOUBLE,
    gain_p_fdr     DOUBLE,
    replicated     BOOLEAN,
    assoc_r        DOUBLE,
    assoc_lo       DOUBLE,
    assoc_hi       DOUBLE,
    assoc_p        DOUBLE,
    assoc_p_fdr    DOUBLE,
    refit_edf      DOUBLE,
    refit_p        DOUBLE,
    curve_r        DOUBLE,
    PRIMARY KEY (feature_set, decomposition, level, group_value, metric, part)
  )")

# -----------------------------------------------------------------------------
# Models (load_hits applies the unit selection; p_sig > 1 keeps every fit)
# -----------------------------------------------------------------------------
fits <- load_hits(results_con, cfg$feature_set, p_sig = 1.01, levels = rc$levels,
                  decomposition = decomp) %>%
  mutate(prim_b = primary_part == "between",
         p_between   = if_else(prim_b, p_num, p_other_num),
         p_within    = if_else(prim_b, p_other_num, p_num),
         edf_between = if_else(prim_b, edf_num, edf_other_num),
         edf_within  = if_else(prim_b, edf_other_num, edf_num),
         f_between   = if_else(prim_b, f_num, f_other_num),
         f_within    = if_else(prim_b, f_other_num, f_num))
sig <- cfg$hits_p_sig
models <- switch(match.arg(rc$scope, c("either", "between", "within", "all")),
  either  = filter(fits, p_between < sig | p_within < sig),
  between = filter(fits, p_between < sig),
  within  = filter(fits, p_within < sig),
  all     = fits)
if (nrow(models) == 0) stop("No models to report (scope = ", rc$scope, ").")
message(sprintf("Effect report: %d model(s) at %s (scope = %s; %d of %d fits)",
                nrow(models), paste(rc$levels, collapse = "/"), rc$scope, nrow(models), nrow(fits)))

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
# edf / F / p of the term containing `v` (smooth, or linear if entered so)
term_stats <- function(m, v) {
  sm <- summary(m)
  st <- sm$s.table; pt <- sm$p.table
  if (!is.null(st)) {
    hit <- which(vapply(rownames(st), function(l) v %in% smooth_term_variables(l), logical(1)))
    if (length(hit)) return(c(edf = st[hit[1], "edf"], f = st[hit[1], "F"], p = st[hit[1], "p-value"]))
  }
  if (!is.null(pt) && v %in% rownames(pt)) return(c(edf = 1, f = pt[v, 3]^2, p = pt[v, 4]))
  c(edf = NA_real_, f = NA_real_, p = NA_real_)
}

# Population-level curve of one term over a z grid, centred on its mean
term_curve <- function(m, v, z) {
  g <- data.frame(z); names(g) <- v
  pr <- predict_from_lp(m, marginal_lpmatrix(m, g))
  mu <- mean(pr$fit)
  tibble(z = z, fit = pr$fit - mu, lo = pr$lo - mu, hi = pr$hi - mu)
}

# Correlation of res and con, bootstrapped over groups (people)
boot_assoc <- function(res, con, grp, B) {
  cr <- function(i) { a <- res[i]; b <- con[i]
    if (length(a) > 2 && stats::sd(a) > 0 && stats::sd(b) > 0) stats::cor(a, b) else NA_real_ }
  idx <- split(seq_along(res), grp)
  est <- cr(seq_along(res))
  bs <- vapply(seq_len(B), function(k) cr(unlist(idx[sample.int(length(idx), replace = TRUE)],
                                                 use.names = FALSE)), numeric(1))
  bs <- bs[!is.na(bs)]
  if (is.na(est) || length(bs) == 0) return(c(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
  c(est = est, lo = unname(stats::quantile(bs, 0.025)), hi = unname(stats::quantile(bs, 0.975)),
    p = (1 + sum(bs <= 0)) / (length(bs) + 1))
}

# Gain from one part on held-out people; d has s, y, pf (full), pr (reduced)
score_part <- function(d, part, B) {
  d <- d %>% filter(!is.na(y), !is.na(pf), !is.na(pr))
  if (part == "between") {
    ss <- d %>% group_by(s) %>% summarise(o = mean(y), f = mean(pf), r = mean(pr), .groups = "drop")
    num <- (ss$o - ss$f)^2 - (ss$o - ss$r)^2; den <- rep(1, nrow(ss))
    mse_r <- mean((ss$o - ss$r)^2); mse_f <- mean((ss$o - ss$f)^2)
  } else {
    dc <- d %>% group_by(s) %>%
      mutate(yc = y - mean(y), fc = pf - mean(pf), rdc = pr - mean(pr)) %>% ungroup()
    ts <- dc %>% group_by(s) %>%
      summarise(num = sum((yc - fc)^2 - (yc - rdc)^2), den = n(), .groups = "drop")
    num <- ts$num; den <- ts$den
    mse_r <- mean((dc$yc - dc$rdc)^2); mse_f <- mean((dc$yc - dc$fc)^2)
  }
  bt <- boot_subjects(num, den, B)
  # Association: does what the term predicts (full - reduced) line up with
  # what the reduced model missed (observed - reduced)? Correlation, 95% CI and
  # one-sided p ("r <= 0") from resampling held-out PEOPLE.
  if (part == "between") {
    res <- ss$o - ss$r; con <- ss$f - ss$r; grp <- seq_along(res)
  } else {
    res <- dc$yc - dc$rdc; con <- dc$fc - dc$rdc; grp <- as.integer(factor(dc$s))
  }
  as <- boot_assoc(res, con, grp, B)
  tibble(mse_reduced = mse_r, mse_full = mse_f,
         assoc_r = as[["est"]], assoc_lo = as[["lo"]], assoc_hi = as[["hi"]], assoc_p = as[["p"]],
         gain_pct = -100 * bt[["est"]] / mse_r,
         gain_lo  = -100 * bt[["hi"]] / mse_r,
         gain_hi  = -100 * bt[["lo"]] / mse_r,
         gain_p   = bt[["p"]])
}

# -----------------------------------------------------------------------------
# One model
# -----------------------------------------------------------------------------
evaluate_model <- function(h) {
  vars <- metric_parts(h$metrics, "between_within")
  key <- tibble(fitted_at = as.character(Sys.time()), feature_set = cfg$feature_set,
                decomposition = decomp, level = h$level, group_value = h$group_value,
                metric = h$metrics, part = names(PARTS),
                train_edf = c(h$edf_between, h$edf_within),
                train_f = c(h$f_between, h$f_within),
                train_p = c(h$p_between, h$p_within),
                n_train_subj = as.integer(h$n_subjects))
  fail <- function(s) list(rows = mutate(key, status = s), curves = NULL)
  if (!h$rds_ok) return(fail("rds_missing"))
  mod <- readRDS(h$rds_path)
  train <- to_fit_frame(mod$model)

  ho <- prepare_holdout(data_con, h$level, h$group_value, h$metrics, mod, cfg)
  if (is.null(ho)) return(fail("model_has_no_zscale"))
  if (nrow(ho) == 0) return(fail("no_holdout_data"))
  ho <- to_pred_frame(ho)
  pf <- predict_population(mod, ho)
  if (n_distinct(ho$global_subjid[!is.na(pf)]) < cfg$holdout_min_subjects)
    return(fail("too_few_holdout_subjects"))

  # Held-out refit (secondary)
  m_ho <- NULL
  if (isTRUE(rc$refit_holdout)) {
    ho_fit <- to_fit_frame(ho[, intersect(names(mod$model), names(ho)), drop = FALSE])
    m_ho <- tryCatch(fit_bam(refit_formula(mod, ho_fit, cfg$k_max), ho_fit, cfg),
                     error = function(e) { message("    [WARN] held-out refit: ", conditionMessage(e)); NULL })
  }

  rows <- list(); curves <- list()
  for (part in names(PARTS)) {
    v <- vars[[part]]
    r <- key[key$part == part, ] %>% mutate(status = "ok")
    red <- tryCatch(fit_bam(refit_formula(mod, train, cfg$k_max, drop_vars = v), train, cfg),
                    error = function(e) NULL)
    if (is.null(red)) { rows[[part]] <- mutate(r, status = "reduced_fit_failed"); next }
    d <- tibble(s = ho$global_subjid, y = ho$pain_rating, pf = pf, pr = predict_population(red, ho))
    r <- bind_cols(r, score_part(d, part, rc$n_boot)) %>%
      mutate(n_holdout_subj = n_distinct(d$s[!is.na(d$pf) & !is.na(d$pr)]),
             n_holdout_trials = sum(!is.na(d$pf) & !is.na(d$pr)))

    # Curves: training over its 1st-99th percentile; held-out refit over the
    # part of that grid inside the held-out 1st-99th percentile
    z <- metric_grid(mod, v, n = rc$grid_n)
    ct <- term_curve(mod, v, z) %>% mutate(source = "Training")
    cv <- NULL
    if (!is.null(m_ho) && v %in% names(m_ho$model)) {
      st <- term_stats(m_ho, v)
      r <- mutate(r, refit_edf = st[["edf"]], refit_p = st[["p"]])
      q <- stats::quantile(ho[[v]], c(0.01, 0.99), na.rm = TRUE, names = FALSE)
      zh <- z[z >= q[1] & z <= q[2]]
      if (length(zh) >= 5) {
        cv <- term_curve(m_ho, v, zh) %>% mutate(source = "Held-out refit")
        tr <- ct$fit[match(zh, ct$z)]
        if (stats::sd(tr) > 1e-8 && stats::sd(cv$fit) > 1e-8)
          r <- mutate(r, curve_r = stats::cor(tr, cv$fit))
      }
    }
    rows[[part]] <- r
    curves[[part]] <- bind_rows(ct, cv) %>%
      mutate(part = part, x = to_original_units(mod, v, z)$x,
             raw_units = to_original_units(mod, v, z[1])$raw)
    # rug: training people's means (between) / a sample of trial deviations (within)
    rug_z <- if (part == "between") unique(train[[v]]) else
      sample(train[[v]], min(2000, nrow(train)))
    attr(curves[[part]], "rug") <- to_original_units(mod, v, rug_z)$x
  }
  list(rows = bind_rows(rows), curves = curves)
}

# -----------------------------------------------------------------------------
# Per-model figure: between | within
# -----------------------------------------------------------------------------
part_panel <- function(cd, row) {
  rug <- attr(cd, "rug")
  stat_line <- sprintf("Training: edf %.1f, p %s", row$train_edf, fmt_p(row$train_p))
  ho_line <- if (row$status == "ok")
    sprintf("Held-out: gain %+.1f%% [%+.1f, %+.1f], BH p %s%s%s",
            row$gain_pct, row$gain_lo, row$gain_hi, fmt_p(row$gain_p_fdr),
            if (!is.na(row$refit_p)) sprintf("; refit p %s", fmt_p(row$refit_p)) else "",
            if (!is.na(row$curve_r)) sprintf(", curve r %.2f", row$curve_r) else "")
    else paste("Held-out:", row$status)
  if (row$status == "ok" && !is.na(row$assoc_r))
    ho_line <- paste0(ho_line, sprintf("\nHeld-out association r %.2f [%.2f, %.2f], BH p %s",
                                       row$assoc_r, row$assoc_lo, row$assoc_hi, fmt_p(row$assoc_p_fdr)))
  verdict <- if (isTRUE(row$replicated)) "REPLICATED" else "not replicated"
  ggplot(cd, aes(x = x)) +
    geom_hline(yintercept = 0, colour = INK_3, linewidth = 0.3, linetype = "dashed") +
    geom_ribbon(data = filter(cd, source == "Training"), aes(ymin = lo, ymax = hi),
                fill = cfg$col_main, alpha = 0.15) +
    geom_line(aes(y = fit, colour = source, linetype = source), linewidth = 0.8) +
    geom_rug(data = data.frame(x = rug), aes(x = x), inherit.aes = FALSE,
             sides = "b", alpha = 0.15, colour = INK_3, length = grid::unit(0.02, "npc")) +
    scale_colour_manual(values = c("Training" = cfg$col_main, "Held-out refit" = COL_HO), name = NULL) +
    scale_linetype_manual(values = c("Training" = "solid", "Held-out refit" = "22"), name = NULL) +
    labs(title = PARTS[[row$part]], subtitle = paste(stat_line, ho_line, verdict, sep = "\n"),
         x = if (row$part == "between") "Person's mean (original units)" else
           "Trial deviation from the person's mean (original units)",
         y = "Effect on pain rating (centred)") +
    theme_gamm(base_size = 10) +
    theme(legend.position = "top", legend.justification = "left",
          plot.title = element_text(size = 10.5))
}

# -----------------------------------------------------------------------------
# Run
# -----------------------------------------------------------------------------
res <- vector("list", nrow(models)); curves_all <- vector("list", nrow(models))
for (i in seq_len(nrow(models))) {
  h <- models[i, ]
  message(sprintf("  [%d/%d] %-8s %-12s %s", i, nrow(models), h$level, h$group_value, h$metrics))
  t0 <- Sys.time()
  out <- tryCatch(evaluate_model(h), error = function(e) {
    message("    [WARN] ", conditionMessage(e)); NULL })
  if (is.null(out)) next
  res[[i]] <- out$rows; curves_all[[i]] <- out$curves
  message(sprintf("    done (%.0f s)", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
res <- bind_rows(res)
for (cn in c("gain_p", "gain_pct", "assoc_p", "assoc_r", "refit_edf", "refit_p", "curve_r")) if (!cn %in% names(res)) res[[cn]] <- NA_real_

# BH within each part, then the replication rule of holdout_replicate.R
res <- res %>% group_by(part) %>%
  mutate(gain_p_fdr = { p <- rep(NA_real_, n()); ok <- !is.na(gain_p)
                        p[ok] <- p.adjust(gain_p[ok], method = "BH"); p },
         assoc_p_fdr = { p <- rep(NA_real_, n()); ok <- !is.na(assoc_p)
                         p[ok] <- p.adjust(assoc_p[ok], method = "BH"); p }) %>%
  ungroup() %>%
  mutate(replicated = !is.na(gain_p_fdr) & gain_pct >= cfg$holdout_min_pct &
                      gain_p_fdr < cfg$holdout_alpha)

# Write table + CSV
cols <- dbListFields(results_con, "effect_report")
for (cn in setdiff(cols, names(res))) res[[cn]] <- NA
res_out <- as.data.frame(res[, cols])
keys <- unique(res_out[, c("feature_set", "decomposition", "level", "group_value", "metric")])
for (i in seq_len(nrow(keys))) {
  invisible(dbExecute(results_con,
    "DELETE FROM effect_report WHERE feature_set = ? AND decomposition = ? AND level = ?
       AND group_value = ? AND metric = ?", params = unname(as.list(keys[i, ]))))
}
invisible(dbAppendTable(results_con, "effect_report", res_out))
tab <- res %>% mutate(metric_label = metric_label(metric), unit_label = unit_label(group_value)) %>%
  select(level, unit = group_value, unit_label, metric, metric_label, part, status, n_train_subj,
         train_edf, train_f, train_p, n_holdout_subj, n_holdout_trials, gain_pct, gain_lo, gain_hi,
         gain_p, gain_p_fdr, replicated, assoc_r, assoc_lo, assoc_hi, assoc_p, assoc_p_fdr,
         refit_edf, refit_p, curve_r) %>%
  arrange(level, part, desc(replicated), train_p)
write.csv(tab, file.path(tab_dir, "effect_report.csv"), row.names = FALSE)

# Per-model figures
for (i in seq_len(nrow(models))) {
  cv <- curves_all[[i]]; if (is.null(cv) || length(cv) == 0) next
  h <- models[i, ]
  rr <- res %>% filter(level == h$level, group_value == h$group_value, metric == h$metrics)
  panels <- lapply(names(PARTS), function(pt) {
    if (is.null(cv[[pt]])) return(plot_spacer())
    part_panel(cv[[pt]], rr[rr$part == pt, ])
  })
  p <- wrap_plots(panels, nrow = 1) +
    plot_annotation(title = sprintf("%s, %s", metric_label(h$metrics), unit_label(h$group_value)),
                    caption = paste0("Curves: population-level partial effects (other covariates at their mean), centred; ",
                                     "band = 95% CI of the training fit.\nGain: share of the model-without-this-term's ",
                                     "held-out error removed by the term (person means for between; deviations from each ",
                                     "person's mean for within),\n95% CI from resampling held-out people, BH across models. ",
                                     "Replicated = gain >= ", cfg$holdout_min_pct, "% with BH p < ", cfg$holdout_alpha, "."),
                    theme = theme_gamm())
  d_out <- fig_unit_dir(cfg$fig_dir, h$level, h$group_value, decomp)
  dir.create(d_out, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(d_out, paste0(sub("_z$", "", h$metrics), "_effects.png")), p,
         width = cfg$fig_width * 2, height = cfg$fig_height * 1.25, dpi = cfg$fig_dpi, bg = "white")
}

# -----------------------------------------------------------------------------
# Summary figures per level
# -----------------------------------------------------------------------------
REP_COLS <- c("Replicated" = cfg$col_main, "Not replicated" = INK_3)
for (lv in unique(res$level)) {
  sd_ <- res %>% filter(level == lv, status == "ok") %>%
    mutate(lab = sprintf("%s, %s", metric_label(metric), unit_label(group_value)),
           grp = factor(ifelse(replicated, "Replicated", "Not replicated"), levels = names(REP_COLS)),
           part_lab = factor(PARTS[part], levels = PARTS))
  if (nrow(sd_) == 0) next
  # rows: best training evidence (either part) first, capped
  ord <- sd_ %>% group_by(lab) %>%
    summarise(any_rep = any(replicated), best_p = min(train_p, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(any_rep), best_p) %>% slice_head(n = rc$max_rows)
  fd <- sd_ %>% filter(lab %in% ord$lab) %>% mutate(lab = factor(lab, levels = rev(ord$lab)))
  n_rep <- sd_ %>% group_by(part) %>% summarise(n = sum(replicated), N = n(), .groups = "drop")
  rep_txt <- paste(sprintf("%s %d of %d", c(between = "between", within = "within")[n_rep$part],
                           n_rep$n, n_rep$N), collapse = ", ")

  p1 <- ggplot(fd, aes(x = gain_pct, y = lab, colour = grp)) +
    geom_vline(xintercept = 0, colour = INK_3, linewidth = 0.4, linetype = "dashed") +
    geom_vline(xintercept = cfg$holdout_min_pct, colour = INK_3, linewidth = 0.3, linetype = "dotted") +
    geom_linerange(aes(xmin = gain_lo, xmax = gain_hi), linewidth = 0.6) +
    geom_point(aes(size = -log10(pmax(train_p, 1e-16)))) +
    scale_colour_manual(values = REP_COLS, name = NULL, drop = FALSE) +
    scale_size_continuous(range = c(1.2, 3.5), name = "Training -log10 p") +
    facet_wrap(~part_lab, nrow = 1) +
    labs(title = sprintf("Held-out replication of between- and within-person effects, %s level (replicated: %s)",
                         lv, rep_txt),
         subtitle = "Share of held-out prediction error removed by each term (positive = the term helps predict new people)",
         x = "Error removed (%), 95% CI", y = NULL,
         caption = paste0("Between: error in held-out people's mean ratings. Within: error in trial-to-trial deviations ",
                          "from each person's own mean.\n95% CI from resampling held-out people; dotted line = ",
                          cfg$holdout_min_pct, "% replication floor; replicated also needs BH p < ", cfg$holdout_alpha,
                          ". Point size = training evidence.",
                          if (nrow(ord) < n_distinct(sd_$lab)) sprintf(" Showing %d of %d models.", nrow(ord),
                                                                       n_distinct(sd_$lab)) else "")) +
    theme_gamm(base_size = 10) +
    theme(legend.position = "top", legend.justification = "left",
          panel.grid.major.y = element_blank(),
          strip.text = element_text(colour = INK, face = "bold", hjust = 0))
  ASSOC_COLS <- c("BH p < alpha" = cfg$col_main, "Not significant" = INK_3)
  fa <- fd %>% mutate(agrp = factor(ifelse(!is.na(assoc_p_fdr) & assoc_p_fdr < cfg$holdout_alpha,
                                           "BH p < alpha", "Not significant"), levels = names(ASSOC_COLS)))
  p1b <- ggplot(fa, aes(x = assoc_r, y = lab, colour = agrp)) +
    geom_vline(xintercept = 0, colour = INK_3, linewidth = 0.4, linetype = "dashed") +
    geom_linerange(aes(xmin = assoc_lo, xmax = assoc_hi), linewidth = 0.6) +
    geom_point(size = 2.2) +
    scale_colour_manual(values = ASSOC_COLS, name = NULL, drop = FALSE,
                        labels = c(sprintf("Association BH p < %.2f", cfg$holdout_alpha), "Not significant")) +
    facet_wrap(~part_lab, nrow = 1) +
    labs(subtitle = "Association: does what each term predicts line up with what the model without it missed? (secondary)",
         x = "Held-out association r, 95% CI", y = NULL,
         caption = paste0("Association: correlation between the term's predicted contribution and the reduced model's ",
                          "held-out residual (per person for between, per trial within person for within);
95% CI ",
                          "from resampling held-out people, BH within term type. More sensitive than the error-reduction ",
                          "criterion, which is noisy at the person level.")) +
    theme_gamm(base_size = 10) +
    theme(legend.position = "top", legend.justification = "left",
          panel.grid.major.y = element_blank(),
          strip.text = element_text(colour = INK, face = "bold", hjust = 0))
  p1 <- p1 / p1b
  ggsave(file.path(sum_dir, sprintf("effect_replication_%s.png", lv)), p1,
         width = cfg$fig_width * 2.1, height = max(7, 4.4 + 0.56 * nlevels(fd$lab)),
         dpi = cfg$fig_dpi, bg = "white", limitsize = FALSE)

  p2 <- ggplot(sd_, aes(x = -log10(pmax(train_p, 1e-16)), y = gain_pct, colour = grp)) +
    geom_hline(yintercept = 0, colour = INK_3, linewidth = 0.4, linetype = "dashed") +
    geom_hline(yintercept = cfg$holdout_min_pct, colour = INK_3, linewidth = 0.3, linetype = "dotted") +
    geom_vline(xintercept = -log10(cfg$hits_p_sig), colour = INK_3, linewidth = 0.3, linetype = "dotted") +
    geom_linerange(aes(ymin = gain_lo, ymax = gain_hi), alpha = 0.35, linewidth = 0.4) +
    geom_point(size = 2) +
    scale_colour_manual(values = REP_COLS, name = NULL, drop = FALSE) +
    facet_wrap(~part_lab, nrow = 1) +
    labs(title = sprintf("Training evidence vs held-out gain, %s level", lv),
         subtitle = "If screening strength carried over to new people, points would rise to the right",
         x = "Training evidence, -log10 p (dotted: screen threshold)", y = "Held-out error removed (%)",
         caption = "Each point is one model x term; vertical bars = 95% CI from resampling held-out people.") +
    theme_gamm(base_size = 10) +
    theme(legend.position = "top", legend.justification = "left",
          strip.text = element_text(colour = INK, face = "bold", hjust = 0))
  ggsave(file.path(sum_dir, sprintf("screen_vs_holdout_%s.png", lv)), p2,
         width = cfg$fig_width * 1.8, height = cfg$fig_height * 1.2, dpi = cfg$fig_dpi, bg = "white")
}

disconnect_db(data_con)
close_results_db(results_con)

# -----------------------------------------------------------------------------
# Console summary
# -----------------------------------------------------------------------------
message("\nStatus: ", paste(sprintf("%s = %d", names(table(res$status)), table(res$status)), collapse = ", "))
for (pt in names(PARTS)) {
  x <- res %>% filter(part == pt, status == "ok")
  message(sprintf("%-8s: %d of %d replicated (gain >= %.1f%%, BH p < %.2f); %d with association BH p < %.2f",
                  pt, sum(x$replicated), nrow(x), cfg$holdout_min_pct, cfg$holdout_alpha,
                  sum(x$assoc_p_fdr < cfg$holdout_alpha, na.rm = TRUE), cfg$holdout_alpha))
}
message("Table:   ", file.path(tab_dir, "effect_report.csv"))
message("Figures: ", sum_dir, " and <fig_dir>/<level>/<unit>/<metric>_effects.png")