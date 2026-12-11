# =============================================================================
# gamm_combo_core.R
# -----------------------------------------------------------------------------
# Shared, combo-capable GAMM fitting engine.
#
# Used by gamm_screen.R (which source_core.R and channel_core.R call). A
# "model" is defined by a character vector of metric column names (length 1
# today, length 2-3 once you're ready for interaction screening). Swapping
# from single-metric to multi-metric combinations is a one-argument change
# (see generate_metric_combos()), not a rewrite.
#
# Public functions:
#   build_combo_formula()      construct a formula from a base + metric vector
#   generate_metric_combos()   enumerate which metric combinations to fit
#   fit_gamm_combo()           fit one bam(), return model + a result-row tibble
#   model_out_dir()            where a unit's .rds files go (per decomposition)
#   impute_covariates()        missing age / sex: keep the subject (V4)
#   apply_covariate_fill()     the same fill applied to new (held-out) rows
#   adds_rank()                does a parametric term add information?
#   init_results_db()          open/create the DuckDB results table
#   write_result_row()         incremental upsert of one fit's result row
#   close_results_db()         clean disconnect
#
# Design notes:
#   - safe_k(): caps smooth k at (n_unique - 1), floor 3, ceiling supplied
#   - safe_bam(): tryCatch wrapper, returns NULL on failure rather than
#     halting the whole screen
#   - select = TRUE + fREML: double-penalty automatic smooth shrinkage
#   - age_z entered linearly, not as a smooth (between-subject, N too small
#     for a reliable nonlinear estimate at N ~ 30-40 per experiment)
#   - fixed/random effects included conditionally (nlevels > 1 / n_distinct
#     > 1) to avoid "contrasts not defined" / unidentifiable RE errors
#
# V2 (Oct 2026):
#   - Smooth-term stats are matched by the variables inside each term label
#     (exact), not by fixed-string substring. None of the 44 v3.1 names is a
#     substring of another today (checked), but the old code relied on that
#     staying true: one future name such as "slow_z" next to "erd_slow_z"
#     would silently report the wrong term's p-value in a 2-metric combo.
#   - gamm_fitted gains feature_set and n_subjects; feature_set is part of
#     the primary key. init_results_db() refuses to append to a pre-v3.1
#     gamm_fitted (no feature_set column) and asks for it to be archived.
#   - safe_bam(): nthreads and discrete are configurable; the warning names
#     the unit generically (ROI or channel).
#   - metric_decomposition = "between_within": each metric enters as its
#     subject mean (_between_z) + the trial deviation from it (_within_z).
#     edf / f_stat / p_value report the PRIMARY part (primary_part, default
#     between: the pain-sensitivity question); edf_other / f_other / p_other
#     the other part. Columns decomposition and primary_part added.
#   - Each saved model carries $zscale (mean / SD of every z-scored column)
#     and $gamm_meta (level, unit, metrics, feature_set).
#   - smooth_or_linear(): a term with < 3 unique values enters linearly.
#     safe_k() floors k at 3, so a two-level covariate (laser_power in a
#     two-level experiment) or a 0/1 metric made every model at that unit
#     fail with "fewer unique covariate combinations than ... degrees of
#     freedom".
#
# V3 (Oct 2026):
#   - gamm_fitted records bam_discrete (whether the p-values came from a
#     discrete fit, which is invalid for subject-level terms; see
#     gamm_defaults.R) and its primary key includes decomposition, so a
#     pooled run no longer overwrites between_within rows. init_results_db()
#     refuses a table without bam_discrete: every row in it came from the
#     old discrete default and its between-subject p-values are invalid.
#   - model_out_dir(): pooled models go to <unit>/pooled/, so their .rds
#     files no longer overwrite the between_within ones.
#
# V4 (Nov 2026):
#   - impute_covariates() / apply_covariate_fill(): with
#     gamm_cfg$missing_covariates = "impute", subjects with missing age or
#     sex are kept: sex -> its own level "U" (unknown), age -> the median of
#     the subjects at that unit + an age_missing indicator (0/1). The fill is
#     stored on every model ($covariate_fill) so held-out rows are filled
#     the same way (prepare_holdout()). "drop" keeps the old complete-case
#     behaviour.
#   - fit_gamm_combo(covariate_fill =) stores it; adds_rank() lets the
#     screen add age_missing only when it is not aliased with the other
#     parametric terms (e.g. age missing for a whole experiment = a cap size).
# =============================================================================

library(dplyr)
library(stringr)
library(purrr)
library(mgcv)
library(tibble)
library(duckdb)
library(DBI)

# =============================================================================
# safe_k / safe_bam
# =============================================================================
safe_k <- function(x, k_max = 10, k_min = 3) {
  n_unique <- length(unique(na.omit(x)))
  max(k_min, min(k_max, n_unique - 1L))
}

# A smooth needs at least k_min (3) unique values. A covariate or metric with
# fewer (e.g. a two-level laser_power, a 0/1 metric) enters linearly instead
# of failing the whole model.
smooth_or_linear <- function(var, x, k_max = 10, k_min = 3) {
  n_unique <- length(unique(na.omit(x)))
  if (n_unique < k_min) return(var)
  sprintf("s(%s, k = %d)", var, as.integer(safe_k(x, k_max = k_max, k_min = k_min)))
}

safe_bam <- function(formula, data, nm, unit = NA_character_, nthreads = 4L,
                     discrete = TRUE) {
  tryCatch(
    bam(formula  = formula,
        data     = data,
        method   = "fREML",
        select   = TRUE,
        discrete = discrete,
        nthreads = nthreads),
    error = function(e) {
      message("  [WARN] Model ", nm, " (unit ", unit, ") failed: ", conditionMessage(e))
      NULL
    }
  )
}

# =============================================================================
# Missing age / sex (V4)
# -----------------------------------------------------------------------------
# impute_covariates(df, mode)
#   mode = "drop"   : nothing changes; the caller drops rows with NA age/sex
#                     (complete cases, the pre-V4 behaviour).
#   mode = "impute" : sex NA / ""  -> "U" (own level: unknown sex)
#                     age NA       -> median age of the subjects in df
#                                     (one value per subject, so people with
#                                     many trials do not weigh more)
#                     age_missing  =  1 where age was filled, else 0
#   Returns list(df, fill); fill = NULL for "drop", else
#   list(mode, age, sex, n_age, n_sex) - stored on each model so held-out
#   rows get the SAME fill (training median, not the held-out median).
# =============================================================================
MISSING_COVARIATES <- c("drop", "impute")

impute_covariates <- function(df, mode = "drop") {
  mode <- match.arg(tolower(mode %||% "drop"), MISSING_COVARIATES)
  if (mode == "drop") return(list(df = df, fill = NULL))
  subj <- df[!duplicated(as.character(df$global_subjid)), c("global_subjid", "age", "sex")]
  sx <- as.character(subj$sex)
  age_fill <- suppressWarnings(stats::median(subj$age, na.rm = TRUE))
  if (!is.finite(age_fill)) age_fill <- 0           # no ages at all: age_z drops out (constant)
  fill <- list(mode = "impute", age = age_fill, sex = "U",
               n_age = sum(is.na(subj$age)), n_sex = sum(is.na(sx) | sx == ""))
  list(df = apply_covariate_fill(df, fill), fill = fill)
}

apply_covariate_fill <- function(df, fill) {
  if (is.null(fill)) return(df)
  miss <- is.na(df$age)
  df$age_missing <- as.numeric(miss)
  df$age[miss] <- fill$age
  sx <- as.character(df$sex)
  sx[is.na(sx) | sx == ""] <- fill$sex
  df$sex <- sx
  df
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# TRUE if parametric term `new` adds a dimension to the model matrix of the
# parametric terms `terms` in df (i.e. it is not aliased with them).
adds_rank <- function(terms, new, df) {
  mm <- function(tt) {
    f <- stats::reformulate(if (length(tt) == 0) "1" else tt)
    qr(stats::model.matrix(f, data = df))$rank
  }
  mm(c(terms, new)) > mm(terms)
}

# =============================================================================
# metric_parts()
# -----------------------------------------------------------------------------
# The model columns a metric enters as.
#   "pooled"          : the metric itself, "x_z"
#   "between_within"  : "x_between_z" = the subject's mean of x_z (who has
#                       high / low values) and "x_within_z" = x_z minus that
#                       mean (this trial vs the subject's own average).
# With a per-subject random intercept in the model, a pooled s(x_z) is
# estimated almost entirely from within-subject variation, so a metric that
# differs BETWEEN people (a trait-like biomarker of pain sensitivity) is
# missed. The split estimates the two separately.
# =============================================================================
metric_parts <- function(metric, decomposition = "pooled") {
  if (identical(decomposition, "between_within")) {
    raw <- sub("_z$", "", metric)
    c(between = paste0(raw, "_between_z"), within = paste0(raw, "_within_z"))
  } else {
    c(pooled = metric)
  }
}

# Adds <raw>_between_z (subject mean of metric_z over that subject's
# non-missing trials) and <raw>_within_z (metric_z - subject mean).
# Used identically for training data (screen) and held-out data, where a new
# person's mean comes from their own trials.
add_between_within <- function(df, metric_z, subj = "global_subjid") {
  raw <- sub("_z$", "", metric_z)
  b <- stats::ave(df[[metric_z]], as.character(df[[subj]]),
                  FUN = function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE))
  df[[paste0(raw, "_between_z")]] <- b
  df[[paste0(raw, "_within_z")]]  <- df[[metric_z]] - b
  df
}

# =============================================================================
# Laser power: within / between split by stimulus design (V4, Dec 2026)
# -----------------------------------------------------------------------------
# CNED experiments deliver laser energy in two ways:
#   "calibrated": one intensity per participant, set individually
#                 (26ByBiosemi, 39ByBP, 30ByANT, 65ByANT). Between people the
#                 energy partly reflects pain sensitivity (more sensitive ->
#                 less energy), so a higher setting does not mean a higher
#                 rating (person-level r = -0.5 in 26ByBiosemi and 30ByANT).
#   "fixed"     : the same levels for everyone, varied within person
#                 (29ByANT, 142ByBiosemi, 223ByBP): more energy, more pain.
# A single s(laser_power_z) mixes the two. With a subject random intercept it
# is learnt from within-person variation, and predicting NEW people applies
# that positive slope between people - in the wrong direction for calibrated
# designs. Laser therefore enters as
#     s(laser_power_within_z)   this trial's energy vs the person's mean
#   + s(laser_between_cal_z)    person's mean energy, calibrated designs
#   + s(laser_between_fix_z)    person's mean energy, fixed designs
# laser_between_<cal|fix>_z holds the between part for rows of that design
# and 0 elsewhere; the experiment random effect absorbs the constant this
# gives the other design's rows (design is a property of the experiment).
# No laser_design main effect: calibrated rows all have
# laser_power_within_z = 0 and fixed rows never do, so s(laser_power_within_z)
# already separates the designs, and a design factor on top made the model
# unidentifiable ("S[[1]] matrix is not +ve definite", Dec 2026).
# Masked columns (rather than s(.., by = design)) let smooth_or_linear()
# fall back to a linear term when a design has fewer than 3 distinct person
# means. Terms without variance are left out.
# =============================================================================
LASER_DESIGNS <- c("calibrated", "fixed")
LASER_TERMS   <- c("laser_power_within_z", "laser_between_cal_z", "laser_between_fix_z")

# Experiment -> design, from TRAINING rows: "calibrated" when most people got
# a single intensity and intensities differ between people; else "fixed".
# override: named character vector (names = experiment_id), e.g.
# gamm_cfg$laser_design = c("2" = "calibrated").
laser_design_map <- function(df, override = NULL) {
  per_exp <- df %>%
    mutate(exp_chr = as.character(experiment_id)) %>%
    group_by(exp_chr, global_subjid) %>%
    summarise(n_lev = n_distinct(laser_power), m = mean(laser_power), .groups = "drop") %>%
    group_by(exp_chr) %>%
    summarise(single = stats::median(n_lev) <= 1,
              varies = isTRUE(stats::sd(m) > 0), .groups = "drop")
  map <- setNames(ifelse(per_exp$single & per_exp$varies, "calibrated", "fixed"),
                  per_exp$exp_chr)
  if (!is.null(override)) {
    ov <- override[names(override) %in% names(map)]
    bad <- setdiff(unique(as.character(ov)), LASER_DESIGNS)
    if (length(bad) > 0) stop("gamm_cfg$laser_design: unknown design(s) ", paste(bad, collapse = ", "))
    map[names(ov)] <- as.character(ov)
  }
  map
}

# Adds laser_power_between_z / laser_power_within_z (via add_between_within),
# laser_design and laser_between_<cal|fix>_z. Needs laser_power_z, scaled
# with the TRAINING mean / SD. Rows of an experiment missing from `map` get
# NA (they cannot be predicted).
add_laser_terms <- function(df, map) {
  df <- add_between_within(df, "laser_power_z")
  d <- unname(map[as.character(df$experiment_id)])
  df$laser_design <- factor(d, levels = LASER_DESIGNS)
  df$laser_between_cal_z <- ifelse(is.na(d), NA_real_,
                                   ifelse(d == "calibrated", df$laser_power_between_z, 0))
  df$laser_between_fix_z <- ifelse(is.na(d), NA_real_,
                                   ifelse(d == "fixed", df$laser_power_between_z, 0))
  df
}

# Laser terms for the base formula (those with variance in df), as cubic
# regression splines. The laser columns have few distinct values (9-15) and
# a spike at 0 (every calibrated trial has laser_power_within_z = 0); the
# default thin-plate basis was numerically unstable on that ("S[[1]] matrix
# is not +ve definite", Dec 2026). cr places its knots at the observed values.
laser_smooth <- function(v, x, k_max = 10, k_min = 3) {
  if (length(unique(na.omit(x))) < k_min) return(v)
  sprintf('s(%s, bs = "cr", k = %d)', v, as.integer(safe_k(x, k_max = k_max, k_min = k_min)))
}
laser_formula_terms <- function(df, k_max = 10) {
  out <- character(0)
  for (v in LASER_TERMS) {
    if (isTRUE(stats::sd(df[[v]], na.rm = TRUE) > 0))
      out <- c(out, laser_smooth(v, df[[v]], k_max = k_max))
  }
  out
}

# Folder for one unit's .rds files. between_within (the default) keeps the
# original layout; pooled gets its own sub-folder so the two never collide.
model_out_dir <- function(out_dir, level, unit, decomposition = "between_within") {
  d <- file.path(out_dir, level, unit)
  if (identical(decomposition, "pooled")) d <- file.path(d, "pooled")
  d
}

# =============================================================================
# build_combo_formula()
# -----------------------------------------------------------------------------
# base_formula : pain_rating ~ ... (covariates + REs already resolved by the
#                caller via safe_k / level guards)
# metrics      : character vector of z-scored column names, e.g.
#                  c("pre_paf_cog_hz_z")                         single
#                  c("pre_paf_cog_hz_z", "erd_asym_z")           additive pair
#                  c("pre_pow_slow_alpha_z", "pre_pow_fast_alpha_z")
#                                       tensor pair if listed in tensor_pairs
# data         : used only to compute safe_k() per metric
# tensor_pairs : list of length-2 character vectors fit as te(a, b)
# k_max        : smooth k ceiling per metric
# =============================================================================
build_combo_formula <- function(base_formula, metrics, data,
                                tensor_pairs = list(), k_max = 10,
                                decomposition = "pooled") {
  if (length(metrics) == 0L) return(base_formula)

  is_tensor_pair <- length(metrics) == 2L &&
    any(map_lgl(tensor_pairs, function(p) setequal(p, metrics)))

  parts <- lapply(metrics, metric_parts, decomposition = decomposition)
  part_names <- names(parts[[1]])

  if (is_tensor_pair) {
    # One tensor per part: te(a_between, b_between) + te(a_within, b_within)
    term <- paste(vapply(part_names, function(pn) {
      v <- c(parts[[1]][[pn]], parts[[2]][[pn]])
      k_vals <- vapply(v, function(x) as.integer(safe_k(data[[x]], k_max = k_max)), integer(1))
      sprintf("te(%s, %s, k = c(%d, %d))", v[1], v[2], k_vals[1], k_vals[2])
    }, character(1)), collapse = " + ")
  } else {
    vars <- unlist(parts, use.names = FALSE)
    terms <- vapply(vars, function(v) smooth_or_linear(v, data[[v]], k_max = k_max),
                    character(1))
    term <- paste(terms, collapse = " + ")
  }

  update(base_formula, as.formula(paste(". ~ . +", term)))
}

# =============================================================================
# generate_metric_combos()
# -----------------------------------------------------------------------------
# Returns a tibble: model_name, metrics (list-column), n_metrics
# =============================================================================
generate_metric_combos <- function(metrics, sizes = 1L, include_baseline = TRUE) {
  combo_list <- list()

  if (include_baseline) {
    combo_list[["m00_baseline"]] <- character(0)
  }

  for (sz in sizes) {
    if (sz > length(metrics)) next
    combo_mat <- combn(metrics, sz)
    for (j in seq_len(ncol(combo_mat))) {
      combo <- combo_mat[, j]
      nm <- paste0("m_", sz, "metric_", paste(str_remove(combo, "_z$"), collapse = "_x_"))
      combo_list[[nm]] <- combo
    }
  }

  tibble(
    model_name = names(combo_list),
    metrics    = unname(combo_list),
    n_metrics  = map_int(combo_list, length)
  )
}

# =============================================================================
# smooth_term_variables()
# -----------------------------------------------------------------------------
# "s(pre_sf_ratio_z)" -> "pre_sf_ratio_z"; "te(a,b)" -> c("a", "b").
# mgcv labels smooths as <type>(<var>[,<var>...])[:<by>]; the by-variable
# part is dropped.
# =============================================================================
smooth_term_variables <- function(label) {
  inner <- sub("^[A-Za-z0-9_.]+\\((.*)\\)(:.*)?$", "\\1", label)
  trimws(strsplit(inner, ",", fixed = TRUE)[[1]])
}

# =============================================================================
# extract_combo_result_row()
# -----------------------------------------------------------------------------
# One summary row per fitted model: identity columns + per-metric smooth-term
# stats (edf, F, p-value) + whole-model fit stats. For combos with 2+
# metrics, stats are pulled for EACH metric and pipe-delimited, so a
# 2-metric row stays one row. In a tensor pair both metrics map to the same
# te() term and so report the same stats.
# =============================================================================
extract_combo_result_row <- function(mod, model_name, level, group_value, metrics,
                                     rds_path, feature_set, n_subjects,
                                     decomposition = "pooled", primary_part = "between",
                                     discrete = FALSE) {
  sm <- summary(mod)
  s_tab <- sm$s.table

  term_vars <- if (is.null(s_tab)) list() else
    setNames(lapply(rownames(s_tab), smooth_term_variables), rownames(s_tab))

  p_tab <- sm$p.table

  get_term_stat <- function(metric, stat_col) {
    hit <- if (length(term_vars) == 0) character(0) else
      names(term_vars)[vapply(term_vars, function(v) metric %in% v, logical(1))]
    if (length(hit) > 0) return(as.numeric(s_tab[hit[1], stat_col]))
    # Metric entered linearly (too few unique values for a smooth): report
    # it from the parametric table on the same scale (edf 1, F = t^2).
    if (!is.null(p_tab) && metric %in% rownames(p_tab)) {
      t_val <- p_tab[metric, 3]
      return(switch(stat_col,
                    "edf"     = 1,
                    "F"       = as.numeric(t_val^2),
                    "p-value" = as.numeric(p_tab[metric, 4]),
                    NA_real_))
    }
    NA_real_
  }

  # Stats for one part of every metric in the combo, pipe-delimited
  part_stats <- function(part) {
    if (length(metrics) == 0L) return(list(edf = NA_character_, f = NA_character_, p = NA_character_))
    vars <- vapply(metrics, function(m) metric_parts(m, decomposition)[[part]], character(1))
    list(edf = paste(round(vapply(vars, get_term_stat, numeric(1), "edf"), 4), collapse = "|"),
         f   = paste(round(vapply(vars, get_term_stat, numeric(1), "F"),   4), collapse = "|"),
         p   = paste(signif(vapply(vars, get_term_stat, numeric(1), "p-value"), 4), collapse = "|"))
  }
  split <- identical(decomposition, "between_within")
  prim  <- part_stats(if (split) primary_part else "pooled")
  other <- if (split) part_stats(setdiff(c("between", "within"), primary_part)) else
    list(edf = NA_character_, f = NA_character_, p = NA_character_)

  # Computed before tibble(): inside tibble(), `metrics` would already refer
  # to the pipe-joined string column, and length() of that is always 1.
  n_metrics_val <- length(metrics)
  metrics_str   <- paste(metrics, collapse = "|")

  tibble(
    fitted_at   = as.character(Sys.time()),
    feature_set = feature_set,
    level       = level,
    group_value = group_value,
    model_name  = model_name,
    metrics     = metrics_str,
    n_metrics   = n_metrics_val,
    decomposition = decomposition,
    primary_part  = if (split) primary_part else "pooled",
    edf         = prim$edf,
    f_stat      = prim$f,
    p_value     = prim$p,
    edf_other   = other$edf,
    f_other     = other$f,
    p_other     = other$p,
    aic         = AIC(mod),
    bic         = BIC(mod),
    dev_expl    = sm$dev.expl,
    r_sq        = sm$r.sq,
    n_obs       = as.integer(nobs(mod)),
    n_subjects  = as.integer(n_subjects),
    bam_discrete = isTRUE(discrete),
    rds_path    = rds_path
  )
}

# =============================================================================
# fit_gamm_combo()
# -----------------------------------------------------------------------------
# Builds the formula, fits via safe_bam(), saves the .rds and returns
# list(model = ..., result_row = tibble). The caller writes result_row
# immediately (incremental writes).
#
# level          : "source" or "channel"
# group_value    : the ROI name (e.g. "Insula_lh") or channel label (e.g. "Cz")
# covariate_fill : from impute_covariates() (NULL = complete cases); stored
#                  on the model as $covariate_fill
# =============================================================================
fit_gamm_combo <- function(data, level, group_value, metrics, base_formula, model_name,
                           out_dir, tensor_pairs = list(), k_max = 10,
                           feature_set = NA_character_, nthreads = 4L,
                           discrete = FALSE, zscale = NULL,
                           decomposition = "pooled", primary_part = "between",
                           covariate_fill = NULL,
                           laser_spec = NULL) {

  formula_use <- build_combo_formula(base_formula, metrics, data,
                                     tensor_pairs = tensor_pairs, k_max = k_max,
                                     decomposition = decomposition)

  # Rows with NA in any of this model's metric columns are dropped by bam();
  # count the subjects that actually contribute.
  vars <- unlist(lapply(metrics, metric_parts, decomposition = decomposition), use.names = FALSE)
  used <- if (length(vars) == 0) rep(TRUE, nrow(data)) else
    stats::complete.cases(data[, vars, drop = FALSE])
  n_subj <- n_distinct(data$global_subjid[used])

  mod <- safe_bam(formula_use, data, model_name, group_value,
                  nthreads = nthreads, discrete = discrete)
  if (is.null(mod)) return(NULL)

  # Stored on the model object so downstream scripts (plots, sex follow-up,
  # holdout) need only the .rds: original-unit scaling of every z-scored
  # column, how missing covariates were filled, and what the model is.
  if (!is.null(zscale)) {
    raw <- c("age", "laser_power", "trial_index", sub("_z$", "", metrics))
    mod$zscale <- zscale[intersect(raw, names(zscale))]
  }
  # Experiment -> laser design map, needed to rebuild the laser terms for
  # held-out people (prepare_holdout)
  mod$laser_spec <- laser_spec
  mod$covariate_fill <- covariate_fill
  mod$gamm_meta <- list(level = level, group_value = group_value, model_name = model_name,
                        metrics = metrics, feature_set = feature_set,
                        decomposition = decomposition,
                        primary_part = if (identical(decomposition, "between_within")) primary_part else "pooled",
                        bam_discrete = isTRUE(discrete),
                        missing_covariates = if (is.null(covariate_fill)) "drop" else "impute")

  rds_path <- file.path(out_dir, paste0(model_name, ".rds"))
  saveRDS(mod, rds_path)

  result_row <- extract_combo_result_row(mod, model_name, level, group_value, metrics,
                                         rds_path, feature_set, n_subj,
                                         decomposition = decomposition, primary_part = primary_part,
                                         discrete = discrete)

  list(model = mod, result_row = result_row)
}

# =============================================================================
# DuckDB results table — incremental write design
# -----------------------------------------------------------------------------
# init_results_db(): opens (or creates) results.duckdb and ensures
#   gamm_fitted exists. Stops if an existing gamm_fitted predates the V3
#   layout (no feature_set / decomposition / bam_discrete column): those rows
#   were fit on differently-defined metrics or with discrete = TRUE, whose
#   between-subject p-values are invalid, and must not be mixed with new ones.
#
# write_result_row(): appends ONE row immediately (delete-then-insert on the
#   primary key). Single-process only; if screens are ever parallelised
#   against the same file this needs a lock or a queue.
#
# close_results_db(): disconnects and shuts down the embedded instance.
# =============================================================================
init_results_db <- function(db_path) {
  dir.create(dirname(db_path), recursive = TRUE, showWarnings = FALSE)
  con <- dbConnect(duckdb::duckdb(), dbdir = db_path)

  if (dbExistsTable(con, "gamm_fitted")) {
    cols <- dbListFields(con, "gamm_fitted")
    if (!all(c("feature_set", "decomposition", "bam_discrete") %in% cols)) {
      dbDisconnect(con, shutdown = TRUE)
      stop("results.duckdb holds a gamm_fitted table from an older version of the GAMM ",
           "stage (no feature_set / decomposition / bam_discrete column). Its ",
           "between-subject p-values came from discrete = TRUE fits and are invalid.\n",
           "Archive it first, e.g. rename\n  ", db_path,
           "\nto results_pre_v3.duckdb, then re-run the screen.")
    }
  }

  dbExecute(con, "
    CREATE TABLE IF NOT EXISTS gamm_fitted (
      fitted_at    VARCHAR,
      feature_set  VARCHAR,
      level        VARCHAR,
      group_value  VARCHAR,
      model_name   VARCHAR,
      metrics      VARCHAR,
      n_metrics    INTEGER,
      decomposition VARCHAR,
      primary_part VARCHAR,
      edf          VARCHAR,
      f_stat       VARCHAR,
      p_value      VARCHAR,
      edf_other    VARCHAR,
      f_other      VARCHAR,
      p_other      VARCHAR,
      aic          DOUBLE,
      bic          DOUBLE,
      dev_expl     DOUBLE,
      r_sq         DOUBLE,
      n_obs        INTEGER,
      n_subjects   INTEGER,
      bam_discrete BOOLEAN,
      rds_path     VARCHAR,
      PRIMARY KEY (feature_set, decomposition, level, group_value, model_name)
    )
  ")
  con
}

write_result_row <- function(con, result_row) {
  if (is.null(result_row)) return(invisible(NULL))

  dbExecute(con,
    "DELETE FROM gamm_fitted
     WHERE feature_set = ? AND decomposition = ? AND level = ? AND group_value = ?
       AND model_name = ?",
    params = list(result_row$feature_set, result_row$decomposition, result_row$level,
                  result_row$group_value, result_row$model_name)
  )
  dbAppendTable(con, "gamm_fitted", as.data.frame(result_row))
  invisible(NULL)
}

close_results_db <- function(con) {
  dbDisconnect(con, shutdown = TRUE)
}