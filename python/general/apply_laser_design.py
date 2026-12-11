#!/usr/bin/env python3
"""
apply_laser_design.py - laser power within/between split by stimulus design (V4, Dec 2026)

Usage (from anywhere):
    python3 apply_laser_design.py ~/Documents/GitHub/pain-alpha-dynamics

Exact find/replace edits in 6 files. All-or-nothing: every edit is checked
first; if any snippet is not found exactly once (your copy differs from the
one the patch was written against), nothing is written and the mismatches
are listed so you can apply those by hand. Edits already applied are skipped.
Review afterwards with `git diff`.
"""
import sys
from pathlib import Path

BLOCK = """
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
#   + laser_design              design main effect
# laser_between_<cal|fix>_z holds the between part for rows of that design
# and 0 elsewhere; the design main effect absorbs the constant this gives
# the other design's rows. Masked columns (rather than s(.., by = design))
# let smooth_or_linear() fall back to a linear term when a design has fewer
# than 3 distinct person means. Terms without variance are left out.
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

# Laser terms for the base formula (those with variance in df)
laser_formula_terms <- function(df, k_max = 10) {
  out <- character(0)
  for (v in LASER_TERMS) {
    if (isTRUE(stats::sd(df[[v]], na.rm = TRUE) > 0))
      out <- c(out, smooth_or_linear(v, df[[v]], k_max = k_max))
  }
  if (nlevels(droplevels(df$laser_design)) > 1L) out <- c(out, "laser_design")
  out
}
"""

EDITS = [
    # ---------------------------------------------------------------- core
    ("R/gamm/helpers/gamm_combo_core.R", "laser helpers after add_between_within()",
     '''  df[[paste0(raw, "_between_z")]] <- b
  df[[paste0(raw, "_within_z")]]  <- df[[metric_z]] - b
  df
}
''',
     '''  df[[paste0(raw, "_between_z")]] <- b
  df[[paste0(raw, "_within_z")]]  <- df[[metric_z]] - b
  df
}
''' + BLOCK),


    ("R/gamm/helpers/gamm_combo_core.R", "fit_gamm_combo(): store laser_spec on the model",
     '''    mod$zscale <- zscale[intersect(raw, names(zscale))]
  }
''',
     '''    mod$zscale <- zscale[intersect(raw, names(zscale))]
  }
  # Experiment -> laser design map, needed to rebuild the laser terms for
  # held-out people (prepare_holdout)
  mod$laser_spec <- laser_spec
'''),

    # -------------------------------------------------------------- screen
    ("R/gamm/helpers/gamm_screen.R", "header: base model",
     '''#   4. Base model: pain_rating ~ s(laser_power_z) + s(trial_index_z) + age_z''',
     '''#   4. Base model: pain_rating ~ <laser terms: within + between by design,
#      see add_laser_terms() in gamm_combo_core.R> + s(trial_index_z) + age_z'''),

    ("R/gamm/helpers/gamm_screen.R", "laser design map + terms after z-scaling",
     '''    zscale <- lapply(c(age = "age", laser_power = "laser_power", trial_index = "trial_index"),
                     function(cn) c(mean = mean(df[[cn]], na.rm = TRUE),
                                    sd = stats::sd(df[[cn]], na.rm = TRUE)))
''',
     '''    zscale <- lapply(c(age = "age", laser_power = "laser_power", trial_index = "trial_index"),
                     function(cn) c(mean = mean(df[[cn]], na.rm = TRUE),
                                    sd = stats::sd(df[[cn]], na.rm = TRUE)))

    # Laser: within / between split by stimulus design (add_laser_terms(),
    # gamm_combo_core.R)
    laser_map  <- laser_design_map(df, cfg$laser_design)
    laser_spec <- list(design_map = laser_map)
    df <- droplevels(add_laser_terms(df, laser_map))
    message("  Laser design: ", paste(sprintf("exp %s = %s", names(laser_map), laser_map),
                                      collapse = ", "))
'''),

    ("R/gamm/helpers/gamm_screen.R", "base formula uses laser terms",
     '''    base_formula <- as.formula(paste(
      "pain_rating ~",
      smooth_or_linear("laser_power_z", df$laser_power_z, k_max = cfg$k_max), "+",
      smooth_or_linear("trial_index_z", df$trial_index_z, k_max = cfg$k_max), "+",
      paste(c(fixed_terms, re_terms), collapse = " + ")
    ))''',
     '''    base_formula <- as.formula(paste(
      "pain_rating ~",
      paste(c(laser_formula_terms(df, k_max = cfg$k_max),
              smooth_or_linear("trial_index_z", df$trial_index_z, k_max = cfg$k_max),
              fixed_terms, re_terms), collapse = " + ")
    ))'''),


    # --------------------------------------------------------- hit helpers
    ("R/gamm/helpers/hit_helpers.R", "marginal_lpmatrix(): average over laser design",
     '''                              marginal_over = c("sex", "sex_o", "cap_size")) {''',
     '''                              marginal_over = c("sex", "sex_o", "cap_size", "laser_design")) {'''),

    ("R/gamm/helpers/hit_helpers.R", "predict_population(): unseen laser design -> NA",
     '''  for (v in c("sex", "sex_o", "cap_size")) {''',
     '''  for (v in c("sex", "sex_o", "cap_size", "laser_design")) {'''),

    ("R/gamm/helpers/hit_helpers.R", "prepare_holdout(): rebuild laser terms",
     '''  # Split: a held-out person's mean comes from their own trials, exactly as
  # for training subjects.''',
     '''  # Laser terms from the design map stored on the model (V4 models). A
  # held-out person's mean energy comes from their own trials.
  if (!is.null(mod$laser_spec)) df <- add_laser_terms(df, mod$laser_spec$design_map)
  # Split: a held-out person's mean comes from their own trials, exactly as
  # for training subjects.'''),

    # ---------------------------------------------------------- robustness
    ("R/robustness/helpers/robustness_helpers.R", "refit_pair(): keep laser_spec",
     '''  m$zscale <- mod$zscale; m$gamm_meta <- mod$gamm_meta''',
     '''  m$zscale <- mod$zscale; m$gamm_meta <- mod$gamm_meta; m$laser_spec <- mod$laser_spec'''),

    ("R/robustness/helpers/robustness_helpers.R", "refit_formula(): drop terms without variance",
     '''    if (fn == "s" && length(vars) == 1) {
      out <- c(out, smooth_or_linear(vars, data[[vars]], k_max = k_max))
      next
    }''',
     '''    # A numeric term with no variance in this subset (e.g. the laser
    # between-person term of a design absent from a LOEO fold) is dropped.
    if (length(vars) == 1 && is.numeric(data[[vars]]) &&
        !isTRUE(stats::sd(data[[vars]], na.rm = TRUE) > 0)) next
    if (fn == "s" && length(vars) == 1) {
      out <- c(out, smooth_or_linear(vars, data[[vars]], k_max = k_max))
      next
    }'''),

    # -------------------------------------------------------------- config
    ("R/gamm/gamm_defaults.R", "laser_design override setting",
     '''    min_trials_grp = 20L, # minimum trials after QC, per ROI or per channel''',
     '''    min_trials_grp = 20L, # minimum trials after QC, per ROI or per channel

    # -- Laser design (add_laser_terms() in helpers/gamm_combo_core.R) ----
    # Laser power enters as a within-person part plus a between-person part
    # for each design: "calibrated" (one intensity per person, set
    # individually) and "fixed" (the same levels for everyone). Detected per
    # experiment from the training data; the screen prints the result.
    # Override if detection is wrong (names = experiment_id), e.g.
    #   laser_design = c("2" = "calibrated"),
    laser_design = NULL,'''),
]

# Pattern-based edits (code that differs between copies). Each pattern must
# match exactly once. `marker` = text that shows the edit is already in.
# required = False: reported but never blocks the other edits.
REGEX_EDITS = [
    dict(rel="R/gamm/helpers/gamm_combo_core.R", name="fit_gamm_combo(): laser_spec argument",
         pattern=r"(fit_gamm_combo\s*<-\s*function\((?:[^()]|\((?:[^()]|\([^()]*\))*\))*?)\)\s*\{",
         repl="\\1,\n                           laser_spec = NULL) {",
         marker="laser_spec = NULL", required=True),
    dict(rel="R/gamm/helpers/gamm_screen.R", name="pass laser_spec to fit_gamm_combo()",
         pattern=r"fit_gamm_combo\(\s*\n",
         repl="fit_gamm_combo(\n        laser_spec   = laser_spec,\n",
         marker="laser_spec   = laser_spec", required=True),
    dict(rel="R/validate/power_analysis.R", name="lmer refit: laser terms",
         pattern=r'fixed <- c\("laser_power_z",',
         repl='fixed <- c("laser_power_within_z", "laser_between_cal_z", "laser_between_fix_z",\n             "laser_power_z",',
         marker="laser_between_cal_z", required=False),
    dict(rel="R/validate/power_analysis.R", name="lmer refit: drop terms without variance",
         pattern=r"(\n(\s*)fixed <- fixed\[fixed %in% names\(df\)\]\n)",
         repl="\\1\\2fixed <- fixed[vapply(fixed, function(v) isTRUE(stats::sd(df[[v]]) > 0), logical(1))]\n",
         marker="isTRUE(stats::sd(df[[v]]) > 0), logical(1))]", required=False),
    dict(rel="R/validate/power_analysis.R", name="lmer refit: laser_design factor",
         pattern=r'for \(v in c\("sex", "cap_size"',
         repl='for (v in c("sex", "cap_size", "laser_design"',
         marker='"cap_size", "laser_design"', required=False),
]


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    root = Path(sys.argv[1]).expanduser()
    texts, plan, problems = {}, [], []
    for rel, name, old, new in EDITS:
        path = root / rel
        if rel not in texts:
            if not path.exists():
                problems.append(f"{rel}: file not found")
                texts[rel] = None
                continue
            texts[rel] = path.read_text(encoding="utf-8")
        t = texts[rel]
        if t is None:
            continue
        if new in t:
            print(f"  already applied  {rel}: {name}")
            continue
        n = t.count(old)
        if n != 1:
            problems.append(f"{rel}: {name} (snippet found {n} times)")
            continue
        plan.append((rel, name, old, new))

    import re
    regex_plan, optional_skipped = [], []
    for e in REGEX_EDITS:
        path = root / e["rel"]
        if e["rel"] not in texts:
            texts[e["rel"]] = path.read_text(encoding="utf-8") if path.exists() else None
        t = texts[e["rel"]]
        msg = None
        if t is None:
            msg = f'{e["rel"]}: file not found'
        elif e["marker"] in t:
            print(f'  already applied  {e["rel"]}: {e["name"]}')
            continue
        else:
            n = len(re.findall(e["pattern"], t))
            if n != 1:
                msg = f'{e["rel"]}: {e["name"]} (pattern found {n} times)'
        if msg:
            (problems if e["required"] else optional_skipped).append(msg)
            continue
        regex_plan.append(e)

    if problems:
        print("\nNOT APPLIED - these edits do not match your files:")
        for p in problems:
            print("  -", p)
        print("\nNothing was written. Apply those edits by hand (see the snippets in this script),")
        print("or send me the current version of the files listed.")
        sys.exit(1)

    for rel, name, old, new in plan:
        texts[rel] = texts[rel].replace(old, new, 1)
        print(f"  applied          {rel}: {name}")
    for e in regex_plan:
        texts[e["rel"]] = re.sub(e["pattern"], lambda m: m.expand(e["repl"]), texts[e["rel"]], count=1)
        print(f'  applied          {e["rel"]}: {e["name"]}')
    for e in optional_skipped:
        print(f"  SKIPPED (optional, apply by hand) {e}")
    for rel in {p[0] for p in plan} | {e["rel"] for e in regex_plan}:
        (root / rel).write_text(texts[rel], encoding="utf-8")
    print(f"\nDone: {len(plan) + len(regex_plan)} edit(s). Review with: git -C {root} diff")


if __name__ == "__main__":
    main()