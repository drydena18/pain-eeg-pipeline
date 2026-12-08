#!/usr/bin/env python3
"""fix_laser_cr.py - laser smooths as cubic regression splines (Dec 2026).
Usage: python3 fix_laser_cr.py ~/Documents/GitHub/pain-alpha-dynamics
Run AFTER fix_laser_design_term.py. Writes nothing unless both edits match."""
import sys
from pathlib import Path
if len(sys.argv) != 2: sys.exit(__doc__)
root = Path(sys.argv[1]).expanduser()
EDITS = [("R/gamm/helpers/gamm_combo_core.R", "laser_formula_terms(): cr basis", '# Laser terms for the base formula (those with variance in df)\nlaser_formula_terms <- function(df, k_max = 10) {\n  out <- character(0)\n  for (v in LASER_TERMS) {\n    if (isTRUE(stats::sd(df[[v]], na.rm = TRUE) > 0))\n      out <- c(out, smooth_or_linear(v, df[[v]], k_max = k_max))\n  }\n  out\n}\n', '# Laser terms for the base formula (those with variance in df), as cubic\n# regression splines. The laser columns have few distinct values (9-15) and\n# a spike at 0 (every calibrated trial has laser_power_within_z = 0); the\n# default thin-plate basis was numerically unstable on that ("S[[1]] matrix\n# is not +ve definite", Dec 2026). cr places its knots at the observed values.\nlaser_smooth <- function(v, x, k_max = 10, k_min = 3) {\n  if (length(unique(na.omit(x))) < k_min) return(v)\n  sprintf(\'s(%s, bs = "cr", k = %d)\', v, as.integer(safe_k(x, k_max = k_max, k_min = k_min)))\n}\nlaser_formula_terms <- function(df, k_max = 10) {\n  out <- character(0)\n  for (v in LASER_TERMS) {\n    if (isTRUE(stats::sd(df[[v]], na.rm = TRUE) > 0))\n      out <- c(out, laser_smooth(v, df[[v]], k_max = k_max))\n  }\n  out\n}\n'),
         ("R/robustness/helpers/robustness_helpers.R", "refit_formula(): keep cr basis", '    if (fn == "s" && length(vars) == 1) {\n      out <- c(out, smooth_or_linear(vars, data[[vars]], k_max = k_max))\n      next\n    }', '    if (fn == "s" && length(vars) == 1) {\n      sm <- smooth_or_linear(vars, data[[vars]], k_max = k_max)\n      # keep the cubic regression spline basis of the laser terms\n      if (grepl("bs\\\\s*=\\\\s*[\'\\"]cr[\'\\"]", l) && startsWith(sm, "s("))\n        sm <- sub("\\\\)$", ", bs = \\"cr\\")", sm)\n      out <- c(out, sm)\n      next\n    }')]
texts, todo, bad = {}, [], []
for rel, name, old, new in EDITS:
    t = texts.setdefault(rel, (root / rel).read_text(encoding="utf-8"))
    if new in t: print("  already applied ", rel, name); continue
    if t.count(old) != 1: bad.append(f"{rel}: {name}"); continue
    todo.append((rel, name, old, new))
if bad: sys.exit("NOT APPLIED - not found: " + "; ".join(bad))
for rel, name, old, new in todo:
    texts[rel] = texts[rel].replace(old, new, 1); print("  applied         ", rel, name)
for rel in {x[0] for x in todo}: (root / rel).write_text(texts[rel], encoding="utf-8")