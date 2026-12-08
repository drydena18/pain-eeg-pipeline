#!/usr/bin/env python3
"""fix_laser_design_term.py - drop the laser_design main effect (Dec 2026).
Usage: python3 fix_laser_design_term.py ~/Documents/GitHub/pain-alpha-dynamics"""
import sys
from pathlib import Path
if len(sys.argv) != 2: sys.exit(__doc__)
p = Path(sys.argv[1]).expanduser() / "R/gamm/helpers/gamm_combo_core.R"
t = p.read_text(encoding="utf-8")
OLD_L = '  if (nlevels(droplevels(df$laser_design)) > 1L) out <- c(out, "laser_design")\n'
OLD_C = "#   + s(laser_between_fix_z)    person's mean energy, fixed designs\n#   + laser_design              design main effect\n# laser_between_<cal|fix>_z holds the between part for rows of that design\n# and 0 elsewhere; the design main effect absorbs the constant this gives\n# the other design's rows. Masked columns (rather than s(.., by = design))\n# let smooth_or_linear() fall back to a linear term when a design has fewer\n# than 3 distinct person means. Terms without variance are left out."
NEW_C = '#   + s(laser_between_fix_z)    person\'s mean energy, fixed designs\n# laser_between_<cal|fix>_z holds the between part for rows of that design\n# and 0 elsewhere; the experiment random effect absorbs the constant this\n# gives the other design\'s rows (design is a property of the experiment).\n# No laser_design main effect: calibrated rows all have\n# laser_power_within_z = 0 and fixed rows never do, so s(laser_power_within_z)\n# already separates the designs, and a design factor on top made the model\n# unidentifiable ("S[[1]] matrix is not +ve definite", Dec 2026).\n# Masked columns (rather than s(.., by = design)) let smooth_or_linear()\n# fall back to a linear term when a design has fewer than 3 distinct person\n# means. Terms without variance are left out.'
if OLD_L not in t and NEW_C in t: sys.exit("already applied")
missing = [n for n, s in (("code line", OLD_L), ("comment", OLD_C)) if t.count(s) != 1]
if missing: sys.exit("NOT APPLIED - not found in " + str(p) + ": " + ", ".join(missing))
p.write_text(t.replace(OLD_L, "").replace(OLD_C, NEW_C), encoding="utf-8")
print("applied: laser_design main effect removed from laser_formula_terms()")