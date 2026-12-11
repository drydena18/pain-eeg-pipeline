#!/usr/bin/env python3
"""
set_hemisphere_clusters.py - name the S1 clusters by hemisphere in every config.

Rewrites spectral.clusters in config/exp*.json so the spectral stage writes
S1_left / S1_right (anatomical) instead of S1_contra / S1_ipsi (relative to a
single per-experiment stim_side). Contra / ipsi are then assigned per trial in
the R merge from R/analysis/behavioural_analysis/stim_laterality.csv, which is
needed because 95ByBP stimulates both hands (trials 1-40 left, 41-80 right).

What it writes (inside "spectral", after "phase" if the block is new):

    "clusters": {
      "enabled": true,
      "min_channels": <kept, default 2>,
      "lateral": {},
      "fixed": {
        "S1_left":   ["C3", "CP1", "CP5"],
        "S1_right":  ["C4", "CP2", "CP6"],
        "SM_furman": ["C3", "Cz", "C4"]
      }
    }

Other keys already in the block are kept; "stim_side" is removed from it. An
"exp.stim_side" key is reported, not changed. "spectral.units" is changed
only with --units.

Usage (repo root):
    python tools/set_hemisphere_clusters.py --dry-run
    python tools/set_hemisphere_clusters.py              # original kept as exp*.json.hemi.bak
    python tools/set_hemisphere_clusters.py --units clusters   # also set spectral.units
    python tools/set_hemisphere_clusters.py --config-dir config --pattern "exp0[16].json"
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import shutil
import sys

S1_LEFT = ["C3", "CP1", "CP5"]
S1_RIGHT = ["C4", "CP2", "CP6"]
SM_FURMAN = ["C3", "Cz", "C4"]


def build_block(old: dict | None) -> dict:
    old = dict(old or {})
    old.pop("stim_side", None)
    new = {
        "enabled": old.pop("enabled", True),
        "min_channels": old.pop("min_channels", 2),
        "lateral": {},
        "fixed": {"S1_left": S1_LEFT, "S1_right": S1_RIGHT, "SM_furman": SM_FURMAN},
    }
    old.pop("lateral", None)
    old_fixed = old.pop("fixed", None) or {}
    # Keep any extra fixed clusters the user added (other than the old names).
    for k, v in old_fixed.items():
        if k not in new["fixed"] and k not in ("S1_contra", "S1_ipsi"):
            new["fixed"][k] = v
    new.update(old)  # any other keys, unchanged
    return new


def insert_after(d: dict, after: str, key: str, value) -> dict:
    if after not in d:
        d[key] = value
        return d
    out = {}
    for k, v in d.items():
        out[k] = v
        if k == after:
            out[key] = value
    return out


def process(path: str, dry_run: bool, units: str | None = None) -> str:
    with open(path, encoding="utf-8") as fh:
        cfg = json.load(fh)
    if "spectral" not in cfg or not isinstance(cfg["spectral"], dict):
        return f"SKIP  {path}: no \"spectral\" section"

    spec = cfg["spectral"]
    had = "clusters" in spec
    block = build_block(spec.get("clusters"))
    if had:
        spec["clusters"] = block
    else:
        cfg["spectral"] = insert_after(spec, "phase", "clusters", block)

    if units is not None:
        cfg["spectral"]["units"] = units
    notes = []
    if isinstance(cfg.get("exp"), dict) and "stim_side" in cfg["exp"]:
        notes.append(f'exp.stim_side = "{cfg["exp"]["stim_side"]}" left in place (no effect with empty lateral)')

    status = ("update" if had else "insert") + " spectral.clusters" + (f" + units={units}" if units else "")
    if not dry_run:
        bak = path + ".hemi.bak"
        if not os.path.exists(bak):   # first run only: never overwrite the original
            shutil.copy2(path, bak)
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(cfg, fh, indent=2, ensure_ascii=False)
            fh.write("\n")
    return f"{'DRY ' if dry_run else ''}{status:28s} {path}" + "".join(f"\n      note: {n}" for n in notes)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config-dir", default="config")
    ap.add_argument("--pattern", default="exp*.json")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--units", choices=["clusters", "electrodes", "all"], default=None,
                    help="also set spectral.units (clusters = fast cluster-only run)")
    a = ap.parse_args()

    paths = sorted(glob.glob(os.path.join(a.config_dir, a.pattern)))
    paths = [p for p in paths if p.endswith(".json")]
    if not paths:
        print(f"No files match {os.path.join(a.config_dir, a.pattern)}", file=sys.stderr)
        return 1
    for p in paths:
        try:
            print(process(p, a.dry_run, a.units))
        except (OSError, json.JSONDecodeError) as e:
            print(f"ERROR {p}: {e}", file=sys.stderr)
            return 1
    if not a.dry_run:
        print("\nRe-run spectral, then check sub-XXX_cluster_qc.csv lists S1_left / S1_right with n_found = 3\n"
              "and no S1_contra / S1_ipsi.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
