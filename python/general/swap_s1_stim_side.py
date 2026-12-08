#!/usr/bin/env python3
"""
swap_s1_stim_side.py
=============================================================================
Relabel S1_contra <-> S1_ipsi in existing spectral outputs for experiments
whose stimulated hand was not the right hand.

Why this is enough (no spectral rerun needed)
---------------------------------------------
The spectral stage assumed right-hand stimulation for every experiment
(stim_side = "right"), so S1_contra = C3/CP1/CP5 (left hemisphere) and
S1_ipsi = C4/CP2/CP6 (right hemisphere). stim_side only decides which
hemisphere's cluster is NAMED _contra; every value in the cluster rows
(powers, CoG, ratios, ERD floor, p5 thresholds, FOOOF) is computed from that
hemisphere's own electrodes either way. For a left-hand experiment, swapping
the two labels therefore gives exactly what a rerun with stim_side = "left"
would write. Verify once: rerun spectral for one swapped subject with
stim_side = "left" and compare its S1 rows to the swapped file.

What it changes
---------------
For each experiment in SWAP, every per-subject file under
<root>/<exp>/spec/ (recursively) ending in
    _spectral_chan_by_trial.csv
    _spectral_chan_summary.csv
    _cluster_qc.csv
gets every cell that is exactly "S1_contra" or "S1_ipsi" swapped, and a
"stim_side" column (if present) flipped left <-> right. Nothing else in the
file is touched: cells are read and written as text, so numbers keep their
exact formatting.

Safety
------
- Dry run by default: prints what it would do. Add --apply to write.
- Backups: each file is copied to <root>/spec_backup_stimswap/<exp>/... before
  it is changed (skip with --no-backup).
- No double swap: each experiment's spec folder gets
  stim_side_swap_manifest.json listing every swapped file and its SHA-256
  after the swap. A file already in the manifest is skipped. If its contents
  changed since (e.g. spectral was rerun with the corrected config), it is
  skipped with a warning, because it may already be correct.
- Writes go to a temporary file in the same folder, then replace the
  original, so an interrupted run never leaves a half-written CSV.
- Warns about any cell that mentions contra/ipsi without being exactly one
  of the two labels, so nothing similar is missed silently.

Usage
-----
    python3 swap_s1_stim_side.py                 # dry run, all of SWAP
    python3 swap_s1_stim_side.py --apply         # write
    python3 swap_s1_stim_side.py --only 39ByBP   # one experiment
    python3 swap_s1_stim_side.py --root /other/path --apply

Afterwards
----------
Set "stim_side": "left" in the configs of the swapped experiments (so any
future spectral rerun writes the same labels), then rerun the R stages from
merge_core.R.
=============================================================================
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
from datetime import datetime
from pathlib import Path

# -----------------------------------------------------------------------------
# CONFIG
# -----------------------------------------------------------------------------
DEFAULT_ROOT = "/cifs/seminowicz/eegPainDatasets/CNED/da-analysis"
SPEC_SUBDIR = "spec"

# Experiment folder name -> which subjects to swap: "all", or a list of
# subject numbers. Folder names must match the directories under the root.
#   Left hand (swap):  Exp 1, 2, 3, 7, 8
#   Right hand (keep): Exp 4 (30ByANT), Exp 5 (65ByANT)
#   Exp 6 (95ByBP):    both hands - needs trial-level coding, not this script
#   Exp 9 (29ByBP):    has no S1 rows yet; run spectral with stim_side = "left",
#                      then uncomment its entry to swap sub-013 (right hand) back.
SWAP: dict[str, str | list[int]] = {
    "26ByBiosemi": "all",    # Exp 1
    "29ByANT": "all",        # Exp 2
    "39ByBP": "all",         # Exp 3
    "142ByBiosemi": "all",   # Exp 7
    "223ByBP": "all",        # Exp 8
    # "29ByBP": [13],        # Exp 9: only sub-013, after the exp09 spectral run
}

FILE_SUFFIXES = (
    "_spectral_chan_by_trial.csv",
    "_spectral_chan_summary.csv",
    "_cluster_qc.csv",
)
LABEL_SWAP = {"S1_contra": "S1_ipsi", "S1_ipsi": "S1_contra"}
SIDE_FLIP = {"left": "right", "right": "left", "Left": "Right", "Right": "Left",
             "LEFT": "RIGHT", "RIGHT": "LEFT", "L": "R", "R": "L"}
MANIFEST_NAME = "stim_side_swap_manifest.json"
BACKUP_DIRNAME = "spec_backup_stimswap"
SUBJECT_RE = re.compile(r"sub-?0*(\d+)", re.IGNORECASE)
SUSPECT_RE = re.compile(r"contra|ipsi", re.IGNORECASE)

csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def subject_number(path: Path) -> int | None:
    m = SUBJECT_RE.search(path.name)
    return int(m.group(1)) if m else None


def line_terminator(path: Path) -> str:
    with open(path, "rb") as f:
        head = f.read(65536)
    return "\r\n" if b"\r\n" in head else "\n"


def load_manifest(spec_dir: Path) -> dict:
    p = spec_dir / MANIFEST_NAME
    if p.exists():
        with open(p, encoding="utf-8") as f:
            return json.load(f)
    return {}


def save_manifest(spec_dir: Path, manifest: dict) -> None:
    p = spec_dir / MANIFEST_NAME
    fd, tmp = tempfile.mkstemp(dir=spec_dir, prefix=".manifest_", suffix=".tmp")
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=1, sort_keys=True)
    os.replace(tmp, p)


def swap_rows(rows: list[list[str]]) -> tuple[list[list[str]], int, list[str]]:
    """Swap S1 labels in every data cell; flip a stim_side column.
    Returns (new rows, number of cells changed, warnings)."""
    if not rows:
        return rows, 0, ["empty file"]
    header = rows[0]
    side_cols = {i for i, h in enumerate(header) if h.strip().lower() == "stim_side"}
    n_changed, warnings, suspects = 0, [], set()
    out = [header]
    for r_i, row in enumerate(rows[1:], start=2):
        new = list(row)
        for c_i, cell in enumerate(row):
            val = cell.strip()
            if val in LABEL_SWAP:
                new[c_i] = cell.replace(val, LABEL_SWAP[val])
                n_changed += 1
            elif c_i in side_cols and val in SIDE_FLIP:
                new[c_i] = cell.replace(val, SIDE_FLIP[val])
                n_changed += 1
            elif SUSPECT_RE.search(cell) and len(suspects) < 5:
                col = header[c_i] if c_i < len(header) else f"col{c_i + 1}"
                suspects.add(f"row {r_i}, column '{col}': {cell!r}")
        out.append(new)
    if suspects:
        warnings.append("cells mention contra/ipsi but were NOT changed: "
                        + "; ".join(sorted(suspects)))
    return out, n_changed, warnings


def process_file(path: Path, apply: bool, backup_root: Path | None,
                 rel_for_backup: Path) -> tuple[int, list[str]]:
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    new_rows, n_changed, warnings = swap_rows(rows)
    if n_changed == 0:
        warnings.append("no S1_contra / S1_ipsi cells found")
    if apply and n_changed > 0:
        if backup_root is not None:
            dest = backup_root / rel_for_backup
            dest.parent.mkdir(parents=True, exist_ok=True)
            if not dest.exists():          # never overwrite the first backup
                shutil.copy2(path, dest)
        lt = line_terminator(path)
        fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=".swap_", suffix=".tmp")
        try:
            with os.fdopen(fd, "w", newline="", encoding="utf-8") as f:
                csv.writer(f, lineterminator=lt).writerows(new_rows)
            shutil.copymode(path, tmp)
            os.replace(tmp, path)
        except BaseException:
            if os.path.exists(tmp):
                os.remove(tmp)
            raise
    return n_changed, warnings


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[3],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=DEFAULT_ROOT, help=f"analysis root (default {DEFAULT_ROOT})")
    ap.add_argument("--apply", action="store_true", help="write changes (default: dry run)")
    ap.add_argument("--only", nargs="+", metavar="EXP", help="limit to these experiment folders")
    ap.add_argument("--no-backup", action="store_true", help="do not back up files before changing them")
    args = ap.parse_args()

    root = Path(args.root)
    if not root.is_dir():
        print(f"[ERROR] root not found: {root}", file=sys.stderr)
        return 2

    plan = {k: v for k, v in SWAP.items() if not args.only or k in args.only}
    unknown = [e for e in (args.only or []) if e not in SWAP]
    if unknown:
        print(f"[ERROR] not in SWAP: {', '.join(unknown)}", file=sys.stderr)
        return 2

    missing = [e for e in plan if not (root / e / SPEC_SUBDIR).is_dir()]
    if missing:
        avail = sorted(p.name for p in root.iterdir() if p.is_dir())
        print(f"[ERROR] no {SPEC_SUBDIR}/ folder for: {', '.join(missing)}\n"
              f"        folders under {root}: {', '.join(avail)}\n"
              f"        Fix the names in SWAP.", file=sys.stderr)
        return 2

    mode = "APPLY" if args.apply else "DRY RUN (add --apply to write)"
    print(f"== swap_s1_stim_side.py | {mode} | root {root}")
    backup_base = None if args.no_backup else root / BACKUP_DIRNAME
    now = datetime.now().isoformat(timespec="seconds")
    totals = {"swapped": 0, "skipped": 0, "warned": 0}

    for exp, who in plan.items():
        spec_dir = root / exp / SPEC_SUBDIR
        manifest = load_manifest(spec_dir)
        files = sorted(p for p in spec_dir.rglob("*.csv")
                       if p.name.endswith(FILE_SUFFIXES) and not p.name.startswith("."))
        if who != "all":
            wanted = set(who)
            files = [p for p in files if subject_number(p) in wanted]
        counts = {s: sum(p.name.endswith(s) for p in files) for s in FILE_SUFFIXES}
        print(f"\n-- {exp}: {len(files)} file(s) "
              f"({', '.join(f'{n} x *{s}' for s, n in counts.items())})"
              + ("" if who == "all" else f"  [subjects {sorted(who)}]"))
        if not files:
            print("   [WARN] nothing matched")
            totals["warned"] += 1
            continue

        n_sw = n_skip = n_cells = 0
        for p in files:
            rel = p.relative_to(spec_dir).as_posix()
            if rel in manifest:
                if sha256(p) == manifest[rel]["sha256"]:
                    n_skip += 1
                else:
                    print(f"   [WARN] {rel}: changed since it was swapped on "
                          f"{manifest[rel]['swapped_at']} (rerun?) - left alone; "
                          f"remove its manifest entry to swap it again")
                    totals["warned"] += 1
                    n_skip += 1
                continue
            n, warns = process_file(p, args.apply,
                                    None if backup_base is None else backup_base / exp,
                                    Path(SPEC_SUBDIR) / rel)
            for w in warns:
                print(f"   [WARN] {rel}: {w}")
                totals["warned"] += 1
            if n > 0:
                n_sw += 1
                n_cells += n
                if args.apply:
                    manifest[rel] = {"sha256": sha256(p), "swapped_at": now, "cells": n}
        if args.apply and n_sw:
            save_manifest(spec_dir, manifest)
        verb = "swapped" if args.apply else "would swap"
        print(f"   {verb} {n_sw} file(s), {n_cells} cell(s); already done {n_skip}")
        totals["swapped"] += n_sw
        totals["skipped"] += n_skip

        # Other CSVs in spec/ that carry S1 labels are reported, not changed.
        others = []
        for p in spec_dir.rglob("*.csv"):
            if p.name.endswith(FILE_SUFFIXES) or p.name.startswith("."):
                continue
            try:
                with open(p, encoding="utf-8", errors="ignore") as f:
                    if "S1_contra" in f.read(1 << 20):
                        others.append(p.relative_to(spec_dir).as_posix())
            except OSError:
                pass
        if others:
            print(f"   [NOTE] {len(others)} other CSV(s) mention S1_contra and were not "
                  f"changed, e.g. {', '.join(sorted(others)[:3])}")

    print(f"\n== {'Swapped' if args.apply else 'Would swap'} {totals['swapped']} file(s); "
          f"{totals['skipped']} already done; {totals['warned']} warning(s).")
    if args.apply and backup_base is not None and totals["swapped"]:
        print(f"   Backups: {backup_base}")
    if args.apply:
        print("   Next: set \"stim_side\": \"left\" in the swapped experiments' configs, "
              "then rerun from merge_core.R.")
    return 0


if __name__ == "__main__":
    sys.exit(main())