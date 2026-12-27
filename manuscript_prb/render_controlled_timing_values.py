#!/usr/bin/env python3
"""Fill controlled-timing placeholders in main.tex and sections/results.tex.

Run once, after verify_timing_summary.py is CLEAN, from the repository root:
  python3 -B manuscript_prb/render_controlled_timing_values.py

Only the two prose files are changed. Tables and figures are generated separately
by build_tables_and_figs.py. The script refuses dry, synthetic, partial, or
non-integration-ready records and reports every inserted number.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re

PATTERN = re.compile(r"@@(AGG|SYS)/([^@]+)@@")
FIELDS = {"median": "median_seconds", "min": "min_seconds", "max": "max_seconds"}


def main() -> int:
    default_root = Path(__file__).resolve().parent.parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=default_root)
    parser.add_argument("--summary", type=Path, default=None)
    parser.add_argument("--check-only", action="store_true", help="resolve and print without writing")
    args = parser.parse_args()
    root = args.repo_root.resolve()
    summary_path = args.summary or root / "external_validation_blps/timing_controlled/prb_v1/summary.json"
    data = json.loads(summary_path.read_text())
    if not (data.get("schema") == "blps-controlled-timing-1.0"
            and data.get("protocol_complete") is True
            and data.get("scope") in ("full", "scf_complete5")
            and data.get("scope_coverage") is True
            and data.get("integration_ready") is True
            and data.get("dry_run") is False
            and data.get("synthetic_test_only") is not True
            and data.get("execution", {}).get("measured_rounds") == 3
            and data.get("execution", {}).get("warmups_per_task") == 1):
        raise SystemExit("refusing timing record: run the full controlled protocol and independent verifier first")

    synth = data["aggregates"]["scf"]["synth_nl_a"]["all_8"]["complete"]["median_seconds"]
    w1 = data["aggregates"]["scf"]["w1_coercive_q4_filteredconvex"]["all_8"]["complete"]["median_seconds"]
    lkt = data["aggregates"]["scf"]["lkt"]["all_8"]["complete"]["median_seconds"]
    if not (w1 > synth > lkt):
        raise SystemExit(f"controlled ordering changed (w1={w1}, synth={synth}, lkt={lkt}); "
                         "revise comparative prose instead of inserting values into the old ordering")

    def resolve(match: re.Match) -> str:
        kind = match.group(1)
        parts = match.group(2).split("/")
        if kind == "AGG" and len(parts) == 3:
            functional, group, field = parts
            stats = data["aggregates"]["scf"][functional][group]["complete"]
        elif kind == "SYS" and len(parts) == 4:
            task_kind, functional, system, field = parts
            stats = data["tasks"][task_kind][functional][system]["parent_wall_seconds"]
        else:
            raise KeyError(match.group(0))
        if field not in FIELDS or stats["n"] != 3:
            raise KeyError(f"unavailable controlled timing statistic: {match.group(0)}")
        value = stats[FIELDS[field]]
        print(f"{match.group(0)} -> {value:.2f}")
        return f"{value:.2f}"

    for relative in ("manuscript_prb/main.tex", "manuscript_prb/sections/results.tex"):
        path = root / relative
        old = path.read_text()
        new = PATTERN.sub(resolve, old)
        unresolved = re.findall(r"@@(?:AGG|SYS)/[^@]+@@", new)
        if unresolved:
            raise RuntimeError(f"unresolved timing placeholders in {relative}: {unresolved}")
        if not args.check_only and new != old:
            temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
            temporary.write_text(new)
            temporary.replace(path)
        print(f"{relative}: {'checked' if args.check_only else 'updated'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
