#!/usr/bin/env python3
"""Read-only verification of the VSP retirement evidence and integrated prose."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

FAILED = {
    "numeric_full_field_22Bohr_additivity_failure",
    "numeric_midplane_ell_growth_under_refinement",
}
STATUS = "RETIRED_AS_CURRENT_EVIDENCE__VALUES_QUARANTINED"
SCRIPT_REL = Path("round5_closing/worker1_vsp/verify_vsp_r5.py")
ARCHIVE_REL = Path("round5_closing/worker1_vsp/vsp_verification.json")
QUARANTINED_TOKENS = [
    "0.0781814415", "0.2067551451", "0.2096659052", "0.2096616850",
    "0.2096616909", "0.0503922621", "0.0533030221", "30.2909780",
    "47.7885723", "77.4298548", "30.291", "47.789", "77.430",
    "289.327", "265.689", "0.2098295759", "0.2097454641",
    "0.0534666930", "0.0533825812", "10.884",
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load(path: Path):
    return json.loads(path.read_text())


def failed_checks(payload: dict) -> set[str]:
    return {r.get("name") for r in payload.get("results", []) if r.get("status") != "PASS"}


def find_repo(evidence: Path) -> Path:
    for parent in evidence.resolve().parents:
        if (parent / SCRIPT_REL).is_file() and (parent / "verifier/operators.py").is_file():
            return parent
    raise RuntimeError("repository root not found; pass --repo")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path)
    parser.add_argument("--evidence", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--skip-manuscript", action="store_true")
    args = parser.parse_args()
    evidence = args.evidence.resolve()
    repo = (args.repo or find_repo(evidence)).resolve()
    checks = []

    def check(name: str, ok: bool, detail=""):
        checks.append({"name": name, "passed": bool(ok), "detail": str(detail)})

    q = load(evidence / "quarantine.json")
    controls = load(evidence / "operator_controls.json")
    current = load(evidence / "current/vsp_verification.json")
    repeat = load(evidence / "current_repeat/vsp_verification.json")
    v2 = load(evidence / "v2_control/vsp_verification.json")
    archive_path = repo / ARCHIVE_REL
    script_path = repo / SCRIPT_REL
    archive = load(archive_path)

    check("quarantine_status", q.get("status") == STATUS, q.get("status"))
    check("archive_not_valid_current_evidence",
          q.get("archived_13_of_13_valid_current_evidence") is False)
    check("failed_check_ids", set(q.get("failed_check_ids", [])) == FAILED)
    check("archive_hash", sha256(archive_path) == q["archived_record"]["sha256"] ==
          "d5bb2f398968ee8415347dec34c368fb465ac73f82ceb405b9d794cacb8c8229")
    check("script_hash", sha256(script_path) == q["script_record"]["sha256"] ==
          "57af4bfa86aa1177c5e4cf525401c8ece87853c06d9d52e1668b70c50f938f54")
    check("archived_record_is_13_of_13",
          archive.get("checks_passed") == archive.get("checks_total") == 13 and
          archive.get("all_passed") is True, "historical record only")
    check("current_is_11_of_13_with_exact_failures",
          current.get("checks_passed") == 11 and current.get("checks_total") == 13 and
          current.get("all_passed") is False and failed_checks(current) == FAILED,
          sorted(failed_checks(current)))
    check("current_hash_matches_record",
          sha256(evidence / "current/vsp_verification.json") == q["current_record"]["sha256"])
    check("current_repeat_byte_identical",
          (evidence / "current/vsp_verification.json").read_bytes() ==
          (evidence / "current_repeat/vsp_verification.json").read_bytes())
    check("v2_control_byte_identical_to_archive",
          (evidence / "v2_control/vsp_verification.json").read_bytes() == archive_path.read_bytes())
    check("v2_control_13_of_13",
          v2.get("checks_passed") == v2.get("checks_total") == 13 and v2.get("all_passed") is True)
    check("frozen_hashes_unchanged", all(
        (repo / rel).is_file() and sha256(repo / rel) == record["sha256"]
        for rel, record in q["frozen_input_hashes"].items()))

    expected = {
        "archived_v2_control": (0, 13, set()),
        "current_default_c": (1, 11, FAILED),
        "current_default_c_repeat": (1, 11, FAILED),
        "current_python_fallback": (1, 11, FAILED),
        "hybrid_v2scalar_currentfield": (1, 11, FAILED),
        "hybrid_currentscalar_v2field": (1, 12,
            {"numeric_full_field_22Bohr_additivity_failure"}),
    }
    actual = {c["name"]: c for c in controls["controls"]}
    check("operator_control_inventory", set(actual) == set(expected), sorted(actual))
    for name, (exit_code, passed, failures) in expected.items():
        c = actual.get(name, {})
        check(f"control:{name}", c.get("exit_code") == exit_code and
              c.get("checks_passed") == passed and set(c.get("failed_checks", [])) == failures,
              {k: c.get(k) for k in ("exit_code", "checks_passed", "failed_checks")})
        output = evidence / Path(c.get("output", {}).get("path", "")).name
        # Locate by the recorded relative path below checks/vsp_quarantine/.
        recorded = c.get("output", {}).get("path", "")
        marker = "manuscript_prb/checks/vsp_quarantine/"
        relative = recorded.split(marker, 1)[1] if marker in recorded else ""
        output = evidence / relative
        check(f"control_output_hash:{name}", bool(relative) and output.is_file() and
              sha256(output) == c["output"]["sha256"], relative)

    if not args.skip_manuscript:
        primary = [repo / "manuscript_prb/main.tex",
                   *sorted((repo / "manuscript_prb/sections").glob("*.tex")),
                   *sorted((repo / "manuscript_prb/tables").glob("*.tex"))]
        texts = {p: p.read_text() for p in primary}
        for rel in ("main.tex", "sections/appendix_repro.tex", "sections/obstructions.tex",
                    "sections/limitations.tex", "sections/conclusions.tex"):
            text = texts[repo / "manuscript_prb" / rel]
            check(f"retired_language:{rel}", "retired" in text.lower())
        main = texts[repo / "manuscript_prb/main.tex"]
        appendix = texts[repo / "manuscript_prb/sections/appendix_repro.tex"]
        check("current_11_of_13_in_main_and_appendix", "11/13" in main and "11/13" in appendix)
        check("failed_ids_in_appendix", all(name.replace("_", "\\_") in appendix for name in FAILED))
        unretired = [f"{p.relative_to(repo)}:{i}" for p, text in texts.items()
                     for i, line in enumerate(text.splitlines(), 1)
                     if "13/13" in line and "retired" not in line.lower()]
        check("no_unretired_13_of_13_in_primary_tex", not unretired, unretired)
        hits = [f"{p.relative_to(repo)}:{i}:{token}" for p, text in texts.items()
                for i, line in enumerate(text.splitlines(), 1)
                for token in QUARANTINED_TOKENS if token in line]
        check("no_quarantined_values_in_primary_tex", not hits, hits)
        readme = (repo / "manuscript_prb/README.md").read_text()
        check("readme_retirement_and_evidence_path",
              "retired" in readme.lower() and "checks/vsp_quarantine/" in readme)
        audit = (repo / "manuscript_prb/audit_manuscript.py").read_text()
        check("audit_uses_quarantine_not_archive_pass",
              "quarantine:round5_vsp_archive" in audit and
              "quarantine:fresh_round5_vsp_current" in audit and
              "certificate:round5_vsp_record" not in audit and '"13/13 PASS"' not in audit)
        style = (repo / "manuscript_prb/check_journal_style.py").read_text()
        check("style_gate_present", "vsp_archive_formally_retired" in style)

    failures = [c for c in checks if not c["passed"]]
    print(json.dumps({"all_passed": not failures, "check_count": len(checks),
                      "failure_count": len(failures), "failures": failures,
                      "checks": checks}, indent=2))
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
