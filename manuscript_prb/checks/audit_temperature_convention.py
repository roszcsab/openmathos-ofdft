#!/usr/bin/env python3
"""Read-only audit of the archived BLPS temperature/entropy convention.

This script loads archived arrays and recomputes algebraic identities only.  It
never imports a KS/OF-DFT solver, runs a calculation, or writes inside the
repository.  By default it writes evidence beside this script in the member
directory.  Usage from the member directory:

    python3 audit_temperature_convention.py --repo-root ../../.. \
        --output temperature_convention_evidence.json
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np

HA_TO_MEV = 27211.386245988  # Frozen runner conversion, used for reporting only.
REQUIRED_NPZ_FIELDS = {
    "base_system_name", "kind", "n_atoms", "N_elec", "E_total", "T_s",
    "E_loc", "E_H", "E_xc", "E_ewald", "evals", "occs", "kweights",
    "kinetic_bands_Ha", "entropy_kB", "TS_Ha", "free_energy_Ha",
    "fixed_occupations", "smearing_Ha", "fixed_occ_gap_Ha", "mu",
    "converged", "scf_converged", "davidson_converged", "kmesh",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def scalar(data: Any, key: str) -> Any:
    value = data[key]
    return value.item() if np.ndim(value) == 0 else value


def walk_key(value: Any, target: str, path: str = "") -> list[dict[str, Any]]:
    found: list[dict[str, Any]] = []
    if isinstance(value, dict):
        for key, item in value.items():
            child = f"{path}.{key}" if path else key
            if key == target:
                found.append({"path": child, "value": item})
            found.extend(walk_key(item, target, child))
    elif isinstance(value, list):
        for index, item in enumerate(value):
            found.extend(walk_key(item, target, f"{path}[{index}]"))
    return found


def main() -> int:
    script_parents = Path(__file__).resolve().parents
    default_root = next(
        (parent for parent in script_parents
         if (parent / "reference_data_blps/manifest.json").is_file()
         and (parent / "manuscript_prb").is_dir()),
        script_parents[3],
    )
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=default_root)
    parser.add_argument(
        "--output", type=Path,
        default=Path(__file__).resolve().with_name("temperature_convention_evidence.json"),
    )
    args = parser.parse_args()
    root = args.repo_root.resolve()
    ref = root / "reference_data_blps"
    manifest_path = ref / "manifest.json"
    results_path = root / "external_validation_blps/results_blps.json"
    runner_path = root / "external_validation_blps/run_blps_validation.py"
    manifest = json.loads(manifest_path.read_text())
    results = json.loads(results_path.read_text())
    runner_text = runner_path.read_text()

    checks: list[dict[str, Any]] = []

    def check(name: str, passed: bool, detail: Any = None) -> None:
        checks.append({"name": name, "passed": bool(passed), "detail": detail})

    # Verify every payload hash named by the frozen manifest, not only the NPZs.
    hash_rows = []
    for rel, expected in sorted(manifest["sha256"].items()):
        path = ref / rel
        actual = sha256(path) if path.is_file() else None
        hash_rows.append({"file": rel, "expected": expected, "actual": actual,
                          "matches": actual == expected})
    check("manifest_payload_hashes", all(row["matches"] for row in hash_rows),
          {"checked": len(hash_rows), "failures": [r["file"] for r in hash_rows if not r["matches"]]})

    records = []
    max_residuals = {
        "energy_decomposition_Ha": 0.0,
        "free_energy_identity_Ha": 0.0,
        "TS_identity_Ha": 0.0,
        "entropy_recompute_kB": 0.0,
        "fermi_occupation_recompute": 0.0,
        "occupation_electron_count": 0.0,
        "orbital_kinetic_Ha": 0.0,
    }
    npz_paths = sorted(ref.glob("*.npz"))
    check("npz_count_36", len(npz_paths) == 36, len(npz_paths))
    for path in npz_paths:
        with np.load(path, allow_pickle=False) as data:
            missing = sorted(REQUIRED_NPZ_FIELDS - set(data.files))
            check(f"required_fields:{path.name}", not missing, missing)
            if missing:
                continue
            occ = np.asarray(data["occs"], dtype=float)
            evals = np.asarray(data["evals"], dtype=float)
            kweights = np.asarray(data["kweights"], dtype=float)
            kinetic = np.asarray(data["kinetic_bands_Ha"], dtype=float)
            sigma = float(scalar(data, "smearing_Ha"))
            fixed = bool(scalar(data, "fixed_occupations"))
            entropy = float(scalar(data, "entropy_kB"))
            ts = float(scalar(data, "TS_Ha"))
            e_total = float(scalar(data, "E_total"))
            free = float(scalar(data, "free_energy_Ha"))
            n_atoms = int(scalar(data, "n_atoms"))
            n_elec = float(scalar(data, "N_elec"))
            mu = float(scalar(data, "mu"))
            components = sum(float(scalar(data, key)) for key in
                             ("T_s", "E_loc", "E_H", "E_xc", "E_ewald"))
            decomposition = e_total - components
            free_identity = free - (e_total - ts)

            # This is the generator's spin-degeneracy-two Fermi--Dirac convention.
            entropy_recomputed = 0.0
            occupation_error = 0.0
            if sigma > 0.0 and not fixed:
                ff = np.clip(occ, 1.0e-300, 1.0 - 1.0e-16)
                entropy_recomputed = float(np.sum(
                    -2.0 * kweights[:, None] *
                    (ff * np.log(ff) + (1.0 - ff) * np.log(1.0 - ff))
                ))
                x = np.clip((evals - mu) / sigma, -80.0, 80.0)
                expected_occ = 1.0 / (1.0 + np.exp(x))
                occupation_error = float(np.max(np.abs(expected_occ - occ)))
            ts_recomputed = sigma * entropy_recomputed if sigma > 0.0 and not fixed else 0.0
            nelec_occ = float(np.sum(2.0 * kweights[:, None] * occ))
            ts_orbital = float(np.sum(2.0 * kweights[:, None] * occ * kinetic))
            residuals = {
                "energy_decomposition_Ha": abs(decomposition),
                "free_energy_identity_Ha": abs(free_identity),
                "TS_identity_Ha": abs(ts - ts_recomputed),
                "entropy_recompute_kB": abs(entropy - entropy_recomputed),
                "fermi_occupation_recompute": occupation_error,
                "occupation_electron_count": abs(nelec_occ - n_elec),
                "orbital_kinetic_Ha": abs(ts_orbital - float(scalar(data, "T_s"))),
            }
            for key, value in residuals.items():
                max_residuals[key] = max(max_residuals[key], value)

            fractional = int(np.count_nonzero((occ > 1.0e-12) & (occ < 1.0 - 1.0e-12)))
            binary = bool(np.all((occ == 0.0) | (occ == 1.0)))
            gap = float(scalar(data, "fixed_occ_gap_Ha"))
            record = {
                "file": path.name,
                "sha256": sha256(path),
                "base_system": str(scalar(data, "base_system_name")),
                "kind": str(scalar(data, "kind")),
                "n_atoms": n_atoms,
                "smearing_Ha": sigma,
                "fixed_occupations": fixed,
                "fractional_occupation_count_above_1e-12": fractional,
                "occupations_exactly_binary": binary,
                "entropy_kB": entropy,
                "TS_Ha": ts,
                "TS_meV_per_atom": ts / n_atoms * HA_TO_MEV,
                "E_total_Ha": e_total,
                "free_energy_Ha": free,
                "E_free_field_present": "E_free" in data.files,
                "fixed_occ_gap_Ha": gap,
                "converged_flag": bool(scalar(data, "converged")),
                "scf_converged_flag": bool(scalar(data, "scf_converged")),
                "davidson_converged_flag": bool(scalar(data, "davidson_converged")),
                "kmesh": np.asarray(data["kmesh"], dtype=int).tolist(),
                "residuals": residuals,
            }
            records.append(record)
            if sigma > 0.0:
                check(f"smeared_occupation_entropy:{path.name}",
                      not fixed and fractional > 0 and entropy > 0.0 and ts > 0.0,
                      {"fractional": fractional, "entropy_kB": entropy, "TS_Ha": ts})
            else:
                check(f"zero_smearing_diamond:{path.name}",
                      record["base_system"] == "Si_diamond" and fixed and binary
                      and entropy == 0.0 and ts == 0.0 and free == e_total and gap > 0.0,
                      {"base": record["base_system"], "fixed": fixed, "binary": binary,
                       "entropy_kB": entropy, "gap_Ha": gap})

    check("energy_decomposition_identities", max_residuals["energy_decomposition_Ha"] <= 5.0e-15,
          max_residuals["energy_decomposition_Ha"])
    check("free_energy_identities", max_residuals["free_energy_identity_Ha"] <= 5.0e-15,
          max_residuals["free_energy_identity_Ha"])
    check("entropy_and_TS_identities",
          max_residuals["entropy_recompute_kB"] <= 5.0e-12
          and max_residuals["TS_identity_Ha"] <= 5.0e-12,
          {k: max_residuals[k] for k in ("entropy_recompute_kB", "TS_identity_Ha")})
    check("fermi_occupation_identities", max_residuals["fermi_occupation_recompute"] <= 1.0e-8,
          max_residuals["fermi_occupation_recompute"])
    check("occupation_electron_counts", max_residuals["occupation_electron_count"] <= 1.0e-8,
          max_residuals["occupation_electron_count"])
    check("orbital_kinetic_identities", max_residuals["orbital_kinetic_Ha"] <= 1.0e-8,
          max_residuals["orbital_kinetic_Ha"])

    smeared = [r for r in records if r["smearing_Ha"] > 0.0]
    zero = [r for r in records if r["smearing_Ha"] == 0.0]
    check("smeared_zero_counts_28_8", len(smeared) == 28 and len(zero) == 8,
          {"smeared": len(smeared), "zero_smearing": len(zero)})
    check("all_zero_smearing_files_are_diamond",
          all(r["base_system"] == "Si_diamond" for r in zero))
    check("all_files_marked_scf_converged", all(r["scf_converged_flag"] for r in records),
          {"note": "Archived flags only; not independent solver or discretization validation."})

    by_base: dict[str, Any] = {}
    for base in sorted({r["base_system"] for r in records}):
        rows = [r for r in records if r["base_system"] == base]
        sigmas = sorted({r["smearing_Ha"] for r in rows})
        by_base[base] = {
            "file_count": len(rows),
            "smearing_values_Ha": sigmas,
            "fixed_occupation_values": sorted({r["fixed_occupations"] for r in rows}),
            "entropy_kB_min_max": [min(r["entropy_kB"] for r in rows), max(r["entropy_kB"] for r in rows)],
            "TS_meV_per_atom_min_max": [min(r["TS_meV_per_atom"] for r in rows), max(r["TS_meV_per_atom"] for r in rows)],
            "minimum_positive_gap_Ha": min((r["fixed_occ_gap_Ha"] for r in rows if r["fixed_occ_gap_Ha"] > 0.0), default=None),
            "has_zero_smearing_counterpart": 0.0 in sigmas,
            "distinct_smearing_count": len(sigmas),
        }
    smeared_bases = sorted({r["base_system"] for r in smeared})
    check("one_smearing_per_smeared_base_system",
          all(by_base[base]["distinct_smearing_count"] == 1 for base in smeared_bases), by_base)
    check("no_zero_smearing_counterpart_for_smeared_base",
          all(not by_base[base]["has_zero_smearing_counterpart"] for base in smeared_bases),
          smeared_bases)

    # EOS JSON uses E_total for its fitted `energies`; E_free is a separate point field.
    eos_records = []
    for path in sorted(ref.glob("*_eos.json")):
        eos = json.loads(path.read_text())
        points = eos["point_files"]
        equilibrium = eos["equilibrium"]
        point_identities = [abs(float(p["E_free"]) - (float(p["E_total"]) - float(p["TS_Ha"]))) for p in points]
        point_identities.append(abs(float(equilibrium["E_free"]) -
                                    (float(equilibrium["E_total"]) - float(equilibrium["TS_Ha"]))))
        total_matches = np.allclose(np.asarray(eos["energies"], dtype=float),
                                    np.asarray([p["E_total"] for p in points], dtype=float),
                                    rtol=0.0, atol=5.0e-15)
        per_atom_matches = np.allclose(np.asarray(eos["energies_Ha_per_atom"], dtype=float),
                                       np.asarray(eos["energies"], dtype=float) / float(eos["n_atoms"]),
                                       rtol=0.0, atol=5.0e-15)
        eos_records.append({
            "file": path.name,
            "sha256": sha256(path),
            "top_level_fit_energy_field": "energies",
            "top_level_energies_equal_point_E_total": bool(total_matches),
            "per_atom_energies_consistent": bool(per_atom_matches),
            "point_field_names": sorted(points[0]),
            "maximum_E_free_identity_residual_Ha": max(point_identities),
            "point_count": len(points),
        })
        check(f"eos_uses_E_total:{path.name}", total_matches and per_atom_matches)
        check(f"eos_E_free_identities:{path.name}", max(point_identities) <= 5.0e-15,
              max(point_identities))

    # The eight system records used by the external runner expose the actual TS scale.
    reference_checks = results["provenance"]["reference_npz_checks"]
    benchmark_bases = set(results["static"]["synth_nl_a"])
    benchmark_rows = []
    for base, row in sorted(reference_checks.items()):
        if base not in benchmark_bases:
            continue
        path = ref / row["file"]
        with np.load(path, allow_pickle=False) as data:
            ts = float(scalar(data, "TS_Ha"))
            nat = int(scalar(data, "n_atoms"))
            benchmark_rows.append({
                "base_system": base,
                "file": row["file"],
                "smearing_Ha": float(scalar(data, "smearing_Ha")),
                "fixed_occupations": bool(scalar(data, "fixed_occupations")),
                "TS_Ha": ts,
                "TS_meV_per_atom": ts / nat * HA_TO_MEV,
                "E_total_Ha": float(scalar(data, "E_total")),
                "free_energy_Ha": float(scalar(data, "free_energy_Ha")),
                "results_record_matches_npz": bool(
                    math.isclose(float(row["TS_Ha"]), ts, rel_tol=0.0, abs_tol=1.0e-15)
                    and math.isclose(float(row["E_total_Ha"]), float(scalar(data, "E_total")), rel_tol=0.0, abs_tol=1.0e-15)
                    and math.isclose(float(row["free_energy_Ha"]), float(scalar(data, "free_energy_Ha")), rel_tol=0.0, abs_tol=1.0e-15)
                ),
            })
    check("eight_benchmark_reference_records_match", len(benchmark_rows) == 8
          and all(r["results_record_matches_npz"] for r in benchmark_rows))

    # Inspect executed OF output metadata and the run_scf source, without executing it.
    scf_rows = [row for functional in results["scf"].values() for row in functional.values() if isinstance(row, dict)]
    entropy_tokens = ("entropy", "smearing", "free_energy", "temperature", "ts_ha")
    of_entropy_keys = sorted({key for row in scf_rows for key in row
                              if key.lower() == "ts_ha" or
                              any(token in key.lower() for token in entropy_tokens[:-1])})
    tree = ast.parse(runner_text)
    run_scf_node = next(node for node in ast.walk(tree)
                        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name == "run_scf")
    run_scf_source = ast.get_source_segment(runner_text, run_scf_node) or ""
    run_scf_tokens = {
        token: len(re.findall(r"(?<![A-Za-z0-9_])" + re.escape(token) + r"(?![A-Za-z0-9_])",
                              run_scf_source, flags=re.IGNORECASE))
        for token in entropy_tokens
    }
    exact_of_energy_expression = "e_total = float(ts + eloc + eh + exc + ewald)" in run_scf_source
    check("of_scf_has_no_entropy_or_smearing_output_fields", not of_entropy_keys,
          {"records": len(scf_rows), "fields": of_entropy_keys})
    check("of_scf_energy_expr_has_no_entropy_term", exact_of_energy_expression
          and all(run_scf_tokens[token] == 0 for token in ("entropy", "free_energy", "temperature", "ts_ha")),
          {"exact_expression_present": exact_of_energy_expression, "token_counts": run_scf_tokens})

    stable_labels = walk_key(results, "stable_phase_at_0K")
    phase_reference = results["phase_ordering"]["reference"]
    check("stable_phase_at_0K_labels_quarantined",
          len(stable_labels) >= 2
          and phase_reference["Si_betaSn_minus_diamond"]["smearing_Ha"] == [0.0, 0.01],
          {"label_occurrences": stable_labels, "phase_reference": phase_reference,
           "reason": "The Si label mixes zero- and finite-smearing internal/free energies; it is not a validated common-zero-T phase certificate."})

    stale_claims = []
    for rel in ("external_validation_blps/build_blps_report.py",
                "external_validation_blps/REPORT_BLPS_EXTERNAL.md"):
        path = root / rel
        if not path.is_file():
            continue
        for number, line in enumerate(path.read_text().splitlines(), 1):
            if "0 K" in line or "0K" in line:
                stale_claims.append({"file": rel, "line": number, "text": line.strip(),
                                     "file_sha256": sha256(path)})

    diamond_rows = [r for r in records if r["base_system"] == "Si_diamond"]
    diamond_subset_supported = bool(diamond_rows) and all(
        r["smearing_Ha"] == 0.0 and r["fixed_occupations"]
        and r["occupations_exactly_binary"] and r["entropy_kB"] == 0.0
        and r["TS_Ha"] == 0.0 and r["fixed_occ_gap_Ha"] > 0.0
        and r["scf_converged_flag"] for r in diamond_rows
    )
    decision = {
        "archive_only_matched_ensemble_alignment_feasible": False,
        "archive_only_dataset_width_converged_zero_T_study_feasible": False,
        "archive_only_zero_T_extrapolation_for_smeared_systems_feasible": False,
        "diamond_zero_smearing_fixed_occupation_subset_description_supported": diamond_subset_supported,
        "diamond_subset_is_discretization_converged_zero_T_certificate": False,
        "reasons": [
            "Twenty-eight NPZs use one nonzero Fermi-Dirac smearing and have fractional occupations and nonzero entropy; the executed OF SCF records have no entropy/smearing fields and run_scf forms E_total without TS.",
            "Stored free_energy_Ha (NPZ) / E_free (EOS point JSON) satisfies F=E-TS, but substituting it does not supply a finite-temperature OF kinetic functional, entropy, or minimized finite-T OF density.",
            "Each smeared base system has only one smearing value and no zero-smearing counterpart; volumes are not a temperature series, so no zero-T extrapolation or self-consistent zero-T density can be recovered.",
            "Eight diamond-Si NPZs support only a zero-smearing, fixed-integer-occupation, archived-SCF-flag subset statement with positive stored gaps. Grid/k-mesh/band convergence and independent solver validation are absent.",
            "A same-T comparison could in principle be developed with a new finite-T OF kinetic/entropy treatment and new OF minimizations using existing finite-T KS references, but no such treatment or outputs are archived; that is not an archive-only relabeling.",
        ],
    }

    failed = [c for c in checks if not c["passed"]]
    evidence = {
        "schema": "blps-temperature-entropy-audit-1.0",
        "scope": "Read-only algebraic/metadata audit; no KS or OF-DFT calculation executed.",
        "repo_root": str(root),
        "input_sha256": {
            "reference_data_blps/manifest.json": sha256(manifest_path),
            "reference_data_blps/README.md": sha256(ref / "README.md"),
            "external_validation_blps/results_blps.json": sha256(results_path),
            "external_validation_blps/run_blps_validation.py": sha256(runner_path),
            "reference_generator_scripts/generate_blps_ks_references.py": sha256(root / "reference_generator_scripts/generate_blps_ks_references.py"),
        },
        "field_conventions": {
            "npz_internal_energy": "E_total",
            "npz_free_energy": "free_energy_Ha",
            "npz_E_free_present_in_any_file": any(r["E_free_field_present"] for r in records),
            "eos_point_internal_energy": "E_total",
            "eos_point_free_energy": "E_free",
            "entropy": "entropy_kB (dimensionless S in atomic units)",
            "entropy_energy": "TS_Ha = smearing_Ha * entropy_kB for smeared files",
            "occupation_convention": "occs are per-spin f in [0,1], with explicit spin degeneracy two in electron/kinetic sums",
            "smearing_temperature_convention": "Fermi function uses (evals-mu)/smearing_Ha and TS=smearing_Ha*S, hence k_B T=smearing_Ha in atomic units",
        },
        "counts": {"npz": len(records), "smeared_npz": len(smeared), "zero_smearing_npz": len(zero),
                   "base_systems": len(by_base), "smeared_base_systems": smeared_bases,
                   "benchmark_base_systems": len(benchmark_rows), "of_scf_records": len(scf_rows)},
        "maximum_absolute_residuals": max_residuals,
        "by_base_system": by_base,
        "benchmark_reference_rows": benchmark_rows,
        "eos_records": eos_records,
        "npz_records": records,
        "manifest_payload_hashes": hash_rows,
        "of_execution_evidence": {"entropy_related_output_keys": of_entropy_keys,
                                  "run_scf_token_counts": run_scf_tokens,
                                  "exact_energy_expression_present": exact_of_energy_expression},
        "stable_phase_at_0K_occurrences": stable_labels,
        "stale_zero_K_claims_outside_manuscript": stale_claims,
        "decision": decision,
        "checks": checks,
        "failed_checks": failed,
        "all_checks_passed": not failed,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(evidence, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "output": str(args.output), "all_checks_passed": not failed,
        "check_count": len(checks), "failed_checks": failed,
        "counts": evidence["counts"], "maximum_absolute_residuals": max_residuals,
        "decision": decision,
        "benchmark_TS_meV_per_atom": {r["base_system"]: r["TS_meV_per_atom"] for r in benchmark_rows},
        "stable_phase_at_0K_occurrences": len(stable_labels),
        "stale_zero_K_claims": [{"file": r["file"], "line": r["line"]} for r in stale_claims],
    }, indent=2))
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
