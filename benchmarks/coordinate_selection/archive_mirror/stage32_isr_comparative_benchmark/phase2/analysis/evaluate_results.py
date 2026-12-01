"""Offline prospective result evaluator. Reads records/logs; never invokes QM."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np


OUTPUT = Path(__file__).resolve().parents[1]
ROOT = OUTPUT.parents[1]
EV = 27.211386245988
KCAL = 627.509474


def aligned_difference(reference, geometry):
    centered_reference = reference - reference.mean(axis=0)
    centered_geometry = geometry - geometry.mean(axis=0)
    left, singular, right = np.linalg.svd(centered_geometry.T @ centered_reference)
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(left @ right)
    return centered_geometry @ (left @ correction @ right) - centered_reference


def angle(geometry, atoms):
    first = geometry[atoms[0]] - geometry[atoms[1]]
    last = geometry[atoms[2]] - geometry[atoms[1]]
    return float(np.degrees(np.arccos(np.clip(first @ last / np.linalg.norm(first) / np.linalg.norm(last), -1, 1))))


def torsion(geometry, atoms):
    first, second, third, last = geometry[atoms]
    axis = third - second
    axis /= np.linalg.norm(axis)
    initial = first - second
    final = last - third
    initial -= initial @ axis * axis
    final -= final @ axis * axis
    if min(np.linalg.norm(initial), np.linalg.norm(final)) < 1e-6:
        raise ValueError("Undefined torsion")
    return float(np.degrees(np.arctan2(np.cross(axis, initial) @ final, initial @ final)))


def geometry_failures(model, geometry, prediction, criteria):
    reference = np.array(model["geometry_A"], dtype=float)
    if geometry.shape != reference.shape or not np.isfinite(geometry).all():
        return ["INVALID_GEOMETRY_ARRAY"]
    displacement = aligned_difference(reference, geometry)
    failures = []
    if np.linalg.norm(displacement, axis=1).max() > criteria["max_atom_displacement_A"]:
        failures.append("MAX_DISPLACEMENT")
    radii = {"H": 0.31, "C": 0.76, "O": 0.66}
    bonds = {tuple(pair) for pair in model["reference_bonds_atoms0"]}
    observed_bonds = set()
    for first in range(len(geometry)):
        for second in range(first + 1, len(geometry)):
            length = float(np.linalg.norm(geometry[first] - geometry[second]))
            if length < criteria["minimum_pair_distance_A"]:
                failures.append("SHORT_CONTACT")
            if length <= 1.25 * (radii[model["symbols"][first]] + radii[model["symbols"][second]]):
                observed_bonds.add((first, second))
            if (first, second) in bonds and abs(length - np.linalg.norm(reference[first] - reference[second])) > criteria["max_bond_change_A"]:
                failures.append("BOND_CHANGE")
    if bonds != observed_bonds:
        failures.append("CONNECTIVITY_CHANGE")
    for center in range(len(geometry)):
        neighbors = [index for index in range(len(geometry)) if tuple(sorted((index, center))) in bonds]
        for first_position, first in enumerate(neighbors):
            for last in neighbors[first_position + 1:]:
                if abs(angle(geometry, [first, center, last]) - angle(reference, [first, center, last])) > criteria["max_bond_angle_change_deg"]:
                    failures.append("ANGLE_CHANGE")
    centered = geometry - geometry.mean(axis=0)
    plane_normal = np.linalg.svd(centered)[2][-1]
    if np.sqrt(np.mean((centered @ plane_normal) ** 2)) > criteria["plane_RMS_A"]:
        failures.append("OUT_OF_PLANE")
    if model["torsion_atoms0"] is not None:
        change = (torsion(geometry, model["torsion_atoms0"]) - torsion(reference, model["torsion_atoms0"]) + 180) % 360 - 180
        if abs(change) > criteria["max_defined_torsion_change_deg"]:
            failures.append("CONFORMER_CHANGE")
    if prediction:
        first, second = [int(value) - 1 for value in prediction["atoms_1based"].split(";")]
        if abs(np.linalg.norm(geometry[first] - geometry[second]) - float(prediction["clamp_value_A"])) > criteria["clamp_tolerance_A"]:
            failures.append("CLAMP_NOT_HELD")
    return sorted(set(failures))


def state_failures(state, criteria):
    failures = []
    for key in ("neutral_converged", "cation_converged"):
        if state.get(key) is not True:
            failures.append(key.upper())
    for key, minimum in (("neutral_occupied_overlap", criteria["occupied_overlap_min"]),
                         ("cation_occupied_overlap", criteria["occupied_overlap_min"]),
                         ("hole_overlap", criteria["hole_overlap_min"])):
        value = state.get(key)
        if not isinstance(value, (int, float)) or not np.isfinite(value) or value < minimum or value > 1 + 1e-8:
            failures.append(key.upper())
    if type(state.get("hole_from_homo")) is not int or state["hole_from_homo"] != 0:
        failures.append("WRONG_HOLE")
    spin = state.get("S2_cation")
    if not isinstance(spin, (int, float)) or not np.isfinite(spin) or not 0 <= spin <= criteria["SCF_S2_cation_max"]:
        failures.append("SPIN_STATE")
    return failures


def point_values(point, verify_logs):
    geometry = np.array(point["geometry_A"], dtype=float)
    if geometry.ndim != 2 or geometry.shape[1] != 3 or not np.isfinite(geometry).all():
        raise ValueError("Invalid point geometry")
    energies = [float(point["neutral_E_Eh"]), float(point["cation_E_Eh"])]
    if not np.isfinite(energies).all():
        raise ValueError("Non-finite electronic energy")
    if verify_logs:
        for role, energy in zip(("neutral", "cation"), energies):
            path = (ROOT / point[f"{role}_log"]).resolve()
            path.relative_to(ROOT)
            if hashlib.sha256(path.read_bytes()).hexdigest() != point[f"{role}_sha256"]:
                raise ValueError("Raw log hash mismatch")
            text = path.read_text(errors="replace")
            values = re.findall(r"converged SCF energy = (-?\d+\.\d+)", text)
            raw_coordinates = re.findall(r"\[INPUT\]\s+\d+\s+[A-Z][a-z]?\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+AA", text)
            if not values or abs(float(values[-1]) - energy) > 1e-8:
                raise ValueError("Raw SCF energy mismatch")
            raw_geometry = np.array(raw_coordinates, dtype=float)
            if raw_geometry.shape != geometry.shape or np.max(np.abs(raw_geometry - geometry)) > 1e-8:
                raise ValueError("Neutral/cation geometry mismatch")
    return geometry, energies[0], (energies[1] - energies[0]) * EV


def evaluate_unit(study, spec, record, verify_logs=True):
    output = {"unit_id": spec["unit_id"], "molecule": spec["molecule"], "kind": spec["kind"],
              "candidate_id": spec["candidate_id"], "success": False, "complete": False,
              "outcome": "NOT_RUN", "failures": [], "cost_core_h": None}
    if record is None:
        return output
    try:
        if record["unit_id"] != spec["unit_id"]:
            raise ValueError("Unit identity mismatch")
        wall, threads = float(record["wall_s"]), record["threads"]
        if not np.isfinite(wall) or wall < 0 or type(threads) is not int or threads != study["threads_per_unit"]:
            raise ValueError("Invalid allocation record")
        output["cost_core_h"] = wall * threads / 3600
        scf_count = record.get("n_scf")
        if type(scf_count) is not int or scf_count < 0:
            raise ValueError("Missing/invalid primitive SCF-call count")
        output["n_scf"] = scf_count
        if record["status"] != "DONE":
            output["outcome"] = record["status"]
            output["complete"] = record["status"] in {"SCF_NONCONVERGENCE", "CLAMP_NONCONVERGENCE", "STATE_FAIL", "GEOMETRY_INFEASIBLE"}
            return output
        if record["configuration"] != study["configuration"]:
            raise ValueError("Electronic-property definition or settings mismatch")
        if scf_count < (5 if spec["kind"] == "reference" else 6):
            raise ValueError("Completed unit omits required SCF calls")
        model, criteria = study["models"][spec["molecule"]], study["criteria"]
        if record["symbols"] != model["symbols"]:
            raise ValueError("Atom identity/order mismatch")
        endpoint = record["points"]["endpoint"]
        geometry, neutral_energy, ip = point_values(endpoint, verify_logs)
        failures = state_failures(endpoint["state"], criteria)
        for key in ("neutral_internal_stable", "neutral_external_stable", "cation_internal_stable"):
            if record["stability"].get(key) is not True:
                failures.append(key.upper())
        prediction = next((row for row in study["predictions"] if row["candidate_id"] == spec["candidate_id"]), None)
        if spec["kind"] == "reference":
            if np.max(np.abs(geometry - np.array(model["geometry_A"]))) > 1e-8:
                failures.append("REFERENCE_GEOMETRY")
            if abs(neutral_energy - model["reference_neutral_Eh"]) > criteria["root_energy_tolerance_Eh"] or abs(ip - model["reference_IP_eV"]) > criteria["reference_IP_tolerance_eV"]:
                failures.append("REFERENCE_REPRODUCTION")
            reference_numbers = [record["cation_state_gap_eV"], record["neutral_repeat_energy_difference_Eh"], record["cation_same_root_energy_difference_Eh"]]
            if not np.isfinite(reference_numbers).all():
                raise ValueError("Invalid reference-state diagnostics")
            if record["cation_state_gap_eV"] < criteria["reference_cation_state_gap_min_eV"]:
                failures.append("REFERENCE_STATE_GAP")
            if max(abs(record["neutral_repeat_energy_difference_Eh"]), abs(record["cation_same_root_energy_difference_Eh"])) > criteria["root_energy_tolerance_Eh"]:
                failures.append("REFERENCE_GUESS_DEPENDENCE")
        else:
            failures.extend(geometry_failures(model, geometry, prediction, criteria))
            optimization = record["optimization"]
            if optimization["converged"] is not True or type(optimization["steps"]) is not int or not 1 <= optimization["steps"] <= criteria["geometry_maxsteps"]:
                failures.append("CLAMP_NONCONVERGENCE")
            for key in ("convergence_energy_Eh", "convergence_grms_Eh_bohr", "convergence_gmax_Eh_bohr", "convergence_drms_A", "convergence_dmax_A"):
                if not np.isfinite(optimization[key]) or abs(optimization[key]) > criteria[key]:
                    failures.append("OPTIMIZATION_TOLERANCE")
            for label in ("half", "fresh"):
                point = record["points"][label]
                other_geometry, other_energy, other_ip = point_values(point, verify_logs)
                failures.extend(state_failures(point["state"], criteria))
                expected = (np.array(model["geometry_A"]) + geometry) / 2 if label == "half" else geometry
                if other_geometry.shape != expected.shape or np.max(np.abs(other_geometry - expected)) > 1e-8:
                    failures.append("VERIFICATION_PATH_GEOMETRY")
                if label == "fresh" and (abs(other_energy - neutral_energy) > criteria["root_energy_tolerance_Eh"] or abs(other_ip - ip) > criteria["reference_IP_tolerance_eV"]):
                    failures.append("FRESH_ROOT_MISMATCH")
        deformation = (neutral_energy - model["reference_neutral_Eh"]) * KCAL
        error = ip - model["reference_IP_eV"] - (float(prediction["target_IP_eV"]) if prediction else 0)
        if spec["kind"] != "reference" and deformation < criteria["negative_deformation_floor_kcal"]:
            failures.append("NEGATIVE_DEFORMATION")
        target_ok = spec["kind"] == "reference" or abs(error) <= criteria["target_tolerance_eV"]
        if not target_ok:
            failures.append("TARGET_MISS")
        output.update({"complete": True, "failures": sorted(set(failures)),
                       "success": not failures, "outcome": "SUCCESS" if not failures else "FAIL",
                       "target_error_eV": error, "absolute_target_error_eV": abs(error),
                       "IP_eV": ip, "deformation_kcal": deformation, "geometry_A": geometry.tolist(),
                       "numerically_valid": not [reason for reason in failures if reason != "TARGET_MISS"]})
        if prediction:
            output.update({"target_eV": float(prediction["target_IP_eV"]),
                           "predicted_energy_kcal": float(prediction["harmonic_deformation_kcal"]),
                           "energy_prediction_error_kcal": deformation - float(prediction["harmonic_deformation_kcal"]),
                           "QM_over_harmonic_energy": deformation / float(prediction["harmonic_deformation_kcal"])})
    except (KeyError, ValueError, TypeError, OSError, IndexError, np.linalg.LinAlgError) as exception:
        output.update({"outcome": "INVALID_RECORD", "failures": [str(exception)], "complete": False})
    return output


def summarize(study, results):
    by_unit = {row["unit_id"]: row for row in results}
    by_candidate = {row["candidate_id"]: row for row in results if row["kind"] == "candidate"}
    replicas = []
    for spec in study["units"]:
        if spec["kind"] != "replica":
            continue
        original, repeat = by_candidate[spec["candidate_id"]], by_unit[spec["unit_id"]]
        passed = False
        interpretation = "UNRESOLVED"
        measurement_failures = {"FRESH_ROOT_MISMATCH", "VERIFICATION_PATH_GEOMETRY", "OPTIMIZATION_TOLERANCE"}
        same_resolved_failure = (original["complete"] and repeat["complete"] and not original["success"] and not repeat["success"]
                                 and original["outcome"] == repeat["outcome"]
                                 and original["failures"] == repeat["failures"]
                                 and not (set(original["failures"]) & measurement_failures))
        if (original.get("numerically_valid") and repeat.get("numerically_valid")) or (same_resolved_failure and "geometry_A" in original and "geometry_A" in repeat):
            delta = aligned_difference(np.array(original["geometry_A"]), np.array(repeat["geometry_A"]))
            passed = (abs(original["IP_eV"] - repeat["IP_eV"]) <= study["criteria"]["replica_IP_difference_eV"]
                      and abs(original["deformation_kcal"] - repeat["deformation_kcal"]) <= study["criteria"]["replica_energy_difference_kcal"]
                      and np.sqrt(np.mean(np.sum(delta ** 2, axis=1))) <= study["criteria"]["replica_geometry_RMSD_A"])
            interpretation = "REPRODUCIBLE_OBSERVATION" if original["success"] and repeat["success"] else "REPRODUCIBLE_TARGET_OR_FEASIBILITY_FAILURE"
        elif same_resolved_failure and original["outcome"] in {"SCF_NONCONVERGENCE", "CLAMP_NONCONVERGENCE", "STATE_FAIL", "GEOMETRY_INFEASIBLE"}:
            passed = True
            interpretation = "CONSISTENT_RECORDED_SCIENTIFIC_FAILURE"
        replicas.append({"unit_id": spec["unit_id"], "pass": bool(passed),
                         "interpretation": interpretation,
                         "energy_difference_kcal": abs(original["deformation_kcal"] - repeat["deformation_kcal"]) if "deformation_kcal" in original and "deformation_kcal" in repeat else None})
    methods = {}
    for method in (*study["selectors"], "CHEMISTRY_ALT"):
        selected = []
        for name in study["models"]:
            role = study["alternative_chemistry"][name] if method == "CHEMISTRY_ALT" else study["selectors"][method]
            selected.extend(row["candidate_id"] for row in study["predictions"] if row["molecule"] == name and row["role"] == role)
        successes = sum(by_candidate[candidate]["success"] for candidate in selected)
        cost_known = all(by_candidate[candidate]["cost_core_h"] is not None for candidate in selected)
        cost_known = cost_known and all(row["cost_core_h"] is not None for row in results if row["kind"] == "reference")
        deployment_cost = sum(by_candidate[candidate]["cost_core_h"] or 0 for candidate in selected)
        deployment_cost += sum(row["cost_core_h"] or 0 for row in results if row["kind"] == "reference")
        methods[method] = {"selected_candidate_ids": selected, "successful_selections": successes,
                           "frozen_target_count": 4, "success_fraction": successes / 4,
                           "deployment_replay_core_h_excluding_derivatives_and_benchmark_replicas": deployment_cost if cost_known else None,
                           "replay_core_h_per_success": deployment_cost / successes if successes and cost_known else None}
        methods[method]["per_molecule_success_count_of_two"] = {
            name: sum(by_candidate[candidate]["success"] for candidate in selected if candidate.startswith(name + "_"))
            for name in study["models"]}
        methods[method]["per_sign_success_count_of_two"] = {
            tag: sum(by_candidate[candidate]["success"] for candidate in selected if candidate.endswith("_" + tag))
            for tag in ("m", "p")}
    difference = methods["ISR"]["success_fraction"] - methods["GRADIENT"]["success_fraction"]
    selected_ids = set(methods["ISR"]["selected_candidate_ids"] + methods["GRADIENT"]["selected_candidate_ids"])
    primary_complete = all(by_candidate[candidate]["complete"] for candidate in selected_ids)
    quality = all(row["success"] for row in results if row["kind"] == "reference") and all(row["pass"] for row in replicas)
    verdict = "INCONCLUSIVE_QC_OR_MISSING_DATA"
    if primary_complete and quality:
        verdict = "ISR_HIGHER_PRIMARY_SUCCESS" if difference > 0 else "GRADIENT_HIGHER_PRIMARY_SUCCESS" if difference < 0 else "NO_PRIMARY_SUCCESS_ADVANTAGE"
    energy_cells = []
    for name in study["models"]:
        for target in (-0.025, 0.025):
            group = [row for row in study["predictions"] if row["molecule"] == name and float(row["target_IP_eV"]) == target]
            feasible = [by_candidate[row["candidate_id"]] for row in group if by_candidate[row["candidate_id"]]["success"]]
            oracle_complete = all(by_candidate[row["candidate_id"]]["complete"] for row in group)
            oracle = min((row["deformation_kcal"] for row in feasible), default=None) if oracle_complete else None
            first = by_candidate[next(row["candidate_id"] for row in group if row["role"] == "ISR")]
            second = by_candidate[next(row["candidate_id"] for row in group if row["role"] == "GRADIENT")]
            paired = first["success"] and second["success"]
            paired_delta = first["deformation_kcal"] - second["deformation_kcal"] if paired else None
            normalized_delta = None
            if paired:
                reference_ip = study["models"][name]["reference_IP_eV"]
                normalized_delta = (first["deformation_kcal"] / (first["IP_eV"] - reference_ip) ** 2
                                    - second["deformation_kcal"] / (second["IP_eV"] - reference_ip) ** 2)
            noise = max((row["energy_difference_kcal"] or 0 for row in replicas if row["unit_id"].startswith(name + "_")), default=0)
            resolution = max(study["criteria"]["energy_resolution_floor_kcal"], 2 * noise)
            energy_cells.append({"molecule": name, "target_eV": target, "oracle_complete": oracle_complete,
                                 "best_verified_feasible_energy_kcal": oracle, "successful_candidates": len(feasible),
                                 "ISR_minus_gradient_energy_kcal": paired_delta,
                                 "comparison_resolution_kcal": resolution,
                                 "ordering_conflict_after_attainment_normalization": bool(paired and paired_delta * normalized_delta < 0),
                                 "ISR_regret_kcal": first["deformation_kcal"] - oracle if first["success"] and oracle is not None else None,
                                 "gradient_regret_kcal": second["deformation_kcal"] - oracle if second["success"] and oracle is not None else None,
                                 "energy_comparison_resolved": bool(paired and quality and abs(paired_delta) > resolution and paired_delta * normalized_delta >= 0)})
            energy_cells[-1]["candidate_regrets_kcal"] = {
                row["candidate_id"]: by_candidate[row["candidate_id"]]["deformation_kcal"] - oracle
                if oracle is not None and by_candidate[row["candidate_id"]]["success"] else None for row in group}
    return {"methods": methods, "primary_paired_success_difference": difference,
            "primary_complete": primary_complete, "common_reference_and_replica_QC": quality,
            "primary_verdict": verdict, "replica_QC": replicas, "secondary_energy_cells": energy_cells,
            "campaign_spent_core_h_lower_bound": sum(row["cost_core_h"] or 0 for row in results),
            "campaign_cost_complete": all(row["cost_core_h"] is not None for row in results),
            "primitive_SCF_calls_lower_bound": sum(row.get("n_scf", 0) for row in results),
            "frozen_ISR_gradient_agreement_selected_cells": 0.0,
            "ISR_compliance_same_frozen_choices": True,
            "molecular_sample_size": 2, "sign_cells": 4,
            "no_population_superiority_inference": True}


def evaluate(study, records, verify_logs=True):
    if len({row["unit_id"] for row in records}) != len(records):
        raise ValueError("Duplicate units must not be silently overwritten")
    known = {row["unit_id"] for row in study["units"]}
    if any(row["unit_id"] not in known for row in records):
        raise ValueError("Unregistered unit in prospective data")
    by_unit = {row["unit_id"]: row for row in records}
    results = [evaluate_unit(study, spec, by_unit.get(spec["unit_id"]), verify_logs) for spec in study["units"]]
    return {"study_id": study["study_id"], "units": results, "summary": summarize(study, results),
            "evidence_scope": "raw energies/geometries checked; state/optimizer diagnostics enforced from provenance-linked QM records" if verify_logs else "SYNTHETIC_TEST_ONLY_NOT_QM_EVIDENCE"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output_path = args.output.resolve()
    if not output_path.is_relative_to(OUTPUT / "evaluations"):
        raise ValueError("Evaluation output must be a new file under phase2/evaluations")
    if output_path.exists():
        raise FileExistsError("Existing evaluations are never overwritten")
    manifest = json.loads((OUTPUT / "SOURCE_DATA_MANIFEST_SHA256.json").read_text())
    for relative, entry in {**manifest["source_data"], **manifest["frozen_artifacts"]}.items():
        if hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() != entry["sha256"]:
            raise ValueError(f"Frozen provenance changed: {relative}")
    study = json.loads((OUTPUT / "FROZEN_STUDY.json").read_text())
    records = json.loads(args.records.read_text())
    result = evaluate(study, records)
    result["input_records_sha256"] = hashlib.sha256(args.records.read_bytes()).hexdigest()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(result["summary"]["primary_verdict"])


if __name__ == "__main__":
    main()
