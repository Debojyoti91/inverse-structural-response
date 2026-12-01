"""Synthetic acceptance-rule tests; fabricated energies are never QM evidence."""

import copy
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from evaluate_results import EV, KCAL, OUTPUT, ROOT, evaluate, point_values


STUDY = json.loads((OUTPUT / "FROZEN_STUDY.json").read_text())


def synthetic_point(geometry, neutral_energy, ip):
    return {"geometry_A": np.asarray(geometry).tolist(), "neutral_E_Eh": neutral_energy,
            "cation_E_Eh": neutral_energy + ip / EV,
            "state": {"neutral_converged": True, "cation_converged": True,
                      "S2_cation": 0.76, "neutral_occupied_overlap": 1.0,
                      "cation_occupied_overlap": 1.0, "hole_overlap": 1.0, "hole_from_homo": 0}}


def synthetic_records():
    records = []
    for spec in STUDY["units"]:
        model = STUDY["models"][spec["molecule"]]
        reference = np.array(model["geometry_A"])
        neutral_energy = model["reference_neutral_Eh"]
        ip = model["reference_IP_eV"]
        geometry = reference.copy()
        if spec["kind"] != "reference":
            prediction = next(row for row in STUDY["predictions"] if row["candidate_id"] == spec["candidate_id"])
            with np.load(ROOT / model["source"]) as archive:
                data = {key: archive[key] for key in archive.files}
            first, second = [int(value) - 1 for value in prediction["atoms_1based"].split(";")]
            unit = reference[first] - reference[second]
            unit /= np.linalg.norm(unit)
            row = np.zeros(reference.size)
            row[3 * first:3 * first + 3] = unit
            row[3 * second:3 * second + 3] = -unit
            modal = data["N"].T @ row
            displacement = float(prediction["target_IP_eV"]) * modal / data["K"] / (data["J_ip"] @ (modal / data["K"]))
            geometry += (data["N"] @ displacement).reshape(-1, 3) * 0.52917721092
            unit = geometry[first] - geometry[second]
            length = np.linalg.norm(unit)
            unit /= length
            correction = (float(prediction["clamp_value_A"]) - length) / 2
            geometry[first] += correction * unit
            geometry[second] -= correction * unit
            neutral_energy += float(prediction["harmonic_deformation_kcal"]) / KCAL
            ip += float(prediction["target_IP_eV"])
        endpoint = synthetic_point(geometry, neutral_energy, ip)
        record = {"unit_id": spec["unit_id"], "status": "DONE", "wall_s": 10.0, "threads": 4,
                  "n_scf": 5 if spec["kind"] == "reference" else 16,
                  "configuration": copy.deepcopy(STUDY["configuration"]), "symbols": model["symbols"],
                  "points": {"endpoint": endpoint},
                  "stability": {"neutral_internal_stable": True, "neutral_external_stable": True, "cation_internal_stable": True}}
        if spec["kind"] == "reference":
            record.update({"cation_state_gap_eV": model["reference_cation_state_gap_eV"],
                           "neutral_repeat_energy_difference_Eh": 0.0, "cation_same_root_energy_difference_Eh": 0.0})
        else:
            record["points"]["fresh"] = copy.deepcopy(endpoint)
            record["points"]["half"] = synthetic_point((reference + geometry) / 2,
                                                       model["reference_neutral_Eh"] + (neutral_energy - model["reference_neutral_Eh"]) / 4,
                                                       model["reference_IP_eV"] + (ip - model["reference_IP_eV"]) / 2)
            record["optimization"] = {"converged": True, "steps": 10,
                                      **{key: 0.0 for key in STUDY["criteria"] if key.startswith("convergence_")}}
        records.append(record)
    return records


class FrozenEvaluationTests(unittest.TestCase):
    def test_both_methods_succeed_is_primary_tie_despite_lower_ISR_energy(self):
        result = evaluate(STUDY, synthetic_records(), verify_logs=False)
        summary = result["summary"]
        self.assertEqual(summary["methods"]["ISR"]["successful_selections"], 4)
        self.assertEqual(summary["methods"]["GRADIENT"]["successful_selections"], 4)
        self.assertEqual(summary["primary_verdict"], "NO_PRIMARY_SUCCESS_ADVANTAGE")
        self.assertTrue(summary["common_reference_and_replica_QC"])
        self.assertTrue(all(row["energy_comparison_resolved"] for row in summary["secondary_energy_cells"]))
        self.assertIn("SYNTHETIC", result["evidence_scope"])

    def test_low_energy_missed_target_is_failure(self):
        records = synthetic_records()
        record = next(row for row in records if row["unit_id"] == "acrolein_d1_3_m")
        model = STUDY["models"]["acrolein"]
        for label in ("endpoint", "fresh"):
            point = record["points"][label]
            point["neutral_E_Eh"] = model["reference_neutral_Eh"] + 0.0001 / KCAL
            point["cation_E_Eh"] = point["neutral_E_Eh"] + (model["reference_IP_eV"] - 0.025 + 0.003) / EV
        result = evaluate(STUDY, records, verify_logs=False)
        unit = next(row for row in result["units"] if row["unit_id"] == record["unit_id"])
        self.assertFalse(unit["success"])
        self.assertIn("TARGET_MISS", unit["failures"])
        self.assertEqual(result["summary"]["primary_paired_success_difference"], -0.25)

    def test_missing_control_censors_oracle_without_changing_primary_success(self):
        records = [row for row in synthetic_records() if row["unit_id"] != "vinylacetylene_d1_3_m"]
        result = evaluate(STUDY, records, verify_logs=False)
        self.assertTrue(result["summary"]["primary_complete"])
        self.assertEqual(result["summary"]["methods"]["ISR"]["successful_selections"], 4)
        cell = next(row for row in result["summary"]["secondary_energy_cells"] if row["molecule"] == "vinylacetylene" and row["target_eV"] < 0)
        self.assertFalse(cell["oracle_complete"])
        self.assertIsNone(cell["best_verified_feasible_energy_kcal"])

    def test_nonconvergence_stays_in_denominator_and_cost(self):
        records = synthetic_records()
        record = next(row for row in records if row["unit_id"] == "acrolein_d1_3_m")
        record["status"] = "CLAMP_NONCONVERGENCE"
        result = evaluate(STUDY, records, verify_logs=False)
        self.assertEqual(result["summary"]["methods"]["ISR"]["successful_selections"], 3)
        self.assertEqual(result["summary"]["methods"]["ISR"]["frozen_target_count"], 4)
        self.assertAlmostEqual(result["summary"]["campaign_spent_core_h_lower_bound"], 22 * 10 * 4 / 3600)

    def test_wrong_property_configuration_rejected(self):
        records = synthetic_records()
        records[2]["configuration"]["cation_method"] = "RKS"
        result = evaluate(STUDY, records, verify_logs=False)
        self.assertEqual(result["units"][2]["outcome"], "INVALID_RECORD")

    def test_wrong_hole_integer_and_spin_are_not_success(self):
        records = synthetic_records()
        records[2]["points"]["endpoint"]["state"]["hole_from_homo"] = False
        records[2]["points"]["endpoint"]["state"]["S2_cation"] = 0.9
        result = evaluate(STUDY, records, verify_logs=False)
        self.assertIn("WRONG_HOLE", result["units"][2]["failures"])
        self.assertIn("SPIN_STATE", result["units"][2]["failures"])

    def test_duplicate_and_unknown_units_rejected(self):
        records = synthetic_records()
        with self.assertRaises(ValueError):
            evaluate(STUDY, records + [records[0]], verify_logs=False)
        records[0]["unit_id"] = "UNREGISTERED"
        with self.assertRaises(ValueError):
            evaluate(STUDY, records, verify_logs=False)

    def test_missing_campaign_cannot_be_interpreted_as_equivalence(self):
        result = evaluate(STUDY, [], verify_logs=False)
        self.assertEqual(result["summary"]["primary_verdict"], "INCONCLUSIVE_QC_OR_MISSING_DATA")
        self.assertEqual(result["summary"]["methods"]["ISR"]["frozen_target_count"], 4)

    def test_unbalanced_replica_failure_invalidates_common_QC(self):
        records = synthetic_records()
        records[-1]["status"] = "FAILED_TECHNICAL"
        result = evaluate(STUDY, records, verify_logs=False)
        self.assertEqual(result["summary"]["methods"]["ISR"]["successful_selections"], 4)
        self.assertEqual(result["summary"]["primary_verdict"], "INCONCLUSIVE_QC_OR_MISSING_DATA")

    def test_reference_drift_not_used_to_recenter_targets(self):
        records = synthetic_records()
        records[0]["points"]["endpoint"]["cation_E_Eh"] += 0.001 / EV
        result = evaluate(STUDY, records, verify_logs=False)
        self.assertIn("REFERENCE_REPRODUCTION", result["units"][0]["failures"])
        self.assertEqual(result["summary"]["primary_verdict"], "INCONCLUSIVE_QC_OR_MISSING_DATA")

    def test_consistent_replicated_failure_remains_informative_negative(self):
        records = synthetic_records()
        for record in records:
            if record["unit_id"] in {"acrolein_d1_3_p", "acrolein_d1_3_p_REPLICA"}:
                record["status"] = "CLAMP_NONCONVERGENCE"
        result = evaluate(STUDY, records, verify_logs=False)
        self.assertTrue(result["summary"]["common_reference_and_replica_QC"])
        self.assertEqual(result["summary"]["primary_verdict"], "GRADIENT_HIGHER_PRIMARY_SUCCESS")

    def test_adiabatic_geometry_mismatch_detected_from_raw_logs(self):
        geometry = np.array(STUDY["models"]["acrolein"]["geometry_A"])
        point = synthetic_point(geometry, -100.0, 10.0)
        with tempfile.TemporaryDirectory(prefix="synthetic_logs_", dir=OUTPUT / "analysis") as temporary:
            for role, energy in (("neutral", point["neutral_E_Eh"]), ("cation", point["cation_E_Eh"])):
                observed = geometry.copy()
                if role == "cation":
                    observed[0, 0] += 0.01
                lines = [f"[INPUT] {index} C {position[0]:.12f} {position[1]:.12f} {position[2]:.12f} AA" for index, position in enumerate(observed)]
                lines.append(f"converged SCF energy = {energy:.14f}")
                path = Path(temporary) / (role + ".out")
                path.write_text("\n".join(lines))
                point[role + "_log"] = str(path.relative_to(ROOT))
                point[role + "_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
            with self.assertRaisesRegex(ValueError, "geometry mismatch"):
                point_values(point, verify_logs=True)


if __name__ == "__main__":
    unittest.main()
