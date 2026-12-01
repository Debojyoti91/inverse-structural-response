"""Stage 25 (zero QM): PHYSICAL_CONTROL_RESULTS.json, figure source data (figure_data/*.csv) and integrity verification of Stages 0-24."""
import csv, hashlib, json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S25 = ROOT / "stage25"
R = S25 / "run"
AJ_PER_EH, NN_PER_EH_BOHR = 4.3597447, 82.387235


def rj(p):
    return json.loads(Path(p).read_text())


def physical():
    scr = rj(R / "ACTUATOR_SCREEN.json")
    demos = {p.parent.name: rj(p) for p in sorted((R / "demo").glob("*/demo.json"))}
    out = {"plan": "stage25/run/PLAN_PREDECLARED.md", "selection_rule": "highest single-coordinate harmonic retention among systems inside their pre-QM accuracy domain (B, C); "
           "secondary = best single coordinate in a different application", "screen_summary": {n: {"top_single": s["top_single"][:3], "top_pair": s["top_pairs"][:1]} for n, s in scr.items()},
           "demonstrators": {}}
    for name, act, unit in (("triazine124", "Angle(N1-N2-C3)", "Eh/rad"), ("acrylonitrile", "Distance(C1-C2)", "Eh/bohr")):
        forces = rj(R / "demo" / f"{name}_isr1_scalar_p_forces.json")
        entry = {"actuator": act, "retention_harmonic": scr[name]["top_single"][0]["retention"], "targets": {}}
        for tag, d in demos.items():
            if not tag.startswith(name):
                continue
            p, pr, c = d["constrained_point"], d["prediction"], d.get("certification")
            lam = p["constraint_force_lambda_Eh_per_unit"]
            e = {"variant": d["variant"], "sign": d["sign"], "clamp_R0": pr["clamp_R0_value"], "clamp_set": p["clamp_value"], "clamp_change": p["clamp_value"] - pr["clamp_R0_value"],
                 "predicted_property_change": pr["predicted_property_change"], "qm_property_change_at_constrained_structure": p["delta"],
                 "predicted_dE_kcal": pr["predicted_dE_kcal"], "qm_dE_kcal": p["dE_kcal"], "predicted_constraint_force": pr["predicted_constraint_force_Eh_per_unit"],
                 "qm_constraint_force": lam, "constraint_force_unit": unit,
                 "qm_constraint_force_physical": (f"{lam * AJ_PER_EH:.4f} aJ/rad (= nN*nm per rad)" if unit == "Eh/rad" else f"{lam * NN_PER_EH_BOHR:.3f} nN"),
                 "constraint_force_per_atom_nN": p["constraint_force_per_atom_nN"], "residual_force_max_atom_nN": p["residual_force_max_atom_nN"],
                 "optimisation_steps": d["optimisation"]["steps"], "structure_vs_R0": {k: d["structure_vs_R0"][k] for k in ("rms_displacement_A", "max_atom_displacement_A",
                 "max_abs_covalent_bond_change_A", "max_abs_angle_change_deg", "max_abs_dihedral_change_deg", "max_abs_out_of_plane_change_deg")},
                 "admissibility_TR23": d["admissibility"]["gate2"], "cation_hole_from_homo": p["hole_from_homo"], "S2_cation": p["S2_cation"],
                 "certification": c, "unconstrained_relaxation": d.get("unconstrained_relaxation")}
            entry["targets"][tag] = e
        entry["stage23_cartesian_isr1_structure_scalar_p"] = {"property_change": forces["point"]["delta"], "qm_dE_kcal": forces["point"]["dE_kcal"],
                                                               "max_atom_force_nN": forces["point"]["grad_max_atom_nN"], "actuator_value": forces["point"]["clamp_value"],
                                                               "force_along_actuator": forces["point"]["constraint_force_lambda_Eh_per_unit"],
                                                               "residual_force_not_held_by_actuator_max_atom_nN": forces["point"]["residual_force_max_atom_nN"]}
        out["demonstrators"][name] = entry
    out["interpretation_limits"] = ["The clamp is imposed mathematically (geomeTRIC $set); no synthesis, scaffold or mechanical actuation is demonstrated.",
                                    "Forces are in the single-molecule mechanochemistry range (~1 nN); whether a chemical scaffold can supply them is a hypothesis.",
                                    "Isolated-molecule B3LYP-D3(BJ)/aug-cc-pVDZ; f- is a Hirshfeld-condensed descriptor, not a measured selectivity."]
    (S25 / "PHYSICAL_CONTROL_RESULTS.json").write_text(json.dumps(out, indent=1))
    return out


def figdata():
    fd = S25 / "figure_data"
    fd.mkdir(exist_ok=True)
    # Fig 2a: predicted second-order (stored W) vs QM ISR-1 closure, radicals
    prev = rj(ROOT / "stage23/selection/A_ZERO_QM_PREVIEW.json")
    rows = []
    for name in ("ethyl", "cyano_methyl_aminyl"):
        pv = {(r["rows"] == ["omega"], r["target"]): r for r in prev[name]["rows"] if r["amp"] == 0.025}
        for kind in ("scalar", "coupled"):
            for sg in ("p", "m"):
                ch = rj(ROOT / f"stage23/run/challenges/{name}_{kind}_{sg}/challenge.json")
                a = next(x for x in ch["attempts"] if x["route"] == "isr1")
                p = pv[(kind == "scalar", 0.025 if sg == "p" else -0.025)]
                rows.append({"molecule": name, "challenge": f"{kind}_{sg}", "predicted_half_QWQ_omega_meV": p["isr1_second_order_err_meV"]["omega"],
                             "qm_isr1_omega_closure_meV": a["closure_error"]["omega"] * 1000, "band_meV": 2.0})
    write(fd / "fig2a_radical_curvature_prediction.csv", rows)
    # Fig 2b: directional curvature, Stage 24
    an, ca = rj(ROOT / "stage24/run/ANALYSIS.json"), rj(ROOT / "stage24/run/CANDIDATES.json")
    rows = [{"molecule": m, "property": p, "measured_even_part": an[m]["props"][p]["even_half_QWQ"], "subspace_model_0.003": ca[m]["model_checks"][p]["pred_half_QWQ"]["0.003"],
             "subspace_model_0.006": ca[m]["model_checks"][p]["pred_half_QWQ"]["0.006"], "ip_hvp": ca[m]["model_checks"][p]["hvp_half_QWQ"], "band": an[m]["props"][p]["band"]}
            for m in ("acrylonitrile", "imidazole") for p in an[m]["props"]]
    write(fd / "fig2b_directional_curvature.csv", rows)
    # Fig 3: outcome matrix
    rows = list(csv.DictReader((S25 / "BENCHMARK_LEDGER.csv").open()))
    write(fd / "fig3_outcomes.csv", [{k: r[k] for k in ("challenge_id", "application", "molecule", "kind", "sign", "s23_class", "s23_outcome_label", "s24_class",
                                                          "current_status", "s23_final_controlled_error", "s23_final_constraint_or_crosstalk", "s23_final_dE_QM_kcal")} for r in rows])
    # Fig 4: actuator demonstrations
    ph = rj(S25 / "PHYSICAL_CONTROL_RESULTS.json")
    rows = []
    for m, e in ph["demonstrators"].items():
        for t, x in e["targets"].items():
            prop = "fminus" if m == "triazine124" else "gap"
            rows.append({"molecule": m, "actuator": e["actuator"], "case": t, "clamp_change": x["clamp_change"], "predicted_change": x["predicted_property_change"],
                         "qm_change": x["qm_property_change_at_constrained_structure"][prop], "predicted_dE_kcal": x["predicted_dE_kcal"], "qm_dE_kcal": x["qm_dE_kcal"],
                         "qm_constraint_force": x["qm_constraint_force"], "certified": (x["certification"] or {}).get("accepted")})
    write(fd / "fig4a_actuator_demonstrations.csv", rows)


def write(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)


def h(p):
    d = hashlib.sha256()
    with open(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 22), b""):
            d.update(c)
    return d.hexdigest()


def integrity():
    res = {}
    for label, snap, key in (("stages_0_22", ROOT / "stage23/STAGES_0_22_SNAPSHOT_SHA256.json", "sha256"), ("stage23", ROOT / "stage24/STAGE23_SNAPSHOT_SHA256.json", "sha256"),
                             ("stage24", R / "STAGE24_SNAPSHOT_SHA256.json", "sha256")):
        ref = rj(snap)[key]
        with ThreadPoolExecutor(8) as ex:
            now = dict(zip(ref, ex.map(lambda f: h(ROOT / f) if (ROOT / f).exists() else None, list(ref))))
        bad = [f for f in ref if now[f] != ref[f]]
        res[label] = {"n_files": len(ref), "changed_or_missing": bad[:20], "pass": not bad}
    (R / "INTEGRITY.json").write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    physical()
    figdata()
    print(json.dumps(integrity()))
