"""D1 descriptor-arm unit (QM). One clamped-coordinate constrained optimisation at the ISR level plus the Stage-23 property point.

  rl_cdftrsp python -B d1_desc_unit.py <run_dir> <uid>        (launched by d1_run.py; spec in <run_dir>/specs/<uid>.json)

Protocol = Stage-25 `demo(..., variant="full")` for an arbitrary pre-selected coordinate:
  s25_qm.coord (clamp value from R0), s25_qm.optimise (geomeTRIC $set, project criteria, aug-cc-pVDZ RKS B3LYP-D3(BJ)),
  s25_qm.analyse_point (neutral RKS + gradient, vertical UKS cation, Multiwfn Hirshfeld f-, constraint-force decomposition),
  s23_engine.eckart_q + s23_core.strain_report / structure / admissibility. All imported unchanged. s23_core is bound to the D1 run
  directory and the parent's setup root BEFORE s25_qm is imported, so nothing is written under stage23/ or stage25/.
The Stage-25 full certification (G.validate) is not part of D1 (declared in the protocol). Result written atomically; one ledger row."""
import json
import os
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import d1_common as C  # noqa: E402


def coord_any(Q25, X, S, label, xyz):
    """Value (deg or Angstrom), Wilson-B row (per bohr) and atoms. Primitives: s25_qm.coord unchanged. Non-bonded separations (not geomeTRIC
    primitives; Stage-25 screen rows): value |r_a - r_b| and the unit-vector row exactly as in s25_actuator.coordinates."""
    import numpy as np
    if not label.startswith("Separation"):
        return Q25.coord(S, label, xyz)
    atoms, _ = C.label_atoms(label)
    a, b = atoms
    r = np.asarray(xyz) * X.ANG_TO_BOHR
    u = (r[a] - r[b]) / np.linalg.norm(r[a] - r[b])
    row = np.zeros(3 * len(S["symbols"])); row[3 * a:3 * a + 3] = u; row[3 * b:3 * b + 3] = -u
    return float(np.linalg.norm(r[a] - r[b]) * X.BOHR_TO_ANG), row, atoms


def analyse_point_any(Q25, X, S, xyz, wd, tag, label):
    """Body of s25_qm.analyse_point, verbatim except that the clamp row comes from coord_any (so separations are supported).
    For primitive coordinates the result is identical to s25_qm.analyse_point."""
    import numpy as np
    NN = Q25.NN
    ev = X.eval_cs(S, xyz, workdir=wd, logtag=tag, grad=True)
    g = ev["n"].grad
    out = {"props": ev["props"], "delta": {p: ev["props"][p] - S["value0"][p] for p in ev["props"]}, "E_Eh": ev["n"].e,
           "dE_kcal": (ev["n"].e - S["meta"]["E_R0_neutral_Eh"]) * 627.5095, "hole_from_homo": ev["hole"]["hole_from_homo"], "S2_cation": ev["S2_cation"],
           "grad_max_atom_nN": float(np.max(np.linalg.norm(g.reshape(-1, 3), axis=1)) * NN), "grad_rms_Eh_bohr": float(np.sqrt(np.mean(g ** 2)))}
    val, b, atoms = coord_any(Q25, X, S, label, xyz)
    lam = float(b @ g / (b @ b))
    resid = g - lam * b
    out.update({"clamp_value": val, "constraint_force_lambda_Eh_per_unit": lam,
                "constraint_force_per_atom_nN": {f"{S['symbols'][a]}{a + 1}": float(np.linalg.norm(lam * b[3 * a:3 * a + 3]) * NN) for a in atoms},
                "residual_force_max_atom_nN": float(np.max(np.linalg.norm(resid.reshape(-1, 3), axis=1)) * NN)})
    return out


def main(run_dir, uid):
    run_dir = Path(run_dir)
    spec = C.rj(run_dir / "specs" / f"{uid}.json")
    P = C.PARENTS[spec["parent"]]
    wd = run_dir / "units" / uid
    out = wd / "result.json"
    if out.exists():
        return
    if wd.exists():                                                     # interrupted earlier: preserve, restart afresh
        dst = run_dir / "_incomplete" / f"{uid}.{time.strftime('%Y%m%dT%H%M%S')}"
        dst.parent.mkdir(parents=True, exist_ok=True)
        wd.rename(dst)
    wd.mkdir(parents=True)
    C.wj(wd / "spec.json", spec)
    os.environ["STAGE23_SETUP_ROOT"] = str(C.ROOT / P["setup_root"])
    os.environ["STAGE23_RUN_ROOT"] = str(run_dir / "s23_runroot")
    sys.path.insert(0, str(C.ROOT / "stage23/scripts"))
    import s23_core as X
    if P["isr_name"] not in X.C_SET:
        X.C_SET = tuple(X.C_SET) + (P["isr_name"],)
    sys.path.insert(0, str(C.ROOT / "stage25"))
    import s25_qm as Q25                                                # binds to the already-imported s23_core (D1 roots)
    import s23_engine as G
    assert str(X.RUN) == str(run_dir / "s23_runroot") and str(X.SETUP) == os.environ["STAGE23_SETUP_ROOT"]
    import numpy as np
    sys.path.insert(0, str(C.S31))
    from isr31.units import power_state
    from isr31.io import append_jsonl
    rec = {"uid": uid, "kind": "descriptor_clamped", "arm": "descriptor", "parent": spec["parent"], "label": spec["label"], "sign": spec["sign"],
           "threads": int(os.environ.get("OMP_NUM_THREADS", "4")), "start_time": time.strftime("%Y-%m-%dT%H:%M:%S"), "power_start": power_state()}
    w0, c0 = time.time(), time.process_time()
    try:
        S = X.system(P["isr_name"])
        cval0, _, atoms = coord_any(Q25, X, S, spec["label"], S["r0"])
        target = cval0 + spec["sign"] * spec["dc_star"]
        if abs(target - spec["clamp"]["value"]) > 1e-6:
            raise ValueError(f"clamp value mismatch: frozen {spec['clamp']['value']} vs recomputed {target}")
        one = [a + 1 for a in atoms]
        cons = f"$set\n{'angle' if spec['label'].startswith('Angle') else 'distance'} {' '.join(map(str, one))} {target:.8f}\n"
        xyz, oc = Q25.optimise(S, S["r0"], wd / "constrained", cons)
        pt = analyse_point_any(Q25, X, S, xyz, wd, "constrained", spec["label"])
        q, resid = G.eckart_q(S, xyz)
        st = X.structure(S, q)
        rec.update({"status": "DONE", "clamp_target": target, "clamp_achieved": pt.get("clamp_value"), "optimisation": oc, "point": pt,
                    "eckart_residual_max_atom_A": resid, "structure_vs_R0": st, "admissibility": X.admissibility(S, st),
                    "strain_harmonic_of_Q": X.strain_report(S, q), "Q": np.asarray(q).tolist()})
        X.wjson(wd / "constrained.xyz.json", {"symbols": S["symbols"], "xyz": np.asarray(xyz).tolist()})
    except KeyboardInterrupt:
        raise
    except Exception as ex:                                             # noqa: BLE001  (recorded, never retried automatically)
        rec.update({"status": "FAILED_TECHNICAL", "error": f"{type(ex).__name__}: {ex}"})
    rec["wall_s"], rec["cpu_s"] = time.time() - w0, time.process_time() - c0
    rec["alloc_core_h"] = rec["wall_s"] * rec["threads"] / 3600
    rec["cpu_core_h"] = rec["cpu_s"] / 3600
    rec["cpu_over_wall"] = rec["cpu_s"] / max(rec["wall_s"], 1e-9)
    rec["end_time"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    rec["power_end"] = power_state()
    C.wj(out, rec)
    append_jsonl(run_dir / "ledger.jsonl", {k: rec.get(k) for k in ("uid", "kind", "status", "wall_s", "cpu_s", "threads", "alloc_core_h", "cpu_core_h",
                                                                     "cpu_over_wall", "start_time", "end_time", "power_start", "power_end")} | {"backend": "stage25-demo"})


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
