"""Stage 25 QM units (run/PLAN_PREDECLARED.md). rl_cdftrsp python; Stage-23 engine imported read-only; all writes under stage25/run.

  demo <molecule> <+1|-1> <full|isr_value>   clamped-coordinate (actuator) demonstration: D1-D5 (+ D6 for full/+1)
  isr_forces <molecule>                     D7: QM gradient at the Stage-23 certified scalar-+ ISR-1 structure
  cco <molecule> <+1|-1>                    unchanged Stage-23 CCO on the coupled challenge (writes stage25/run/cco)
  certify_imidazole_cco                     certification of the converged Stage-23 imidazole coupled-+ CCO geometry"""
import contextlib, hashlib, json, os, sys
from pathlib import Path

import numpy as np

S25 = Path(__file__).resolve().parent
ROOT = S25.parent
os.environ["STAGE23_RUN_ROOT"] = str(S25 / "run")
sys.path[:0] = [str(S25), str(ROOT / "stage23/scripts")]
import s23_core as X        # noqa: E402
import s23_engine as G      # noqa: E402
import s25_actuator as AC   # noqa: E402

X.CAP_ALLOC, X.STOP_ALLOC = 6.0, 5.5
RUN = S25 / "run"
ACT = {"triazine124": "Angle(N1-N2-C3)", "acrylonitrile": "Distance(C1-C2)"}
OPT = {"convergence_energy": 1e-7, "convergence_grms": 1.5e-4, "convergence_gmax": 2.5e-4, "convergence_drms": 6.0e-4, "convergence_dmax": 9.0e-4}
NN = 82.387235                                                           # nN per Eh/bohr
PROJ = {"triazine124": 0.6, "acrylonitrile": 0.25}


def plan_hash():
    if not X.ledger_rows():
        X.ledger_add("plan_hash", 0, 0, 0, 0, "meta", plan_sha256=hashlib.sha256((RUN / "PLAN_PREDECLARED.md").read_bytes()).hexdigest())


def coord(S, label, xyz):
    """Current value (deg or Angstrom) and Wilson-B row (per bohr) of a primitive on the R0 topology at geometry xyz."""
    from geometric.internal import PrimitiveInternalCoordinates
    from geometric.molecule import Molecule
    m = Molecule(); m.elem = list(S["symbols"]); m.xyzs = [np.asarray(S["r0"])]; m.build_topology()
    ic = PrimitiveInternalCoordinates(m, build=True, connect=True, addcart=False)
    k = next(i for i, p in enumerate(ic.Internals) if f"{type(p).__name__}(" + "-".join(f"{S['symbols'][a]}{a + 1}" for a in
             [x for x in (getattr(p, "a", None), getattr(p, "b", None), getattr(p, "c", None), getattr(p, "d", None)) if x is not None]) + ")" == label)
    xb = (np.asarray(xyz) * X.ANG_TO_BOHR).reshape(-1)
    v = float(ic.Internals[k].value(xb))
    p = ic.Internals[k]
    atoms = [x for x in (getattr(p, "a", None), getattr(p, "b", None), getattr(p, "c", None)) if x is not None]
    return (np.degrees(v) if "Angle" in label else v * X.BOHR_TO_ANG), np.asarray(ic.wilsonB(xb))[k], atoms


def optimise(S, start, wd, constraint=None):
    from pyscf.geomopt import geometric_solver
    wd.mkdir(parents=True, exist_ok=True)
    mol = X.build_mol(S["symbols"], start, 0, 0, log=wd / "opt.out")
    mf = X.make_mf(mol, True)
    kw = dict(OPT)
    if constraint:
        (wd / "constraints.txt").write_text(constraint)
        kw["constraints"] = str(wd / "constraints.txt")
    cwd, w0, c0 = os.getcwd(), *X.clock()
    steps = []
    try:
        os.chdir(wd)
        with (wd / "driver.log").open("w") as fh, contextlib.redirect_stdout(fh), contextlib.redirect_stderr(fh):
            opt = geometric_solver.optimize(mf, maxsteps=80, assert_convergence=True, callback=lambda env: steps.append(1), **kw)
    finally:
        os.chdir(cwd)
    w1, c1 = X.clock()
    return np.asarray(opt.atom_coords(), float) * X.BOHR_TO_ANG, {"wall_s": w1 - w0, "cpu_s": c1 - c0, "steps": len(steps)}


def analyse_point(S, xyz, wd, tag, label):
    """Direct QM at a geometry: neutral RKS + gradient, vertical cation (+ Multiwfn for C); constraint-force decomposition."""
    ev = X.eval_cs(S, xyz, workdir=wd, logtag=tag, grad=True)
    g = ev["n"].grad
    out = {"props": ev["props"], "delta": {p: ev["props"][p] - S["value0"][p] for p in ev["props"]}, "E_Eh": ev["n"].e,
           "dE_kcal": (ev["n"].e - S["meta"]["E_R0_neutral_Eh"]) * 627.5095, "hole_from_homo": ev["hole"]["hole_from_homo"], "S2_cation": ev["S2_cation"],
           "grad_max_atom_nN": float(np.max(np.linalg.norm(g.reshape(-1, 3), axis=1)) * NN), "grad_rms_Eh_bohr": float(np.sqrt(np.mean(g ** 2)))}
    if label:
        val, b, atoms = coord(S, label, xyz)
        lam = float(b @ g / (b @ b))
        resid = g - lam * b
        out.update({"clamp_value": val, "constraint_force_lambda_Eh_per_unit": lam,
                    "constraint_force_per_atom_nN": {f"{S['symbols'][a]}{a + 1}": float(np.linalg.norm(lam * b[3 * a:3 * a + 3]) * NN) for a in atoms},
                    "residual_force_max_atom_nN": float(np.max(np.linalg.norm(resid.reshape(-1, 3), axis=1)) * NN)})
    return out, 2


def demo(name, sign, variant):
    tag = f"{name}_{'p' if sign > 0 else 'm'}_{variant}"
    wd = RUN / "demo" / tag
    if (wd / "demo.json").exists():
        return X.rjson(wd / "demo.json")
    if not X.budget_ok(PROJ[name]):
        X.wjson(wd / "NOT_RUN_BUDGET.json", {"spent": X.spent()}); return None
    S = X.system(name)
    sc = X.rjson(RUN / "ACTUATOR_SCREEN.json")[name]
    label = ACT[name]
    assert sc["top_single"][0]["label"] == label
    c0, b0, atoms = coord(S, label, S["r0"])
    dc = sign * sc["best_single_setting"]["clamp_change_full_target"][0] if variant == "full" else sc["top_single"][0]["dc_isr1"] * sign
    target_val = c0 + (np.degrees(dc) if "Angle" in label else dc * X.BOHR_TO_ANG)
    one = [a + 1 for a in atoms]
    cons = f"$set\n{'angle' if 'Angle' in label else 'distance'} {' '.join(map(str, one))} {target_val:.8f}\n"
    w0, c00 = X.clock()
    xyz, oc = optimise(S, S["r0"], wd / "constrained", cons)
    pt, n1 = analyse_point(S, xyz, wd, "constrained", label)
    q, resid = G.eckart_q(S, xyz)
    w1, c1 = X.clock()
    X.ledger_add(f"demo_{tag}_opt_and_point", w1 - w0, c1 - c00, X.THREADS, oc["steps"] + n1, "demo")
    pred = {"clamp_change": dc, "clamp_target_value": target_val, "clamp_R0_value": c0, "harmonic_retention": sc["top_single"][0]["retention"],
            "predicted_property_change": (sign * sc["delta"]) * (1.0 if variant == "full" else sc["top_single"][0]["retention"]),
            "predicted_dE_kcal": sc["best_single_setting"]["dE_harm_full_target_kcal"] if variant == "full" else None,
            "predicted_constraint_force_Eh_per_unit": sign * sc["best_single_setting"]["constraint_force_Eh_per_unit"][0] if variant == "full" else None}
    cand = {"route": f"actuator_{variant}", "rows": [X.APPS[S["app"]]["controlled"]], "targets": [sign * sc["delta"]], "Q": q.tolist(),
            "predicted_dE_Eh": float(0.5 * q @ (np.asarray(S["K"]) * q))}
    st = X.structure(S, q)
    res = None
    if variant == "full":
        res = G.validate(S, cand, wd / "certify", kind="demo_certify")
    out = {"tag": tag, "molecule": name, "app": S["app"], "actuator": label, "variant": variant, "sign": sign, "prediction": pred, "optimisation": oc,
           "constrained_point": pt, "eckart_residual_max_atom_A": resid, "structure_vs_R0": st, "admissibility": X.admissibility(S, st),
           "strain_harmonic_of_Q": X.strain_report(S, q),
           "certification": {k: res[k] for k in ("accepted", "failures", "category", "achieved_delta", "closure_error", "dE_QM_Eh", "energy_ratio", "root_check", "stability", "n_scf", "cost")} if res else None}
    if variant == "full" and sign > 0:
        w0, c00 = X.clock()
        xr, orr = optimise(S, xyz, wd / "unconstrained")
        pr, n2 = analyse_point(S, xr, wd, "unconstrained", label)
        w1, c1 = X.clock()
        X.ledger_add(f"demo_{tag}_unconstrained_relax", w1 - w0, c1 - c00, X.THREADS, orr["steps"] + n2, "demo")
        out["unconstrained_relaxation"] = {"optimisation": orr, "point": pr, "rmsd_to_R0_A": float(np.sqrt(np.mean(np.sum((xr - np.asarray(S["r0"])) ** 2, axis=1))))}
    out["written"] = X.now()
    X.wjson(wd / "demo.json", out)
    return out


def isr_forces(name):
    f = RUN / "demo" / f"{name}_isr1_scalar_p_forces.json"
    if f.exists():
        return X.rjson(f)
    S = X.system(name)
    q = np.asarray(X.rjson(ROOT / f"stage23/run/challenges/{name}_scalar_p/challenge.json")["attempts"][0]["Q"])
    w0, c0 = X.clock()
    pt, n = analyse_point(S, X.coords_from_q(S, q), RUN / "demo", f"{name}_isr1_scalar_p", ACT[name])
    w1, c1 = X.clock()
    X.ledger_add(f"isr_forces_{name}", w1 - w0, c1 - c0, X.THREADS, n, "demo")
    out = {"molecule": name, "source": f"stage23/run/challenges/{name}_scalar_p (certified ISR-1)", "point": pt, "harmonic_strain": X.strain_report(S, q)}
    X.wjson(f, out)
    return out


def certify_imidazole_cco():
    od = RUN / "cco_certify" / "imidazole_coupled_p"
    r = X.rjson(ROOT / "stage23/run/cco/imidazole_coupled_p/cco.json")
    S = X.system("imidazole")
    q = np.asarray(r["Q"])
    cand = {"route": "cco", "rows": r["rows"], "targets": r["targets"], "Q": q.tolist(), "predicted_dE_Eh": float(0.5 * q @ (np.asarray(S["K"]) * q))}
    res = G.validate(S, cand, od, kind="cco_certify")
    print("imidazole CCO certification", res["accepted"], res["failures"], res["closure_error"], res["dE_QM_Eh"] * 627.5095)


if __name__ == "__main__":
    plan_hash()
    cmd = sys.argv[1]
    if cmd == "demo":
        r = demo(sys.argv[2], int(sys.argv[3]), sys.argv[4])
        if r:
            print(r["tag"], r["constrained_point"]["delta"], (r["certification"] or {}).get("accepted"), (r["certification"] or {}).get("failures"), flush=True)
    elif cmd == "isr_forces":
        r = isr_forces(sys.argv[2]); print(r["point"]["grad_max_atom_nN"])
    elif cmd == "cco":
        r = G.cco(sys.argv[2], "coupled", int(sys.argv[3])); print(sys.argv[2], r["outcome"], r.get("iterations"), (r.get("certification") or {}).get("closure_error"))
    elif cmd == "certify_imidazole_cco":
        certify_imidazole_cco()
