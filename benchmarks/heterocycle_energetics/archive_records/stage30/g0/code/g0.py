"""Stage 30 Gate G0 (G0_CRITERIA.md). rl_cdftrsp python, -B. Writes only under stage30/g0/run.
  unit <uid>   one neutral L_geo optimisation + L_geo stability + L_E single point (subprocess of drive)
  drive        regression first, then the probe units in frozen order with the budget rule (2 lanes x 4 threads)
  report       zero QM: G0 tables and verdict -> run/G0_RESULTS.json
Protocol functions mol_rks / optimise / single_point / stability_lgeo are verbatim copies of stage27/s27.py;
angle / write_xyz of stage27/s27_build.py (textual identity tested in g0_tests.py)."""
import contextlib, json, os, subprocess, sys, time
from pathlib import Path

import numpy as np

G0 = Path(__file__).resolve().parents[1]
ROOT = G0.parents[1]
RUN = G0 / "run"
LIB = ROOT / "stage30/p0/library"
PY = sys.executable
THREADS = int(os.environ.get("OMP_NUM_THREADS", "4"))
OPT = {"convergence_energy": 1e-7, "convergence_grms": 1.5e-4, "convergence_gmax": 2.5e-4, "convergence_drms": 6.0e-4, "convergence_dmax": 9.0e-4}
MAXMEM = 20000
DTHETA = 2.56143
THETA0, THETA_M = 118.41495533453173, 118.05659942041693
E0_REG = -280.12468143320075
S_B = -5.3034
TAU = -6.66
CEIL, STOP = 6.0, 5.5
LANES = 2
PRIOR = {"C3": (0.0, 6.0), "ANN_SAT": (0.7, 2.0), "ANN_AROM": (0.0, 6.0)}
PROBES = {"L02": ("C3", "+"), "L03": ("C3", "+"), "L04": ("C3", "+"), "L05": ("C3", "-"), "L09": ("C3", None), "L12": ("ANN_SAT", "+"),
          "L13": ("ANN_SAT", "<=0"), "L14": ("ANN_AROM", None)}
# frozen execution order: (unit id, candidate, start file)
UNITS = [("D0_s1", "D0", "D0/neutral_start1.xyz"),
         ("L05_s1", "L05", "L05/neutral_start1.xyz"),
         ("L09_s1", "L09", "L09/neutral_start1.xyz"), ("L09_imino_N2H", "L09", "L09/L09_imino_N2H_start1.xyz"),
         ("L09_imino_N4H", "L09", "L09/L09_imino_N4H_start1.xyz"),
         ("L12_s1", "L12", "L12/neutral_start1.xyz"), ("L14_s1", "L14", "L14/neutral_start1.xyz"),
         ("L02_s1", "L02", "L02/neutral_start1.xyz"), ("L03_s1", "L03", "L03/neutral_start1.xyz"),
         ("L04_s1", "L04", "L04/neutral_start1.xyz"), ("L04_s2", "L04", "L04/neutral_start2.xyz"),
         ("L13_s1", "L13", "L13/neutral_start1.xyz"), ("L13_s2", "L13", "L13/neutral_start2.xyz")]


# ---------------------------------------------------------------------- verbatim copies (stage27/s27_build.py)
def write_xyz(p, sym, x, comment):
    Path(p).parent.mkdir(parents=True, exist_ok=True)
    Path(p).write_text(f"{len(sym)}\n{comment}\n" + "".join(f"{s:2s} {a:16.10f} {b:16.10f} {c:16.10f}\n" for s, (a, b, c) in zip(sym, x)))


def angle(x, i, j, k):
    a, b = x[i] - x[j], x[k] - x[j]
    return float(np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1))))


# ---------------------------------------------------------------------- verbatim copies (stage27/s27.py)
def mol_rks(sym, x, charge, basis, xc, grid, log=None):
    from pyscf import dft, gto
    mol = gto.M(atom=[(s, tuple(map(float, v))) for s, v in zip(sym, x)], basis=basis, charge=charge, spin=0, unit="Angstrom",
                max_memory=MAXMEM, verbose=4 if log else 0, output=str(log) if log else None)
    mf = dft.RKS(mol)
    mf.xc, mf.disp, mf.grids.level, mf.conv_tol, mf.max_cycle, mf.max_memory = xc, "d3bj", grid, 1e-10, 200, MAXMEM
    return mol, mf


def optimise(sym, x, charge, wd, clamp_deg=None):
    from pyscf.geomopt import geometric_solver
    wd = Path(wd).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    mol, mf = mol_rks(sym, x, charge, "def2-svp", "b3lyp", 4, log=wd / "opt.out")
    kw = dict(OPT)
    if clamp_deg is not None:
        (wd / "constraints.txt").write_text(f"$set\nangle 1 2 3 {clamp_deg:.8f}\n")
        kw["constraints"] = str(wd / "constraints.txt")
    steps, cwd = [], os.getcwd()
    t0 = time.time()
    try:
        os.chdir(wd)
        with (wd / "driver.log").open("w") as fh, contextlib.redirect_stdout(fh), contextlib.redirect_stderr(fh):
            m2 = geometric_solver.optimize(mf, maxsteps=100, assert_convergence=True, callback=lambda env: steps.append(1), **kw)
    finally:
        os.chdir(cwd)
    xo = np.asarray(m2.atom_coords(), float) * 0.52917721092
    # final L_geo energy at the optimised geometry (same settings)
    _, mf2 = mol_rks(sym, xo, charge, "def2-svp", "b3lyp", 4)
    e = float(mf2.kernel())
    return xo, e, len(steps), time.time() - t0, mf2


def single_point(sym, x, charge, xc, wd, tag, stability):
    from pyscf.scf import stability as st
    t0 = time.time()
    mol, mf = mol_rks(sym, x, charge, "aug-cc-pvdz", xc, 5, log=wd / f"sp_{tag}.out")
    e = float(mf.kernel())
    out = {"E_Eh": e, "converged": bool(mf.converged), "nbf": int(mol.nao), "incore": bool(mf._eri is not None)}
    occ = np.asarray(mf.mo_occ) > 0
    eps = np.asarray(mf.mo_energy)
    out["homo_lumo_gap_eV"] = float((eps[~occ][0] - eps[occ][-1]) * 27.211386)
    if stability:
        with contextlib.redirect_stdout(open(os.devnull, "w")), contextlib.redirect_stderr(open(os.devnull, "w")):
            r = st.rhf_stability(mf, internal=True, external=True, verbose=0, return_status=True)
        out.update({"internal_stable": bool(r[2]), "external_stable": bool(r[3])})
    out["wall_s"] = time.time() - t0
    return out


def stability_lgeo(mf):
    """Amendment 1: internal + RKS->UKS stability of the converged L_geo (def2-SVP) solution at the optimised geometry."""
    from pyscf.scf import stability as st
    t0 = time.time()
    with contextlib.redirect_stdout(open(os.devnull, "w")), contextlib.redirect_stderr(open(os.devnull, "w")):
        r = st.rhf_stability(mf, internal=True, external=True, verbose=0, return_status=True)
    return {"level": "L_geo", "converged": bool(mf.converged), "internal_stable": bool(r[2]), "external_stable": bool(r[3]), "wall_s": time.time() - t0}


# ---------------------------------------------------------------------- helpers (new)
def read_xyz(p):
    rows = [l.split() for l in Path(p).read_text().splitlines() if l.strip()]
    n = int(rows[0][0])
    return [r[0] for r in rows[2:2 + n]], np.array([[float(v) for v in r[1:4]] for r in rows[2:2 + n]])


def graph(sym, x):
    from geometric.molecule import Molecule
    m = Molecule()
    m.elem, m.xyzs = list(sym), [np.asarray(x)]
    m.build_topology()
    return sorted(tuple(sorted(map(int, b))) for b in m.bonds)


def ring_planarity(x):
    c = x[:6] - x[:6].mean(0)
    n = np.linalg.svd(c)[2][-1]
    return float(np.max(np.abs(c @ n)))


def rj(p):
    return json.loads(Path(p).read_text())


def wj(p, d):
    Path(p).parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(p) + ".tmp")
    tmp.write_text(json.dumps(d, indent=1))
    tmp.replace(p)


def unit(uid):
    spec = {u: (c, f) for u, c, f in UNITS}[uid]
    out = RUN / "units" / uid / "result.json"
    if out.exists():
        print("exists", uid)
        return
    sym, x0 = read_xyz(LIB / spec[1])
    wd = RUN / "units" / uid
    rec = {"uid": uid, "candidate": spec[0], "start": spec[1], "threads": THREADS}
    w0, c0 = time.time(), time.process_time()
    try:
        xo, e, steps, t_opt, mf = optimise(sym, x0, 0, wd / "opt")
        write_xyz(wd / "opt.xyz", sym, xo, f"Stage-30 G0 {uid} B3LYP-D3(BJ)/def2-SVP")
        stab = stability_lgeo(mf)
        sp = single_point(sym, xo, 0, "b3lyp", wd, "b3lyp", stability=False)
        g0_, g1_ = graph(sym, x0), graph(sym, xo)
        rec.update({"status": "DONE", "E_Lgeo_Eh": e, "opt_steps": steps, "theta_N1N2C3_deg": angle(xo, 0, 1, 2), "L_geo_stability": stab, "L_E": sp,
                    "graph_preserved": g0_ == g1_, "ring_planarity_A": ring_planarity(xo),
                    "ring_angles_deg": {"C6N1N2": angle(xo, 5, 0, 1), "N1N2C3": angle(xo, 0, 1, 2), "N2C3N4": angle(xo, 1, 2, 3),
                                        "C3N4C5": angle(xo, 2, 3, 4), "N4C5C6": angle(xo, 3, 4, 5), "C5C6N1": angle(xo, 4, 5, 0)},
                    "timing_s": {"opt": t_opt, "stab": stab["wall_s"], "sp_b3lyp": sp["wall_s"]}})
    except Exception as ex:                                            # reported as FAILED_TECHNICAL; never retried with altered settings
        rec.update({"status": "FAILED_TECHNICAL", "error": f"{type(ex).__name__}: {ex}"})
    rec["wall_s"], rec["cpu_s"] = time.time() - w0, time.process_time() - c0
    rec["alloc_core_h"] = rec["wall_s"] * THREADS / 3600
    wj(out, rec)
    with (RUN / "ledger.jsonl").open("a") as h:
        h.write(json.dumps({k: rec[k] for k in ("uid", "status", "wall_s", "cpu_s", "threads", "alloc_core_h")} | {"time": time.strftime("%Y-%m-%dT%H:%M:%S")}) + "\n")
    print(json.dumps({k: rec.get(k) for k in ("uid", "status", "theta_N1N2C3_deg", "E_Lgeo_Eh", "opt_steps", "alloc_core_h")}))


# ---------------------------------------------------------------------- budget and driver
def model_projection(uid):
    cp = rj(ROOT / "stage30/COST_PROJECTION.json")["candidates"]
    cand = {u: c for u, c, _ in UNITS}[uid]
    starts = 1 if "imino" in uid or cand == "D0" else len([u for u, c, _ in UNITS if c == cand and "imino" not in u])
    t1 = cp[cand]["tier1"] / max(starts, 1)                            # one optimisation start
    return t1 * 1.10                                                    # + L_E single point (0.10 x opt)


def spent():
    f = RUN / "ledger.jsonl"
    return sum(json.loads(l)["alloc_core_h"] for l in f.read_text().splitlines()) if f.exists() else 0.0


def ratio():
    r = []
    for u, _, _ in UNITS:
        f = RUN / "units" / u / "result.json"
        if f.exists():
            d = rj(f)
            r.append(d["alloc_core_h"] / model_projection(u))
    return float(np.median(r)) if r else 1.0


def launch(uid):
    (RUN / "logs").mkdir(parents=True, exist_ok=True)
    env = {**os.environ, "OMP_NUM_THREADS": str(THREADS), "MKL_NUM_THREADS": str(THREADS), "OPENBLAS_NUM_THREADS": str(THREADS)}
    return subprocess.Popen([PY, "-B", str(Path(__file__).resolve()), "unit", uid], cwd=str(G0), env=env,
                            stdout=open(RUN / "logs" / f"{uid}.log", "w"), stderr=subprocess.STDOUT)


def drive():
    RUN.mkdir(parents=True, exist_ok=True)
    plan = {"started": time.strftime("%Y-%m-%dT%H:%M:%S"), "decisions": []}
    # 1. regression, alone
    if not (RUN / "units/D0_s1/result.json").exists():
        launch("D0_s1").wait()
    d = rj(RUN / "units/D0_s1/result.json")
    reg = d["status"] == "DONE" and abs(d["theta_N1N2C3_deg"] - THETA0) <= 0.02 and abs(d["E_Lgeo_Eh"] - E0_REG) <= 1e-5
    plan["regression"] = {"pass": bool(reg), "theta": d.get("theta_N1N2C3_deg"), "E": d.get("E_Lgeo_Eh")}
    wj(RUN / "PLAN.json", plan)
    if not reg:
        print("REGRESSION FAILED: stop")
        return
    pending = [u for u, _, _ in UNITS if u != "D0_s1"]
    running = {}
    while pending or running:
        for u, p in list(running.items()):
            if p.poll() is not None:
                running.pop(u)
        while pending and len(running) < LANES:
            u = pending[0]
            if (RUN / "units" / u / "result.json").exists():
                pending.pop(0)
                continue
            proj = model_projection(u) * ratio()
            reserved = sum(model_projection(r) * ratio() for r in running)
            ok = spent() + reserved + proj <= STOP
            plan["decisions"].append({"uid": u, "time": time.strftime("%H:%M:%S"), "spent": spent(), "reserved": reserved, "projection": proj, "launch": ok})
            wj(RUN / "PLAN.json", plan)
            pending.pop(0)
            if ok:
                running[u] = launch(u)
            else:
                wj(RUN / "units" / u / "result.json", {"uid": u, "status": "NOT_RUN_BUDGET", "projection": proj, "alloc_core_h": 0.0})
        time.sleep(5)
    plan["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    wj(RUN / "PLAN.json", plan)
    (RUN / "DRIVE_DONE").write_text(plan["finished"])


# ---------------------------------------------------------------------- report (zero QM)
def report():
    from math import erf, sqrt
    U = {u: rj(RUN / "units" / u / "result.json") for u, _, _ in UNITS if (RUN / "units" / u / "result.json").exists()}
    bonds = rj(LIB / "BUILD_REPORT.json")["records"]
    cls = rj(ROOT / "stage30/p0/CLASSIFICATION.json")["classes"]
    reg = U.get("D0_s1", {})
    res = {"regression": {"theta": reg.get("theta_N1N2C3_deg"), "dtheta_vs_stage27": (reg.get("theta_N1N2C3_deg") or np.nan) - THETA0,
                          "E": reg.get("E_Lgeo_Eh"), "dE_vs_stage27_Eh": (reg.get("E_Lgeo_Eh") or np.nan) - E0_REG}, "probes": {}}
    for p, (klass, pred) in PROBES.items():
        starts = [U[u] for u, c, _ in UNITS if c == p and "imino" not in u and u in U]
        done = [s for s in starts if s.get("status") == "DONE"]
        r = {"family": klass, "frozen_prediction": pred, "realizability": cls[p]["class"], "starts": [
            {"uid": s["uid"], "status": s.get("status"), "theta": s.get("theta_N1N2C3_deg"), "E_Lgeo": s.get("E_Lgeo_Eh"),
             "E_LE": (s.get("L_E") or {}).get("E_Eh"), "steps": s.get("opt_steps")} for s in starts]}
        if not done:
            r["status"] = starts[0].get("status") if starts else "NOT_RUN"
            r["valid"] = False
            res["probes"][p] = r
            continue
        k = min(done, key=lambda s: s["L_E"]["E_Eh"])                   # lowest L_E kept
        k_geo = min(done, key=lambda s: s["E_Lgeo_Eh"])
        th = k["theta_N1N2C3_deg"]
        rdk = sorted(tuple(b) for b in bonds[p]["bonds"])
        sym, xo = read_xyz(RUN / "units" / k["uid"] / "opt.xyz")
        checks = {"converged": True, "stable": bool(k["L_geo_stability"]["internal_stable"] and k["L_geo_stability"]["external_stable"]),
                  "LE_converged": bool(k["L_E"]["converged"]), "gap_ge_1eV": bool(k["L_E"]["homo_lumo_gap_eV"] >= 1.0),
                  "graph_equals_rdkit": graph(sym, xo) == rdk, "ring_planar": bool(k["ring_planarity_A"] <= 0.10)}
        if p == "L09":
            taut = {u: U.get(u) for u in ("L09_imino_N2H", "L09_imino_N4H")}
            dE = {u: ((t["L_E"]["E_Eh"] - k["L_E"]["E_Eh"]) * 2625.4996 if t and t.get("status") == "DONE" else None) for u, t in taut.items()}
            r["tautomer_dE_kJ_vs_amino"] = dE
            checks["tautomer_amino_lowest_by_10kJ"] = all(v is not None and v >= 10.0 for v in dE.values())
        valid = all(checks.values())
        dpar = th - THETA0
        dref = th - (THETA_M if klass.startswith("ANN") else THETA0)
        mu, sg = PRIOR[klass]
        A = S_B * dpar
        z = (TAU - (A + mu)) / sg
        r.update({"status": "DONE", "valid": valid, "checks": checks, "kept_start": k["uid"], "kept_by_Lgeo_would_be": k_geo["uid"],
                  "theta": th, "dtheta_par": dpar, "rho_par": dpar / DTHETA, "matched_reference": "M" if klass.startswith("ANN") else "parent",
                  "dtheta_ref": dref, "rho_ref": dref / DTHETA,
                  "theta_all_starts": [s["theta_N1N2C3_deg"] for s in done],
                  "conformer_sensitive": bool(len(done) > 1 and (max(s["theta_N1N2C3_deg"] for s in done) - min(s["theta_N1N2C3_deg"] for s in done)) > 0.2),
                  "ring_angles_deg": k["ring_angles_deg"], "ring_planarity_A": k["ring_planarity_A"], "gap_eV": k["L_E"]["homo_lumo_gap_eV"],
                  "PREDICTION_A_pred_kJ": A, "PREDICTION_N_pred_kJ": [A + mu - sg, A + mu, A + mu + sg],
                  "PREDICTION_P_N_le_tau": 0.5 * (1 + erf(z / sqrt(2))), "PREDICTION_required_dtheta_at_prior_mean": (6.66 + mu) / 5.30})
        if pred == "+":
            r["sign_correct"] = bool(valid and dpar >= 0.1)
        elif pred == "-":
            r["sign_correct"] = bool(valid and dpar <= -0.1)
        elif pred == "<=0":
            r["sign_correct"] = bool(valid and dpar < 0.1)
        res["probes"][p] = r
    P = res["probes"]
    reach = [p for p, r in P.items() if r.get("valid") and r["rho_par"] >= 0.5]
    n_ok = sum(1 for p, r in P.items() if r["frozen_prediction"] is not None and r.get("sign_correct"))
    a, b = bool(reach), n_ok >= 4
    verdict = "PASS" if (a and b) else ("PARTIAL" if (a or b) else "FAIL")
    if verdict == "PASS" and all(P[p]["realizability"] == "iv" for p in reach):
        verdict = "PASS_PHYSICS_ONLY_REACH"
    led = [json.loads(l) for l in (RUN / "ledger.jsonl").read_text().splitlines()]
    res["gate"] = {"G0a_reach": a, "probes_reaching_rho_0.5": reach, "G0b_signs_correct": n_ok, "G0b_of": 6, "G0b": b, "verdict": verdict}
    res["cost"] = {"alloc_core_h": sum(x["alloc_core_h"] for x in led), "cpu_core_h": sum(x["cpu_s"] for x in led) / 3600, "units": len(led),
                   "ceiling": CEIL}
    wj(RUN / "G0_RESULTS.json", res)
    print(json.dumps(res["gate"], indent=1), json.dumps(res["cost"]))


if __name__ == "__main__":
    {"unit": lambda: unit(sys.argv[2]), "drive": drive, "report": report}[sys.argv[1]]()
