"""Stage 30 P4 — focused L21/L23 follow-up (P4_AMENDMENT_1.md). rl_cdftrsp python, -B. Writes only under stage30/p4/run.
  unit <uid>   one unit:  T1_<c>_s<k> neutral start | T2_<c>_<N1|N2>_s<k> cation | HS_<c>_<species> Hessian |
                          CS_L21_<N1|N2> self-clamp at theta(L21) | CF_L21_neutral / CF_L21_<N1|N2> clamp at theta0 | PB_L21_<N1|N2> PBE0 SP |
                          RP_L21_N2 replica
  drive        priority blocks E -> C (all-or-nothing) -> P -> R -> H23; strict reservation STOP 14.5; no launch while not on AC power
  report       zero QM -> run/P4_RESULTS.json
Protocol functions come unchanged from the frozen G0 module (stage30/g0/code/g0.py = verbatim Stage-27 copies); attach from the frozen P2 module;
hessian_thermo is a verbatim copy of stage28/phaseA/s28a.py (adds temperatures and frequency list); qrrho_dG verbatim from s28a_report.py."""
import contextlib, json, os, subprocess, sys, time
from pathlib import Path

import numpy as np

P4 = Path(__file__).resolve().parents[1]
ROOT = P4.parents[1]
sys.path.insert(0, str(ROOT / "stage30/g0/code"))
sys.path.insert(0, str(ROOT / "stage30/p2/code"))
import g0 as G    # noqa: E402  (frozen; functions only)
import p2 as P2M  # noqa: E402  (frozen; attach only)

RUN = P4 / "run"
BUILD = P4 / "build"
PY = sys.executable
THREADS = int(os.environ.get("OMP_NUM_THREADS", "4"))
HARTREE_KJ = 2625.4996
R_KJ = 8.314462618e-3
TH0, DTHETA, S_B, TAU = G.THETA0, 2.56143, -5.3034, -6.66
CEIL, STOP, LANES = 15.0, 14.5, 2
SITES = {"N1": 0, "N2": 1}
SEED_REP = 2026102130
TEMPS = (250.0, 298.15, 350.0, 400.0)
S27 = ROOT / "stage27/run/sp"
DELTA_TZ = (G.rj(S27 / "tzH2/result.json")["L_E"]["E_Eh"] - G.rj(S27 / "tzH1/result.json")["L_E"]["E_Eh"]) * HARTREE_KJ
DELTA_TZ_PBE0 = (G.rj(S27 / "tzH2/result.json")["L_M"]["E_Eh"] - G.rj(S27 / "tzH1/result.json")["L_M"]["E_Eh"]) * HARTREE_KJ
DELTA_TZ_S = -3.44                                                       # Stage-27 delta_s(tz; theta0), N2-N1 (MATHEMATICAL_FORMULATION.md section 5)
AC_CHECK = True


# ---------------------------------------------------------------------- verbatim copies (stage28/phaseA/s28a.py, s28a_report.py)
def hessian_thermo(mf):
    from pyscf.hessian import thermo
    t0 = time.time()
    with contextlib.redirect_stdout(open(os.devnull, "w")):
        h = mf.Hessian().kernel()
    fa = thermo.harmonic_analysis(mf.mol, h)
    f = np.asarray(fa["freq_wavenumber"])
    imag = [float(abs(v.imag)) for v in f if np.iscomplexobj(f) and abs(v.imag) > 1e-6]
    real = sorted(float(v.real) for v in f if not (np.iscomplexobj(f) and abs(v.imag) > 1e-6))
    byT = {}
    for T in TEMPS:
        th = thermo.thermo(mf, fa["freq_au"], T, 101325)
        E0 = th["E0"][0]
        byT[f"{T:.2f}"] = {"Hcorr_Eh": th["H_tot"][0] - E0, "Gcorr_Eh": th["G_tot"][0] - E0, "S_tot_Eh_per_K": th["S_tot"][0],
                           "S_vib_Eh_per_K": th["S_vib"][0], "ZPE_Eh": th["ZPE"][0]}
    th = thermo.thermo(mf, fa["freq_au"], 298.15, 101325)
    E0 = th["E0"][0]
    return {"wall_s": time.time() - t0, "imag_cm1": imag, "lowest_real_cm1": real[:3], "real_freqs_cm1": real, "n_freq": int(len(f)),
            "sym_number": int(th["sym_number"][0]), "rot_const_GHz": [float(v) for v in np.ravel(th["rot_const"][0])],
            "ZPE_Eh": th["ZPE"][0], "Hcorr_Eh": th["H_tot"][0] - E0, "Gcorr_Eh": th["G_tot"][0] - E0, "E0_Lgeo_Eh": E0, "by_T": byT}


def qrrho_dG(freqs, T=298.15, w0=100.0, alpha=4, Bav=1e-44):
    """Grimme quasi-RRHO correction to G (kJ/mol): -T * sum_i [S_q(nu_i) - S_harm(nu_i)]."""
    h, k, c = 6.62607015e-34, 1.380649e-23, 2.99792458e10
    out = 0.0
    for nu in freqs:
        if nu <= 0:
            continue
        x = h * c * nu / (k * T)
        Sv = R_KJ * (x / np.expm1(x) - np.log(1 - np.exp(-x)))
        mu = h / (8 * np.pi ** 2 * nu * c)
        mup = mu * Bav / (mu + Bav)
        Sr = R_KJ * (0.5 + np.log(np.sqrt(8 * np.pi ** 3 * mup * k * T / h ** 2)))
        w = 1 / (1 + (w0 / nu) ** alpha)
        out += w * Sv + (1 - w) * Sr - Sv
    return -T * out


# ---------------------------------------------------------------------- species bookkeeping
def res(uid):
    f = RUN / "units" / uid / "result.json"
    return G.rj(f) if f.exists() else None


def done(uid):
    r = res(uid)
    return r is not None and r.get("status") == "DONE"


def state_ok(r):
    """V-state at Tiers 1-2 (P2 rule): L_geo internal + external stability, L_E converged, gap >= 1 eV, graph preserved, ring planarity <= 0.10 A,
    proton mapping for cations."""
    if r is None or r.get("status") != "DONE":
        return False
    st = r["L_geo_stability"]
    ok = st["internal_stable"] and st["external_stable"] and r["L_E"]["converged"] and r["L_E"]["homo_lumo_gap_eV"] >= 1.0 \
        and r["graph_preserved"] and r["ring_planarity_A"] <= 0.10
    if "mapping" in r:
        ok = ok and r["mapping"]["proton_on_site"]
    return bool(ok)


def kept_neutral(c):
    recs = [r for r in (res(f"T1_{c}_s{k}") for k in (1, 2)) if r and r.get("status") == "DONE"]
    if not recs:
        return None
    return min(recs, key=lambda r: r["L_E"]["E_Eh"])


def cation_seed(c, uid):
    """N1H+/N2H+ s1 from the kept neutral; N2H+ s2 (conditional) from the lowest syn-N4 neutral when the kept neutral is syn-N2."""
    k = kept_neutral(c)
    if uid.endswith("_s1"):
        return k
    syn4 = [r for r in (res(f"T1_{c}_s{j}") for j in (1, 2)) if r and r.get("status") == "DONE" and r["tBu_rotamer"] == "syn-N4"]
    return min(syn4, key=lambda r: r["L_E"]["E_Eh"]) if syn4 else None


def needs_second_n2(c):
    k = kept_neutral(c)
    return bool(k and k["tBu_rotamer"] == "syn-N2" and cation_seed(c, f"T2_{c}_N2_s2") is not None)


def kept_cation(c, s):
    recs = [r for r in (res(f"T2_{c}_{s}_s{k}") for k in (1, 2)) if r and r.get("status") == "DONE"]
    return min(recs, key=lambda r: r["L_E"]["E_Eh"]) if recs else None


def tbu_label(x):
    d = [_dih(x, 1, 2, 6, m) for m in (7, 8, 9)]
    k = int(np.argmin([min(abs(v), 180 - abs(v)) for v in d]))
    return ("syn-N2" if abs(d[k]) < 90 else "syn-N4"), d


def _dih(x, a, b, c, d):
    b0, b1, b2 = x[a] - x[b], x[c] - x[b], x[d] - x[c]
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def pucker(sym, x):
    """Signed distances (A) of the three sp3 ring carbons of L21 (atoms 10-12) from the triazine plane."""
    c = x[:6] - x[:6].mean(0)
    n = np.linalg.svd(c)[2][-1]
    return [float((x[i] - x[:6].mean(0)) @ n) for i in (10, 11, 12)] if sym[10] == "C" and sym[11] == "C" and sym[12] == "C" else None


# ---------------------------------------------------------------------- one unit
def species_input(uid):
    """(symbols, start coordinates, charge, site, clamp_deg, kind)"""
    p = uid.split("_")
    kind, c = p[0], p[1]
    if kind == "T1":
        sym, x = G.read_xyz(BUILD / f"{c}_neutral_s{p[2][1:]}.xyz")
        return sym, x, 0, None, None, "opt"
    if kind == "T2":
        seed = cation_seed(c, uid)
        sym0, xn = G.read_xyz(RUN / "units" / seed["uid"] / "opt.xyz")
        sym, x = P2M.attach(list(sym0), xn, SITES[p[2]], "H")
        return sym, x, 1, SITES[p[2]], None, "opt"
    if kind == "HS":
        src = {"neutral": kept_neutral(c)}.get(p[2]) or kept_cation(c, p[2])
        sym, x = G.read_xyz(RUN / "units" / src["uid"] / "opt.xyz")
        return sym, x, src["charge"], None, None, "hess"
    if kind == "CS":                                                    # self-clamp: cation of the relaxed L21 at theta(L21)
        k = kept_neutral(c)
        sym0, xn = G.read_xyz(RUN / "units" / k["uid"] / "opt.xyz")
        sym, x = P2M.attach(list(sym0), xn, SITES[p[2]], "H")
        return sym, x, 1, SITES[p[2]], k["theta_N1N2C3_deg"], "opt_pbe0"
    if kind == "CF" and p[2] == "neutral":                              # same composition, theta clamped at theta0
        k = kept_neutral(c)
        sym, x = G.read_xyz(RUN / "units" / k["uid"] / "opt.xyz")
        return sym, x, 0, None, TH0, "opt_pbe0"
    if kind == "CF":
        sym0, xn = G.read_xyz(RUN / "units" / "CF_L21_neutral" / "opt.xyz")
        sym, x = P2M.attach(list(sym0), xn, SITES[p[2]], "H")
        return sym, x, 1, SITES[p[2]], TH0, "opt_pbe0"
    if kind == "PB":
        src = kept_cation(c, p[2])
        sym, x = G.read_xyz(RUN / "units" / src["uid"] / "opt.xyz")
        return sym, x, 1, SITES[p[2]], None, "sp_pbe0"
    if kind == "RP":
        src = kept_cation(c, p[2])
        sym, x = G.read_xyz(RUN / "units" / src["uid"] / "opt.xyz")
        rng = np.random.default_rng(SEED_REP)
        return sym, x + rng.uniform(-0.05, 0.05, x.shape), 1, SITES[p[2]], None, "opt"
    raise ValueError(uid)


def run_unit(uid):
    out = RUN / "units" / uid / "result.json"
    if out.exists():
        return
    wd = RUN / "units" / uid
    wd.mkdir(parents=True, exist_ok=True)
    w0, c0 = time.time(), time.process_time()
    rec = {"uid": uid, "threads": THREADS}
    try:
        sym, x0, charge, site, clamp, kind = species_input(uid)
        rec.update({"charge": charge, "clamp_deg": clamp, "kind": kind})
        if kind == "hess":
            src = {"neutral": kept_neutral(uid.split("_")[1])}.get(uid.split("_")[2]) or kept_cation(uid.split("_")[1], uid.split("_")[2])
            _, mf = G.mol_rks(sym, x0, charge, "def2-svp", "b3lyp", 4)
            mf.kernel()
            hs = hessian_thermo(mf)
            big = [v for v in hs["imag_cm1"] if v > 30.0]
            rec.update({"status": "DONE", "species_uid": src["uid"], "thermo": hs, "minimum": "VERIFIED_MINIMUM" if not big else "NOT_A_MINIMUM",
                        "imag_gt_30i": big})
            raise StopIteration
        if kind == "sp_pbe0":
            sp = G.single_point(sym, x0, charge, "pbe0", wd, "pbe0", stability=False)
            rec.update({"status": "DONE", "species_uid": kept_cation(uid.split("_")[1], uid.split("_")[2])["uid"], "L_M": sp})
            raise StopIteration
        xo, e, steps, t_opt, mf = G.optimise(sym, x0, charge, wd / "opt", clamp)
        G.write_xyz(wd / "opt.xyz", sym, xo, f"Stage-30 P4 {uid} B3LYP-D3(BJ)/def2-SVP charge {charge}" + ("" if clamp is None else f", clamp N1-N2-C3 = {clamp:.6f} deg"))
        stab = G.stability_lgeo(mf)
        sp = G.single_point(sym, xo, charge, "b3lyp", wd, "b3lyp", stability=False)
        pb = G.single_point(sym, xo, charge, "pbe0", wd, "pbe0", stability=False) if kind == "opt_pbe0" else None
        lab, tb = tbu_label(xo)
        rec.update({"status": "DONE", "E_Lgeo_Eh": e, "opt_steps": steps, "theta_N1N2C3_deg": G.angle(xo, 0, 1, 2), "L_geo_stability": stab, "L_E": sp,
                    "L_M": pb, "graph_preserved": G.graph(sym, x0) == G.graph(sym, xo), "ring_planarity_A": G.ring_planarity(xo),
                    "tBu_rotamer": lab, "N2-C3-Cq-Cme_deg": tb, "pucker_A": pucker(sym, xo),
                    "ring_angles_deg": {"C6N1N2": G.angle(xo, 5, 0, 1), "N1N2C3": G.angle(xo, 0, 1, 2), "N2C3N4": G.angle(xo, 1, 2, 3),
                                        "C3N4C5": G.angle(xo, 2, 3, 4), "N4C5C6": G.angle(xo, 3, 4, 5), "C5C6N1": G.angle(xo, 4, 5, 0)},
                    "timing_s": {"opt": t_opt, "stab": stab["wall_s"], "sp_b3lyp": sp["wall_s"], "sp_pbe0": pb["wall_s"] if pb else 0.0}})
        if uid.startswith("T2_"):
            rec["neutral_seed"] = cation_seed(uid.split("_")[1], uid)["uid"]
        if site is not None:                                            # Stage-28 mapping rule
            a = len(sym) - 1
            dsite = float(np.linalg.norm(xo[a] - xo[site]))
            other = min(float(np.linalg.norm(xo[a] - xo[i])) for i, s in enumerate(sym) if s != "H" and i != site)
            rec["mapping"] = {"proton_on_site": bool(dsite <= 1.10 and dsite < other), "d_site_A": dsite, "d_nearest_other_heavy_A": other}
    except StopIteration:
        pass
    except Exception as ex:
        rec.update({"status": "FAILED_TECHNICAL", "error": f"{type(ex).__name__}: {ex}"})
    rec["wall_s"], rec["cpu_s"] = time.time() - w0, time.process_time() - c0
    rec["alloc_core_h"] = rec["wall_s"] * THREADS / 3600
    rec["cpu_over_wall"] = rec["cpu_s"] / max(rec["wall_s"], 1e-9)
    G.wj(out, rec)
    with (RUN / "ledger.jsonl").open("a") as h:
        h.write(json.dumps({k: rec[k] for k in ("uid", "status", "wall_s", "cpu_s", "threads", "alloc_core_h", "cpu_over_wall")}
                           | {"time": time.strftime("%Y-%m-%dT%H:%M:%S")}) + "\n")
    print(json.dumps({k: rec.get(k) for k in ("uid", "status", "theta_N1N2C3_deg", "minimum", "alloc_core_h")}))


# ---------------------------------------------------------------------- budget
def estimates():
    e = G.rj(BUILD / "COST_ESTIMATE.json")
    m = {u["uid"]: u["central"] for u in e["units"]}
    for c in ("L21", "L23"):
        m[f"T2_{c}_N2_s2"] = m[f"T2_{c}_N2_s1"]
    return m


def group(uid):
    return "hess" if uid.startswith("HS_") else ("sp" if uid.startswith("PB_") else "opt")


def ratio(g):
    est = estimates()
    v = [res(u)["alloc_core_h"] / est[u] for u in est if group(u) == g and res(u) and res(u).get("status") == "DONE" and res(u).get("cpu_over_wall", 4) > 3.0]
    return float(np.median(v)) if v else 1.0


def projection(uid):
    return estimates()[uid] * ratio(group(uid))


def spent():
    f = RUN / "ledger.jsonl"
    return sum(json.loads(l)["alloc_core_h"] for l in f.read_text().splitlines()) if f.exists() else 0.0


def on_ac():
    if not AC_CHECK:
        return True
    try:
        return "AC Power" in subprocess.run(["pmset", "-g", "batt"], capture_output=True, text=True, timeout=20).stdout
    except Exception:
        return False


def launch(uid):
    (RUN / "logs").mkdir(parents=True, exist_ok=True)
    env = {**os.environ, "OMP_NUM_THREADS": str(THREADS), "MKL_NUM_THREADS": str(THREADS), "OPENBLAS_NUM_THREADS": str(THREADS)}
    return subprocess.Popen([PY, "-B", str(Path(__file__).resolve()), "unit", uid], cwd=str(P4), env=env,
                            stdout=open(RUN / "logs" / f"{uid}.log", "w"), stderr=subprocess.STDOUT)


def mark(uid, status, **kw):
    G.wj(RUN / "units" / uid / "result.json", {"uid": uid, "status": status, "alloc_core_h": 0.0, **kw})


def schedule(pending, ready, plan, tag, block_check=None):
    """Run `pending` uids in priority order; ready(uid) -> True / False (wait) / None (can never run)."""
    running = {}
    while pending or running:
        for u, p in list(running.items()):
            if p.poll() is not None:
                running.pop(u)
        progressed = False
        for u in list(pending):
            if len(running) >= LANES:
                break
            if (RUN / "units" / u / "result.json").exists():
                pending.remove(u)
                continue
            rd = ready(u)
            if rd is None:
                mark(u, "NOT_APPLICABLE")
                pending.remove(u)
                progressed = True
                continue
            if not rd:
                continue
            if not on_ac():
                plan["ac_waits"].append(time.strftime("%H:%M:%S"))
                G.wj(RUN / "PLAN.json", plan)
                time.sleep(30)
                break
            proj = projection(u)
            reserved = sum(projection(r) for r in running)
            ok = spent() + reserved + proj <= STOP
            plan["decisions"].append({"phase": tag, "uid": u, "time": time.strftime("%H:%M:%S"), "spent": spent(), "reserved": reserved, "projection": proj, "launch": ok})
            pending.remove(u)
            if ok:
                running[u] = launch(u)
            else:
                mark(u, "NOT_RUN_BUDGET", projection=proj)
            progressed = True
            G.wj(RUN / "PLAN.json", plan)
        if not progressed:
            time.sleep(5)


def drive():
    RUN.mkdir(parents=True, exist_ok=True)
    plan = {"started": time.strftime("%Y-%m-%dT%H:%M:%S"), "decisions": [], "ac_waits": [], "blocks": {}}
    schedule([f"T1_{c}_s{k}" for c in ("L21", "L23") for k in (1, 2)], lambda u: True, plan, "E-T1")

    def t2_ready(u):
        c = u.split("_")[1]
        if kept_neutral(c) is None or not state_ok(kept_neutral(c)):
            return None
        if u.endswith("_s2"):
            return True if needs_second_n2(c) else None
        return True
    schedule([f"T2_{c}_{s}_s{k}" for c in ("L21", "L23") for s, k in (("N1", 1), ("N2", 1), ("N2", 2))], t2_ready, plan, "E-T2")

    def hs_ready(u):
        c, s = u.split("_")[1], u.split("_")[2]
        r = kept_neutral(c) if s == "neutral" else kept_cation(c, s)
        return True if (r is not None and state_ok(r)) else None
    schedule(["HS_L21_neutral", "HS_L21_N2", "HS_L21_N1"], hs_ready, plan, "E-HS")
    # block C: launched only if the whole block fits (a partial counterfactual set cannot give A_par)
    C = ["CS_L21_N1", "CS_L21_N2", "CF_L21_neutral", "CF_L21_N1", "CF_L21_N2"]
    valid21 = kept_neutral("L21") is not None and state_ok(kept_neutral("L21"))
    need = sum(projection(u) for u in C)
    fitC = valid21 and spent() + need <= STOP
    plan["blocks"]["C"] = {"time": time.strftime("%H:%M:%S"), "spent": spent(), "block_projection": need, "launch": fitC}
    G.wj(RUN / "PLAN.json", plan)
    if fitC:
        schedule(C[:3], lambda u: True, plan, "C")
        schedule(C[3:], lambda u: True if done("CF_L21_neutral") else None, plan, "C")
    else:
        for u in C:
            mark(u, "NOT_RUN_BUDGET" if valid21 else "NOT_APPLICABLE", block_projection=need)
    cat_ok = lambda u: True if (kept_cation("L21", u.split("_")[2]) is not None and state_ok(kept_cation("L21", u.split("_")[2]))) else None
    schedule(["PB_L21_N1", "PB_L21_N2"], cat_ok, plan, "P")
    schedule(["RP_L21_N2"], cat_ok, plan, "R")
    schedule(["HS_L23_neutral", "HS_L23_N2", "HS_L23_N1"], hs_ready, plan, "H23")
    plan["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    G.wj(RUN / "PLAN.json", plan)
    (RUN / "DRIVE_DONE").write_text(plan["finished"])


# ---------------------------------------------------------------------- outcomes (zero QM)
def E_LE(r):
    return r["L_E"]["E_Eh"] * HARTREE_KJ


def report():
    pred = G.rj(BUILD / "PREDICTION.json")
    comp, p21 = pred["components"], pred["prediction"]["L21_additive"]
    out = {"constants": {"theta0": TH0, "delta_tz_B3LYP": DELTA_TZ, "delta_tz_PBE0": DELTA_TZ_PBE0, "delta_s_tz_theta0": DELTA_TZ_S, "tau": TAU, "s_B": S_B},
           "prediction_frozen": pred["prediction"], "species": {}}
    mol = {}
    for c in ("L21", "L23"):
        n = kept_neutral(c)
        starts = {f"s{k}": ({kk: res(f"T1_{c}_s{k}").get(kk) for kk in ("status", "theta_N1N2C3_deg", "tBu_rotamer", "E_Lgeo_Eh")}
                            | {"E_LE_rel_kJ": (E_LE(res(f"T1_{c}_s{k}")) - E_LE(n)) if (n and done(f"T1_{c}_s{k}")) else None}) if res(f"T1_{c}_s{k}") else None
                  for k in (1, 2)}
        cat = {}
        for s in ("N1", "N2"):
            k = kept_cation(c, s)
            allc = {f"s{j}": ({kk: res(f"T2_{c}_{s}_s{j}").get(kk) for kk in ("status", "theta_N1N2C3_deg", "tBu_rotamer", "neutral_seed")}
                              | {"E_LE_rel_kJ": (E_LE(res(f"T2_{c}_{s}_s{j}")) - E_LE(k)) if (k and done(f"T2_{c}_{s}_s{j}")) else None})
                    if res(f"T2_{c}_{s}_s{j}") else None for j in (1, 2)}
            cat[s] = None if k is None else {"uid": k["uid"], "theta": k["theta_N1N2C3_deg"], "state_ok": state_ok(k), "gap_eV": k["L_E"]["homo_lumo_gap_eV"],
                                              "stability": k["L_geo_stability"], "mapping": k["mapping"], "tBu_rotamer": k["tBu_rotamer"],
                                              "ring_planarity_A": k["ring_planarity_A"], "pucker_A": k.get("pucker_A"), "starts": allc}
        m = {"neutral": None if n is None else {"uid": n["uid"], "theta": n["theta_N1N2C3_deg"], "dtheta_par": n["theta_N1N2C3_deg"] - TH0,
                                               "rho_par": (n["theta_N1N2C3_deg"] - TH0) / DTHETA, "state_ok": state_ok(n), "gap_eV": n["L_E"]["homo_lumo_gap_eV"],
                                               "stability": n["L_geo_stability"], "tBu_rotamer": n["tBu_rotamer"], "pucker_A": n.get("pucker_A"),
                                               "ring_planarity_A": n["ring_planarity_A"], "ring_angles_deg": n["ring_angles_deg"], "starts": starts},
             "cations": cat}
        if n and all(cat[s] for s in ("N1", "N2")) and state_ok(n) and all(cat[s]["state_ok"] for s in ("N1", "N2")):
            d = E_LE(kept_cation(c, "N2")) - E_LE(kept_cation(c, "N1"))
            m.update({"delta_N2_N1": d, "N_par": d - DELTA_TZ, "A_pred": S_B * m["neutral"]["dtheta_par"]})
            m["rest_est"] = m["N_par"] - m["A_pred"]
            m["A_pred_over_N"] = m["A_pred"] / m["N_par"]
            m["cation_dtheta_vs_tz"] = {"N1": cat["N1"]["theta"] - G.rj(S27 / "tzH1/result.json")["theta_N1N2C3_deg"],
                                        "N2": cat["N2"]["theta"] - G.rj(S27 / "tzH2/result.json")["theta_N1N2C3_deg"]}
        mol[c] = m
    out["species"] = mol
    L21, L23 = mol["L21"], mol["L23"]
    # Tier-2 apparent class and P2 flag (unchanged rules)
    if "N_par" in L21:
        N = L21["N_par"]
        L21["apparent_class"] = ("APPARENT_TARGET_MET" if N <= TAU else "APPARENT_PARTIAL" if N <= -1.0 else "APPARENT_NONE" if abs(N) < 1.0 else "APPARENT_OPPOSITE")
        if L21["apparent_class"] == "APPARENT_TARGET_MET":
            L21["flag"] = "E1_CANDIDATE_UNCERTIFIED" if (L21["neutral"]["rho_par"] >= 0.5 and L21["A_pred_over_N"] >= 0.5) else "E2_CANDIDATE_UNCERTIFIED"
    # additivity (P4_AMENDMENT_1 section 4; bands frozen there)
    add = {}
    if L21["neutral"]:
        e = L21["neutral"]["dtheta_par"] - p21["dtheta_par"]
        add["theta_L21_parent_frame"] = {"observed": L21["neutral"]["dtheta_par"], "additive": p21["dtheta_par"], "epsilon": e, "ratio": L21["neutral"]["dtheta_par"] / p21["dtheta_par"],
                                         "class": "ADDITIVE" if abs(e) <= 0.25 else ("SUBADDITIVE" if e < 0 else "SUPERADDITIVE"),
                                         "csv_sign_prediction_(>L02_and_>P5)": bool(L21["neutral"]["dtheta_par"] > comp["L02"]["dtheta_par"] and L21["neutral"]["dtheta_par"] > comp["P5"]["dtheta_par"])}
    if L23["neutral"]:
        p23 = pred["prediction"]["L23_additive"]
        e = L23["neutral"]["dtheta_par"] - p23["dtheta_par"]
        add["theta_L23_parent_frame"] = {"observed": L23["neutral"]["dtheta_par"], "additive": p23["dtheta_par"], "epsilon": e,
                                         "class": "ADDITIVE" if abs(e) <= 0.25 else ("SUBADDITIVE" if e < 0 else "SUPERADDITIVE")}
    if L21["neutral"] and L23["neutral"]:
        o = L21["neutral"]["theta"] - L23["neutral"]["theta"]
        a = pred["prediction"]["matched_L21_minus_L23"]["equals_P5_minus_M"]["dtheta"]
        add["theta_matched_L21_minus_L23"] = {"observed": o, "rho_ref": o / DTHETA, "P5_minus_M": a, "epsilon": o - a,
                                              "class": "ADDITIVE" if abs(o - a) <= 0.25 else ("SUBADDITIVE" if o - a < 0 else "SUPERADDITIVE")}
    for c, key, padd in (("L21", "N_L21_parent_frame", p21["N_par"]), ("L23", "N_L23_parent_frame", pred["prediction"]["L23_additive"]["N_par"])):
        if "N_par" in mol[c]:
            e = mol[c]["N_par"] - padd
            band = max(1.0, 0.25 * abs(padd))
            add[key] = {"observed": mol[c]["N_par"], "additive": padd, "epsilon": e, "band": band,
                        "class": "ADDITIVE" if abs(e) <= band else ("MORE_N2_FAVOURING" if e < 0 else "LESS_N2_FAVOURING")}
    if "N_par" in L21 and "N_par" in L23:
        o = L21["delta_N2_N1"] - L23["delta_N2_N1"]
        a = pred["prediction"]["matched_L21_minus_L23"]["equals_P5_minus_M"]["N"]
        band = max(1.0, 0.25 * abs(a))
        add["N_matched_L21_minus_L23"] = {"observed": o, "P5_minus_M": a, "epsilon": o - a, "band": band,
                                          "class": "ADDITIVE" if abs(o - a) <= band else ("MORE_N2_FAVOURING" if o - a < 0 else "LESS_N2_FAVOURING"),
                                          "A_pred_ref": S_B * (L21["neutral"]["theta"] - L23["neutral"]["theta"])}
        add["N_matched_L21_minus_L23"]["rest_ref_est"] = o - add["N_matched_L21_minus_L23"]["A_pred_ref"]
    out["additivity"] = add
    # Hessians
    hs = {}
    for u in ("HS_L21_neutral", "HS_L21_N2", "HS_L21_N1", "HS_L23_neutral", "HS_L23_N2", "HS_L23_N1"):
        r = res(u)
        hs[u] = None if r is None else {k: r.get(k) for k in ("status", "species_uid", "minimum", "imag_gt_30i", "alloc_core_h", "cpu_over_wall")} | \
            ({"imag_cm1": r["thermo"]["imag_cm1"], "lowest_real_cm1": r["thermo"]["lowest_real_cm1"]} if r.get("thermo") else {})
    out["hessians"] = hs
    # counterfactual decomposition (formulation section 5), only if the whole block ran
    dec = None
    if all(done(u) for u in ("CS_L21_N1", "CS_L21_N2", "CF_L21_N1", "CF_L21_N2")) and "N_par" in L21:
        sX = E_LE(res("CS_L21_N2")) - E_LE(res("CS_L21_N1"))
        sCF = E_LE(res("CF_L21_N2")) - E_LE(res("CF_L21_N1"))
        A = sX - sCF
        C = sCF - DELTA_TZ_S
        R = (L21["delta_N2_N1"] - sX) - (DELTA_TZ - DELTA_TZ_S)
        states = all(state_ok(res(u)) for u in ("CS_L21_N1", "CS_L21_N2", "CF_L21_neutral", "CF_L21_N1", "CF_L21_N2"))
        pm = lambda u: res(u)["L_M"]["E_Eh"] * HARTREE_KJ
        A_pbe0 = (pm("CS_L21_N2") - pm("CS_L21_N1")) - (pm("CF_L21_N2") - pm("CF_L21_N1"))
        dec = {"delta_s_X_thetaX": sX, "delta_s_CF_theta0": sCF, "A_par": A, "C_par": C, "R_par": R, "sum": A + C + R, "N_par": L21["N_par"], "A_par_PBE0": A_pbe0,
               "states_ok": states, "V2_AGREE": bool(abs(A - L21["A_pred"]) <= max(1.0, 0.25 * abs(L21["A_pred"])) and (abs(L21["A_pred"]) < 1 or np.sign(A) == np.sign(L21["A_pred"]))),
               "gamma": A / L21["N_par"], "V4": bool(A < 0 and L21["N_par"] < 0 and A / L21["N_par"] >= 0.5),
               "strain_CF_neutral_kJ": (E_LE(res("CF_L21_neutral")) - E_LE(kept_neutral("L21")))}
    out["decomposition"] = dec
    # E1 criteria V1-V7 (BENCHMARK_AND_BASELINES section 3; unchanged)
    V = {}
    if L21["neutral"]:
        r = L21["neutral"]["rho_par"]
        V["V1"] = {"rho_par": r, "class": "SUSTAINED" if r >= 0.5 else "WEAK" if r >= 0.2 else "NONE" if abs(r) < 0.2 else "OPPOSITE"}
    V["V2"] = {"status": "EVALUATED", "AGREE": dec["V2_AGREE"]} if dec else {"status": "NOT_RUN"}
    pb = [res("PB_L21_N1"), res("PB_L21_N2")]
    rp = res("RP_L21_N2")
    u_num = None
    if rp and rp.get("status") == "DONE" and kept_cation("L21", "N2"):
        u_num = max(0.05, abs(E_LE(rp) - E_LE(kept_cation("L21", "N2"))))
    if "N_par" in L21:
        N = L21["N_par"]
        v3 = {"N_par": N, "meets_tau": N <= TAU, "u_num": u_num}
        if all(p and p.get("status") == "DONE" for p in pb):
            Np = (pb[1]["L_M"]["E_Eh"] - pb[0]["L_M"]["E_Eh"]) * HARTREE_KJ - DELTA_TZ_PBE0
            v3.update({"N_PBE0": Np, "u_meth": abs(N - Np)})
            v3["RESOLVED"] = bool(abs(N) >= 1.0 and u_num is not None and abs(N) >= 3 * u_num and np.sign(Np) == np.sign(N) and abs(Np) >= 1.0 and abs(N - Np) < abs(N))
            v3["RESOLVED_status"] = "EVALUATED" if u_num is not None else "INCOMPLETE (no replica u_num)"
        else:
            v3["RESOLVED_status"] = "NOT_EVALUATED (no PBE0)"
        V["V3"] = v3
        V["V5"] = {"N_agree": (abs(N - v3["N_PBE0"]) <= max(1.0, 0.25 * abs(N))) if "N_PBE0" in v3 else None,
                   "A_agree": (abs(dec["A_par"] - dec["A_par_PBE0"]) <= max(1.0, 0.25 * abs(dec["A_par"]))) if dec else None,
                   "status": "EVALUATED" if ("N_PBE0" in v3 and dec) else "INCOMPLETE"}
    V["V4"] = {"status": "EVALUATED", "pass": dec["V4"], "gamma": dec["gamma"]} if dec else {"status": "NOT_RUN", "A_pred_over_N_estimate": L21.get("A_pred_over_N")}
    h1, h2 = res("HS_L21_N1"), res("HS_L21_N2")
    if h1 and h2 and h1.get("status") == "DONE" and h2.get("status") == "DONE":
        dG = (E_LE(kept_cation("L21", "N2")) + h2["thermo"]["Gcorr_Eh"] * HARTREE_KJ) - (E_LE(kept_cation("L21", "N1")) + h1["thermo"]["Gcorr_Eh"] * HARTREE_KJ)
        t1, t2 = G.rj(S27 / "tzH1/result.json"), G.rj(S27 / "tzH2/result.json")
        dGtz = (t2["L_E"]["E_Eh"] + t2["thermo"]["Gcorr_Eh"] - t1["L_E"]["E_Eh"] - t1["thermo"]["Gcorr_Eh"]) * HARTREE_KJ
        ddG = dG - dGtz
        V["V6"] = {"ddG298_vs_tz": ddG, "sign_matches_N": bool(np.sign(ddG) == np.sign(L21.get("N_par", 0))),
                   "magnitude_ge_half_N": bool(abs(ddG) >= 0.5 * abs(L21.get("N_par", 0))),
                   "T_range_and_qRRHO": "NOT_EVALUATED: Stage-27 parent records hold 298 K corrections only (no frequency list)",
                   "L21_only_dG_by_T": {T: (E_LE(kept_cation("L21", "N2")) + h2["thermo"]["by_T"][T]["Gcorr_Eh"] * HARTREE_KJ)
                                        - (E_LE(kept_cation("L21", "N1")) + h1["thermo"]["by_T"][T]["Gcorr_Eh"] * HARTREE_KJ) for T in h1["thermo"]["by_T"]},
                   "L21_only_dG298_qRRHO_shift": qrrho_dG(h2["thermo"]["real_freqs_cm1"]) - qrrho_dG(h1["thermo"]["real_freqs_cm1"]),
                   "status": "PARTIAL"}
    else:
        V["V6"] = {"status": "NOT_RUN"}
    hs21 = [hs.get(u) for u in ("HS_L21_neutral", "HS_L21_N1", "HS_L21_N2")]
    V["V7"] = {"minima": {u: (h or {}).get("minimum") or (h or {}).get("status") for u, h in zip(("neutral", "N1H+", "N2H+"), hs21)},
               "states_ok": bool(L21["neutral"] and L21["neutral"]["state_ok"] and all(L21["cations"][s] and L21["cations"][s]["state_ok"] for s in ("N1", "N2"))),
               "replica": {"u_num": u_num} if u_num is not None else "NOT_RUN",
               "conformers": "lowest of the declared starts (P4_AMENDMENT_1 section 2)"}
    V["V7"]["pass"] = bool(V["V7"]["states_ok"] and all(v == "VERIFIED_MINIMUM" for v in V["V7"]["minima"].values()) and u_num is not None)
    required = {"V1": V.get("V1", {}).get("class") == "SUSTAINED", "V2": V["V2"].get("AGREE") is True, "V3": bool(V.get("V3", {}).get("meets_tau") and V.get("V3", {}).get("RESOLVED")),
                "V4": V["V4"].get("pass") is True, "V5": bool(V.get("V5", {}).get("N_agree") and V.get("V5", {}).get("A_agree")),
                "V6": False, "V7": V["V7"]["pass"]}
    unperformed = [k for k, st in (("V2", V["V2"].get("status")), ("V4", V["V4"].get("status")), ("V5", V.get("V5", {}).get("status")),
                                   ("V6", "INCOMPLETE" if V["V6"].get("status") != "EVALUATED" else "EVALUATED")) if st != "EVALUATED"]
    if V["V7"]["replica"] == "NOT_RUN" or any(v != "VERIFIED_MINIMUM" for v in V["V7"]["minima"].values()):
        unperformed.append("V7")
    if V.get("V3", {}).get("RESOLVED_status") != "EVALUATED":
        unperformed.append("V3 (RESOLVED)")
    failed = [k for k, bad in (("V1", "V1" in V and V["V1"]["class"] != "SUSTAINED"),
                               ("V3 (tau)", "V3" in V and not V["V3"]["meets_tau"]),
                               ("V3 (RESOLVED)", V.get("V3", {}).get("RESOLVED_status") == "EVALUATED" and V["V3"].get("RESOLVED") is False),
                               ("V2", V["V2"].get("status") == "EVALUATED" and not V["V2"]["AGREE"]),
                               ("V4", V["V4"].get("status") == "EVALUATED" and not V["V4"]["pass"]),
                               ("V7 (state or minimum)", (not V["V7"]["states_ok"]) or any(v == "NOT_A_MINIMUM" for v in V["V7"]["minima"].values())),
                               ("Tier 1-2 incomplete", "N_par" not in L21)) if bad]
    out["criteria"] = V
    out["E1_failed_criteria"] = failed
    out["E1_verdict"] = ("NOT_E1" if failed else "E1_NOT_DETERMINABLE_CERTIFICATION_INCOMPLETE" if unperformed else
                         ("E1" if all(required.values()) else "NOT_E1"))
    out["unperformed_certification"] = unperformed
    out["required_status"] = required
    led = [json.loads(l) for l in (RUN / "ledger.jsonl").read_text().splitlines()] if (RUN / "ledger.jsonl").exists() else []
    out["cost"] = {"alloc_core_h": sum(x["alloc_core_h"] for x in led), "cpu_core_h": sum(x["cpu_s"] for x in led) / 3600, "units": len(led),
                   "low_cpu_over_wall_units": [x["uid"] for x in led if x.get("cpu_over_wall", 4) < 3.0], "ceiling": CEIL, "stop": STOP}
    G.wj(RUN / "P4_RESULTS.json", out)
    print(json.dumps({"E1_verdict": out["E1_verdict"], "unperformed": unperformed, "cost": out["cost"]}, indent=1))


if __name__ == "__main__":
    {"unit": lambda: run_unit(sys.argv[2]), "drive": drive, "report": report}[sys.argv[1]]()
