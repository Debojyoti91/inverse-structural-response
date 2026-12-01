"""Stage 30 P2 core screen (P2_AMENDMENT_1.md). rl_cdftrsp python, -B. Writes only under stage30/p2/run.
  unit <uid>   one species unit (T1 neutral start / T2 cation start / HS Hessian)
  drive        Tier 1 -> Tier 2 (all 19) -> minimum checks -> diagnostic Hessians, budget rule 24.5 alloc core-h, 2 lanes x 4 threads
  report       zero QM: per-candidate outcomes -> run/P2_RESULTS.json
Protocol functions come unchanged from the frozen G0 module (stage30/g0/code/g0.py, itself verbatim Stage-27 copies);
attach / unit / hessian_thermo are verbatim copies of stage27/s27_build.py and stage27/s27.py (textual identity tested in p2_tests.py)."""
import contextlib, json, os, subprocess, sys, time
from pathlib import Path

import numpy as np

P2 = Path(__file__).resolve().parents[1]
ROOT = P2.parents[1]
sys.path.insert(0, str(ROOT / "stage30/g0/code"))
import g0 as G   # noqa: E402  (frozen G0 module; functions only)

RUN = P2 / "run"
G0RUN = ROOT / "stage30/g0/run"
LIB = ROOT / "stage30/p0/library"
PY = sys.executable
THREADS = int(os.environ.get("OMP_NUM_THREADS", "4"))
HARTREE_KJ = 2625.4996
DELTA_TZ = (-280.71713499027265 - (-280.71291785351593)) * HARTREE_KJ      # stage27 tzH2 - tzH1, L_E
DELTA_M = (-359.3975722981579 - (-359.3938873966965)) * HARTREE_KJ         # stage28 MH2 - MH1, L_E
TAU, S_B, DTHETA = -6.66, -5.3034, 2.56143
CEIL, STOP, LANES = 25.0, 24.5, 2
CORE = ["L01", "L02", "L03", "L04", "L05", "L06", "L07", "L08", "L09", "L10", "L11", "L12", "L13", "L14", "L16", "L17", "L18", "L19", "L20"]
FAMILY = {**{k: "C3" for k in CORE[:11]}, "L12": "ANN_SAT", "L13": "ANN_SAT", "L14": "ANN_AROM", "L16": "ANN_HET",
          **{k: "ELEC" for k in ("L17", "L18", "L19", "L20")}}
G0_PROBES = {"L02", "L03", "L04", "L05", "L09", "L12", "L13", "L14"}
NEW_T1 = {"L01": 1, "L06": 2, "L07": 1, "L08": 2, "L10": 1, "L11": 1, "L16": 1, "L17": 1, "L18": 1, "L19": 1, "L20": 1}
SITES = {"N1": 0, "N2": 1}


# ---------------------------------------------------------------------- verbatim copies (stage27/s27_build.py, stage27/s27.py)
def unit(v):
    return v / np.linalg.norm(v)


def attach(sym, x, site, add):
    """Proton (N-H 1.02 A) or methyl (N-C 1.48 A) on ring atom `site`, along the external bisector of its ring angle; appended last."""
    k = site
    v = unit(2 * x[k] - x[(k - 1) % 6] - x[(k + 1) % 6])
    if add == "H":
        return sym + ["H"], np.vstack([x, x[k] + 1.02 * v])
    c = x[k] + 1.48 * v
    return sym + ["C", "H", "H", "H"], np.vstack([x, c, *methyl_h(x[k], c, 30.0)])


def hessian_thermo(mf):
    from pyscf.hessian import thermo
    t0 = time.time()
    with contextlib.redirect_stdout(open(os.devnull, "w")):
        h = mf.Hessian().kernel()
    fa = thermo.harmonic_analysis(mf.mol, h)
    th = thermo.thermo(mf, fa["freq_au"], 298.15, 101325)
    f = np.asarray(fa["freq_wavenumber"])
    imag = [float(abs(v.imag)) for v in f if np.iscomplexobj(f) and abs(v.imag) > 1e-6]
    real = sorted(float(v.real) for v in f if not (np.iscomplexobj(f) and abs(v.imag) > 1e-6))
    E0 = th["E0"][0]
    return {"wall_s": time.time() - t0, "imag_cm1": imag, "lowest_real_cm1": real[:3], "n_freq": int(len(f)), "sym_number": int(th["sym_number"][0]),
            "ZPE_Eh": th["ZPE"][0], "Hcorr_Eh": th["H_tot"][0] - E0, "Gcorr_Eh": th["G_tot"][0] - E0, "E0_Lgeo_Eh": E0}


def methyl_h(*a, **k):                                                  # never used for add="H"; present so attach is self-contained
    raise RuntimeError("methyl attachment not used in Stage 30")


# ---------------------------------------------------------------------- unit registry
def t1_units():
    return [(f"T1_{c}_s{k}", c, k) for c in sorted(NEW_T1, key=lambda c: json.loads((ROOT / "stage30/COST_PROJECTION.json").read_text())["candidates"][c]["tier1"])
            for k in range(1, NEW_T1[c] + 1)]


def neutral_records(c):
    """All neutral start records of candidate c (G0 or P2)."""
    if c in G0_PROBES:
        out = []
        for u, cand, _ in G.UNITS:
            if cand == c and "imino" not in u:
                out.append((G0RUN / "units" / u, G.rj(G0RUN / "units" / u / "result.json")))
        return out
    return [(RUN / "units" / u, G.rj(RUN / "units" / u / "result.json")) for u, cc, _ in t1_units() if cc == c and (RUN / "units" / u / "result.json").exists()]


def kept_neutral(c):
    recs = [(d, r) for d, r in neutral_records(c) if r.get("status") == "DONE"]
    if not recs:
        return None, None, []
    d, r = min(recs, key=lambda t: t[1]["L_E"]["E_Eh"])
    return d, r, recs


def cation_starts(c):
    d, r, recs = kept_neutral(c)
    if d is None:
        return []
    starts = [d]
    if c in ("L06", "L08"):
        for d2, r2 in recs:
            if d2 != d and abs(r2["L_E"]["E_Eh"] - r["L_E"]["E_Eh"]) * HARTREE_KJ > 0.1:
                starts.append(d2)
    return starts


def run_unit(uid):
    out = RUN / "units" / uid / "result.json"
    if out.exists():
        return
    wd = RUN / "units" / uid
    wd.mkdir(parents=True, exist_ok=True)
    w0, c0 = time.time(), time.process_time()
    rec = {"uid": uid, "threads": THREADS}
    try:
        kind, c = uid.split("_")[0], uid.split("_")[1]
        if kind == "T1":
            k = int(uid.split("_s")[-1])
            sym, x0 = G.read_xyz(LIB / c / f"neutral_start{k}.xyz")
            charge, site = 0, None
        elif kind == "T2":
            site_lbl, k = uid.split("_")[2], int(uid.split("_s")[-1])
            nd = cation_starts(c)[k - 1]
            sym0, xn = G.read_xyz(nd / "opt.xyz")
            sym, x0 = attach(list(sym0), xn, SITES[site_lbl], "H")
            charge, site = 1, SITES[site_lbl]
            rec["neutral_seed"] = str(nd.relative_to(ROOT))
        else:                                                           # HS_<c>_<species uid dir>
            src = Path(json.loads((RUN / "hs_plan.json").read_text())[uid])
            sym, xo = G.read_xyz(src / "opt.xyz")
            charge = 1 if "/T2_" in str(src) else 0
            _, mf = G.mol_rks(sym, xo, charge, "def2-svp", "b3lyp", 4)
            mf.kernel()
            hs = hessian_thermo(mf)
            big = [v for v in hs["imag_cm1"] if v > 30.0]
            rec.update({"status": "DONE", "species_dir": str(src.relative_to(ROOT)), "charge": charge, "thermo": hs,
                        "minimum": "VERIFIED_MINIMUM" if not big else "NOT_A_MINIMUM", "imag_gt_30i": big})
            raise StopIteration
        rec["start_heavy_graph"] = G.graph([s for s in sym], x0)
        xo, e, steps, t_opt, mf = G.optimise(sym, x0, charge, wd / "opt")
        G.write_xyz(wd / "opt.xyz", sym, xo, f"Stage-30 P2 {uid} B3LYP-D3(BJ)/def2-SVP charge {charge}")
        stab = G.stability_lgeo(mf)
        sp = G.single_point(sym, xo, charge, "b3lyp", wd, "b3lyp", stability=False)
        g_start, g_end = G.graph(sym, x0), G.graph(sym, xo)
        rec.update({"status": "DONE", "charge": charge, "E_Lgeo_Eh": e, "opt_steps": steps, "theta_N1N2C3_deg": G.angle(xo, 0, 1, 2),
                    "L_geo_stability": stab, "L_E": sp, "graph_preserved": g_start == g_end, "ring_planarity_A": G.ring_planarity(xo),
                    "ring_angles_deg": {"C6N1N2": G.angle(xo, 5, 0, 1), "N1N2C3": G.angle(xo, 0, 1, 2), "N2C3N4": G.angle(xo, 1, 2, 3),
                                        "C3N4C5": G.angle(xo, 2, 3, 4), "N4C5C6": G.angle(xo, 3, 4, 5), "C5C6N1": G.angle(xo, 4, 5, 0)},
                    "timing_s": {"opt": t_opt, "stab": stab["wall_s"], "sp_b3lyp": sp["wall_s"]}})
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
    G.wj(out, rec)
    with (RUN / "ledger.jsonl").open("a") as h:
        h.write(json.dumps({k: rec[k] for k in ("uid", "status", "wall_s", "cpu_s", "threads", "alloc_core_h")} | {"time": time.strftime("%Y-%m-%dT%H:%M:%S")}) + "\n")
    print(json.dumps({k: rec.get(k) for k in ("uid", "status", "theta_N1N2C3_deg", "E_Lgeo_Eh", "minimum", "alloc_core_h")}))


# ---------------------------------------------------------------------- projections and budget
def cp():
    return json.loads((ROOT / "stage30/COST_PROJECTION.json").read_text())["candidates"]


def g0_ratio():
    """Median measured/model ratio of the completed G0 neutral units (Tier-1 calibration)."""
    vals = []
    for u, _, _ in G.UNITS:
        d = G.rj(G0RUN / "units" / u / "result.json")
        vals.append(d["alloc_core_h"] / G.model_projection(u))
    return float(np.median(vals))


def cation_model(c):
    return cp()[c]["tier2"] / 2.0                                       # per cation (Tier-2 model covers 2 cations + SPs)


def cation_ratio():
    v = []
    for f in (RUN / "units").glob("T2_*/result.json"):
        d = G.rj(f)
        if d.get("status") == "DONE":
            v.append(d["alloc_core_h"] / cation_model(d["uid"].split("_")[1]))
    return float(np.median(v)) if v else 1.0


def projection(uid):
    kind, c = uid.split("_")[0], uid.split("_")[1]
    if kind == "T1":
        return cp()[c]["tier1"] / NEW_T1[c] * 1.10 * g0_ratio()
    if kind == "T2":
        return cation_model(c) * cation_ratio()
    src = Path(json.loads((RUN / "hs_plan.json").read_text())[uid])
    return 0.90 * G.rj(src / "result.json")["alloc_core_h"]


def spent():
    f = RUN / "ledger.jsonl"
    return sum(json.loads(l)["alloc_core_h"] for l in f.read_text().splitlines()) if f.exists() else 0.0


def launch(uid):
    (RUN / "logs").mkdir(parents=True, exist_ok=True)
    env = {**os.environ, "OMP_NUM_THREADS": str(THREADS), "MKL_NUM_THREADS": str(THREADS), "OPENBLAS_NUM_THREADS": str(THREADS)}
    return subprocess.Popen([PY, "-B", str(Path(__file__).resolve()), "unit", uid], cwd=str(P2), env=env,
                            stdout=open(RUN / "logs" / f"{uid}.log", "w"), stderr=subprocess.STDOUT)


def schedule(pending, ready, plan, tag):
    """Run `pending` uids (list, priority order); ready(uid) tells whether dependencies are met."""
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
            if not ready(u):
                continue
            proj = projection(u)
            reserved = sum(projection(r) for r in running)
            ok = spent() + reserved + proj <= STOP
            plan["decisions"].append({"phase": tag, "uid": u, "time": time.strftime("%H:%M:%S"), "spent": spent(), "reserved": reserved, "projection": proj, "launch": ok})
            pending.remove(u)
            if ok:
                running[u] = launch(u)
            else:
                G.wj(RUN / "units" / u / "result.json", {"uid": u, "status": "NOT_RUN_BUDGET", "projection": proj, "alloc_core_h": 0.0})
            progressed = True
            G.wj(RUN / "PLAN.json", plan)
        if not progressed:
            time.sleep(5)
        # units whose dependencies can never be met (failed neutral) are marked
        for u in list(pending):
            if u.startswith("T2_") and not running and all(not x.startswith("T1_") for x in pending) and not ready(u):
                G.wj(RUN / "units" / u / "result.json", {"uid": u, "status": "NOT_RUN_NO_VALID_NEUTRAL", "alloc_core_h": 0.0})
                pending.remove(u)


def neutral_valid(c):
    d, r, _ = kept_neutral(c)
    if r is None:
        return False
    st = r["L_geo_stability"]
    return bool(st["internal_stable"] and st["external_stable"] and r["L_E"]["converged"] and r["L_E"]["homo_lumo_gap_eV"] >= 1.0
                and r["graph_preserved"] and r["ring_planarity_A"] <= 0.10)


def t2_uids():
    order = sorted(CORE, key=lambda c: cp()[c]["tier2"])
    out = []
    for c in order:
        n = 2 if c in ("L06", "L08") else 1
        for k in range(1, n + 1):
            out += [f"T2_{c}_N1_s{k}", f"T2_{c}_N2_s{k}"]
    return out


def drive():
    RUN.mkdir(parents=True, exist_ok=True)
    plan = {"started": time.strftime("%Y-%m-%dT%H:%M:%S"), "decisions": []}
    t1 = [u for u, _, _ in t1_units()]
    schedule(list(t1), lambda u: True, plan, "T1")

    def t2_ready(u):
        c, k = u.split("_")[1], int(u.split("_s")[-1])
        if not neutral_valid(c):
            return False
        return k <= len(cation_starts(c))
    pend = []
    for u in t2_uids():
        c, k = u.split("_")[1], int(u.split("_s")[-1])
        if not neutral_valid(c):
            G.wj(RUN / "units" / u / "result.json", {"uid": u, "status": "NOT_RUN_INVALID_NEUTRAL", "alloc_core_h": 0.0})
        elif k > len(cation_starts(c)):
            G.wj(RUN / "units" / u / "result.json", {"uid": u, "status": "NO_DISTINCT_SECOND_START", "alloc_core_h": 0.0})
        else:
            pend.append(u)
    schedule(pend, t2_ready, plan, "T2")
    # minimum checks: apparent successes in increasing N_par, then the diagnostic block
    res = outcomes()
    hs = {}
    succ = sorted([c for c, r in res.items() if r.get("class") == "APPARENT_TARGET_MET"], key=lambda c: res[c]["N_par"])
    for c in succ:
        hs[f"HS_{c}_neutral"] = res[c]["neutral_dir"]
        hs[f"HS_{c}_N1"] = res[c]["cation_dirs"]["N1"]
        hs[f"HS_{c}_N2"] = res[c]["cation_dirs"]["N2"]
    diag = [c for c in ("L12", "L03", "L02") if c not in succ and res.get(c, {}).get("neutral_dir")]
    for c in diag:
        hs[f"HS_{c}_neutralDIAG"] = res[c]["neutral_dir"]
    plan["minimum_check_candidates"], plan["diagnostic_hessians"] = succ, diag
    G.wj(RUN / "hs_plan.json", {k: str(ROOT / v) for k, v in hs.items()})
    schedule(list(hs), lambda u: True, plan, "HS")
    plan["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    G.wj(RUN / "PLAN.json", plan)
    (RUN / "DRIVE_DONE").write_text(plan["finished"])


# ---------------------------------------------------------------------- outcomes (zero QM)
def outcomes():
    cls = G.rj(ROOT / "stage30/p0/CLASSIFICATION.json")["classes"]
    res = {}
    for c in CORE:
        nd, nr, recs = kept_neutral(c)
        r = {"family": FAMILY[c], "realizability": cls[c]["class"]}
        if nr is None:
            st = [x.get("status") for _, x in neutral_records(c)] or ["NOT_RUN"]
            r.update({"class": "INVALID_NEUTRAL" if "FAILED_TECHNICAL" in st else st[0]})
            res[c] = r
            continue
        th = nr["theta_N1N2C3_deg"]
        dpar = th - G.THETA0
        ref = G.THETA_M if FAMILY[c].startswith("ANN") else G.THETA0
        r.update({"neutral_dir": str(nd.relative_to(ROOT)), "neutral_valid": neutral_valid(c), "theta": th, "dtheta_par": dpar, "rho_par": dpar / DTHETA,
                  "matched_reference": "M" if FAMILY[c].startswith("ANN") else "parent", "dtheta_ref": th - ref, "rho_ref": (th - ref) / DTHETA,
                  "theta_all_neutral_starts": [x["theta_N1N2C3_deg"] for _, x in recs], "A_pred": S_B * dpar, "gap_neutral_eV": nr["L_E"]["homo_lumo_gap_eV"]})
        if not r["neutral_valid"]:
            r["class"] = "INVALID_NEUTRAL"
            res[c] = r
            continue
        cat, cdir, bad = {}, {}, []
        for s in ("N1", "N2"):
            recs_s = [G.rj(f) for f in sorted((RUN / "units").glob(f"T2_{c}_{s}_s*/result.json"))]
            statuses = [x.get("status") for x in recs_s]
            done = [x for x in recs_s if x.get("status") == "DONE"]
            if not done:
                bad.append(f"{s}:{statuses}")
                continue
            k = min(done, key=lambda x: x["L_E"]["E_Eh"])
            st = k["L_geo_stability"]
            ok = bool(st["internal_stable"] and st["external_stable"] and k["L_E"]["converged"] and k["L_E"]["homo_lumo_gap_eV"] >= 1.0
                      and k["graph_preserved"] and k["mapping"]["proton_on_site"] and k["ring_planarity_A"] <= 0.10)
            cat[s] = {"uid": k["uid"], "E_LE": k["L_E"]["E_Eh"], "theta": k["theta_N1N2C3_deg"], "valid": ok, "gap_eV": k["L_E"]["homo_lumo_gap_eV"],
                      "mapping": k["mapping"], "n_starts": len(done), "theta_all_starts": [x["theta_N1N2C3_deg"] for x in done]}
            cdir[s] = str((RUN / "units" / k["uid"]).relative_to(ROOT))
            if not ok:
                bad.append(f"{s}:invalid")
        r["cations"], r["cation_dirs"] = cat, cdir
        if bad:
            r["class"] = "NOT_RUN_BUDGET" if any("NOT_RUN_BUDGET" in b for b in bad) else ("FAILED_TECHNICAL" if any("FAILED" in b for b in bad) else "INVALID_CATION")
            r["cation_problems"] = bad
            res[c] = r
            continue
        delta = (cat["N2"]["E_LE"] - cat["N1"]["E_LE"]) * HARTREE_KJ
        N = delta - DELTA_TZ
        r.update({"delta_N2_N1": delta, "N_par": N, "N_M": (delta - DELTA_M) if FAMILY[c].startswith("ANN") else None,
                  "rest_est": N - r["A_pred"], "A_pred_over_N": r["A_pred"] / N if abs(N) > 1e-9 else None})
        r["class"] = ("APPARENT_TARGET_MET" if N <= TAU else "APPARENT_PARTIAL" if N <= -1.0 else "APPARENT_NONE" if abs(N) < 1.0 else "APPARENT_OPPOSITE")
        if r["class"] == "APPARENT_TARGET_MET":
            r["flag"] = "E1_CANDIDATE_UNCERTIFIED" if (r["rho_par"] >= 0.5 and r["A_pred"] / N >= 0.5) else "E2_CANDIDATE_UNCERTIFIED"
        res[c] = r
    return res


def report():
    res = outcomes()
    hs = {}
    for f in (RUN / "units").glob("HS_*/result.json"):
        d = G.rj(f)
        hs[d["uid"]] = {k: d.get(k) for k in ("status", "species_dir", "charge", "minimum", "imag_gt_30i", "alloc_core_h")} | \
                       ({"imag_cm1": d["thermo"]["imag_cm1"], "lowest_real_cm1": d["thermo"]["lowest_real_cm1"], "Gcorr_Eh": d["thermo"]["Gcorr_Eh"],
                         "Hcorr_Eh": d["thermo"]["Hcorr_Eh"]} if d.get("thermo") else {})
    led = [json.loads(l) for l in (RUN / "ledger.jsonl").read_text().splitlines()] if (RUN / "ledger.jsonl").exists() else []
    out = {"delta_tz_N2N1": DELTA_TZ, "delta_M_N2N1": DELTA_M, "candidates": res, "hessians": hs,
           "counts": {k: sum(1 for r in res.values() if r.get("class") == k) for k in sorted({r.get("class") for r in res.values()})},
           "cost": {"alloc_core_h_P2": sum(x["alloc_core_h"] for x in led), "cpu_core_h_P2": sum(x["cpu_s"] for x in led) / 3600, "units": len(led),
                    "ceiling": CEIL, "reservation_stop": STOP}}
    G.wj(RUN / "P2_RESULTS.json", out)
    print(json.dumps(out["counts"]), json.dumps(out["cost"]))


if __name__ == "__main__":
    {"unit": lambda: run_unit(sys.argv[2]), "drive": drive, "report": report}[sys.argv[1]]()
