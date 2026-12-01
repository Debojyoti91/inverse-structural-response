"""Stage-31 Release 3 (RELEASE3_EXECUTION.md): Tier-3b certification of T01 and T02, plus the separately accounted Q06 anti-OMe diagnostic.

Tier 3b: each candidate's block is exactly the frozen Campaign.t3cert_specs(cid) (PB_ x2, HS_ x3, RP_ x1), unchanged except the provenance fields
start.from_dir (Release-1 seed location) and release = "R3-T3b". Units run in run/release3/ (own units/, specs/, ledger.jsonl, JOURNAL.jsonl).
Evaluation is the frozen evidence.assemble / certify.evaluate on Release-1 (run/pilot), Release-2 (run/release2) and Release-3 records.
Q06-SENS: the preregistered protocol (RELEASE2_Q06_ROTAMER_SENSITIVITY_PROTOCOL.md, Q06_SENSITIVITY_SPEC.json), run in run/q06_sens/ with its
own ledger, approval and budget; its results never enter Group-2 classifications and the frozen Q06 records are never touched.
The launch guard, power/lid gate, sleep detector, journal and restart logic are the frozen Release-2 BlockRunner (imported, unchanged).
  freeze-guard | plan | run | status | evaluate            Tier 3b
  q06-run | q06-status | q06-evaluate                      Q06-SENS"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

from . import certify as CE
from . import classify as CL
from . import config as K
from . import cost as C
from . import ops2 as O
from . import release2 as R2
from .cli import GROUPS, negative_controls, qrrho_fn
from .io import now, read_jsonl, read_xyz, rj, wj
from .units import state_ok

PILOT, R2DIR = R2.PILOT, R2.R2DIR
R3DIR = K.RUN / "release3"
QDIR = K.RUN / "q06_sens"
ORDER3 = (("G1", "T01"), ("G1", "T02"))

# guard constants (frozen in RELEASE3_EXECUTION.md section 3 before any Release-3 QM)
RATE_FACTOR = 1.10
SP_OVERHEAD_S = 60.0                # molecule build, grids and I/O around one single point
REPLICA_STEPS = 40                  # measured replica steps: Stage 27/30 n = 3, median 17 (RP_L21_N2 17); 2.35x
HESS_PREFIXES = ("HS_", "HP_")


# ---------------------------------------------------------------------- campaign over the three release directories
def campaign3(grp, pilot=PILOT, r2=R2DIR, r3=R3DIR):
    from .workflow import Campaign

    class R3Campaign(Campaign):
        def res(self, uid):
            for pre, d in ((("PB_", "HS_", "RP_"), r3), (("CS_", "CF_", "CFN_"), r2)):
                if d is not None and uid.startswith(pre):
                    f = Path(d) / "units" / uid / "result.json"
                    return rj(f) if f.exists() else None
            return super().res(uid)

    g = GROUPS[grp]
    return R3Campaign(pilot, K.family(R2.FAMILY[grp]), g["lib"] / "build" / "BUILD_REPORT.json", negative_controls(grp))


def blocks3(pilot=PILOT, r2=R2DIR, order=ORDER3):
    out = []
    for grp, cid in order:
        specs = campaign3(grp, pilot, r2, None).t3cert_specs(cid)
        for s in specs:
            s["start"]["from_dir"] = R2._where(Path(pilot) / "units" / s["start"]["from_unit"])
            s["release"] = "R3-T3b"
        out.append((cid, specs))
    return out


# ---------------------------------------------------------------------- guard (zero QM)
def hess_calibration(m):
    """Measured / model ratios of every completed Stage-30 Hessian unit not affected by sleep (CPU/wall >= 3.0)."""
    import glob
    rows = []
    for f in sorted(glob.glob(str(K.ROOT / "stage30/p4/run/units/*/result.json"))):
        r = rj(f)
        if r.get("status") != "DONE" or not r["uid"].startswith(HESS_PREFIXES) or r["cpu_s"] / r["wall_s"] < K.LOW_CPU_OVER_WALL:
            continue
        d = Path(f).parent
        sym = read_xyz(d / "opt.xyz")[0] if (d / "opt.xyz").exists() else read_xyz(d.parent / r["species_uid"] / "opt.xyz")[0] \
            if r.get("species_uid") and (d.parent / r["species_uid"] / "opt.xyz").exists() else None
        if sym is None:
            continue
        ns = C.nbf(sym, "svp")
        rows.append({"uid": r["uid"], "nbf_svp": ns, "wall_s": r["wall_s"], "ratio": r["wall_s"] / (m["hess"]["a"] * ns ** m["hess"]["b"])})
    return rows


def guard_table3(pilot=PILOT, r2=R2DIR):
    m, rows = R2.calibration(pilot)
    hc = hess_calibration(m)
    r_h = max(x["ratio"] for x in hc)
    r2rows = {}
    for p in sorted((Path(r2) / "units").glob("C*/result.json")):
        r = rj(p)
        if r.get("status") == "DONE" and r["cpu_over_wall"] >= K.LOW_CPU_OVER_WALL:
            r2rows[r["uid"]] = r
    units = {}
    for cid, sp in blocks3(pilot, r2):
        for s in sp:
            sym = read_xyz(K.ROOT / s["start"]["from_dir"] / "opt.xyz")[0]
            ns, na = C.nbf(sym, "svp"), C.nbf(sym, "aug")
            own = [x for x in rows if x["candidate"] == cid and x["charge"] == s["charge"] and x["clean"]]
            sp_meas = [x["t_sp"] for x in own] + [r["timing_s"].get("sp_pbe0", 0.0) for u, r in r2rows.items()
                                                  if r["candidate"] == cid and r["charge"] == s["charge"]]
            if s["kind"] == "sp":
                w = RATE_FACTOR * len(s["sp"]) * (max(sp_meas) + SP_OVERHEAD_S)
                basis = {"source": "max measured single point of the candidate (Release 1-2) + overhead", "t_sp_s": max(sp_meas)}
            elif s["kind"] == "hess":
                t = m["hess"]["a"] * ns ** m["hess"]["b"] * r_h
                w = RATE_FACTOR * t
                basis = {"source": "frozen Hessian model x max measured/model ratio over clean Stage-30 Hessian units", "ratio": r_h, "t_hess_s": t}
            else:                                                   # opt_replica: relaxed restart near the kept minimum
                t_step, t_stab, t_sp = (max(x[k] for x in own) for k in ("t_step", "t_stab", "t_sp"))
                w = RATE_FACTOR * (REPLICA_STEPS * t_step + t_stab + len(s["sp"]) * t_sp)
                basis = {"source": "own clean Tier-2 cation units", "steps_bound": REPLICA_STEPS, "t_step_s": t_step, "t_stab_s": t_stab, "t_sp_s": t_sp}
            kind = {"sp": "sp", "hess": "hess", "opt_replica": "opt_replica"}[s["kind"]]
            units[s["uid"]] = {"ub_core_h": w * K.THREADS / 3600, "nbf_svp": ns, "nbf_aug": na, "basis": basis,
                               "central_core_h": C.unit_cost(m, kind, sym, "central", n_sp=len(s.get("sp", [])) or 1),
                               "high_core_h": C.unit_cost(m, kind, sym, "high", n_sp=len(s.get("sp", [])) or 1)}
    bl = blocks3(pilot, r2)
    return {"blocks": [[c, [s["uid"] for s in sp]] for c, sp in bl], "units": units, "hess_calibration": hc,
            "block_ub": {c: sum(units[s["uid"]]["ub_core_h"] for s in sp) for c, sp in bl},
            "constants": {"RATE_FACTOR": RATE_FACTOR, "SP_OVERHEAD_S": SP_OVERHEAD_S, "REPLICA_STEPS": REPLICA_STEPS, "threads": K.THREADS,
                          "lanes": K.LANES, "WATCHDOG_MARGIN": R2.WATCHDOG_MARGIN}}


def freeze_guard():
    f = R3DIR / "GUARD_R3.json"
    if f.exists():
        raise SystemExit(f"{f} exists; written once")
    g = guard_table3()
    g["written"] = now()
    wj(f, g)
    print(json.dumps({"block_ub": g["block_ub"], "total_ub": sum(g["block_ub"].values())}, indent=1))


def plan():
    g = rj(R3DIR / "GUARD_R3.json") if (R3DIR / "GUARD_R3.json").exists() else guard_table3()
    for c, uids in g["blocks"]:
        print(c, f"UB {g['block_ub'][c]:.2f}", f"central {sum(g['units'][u]['central_core_h'] for u in uids):.2f}",
              f"high {sum(g['units'][u]['high_core_h'] for u in uids):.2f}")
        for u in uids:
            x = g["units"][u]
            print(f"   {u:16s} UB {x['ub_core_h']:.3f} central {x['central_core_h']:.3f} high {x['high_core_h']:.3f}  ({x['basis']['source'][:40]})")
    print("total UB", round(sum(g["block_ub"].values()), 3))


def approval(d, name, tier, order):
    f = Path(d) / name
    if not f.exists():
        raise SystemExit(f"no approval: {f}")
    a = rj(f)
    if a.get("tier") != tier or [tuple(x) for x in a["scope"]["order"]] != list(order):
        raise SystemExit(f"{name}: scope does not match the frozen plan")
    return a


def runner(run_dir, bl, ub, a):
    maxmem = rj(PILOT / "OPS.json").get("maxmem_mb")
    return R2.BlockRunner(run_dir, bl, ub, a["ceiling"], a["stop"], R2.subprocess_launcher(run_dir, maxmem), detector=O.SleepDetector())


def run():
    a = approval(R3DIR, "APPROVAL_R3.json", "3b", ORDER3)
    for f in ("GUARD_R3.json", "PREFLIGHT_OK_R3.json"):
        if not (R3DIR / f).exists():
            raise SystemExit(f"missing {R3DIR / f}")
    g = rj(R3DIR / "GUARD_R3.json")
    bl = blocks3()
    if [[c, [s["uid"] for s in sp]] for c, sp in bl] != g["blocks"]:
        raise SystemExit("the frozen Tier-3b plan differs from GUARD_R3.json; refusing")
    out = runner(R3DIR, bl, {u: v["ub_core_h"] for u, v in g["units"].items()}, a).run()
    print("RELEASE3", out, f"spent {R2.C.Budget(a['ceiling'], a['stop'], [R3DIR / 'ledger.jsonl']).spent():.3f}")
    evaluate()
    return out


def status(d=None):
    d = Path(d or R3DIR)
    led = read_jsonl(d / "ledger.jsonl")
    res = {p.parent.name: rj(p)["status"] for p in (d / "units").glob("*/result.json")} if (d / "units").exists() else {}
    j = O.Journal(d / "JOURNAL.jsonl")
    print(json.dumps({"alloc_core_h": sum(x["alloc_core_h"] for x in led), "rows": len(led), "results": res, "open_attempts": sorted(j.open_attempts()),
                      "admitted": j.admitted(), "terminal": [r for r in j.rows() if r["event"] == "terminal"]}, indent=1, default=str))


# ---------------------------------------------------------------------- Tier-3b evaluation (zero QM)
def conformer_robustness(camp, cid, fam):
    """Descriptive (RELEASE3_EXECUTION section 6): distinct cation minima per site and their L_E gaps; the electronic Boltzmann-weighted N over
    distinct minima at 298.15 K (certify.boltzmann_G). Never a criterion."""
    out = {}
    eff = {}
    for site in (fam.target_site, fam.other_site):
        kept, groups = camp.kept_cation(cid, site)
        mins = []
        for g in groups:
            r = camp.res(g[0])
            mins.append({"uid": g[0], "members": g, "E_LE_kJ": r["L_E"]["E_Eh"] * K.HARTREE_KJ, "conformer": r["conformer"]})
        e0 = min(x["E_LE_kJ"] for x in mins)
        for x in mins:
            x["rel_kJ"] = x["E_LE_kJ"] - e0
        Geff, w = CE.boltzmann_G([x["E_LE_kJ"] for x in mins])
        for x, wi in zip(mins, w):
            x["pop_298"] = wi
        out[site] = {"kept": kept["uid"], "distinct_minima": mins, "next_gap_kJ": sorted(x["rel_kJ"] for x in mins)[1] if len(mins) > 1 else None}
        eff[site] = Geff
    N_pop = (eff[fam.target_site] - eff[fam.other_site]) - fam.delta_rel_parent
    out["N_population_electronic_298"] = N_pop
    out["meets_tau_with_population"] = CE.meets_target(N_pop, fam.tau)
    return out


def evaluate(pilot=PILOT, r2=R2DIR, r3=R3DIR, write=True, order=ORDER3):
    q = qrrho_fn("subprocess") if pilot == PILOT else (lambda f, T=298.15: 0.0)
    led = read_jsonl(Path(r3) / "ledger.jsonl")
    out = {"written": now(), "candidates": {}}
    for grp, cid in order:
        camp = campaign3(grp, pilot, r2, r3)
        fam = camp.fam
        uids = [s["uid"] for s in camp.t3cert_specs(cid)]
        st = {u: (camp.res(u) or {}).get("status", "NOT_RUN") for u in uids}
        cert = camp.certify(cid, q)
        crit = cert["certification"]["criteria"]
        ev = cert["ev"]
        rl = camp.roles(cid)
        hs = {k: {"unit": rl[k]["uid"], "minimum": (rl[k] or {}).get("minimum"),
                  "lowest_real_cm1": (camp.res(rl[k]["uid"])["thermo"]["lowest_real_cm1"][:3]),
                  "imag_cm1": camp.res(rl[k]["uid"])["thermo"]["imag_cm1"]} for k in ("hess_neutral", "hess_t", "hess_o") if rl.get(k)}
        rec = {"units": st, "all_units_done": all(v == "DONE" for v in st.values()),
               "verdict": cert["certification"]["verdict"], "failed": cert["certification"]["failed"], "unperformed": cert["certification"]["unperformed"],
               "outcome_class": cert["outcome_class"], "criteria": crit, "u_num": cert["certification"]["u_num"],
               "N": ev.get("N"), "N_pbe0": ev.get("N_pbe0"), "rho": ev["rho"], "A_pred": ev["A_pred"], "decomp": cert.get("decomp"),
               "decomp_pbe0": cert.get("decomp_pbe0"), "decomposition_determinate": ev.get("decomposition_determinate"), "consistency": cert.get("consistency"),
               "thermo": cert.get("thermo"), "replica_dE_kJ": ev.get("replica_dE"), "hessians": hs, "states_ok": ev.get("states_ok"),
               "method": {"N_minus_N_pbe0": (ev["N"] - ev["N_pbe0"]) if ev.get("N_pbe0") is not None else None,
                          "A_minus_A_pbe0": (cert["decomp"]["A"] - cert["decomp_pbe0"]["A"]) if cert.get("decomp_pbe0") else None,
                          "gamma_b3lyp": cert["decomp"]["gamma"], "gamma_pbe0": (cert.get("decomp_pbe0") or {}).get("gamma")},
               "conformers": conformer_robustness(camp, cid, fam),
               "alloc_core_h": sum(x["alloc_core_h"] for x in led if x.get("unit", x["uid"]) in uids),
               "cpu_core_h": sum(x["cpu_core_h"] for x in led if x.get("unit", x["uid"]) in uids)}
        rec["certified_E1"] = rec["verdict"] == "E1 (PASS)" and rec["all_units_done"]
        out["candidates"][cid] = rec
    out["cost"] = {"alloc_core_h": sum(x["alloc_core_h"] for x in led), "cpu_core_h": sum(x["cpu_core_h"] for x in led), "rows": len(led)}
    if write:
        wj(Path(r3) / "RELEASE3_RESULTS.json", out)
    return out


# ---------------------------------------------------------------------- Q06-SENS (separately accounted diagnostic)
QORDER = (("G2", "Q06"),)


def q06_spec():
    return rj(R2DIR / "Q06_SENSITIVITY_SPEC.json")


def q06_s1(spec=None):
    return [json.loads(json.dumps(s)) for s in (spec or q06_spec())["stage_S1_units"]]


def q06_records(camp, site, qdir):
    """Frozen T2_Q06_<site>_s1 (Release 1) and T2S_Q06_<site>_s2 (this diagnostic) as distinct-minima records."""
    from .certify import distinct_minima
    recs = []
    for uid, d in ((f"T2_Q06_{site}_s1", Path(camp.run) / "units"), (f"T2S_Q06_{site}_s2", Path(qdir) / "units")):
        f = d / uid / "result.json"
        if f.exists():
            r = rj(f)
            if r.get("status") == "DONE" and state_ok(r):
                sym, x = read_xyz(d / uid / "opt.xyz")
                recs.append({"uid": uid, "sym": sym, "x": x, "E_kJ": r["L_E"]["E_Eh"] * K.HARTREE_KJ, "seed": "T1_Q06_s2" if "T2S_" in uid else "T1_Q06_s1",
                             "conformer": r["conformer"], "dir": str(d.parent)})       # the run directory (norm() appends units/<uid>)
    if not recs:
        return None, []
    mins, groups = distinct_minima(recs)
    return mins[0], groups


def q06_s2_specs(pilot=PILOT, qdir=QDIR):
    """The preregistered S2 rule: the frozen t3c_specs logic applied to the sensitivity kept cations, only for sites whose kept cation is the
    anti-seeded unit; uids prefixed SENS_. Returns (specs, decision)."""
    camp = R2.campaign_at("G2", pilot)
    fam = camp.fam
    o = camp.t2_outcome("Q06")
    kept = {site: q06_records(camp, site, qdir)[0] for site in (fam.target_site, fam.other_site)}
    changed = [s for s, k in kept.items() if k is not None and k["seed"] == "T1_Q06_s2"]
    dec = {"kept": {s: (k["uid"] if k else None) for s, k in kept.items()}, "changed_sites": changed}
    if not changed:
        return [], dec
    seed = "T1_Q06_s2"
    cfn = f"SENS_CFN_Q06_{seed.split('_')[-1]}"
    from_dir = R2._where(Path(pilot) / "units" / seed)
    specs = [camp.base("Q06", cfn, "opt_clamped", 0, {"from_unit": seed, "from_dir": from_dir},
                       clamp={"atoms": fam.actuator, "kind": fam.actuator_kind, "value": fam.c0}, stability=True, sp=["b3lyp", "pbe0"])]
    for site in changed:
        conf = kept[site]["conformer"]
        specs.append(camp.base("Q06", f"SENS_CS_Q06_{site}", "opt_clamped", 1, {"from_unit": seed, "attach_site": fam.sites[site], "from_dir": from_dir},
                               site=fam.sites[site], clamp={"atoms": fam.actuator, "kind": fam.actuator_kind, "value": o["c"]}, stability=True,
                               sp=["b3lyp", "pbe0"], expected_conformer=conf))
        specs.append(camp.base("Q06", f"SENS_CF_Q06_{site}", "opt_clamped", 1, {"from_unit": cfn, "attach_site": fam.sites[site]}, site=fam.sites[site],
                               clamp={"atoms": fam.actuator, "kind": fam.actuator_kind, "value": fam.c0}, stability=True, sp=["b3lyp", "pbe0"],
                               expected_conformer=conf))
    for s in specs:
        s["release"] = "Q06-SENS"
    return specs, dec


def q06_ub(spec_uid, sens):
    b = sens["upper_bounds_core_h"]
    if spec_uid in b["S1"]:
        return b["S1"][spec_uid]["ub_core_h"]
    return b["S2_per_unit"]["CFN" if "_CFN_" in spec_uid else "CS_or_CF"]["ub_core_h"]


def q06_run():
    a = approval(QDIR, "APPROVAL_Q06SENS.json", "Q06-SENS", QORDER)
    if not (QDIR / "PREFLIGHT_OK_Q06SENS.json").exists():
        raise SystemExit("missing PREFLIGHT_OK_Q06SENS.json")
    sens = q06_spec()
    s1 = q06_s1(sens)
    out = runner(QDIR, [("S1", s1)], {s["uid"]: q06_ub(s["uid"], sens) for s in s1}, a).run()
    print("Q06-SENS S1", out)
    if out != "DONE" or any(rj(QDIR / "units" / s["uid"] / "result.json")["status"] != "DONE" for s in s1):
        wj(QDIR / "S2_DECISION.json", {"time": now(), "decision": "S2 not evaluated: S1 incomplete", "s1": out})
        q06_evaluate()
        return out
    s2, dec = q06_s2_specs()
    wj(QDIR / "S2_DECISION.json", {"time": now(), **dec, "s2_units": [s["uid"] for s in s2], "rule": sens["stage_S2_conditional_rule"]})
    if s2:
        bl = [("S1", s1), ("S2", s2)]
        out = runner(QDIR, bl, {s["uid"]: q06_ub(s["uid"], sens) for _, sp in bl for s in sp}, a).run()
        print("Q06-SENS S2", out)
    q06_evaluate()
    return out


def q06_evaluate(pilot=PILOT, r2=R2DIR, qdir=QDIR, write=True):
    from . import evidence as EV
    camp = R2.campaign_at("G2", pilot, r2)
    fam = camp.fam
    frozen = R2.evaluate(pilot, r2, write=False)["candidates"]["Q06"]      # frozen Release-2 Q06 result, recomputed (zero QM)
    o = camp.t2_outcome("Q06")
    out = {"written": now(), "label": "Q06-SENS (preregistered sensitivity; outside every Group-2 classification and count)",
           "frozen": {"N": o["N"], "class": o["class"], "kept_cations": o["kept_cations"],
                      "A": frozen and frozen.get("A"), "C": frozen and frozen.get("C"), "R": frozen and frozen.get("R"), "gamma": frozen and frozen.get("gamma")}}
    kept, groups = {}, {}
    for site in (fam.target_site, fam.other_site):
        k, g = q06_records(camp, site, qdir)
        kept[site], groups[site] = k, g
    s1_units = {f"T2S_Q06_{s}_s2": rj(Path(qdir) / "units" / f"T2S_Q06_{s}_s2" / "result.json") if (Path(qdir) / "units" / f"T2S_Q06_{s}_s2" / "result.json").exists()
                else None for s in (fam.target_site, fam.other_site)}
    out["S1_units"] = {u: (None if r is None else {"status": r["status"], "state_ok": state_ok(r), "conformer": r.get("conformer"),
                                                   "E_LE_kJ": r["L_E"]["E_Eh"] * K.HARTREE_KJ if r.get("L_E") else None, "mapping": r.get("mapping"),
                                                   "opt_steps": r.get("opt_steps")}) for u, r in s1_units.items()}
    if not all(kept.values()):
        out["status"] = "INCOMPLETE"
        if write:
            wj(Path(qdir) / "Q06_SENS_RESULTS.json", out)
        return out
    d = kept[fam.target_site]["E_kJ"] - kept[fam.other_site]["E_kJ"]
    N = d - fam.delta_rel_parent
    cls = CL.tier2_class(N, fam.tau)
    out["sensitivity"] = {"kept": {s: kept[s]["uid"] for s in kept}, "distinct_minima": groups,
                          "delta": d, "N": N, "class": cls, "N_minus_N_frozen": N - o["N"]}
    switched = kept[fam.target_site]["seed"] == "T1_Q06_s2"
    out["reading_rotamer_artefact"] = "CONFIRMED" if (switched and abs(N - o["N"]) >= 10.0) else "NOT_CONFIRMED"
    out["reading_detail"] = {"target_kept_switched_to_anti": switched, "abs_N_change": abs(N - o["N"]), "threshold_kJ": 10.0}
    # per-site L_E of both seeds (descriptive)
    both = {}
    for site in (fam.target_site, fam.other_site):
        both[site] = {}
        for uid, dd in ((f"T2_Q06_{site}_s1", Path(pilot) / "units"), (f"T2S_Q06_{site}_s2", Path(qdir) / "units")):
            f = dd / uid / "result.json"
            if f.exists():
                r = rj(f)
                both[site][uid] = {"E_LE_kJ": r["L_E"]["E_Eh"] * K.HARTREE_KJ, "conformer": r["conformer"], "state_ok": state_ok(r)}
    out["per_site_seeds"] = both
    # S2 decomposition, if the rule triggered and its units completed
    dec = rj(Path(qdir) / "S2_DECISION.json") if (Path(qdir) / "S2_DECISION.json").exists() else None
    out["S2_decision"] = dec
    if dec and dec.get("s2_units"):
        def norm(uid, dd):
            f = Path(dd) / "units" / uid / "result.json"
            if not f.exists():
                return None
            r = rj(f)
            if r.get("status") != "DONE":
                return None
            le, lm = r.get("L_E") or {}, r.get("L_M") or {}
            return {"uid": uid, "E_LE_kJ": le["E_Eh"] * K.HARTREE_KJ if le else None, "E_LM_kJ": lm["E_Eh"] * K.HARTREE_KJ if lm else None,
                    "actuator": r.get("actuator"), "clamp": r.get("clamp"), "state_ok": state_ok(r), "conformer": r.get("conformer"),
                    "thermo": r.get("thermo"), "minimum": r.get("minimum")}
        t, s_ = fam.target_site, fam.other_site
        loc = lambda site, kind: (f"SENS_{kind}_Q06_{site}", qdir) if site in dec["changed_sites"] else (f"{kind}_Q06_{site}", r2)
        seeds = {site: kept[site]["seed"] for site in (t, s_)}
        cfn_map = {}
        for site in (t, s_):
            sd = seeds[site]
            cfn_map.setdefault(sd, (f"SENS_CFN_Q06_{sd.split('_')[-1]}", qdir) if sd == "T1_Q06_s2" else (f"CFN_Q06_{sd.split('_')[-1]}", r2))
        cf_neutral = list(cfn_map.values())[-1]                        # frozen t3c_specs ordering (insert(0) per seed) -> roles cfn[0]
        rel = lambda site: norm(kept[site]["uid"], kept[site]["dir"])
        roles = {"neutral": norm("T2N_Q06", Path(pilot)), "rel_t": rel(t), "rel_o": rel(s_), "X_t": norm(*loc(t, "CS")), "X_o": norm(*loc(s_, "CS")),
                 "CF_t": norm(*loc(t, "CF")), "CF_o": norm(*loc(s_, "CF")), "CF_neutral": norm(*cf_neutral), "lowest_declared_conformers": True}
        if all(roles[k] for k in ("neutral", "rel_t", "rel_o", "X_t", "X_o", "CF_t", "CF_o")):
            a = EV.assemble(fam, roles, lambda f, T=298.15: 0.0)
            dd = a["decomp"]
            out["S2_decomposition"] = {"determinate": a["ev"]["decomposition_determinate"], "consistency": a["consistency"],
                                       **{k: dd[k] for k in ("A", "C", "R", "N", "gamma", "rest")}, "A_pbe0": (a.get("decomp_pbe0") or {}).get("A"),
                                       "units": {k: roles[k]["uid"] for k in roles if isinstance(roles[k], dict)}}
            if frozen and frozen.get("A") is not None:
                Af = frozen["A"]
                out["reading_A"] = "A-stable" if abs(dd["A"] - Af) <= max(1.0, 0.25 * abs(Af)) else "A-sensitive"
        else:
            out["S2_decomposition"] = "NOT_AVAILABLE (S2 units incomplete)"
    else:
        out["reading_A"] = "NOT_APPLICABLE (no kept cation changed; the frozen decomposition stands for both seedings)"
    out["specificity"] = "unchanged: rho = %.3f < 0.5 is fixed by the unchanged kept neutral; Q06 cannot be E1-eligible" % o["rho"]
    led = read_jsonl(Path(qdir) / "ledger.jsonl")
    out["cost"] = {"alloc_core_h": sum(x["alloc_core_h"] for x in led), "cpu_core_h": sum(x["cpu_core_h"] for x in led), "rows": len(led)}
    out["status"] = "DONE"
    if write:
        wj(Path(qdir) / "Q06_SENS_RESULTS.json", out)
    return out


if __name__ == "__main__":
    {"freeze-guard": freeze_guard, "plan": plan, "run": run, "status": status, "evaluate": evaluate,
     "q06-run": q06_run, "q06-status": lambda: status(QDIR), "q06-evaluate": q06_evaluate}[sys.argv[1]]()
