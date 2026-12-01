"""Tiered campaign for one library and one family.

Tier 0  build report (chem.py, zero QM)
Tier 1  T1_<id>_s<k>     L_geo optimisation of every declared neutral start (no single point, no stability: efficiency rule E1)
        T1SP_<id>_s<k>   L_E single point only for distinct starts within 3 kJ/mol (L_geo) of the lowest; kept neutral = lowest L_E among
                         those, else lowest L_geo (validated on 12/12 Stage-30 conformer pairs, tests/test_regression.py)
        ISR evaluation   c_X, dc, rho, A_pred = s_B dc (zero QM)
Tier 2  T2N_<id>         kept neutral re-converged + L_geo stability + L_E (state checks)
        T2_<id>_<site>_s<j>  cations from every distinct neutral rotamer family within 10 kJ/mol (L_geo) of the kept neutral (Stage-30 L06/L21
                         lesson); kept cation per site = lowest L_E distinct minimum. -> delta, N, Tier-2 class and flag
Tier 3  C block          CS_<id>_<site> (self-clamp at c_X), CFN_<id>_<seed> (neutral at c_ref), CF_<id>_<site> (cations at c_ref), all with
                         L_E + L_M; seeded from the neutral rotamer that produced each kept cation (conformer consistency)
        gate             determinate decomposition + V4 (+ V2 recorded)
        certification    PB_<id>_<site> (L_M of relaxed cations), HS_<id>_<species> (Hessians), RP_<id>_<target> (replica)"""
from __future__ import annotations

from pathlib import Path

from . import certify as CE
from . import classify as CL
from . import config as K
from . import evidence as EV
from . import isr as ISR
from .io import read_xyz, rj
from .units import state_ok

NEUTRAL_FAMILY_WINDOW_KJ = 10.0
REPLICA_SEED = 2026103101


class Campaign:
    def __init__(self, run_dir, family: K.Family, build_report, negative_controls=()):
        self.run = Path(run_dir)
        self.fam = family
        self.build = rj(build_report)["records"]
        self.negative_controls = set(negative_controls)

    # ------------------------------------------------------------------ helpers
    def res(self, uid):
        f = self.run / "units" / uid / "result.json"
        return rj(f) if f.exists() else None

    def done(self, uid):
        r = self.res(uid)
        return r is not None and r.get("status") in ("DONE", "REUSED")

    def ids(self):
        return [k for k, v in self.build.items() if v["valid"]]

    def base(self, cid, uid, kind, charge, start, **kw):
        return {"uid": uid, "kind": kind, "charge": charge, "start": start, "candidate": cid, "family": self.fam.name,
                "actuator": self.fam.actuator, "actuator_kind": self.fam.actuator_kind, **kw}

    # ------------------------------------------------------------------ Tier 1
    def t1_specs(self, cid):
        return [self.base(cid, f"T1_{cid}_s{k}", "opt_lgeo", 0, {"xyz": s["file"]}, stability=False, sp=[])
                for k, s in enumerate(self.build[cid]["neutral_starts"], 1)]

    def t1_minima(self, cid):
        from .certify import distinct_minima
        recs = []
        for s in self.t1_specs(cid):
            r = self.res(s["uid"])
            if r and r.get("status") == "DONE" and r.get("graph_preserved"):
                sym, x = read_xyz(self.run / "units" / s["uid"] / "opt.xyz")
                recs.append({"uid": s["uid"], "sym": sym, "x": x, "E_kJ": r["E_Lgeo_Eh"] * K.HARTREE_KJ, "conformer": r["conformer"]})
        return distinct_minima(recs) if recs else ([], [])

    def t1sp_specs(self, cid):
        mins, _ = self.t1_minima(cid)
        if len(mins) < 2:
            return []
        e0 = mins[0]["E_kJ"]
        near = [m for m in mins if m["E_kJ"] - e0 <= K.CONFORMER_LE_MARGIN_KJ]
        if len(near) < 2:
            return []
        return [self.base(cid, m["uid"].replace("T1_", "T1SP_"), "sp", 0, {"from_unit": m["uid"]}, sp=["b3lyp"]) for m in near]

    def kept_neutral(self, cid):
        mins, groups = self.t1_minima(cid)
        if not mins:
            return None
        sps = [s for s in self.t1sp_specs(cid) if self.done(s["uid"])]
        if sps and len(sps) == len(self.t1sp_specs(cid)):
            best = min(sps, key=lambda s: self.res(s["uid"])["L_E"]["E_Eh"])
            return best["start"]["from_unit"]
        if self.t1sp_specs(cid) and not sps:
            return None                                                 # waiting for the L_E tie-break
        return mins[0]["uid"]

    def isr_eval(self, cid):
        k = self.kept_neutral(cid)
        if k is None or self.fam.status not in ("FROZEN", "REFERENCE_MEASURED"):
            return None
        return ISR.predict(self.res(k)["actuator"], self.fam) | {"kept_neutral": k, "conformer": self.res(k)["conformer"]}

    # ------------------------------------------------------------------ Tier 2
    def neutral_seeds(self, cid):
        """Kept neutral first, then the other distinct rotamer families within the window."""
        k = self.kept_neutral(cid)
        mins, _ = self.t1_minima(cid)
        ek = next(m["E_kJ"] for m in mins if m["uid"] == k)
        seen, out = set(), []
        for m in [x for x in mins if x["uid"] == k] + [x for x in mins if x["uid"] != k]:
            if m["E_kJ"] - ek <= NEUTRAL_FAMILY_WINDOW_KJ and m["conformer"] not in seen:
                out.append(m["uid"]); seen.add(m["conformer"])
        return out

    def t2_specs(self, cid):
        k = self.kept_neutral(cid)
        out = [self.base(cid, f"T2N_{cid}", "opt_full", 0, {"from_unit": k}, stability=True, sp=["b3lyp"])]
        for site in (self.fam.target_site, self.fam.other_site):
            for j, seed in enumerate(self.neutral_seeds(cid), 1):
                out.append(self.base(cid, f"T2_{cid}_{site}_s{j}", "opt_full", 1, {"from_unit": seed, "attach_site": self.fam.sites[site]},
                                     site=self.fam.sites[site], stability=True, sp=["b3lyp"], seed_neutral=seed))
        return out

    def kept_cation(self, cid, site):
        from .certify import distinct_minima
        recs = []
        for s in self.t2_specs(cid):
            if s.get("site") != self.fam.sites[site]:
                continue
            r = self.res(s["uid"])
            if r and r.get("status") == "DONE" and state_ok(r):
                sym, x = read_xyz(self.run / "units" / s["uid"] / "opt.xyz")
                recs.append({"uid": s["uid"], "sym": sym, "x": x, "E_kJ": r["L_E"]["E_Eh"] * K.HARTREE_KJ, "seed": s["seed_neutral"]})
        if not recs:
            return None, []
        mins, groups = distinct_minima(recs)
        return mins[0], groups

    def t2_outcome(self, cid):
        p = self.isr_eval(cid)
        if p is None:
            return {"status": "TIER1_INCOMPLETE"}
        n = self.res(f"T2N_{cid}")
        kt, gt = self.kept_cation(cid, self.fam.target_site)
        ko, go = self.kept_cation(cid, self.fam.other_site)
        if not (n and state_ok(n) and kt and ko):
            return {"status": "TIER2_INCOMPLETE_OR_INVALID", **p}
        d = kt["E_kJ"] - ko["E_kJ"]
        N = d - self.fam.delta_rel_parent
        cls = CL.tier2_class(N, self.fam.tau)
        return {"status": "DONE", **p, "delta": d, "N": N, "class": cls, "flag": CL.tier2_flag(cls, p["rho"], p["A_pred"], N), "rest_est": N - p["A_pred"],
                "A_pred_over_N": p["A_pred"] / N if abs(N) > 1e-9 else None, "kept_cations": {"target": kt["uid"], "other": ko["uid"]},
                "distinct_cation_minima": {"target": gt, "other": go}}

    def e1_eligible(self, cid):
        o = self.t2_outcome(cid)
        return o.get("status") == "DONE" and o["class"] == "APPARENT_TARGET_MET" and o["rho"] >= 0.5

    # ------------------------------------------------------------------ Tier 3
    def t3c_specs(self, cid):
        o = self.t2_outcome(cid)
        cX = o["c"]
        out, cfn = [], {}
        for site, key in ((self.fam.target_site, "target"), (self.fam.other_site, "other")):
            kc = self.res(o["kept_cations"][key])
            seed = rj(self.run / "units" / o["kept_cations"][key] / "spec.json")["start"]["from_unit"]
            cfn.setdefault(seed, f"CFN_{cid}_{seed.split('_')[-1]}")
            clampX = {"atoms": self.fam.actuator, "kind": self.fam.actuator_kind, "value": cX}
            clamp0 = {"atoms": self.fam.actuator, "kind": self.fam.actuator_kind, "value": self.fam.c0}
            out.append(self.base(cid, f"CS_{cid}_{site}", "opt_clamped", 1, {"from_unit": seed, "attach_site": self.fam.sites[site]}, site=self.fam.sites[site],
                                 clamp=clampX, stability=True, sp=["b3lyp", "pbe0"], expected_conformer=kc["conformer"]))
            out.append(self.base(cid, f"CF_{cid}_{site}", "opt_clamped", 1, {"from_unit": cfn[seed], "attach_site": self.fam.sites[site]}, site=self.fam.sites[site],
                                 clamp=clamp0, stability=True, sp=["b3lyp", "pbe0"], expected_conformer=kc["conformer"]))
        for seed, uid in cfn.items():
            out.insert(0, self.base(cid, uid, "opt_clamped", 0, {"from_unit": seed},
                                    clamp={"atoms": self.fam.actuator, "kind": self.fam.actuator_kind, "value": self.fam.c0}, stability=True, sp=["b3lyp", "pbe0"]))
        return out

    def t3cert_specs(self, cid):
        o = self.t2_outcome(cid)
        kt, ko = o["kept_cations"]["target"], o["kept_cations"]["other"]
        out = [self.base(cid, f"PB_{cid}_{s}", "sp", 1, {"from_unit": u}, sp=["pbe0"]) for s, u in ((self.fam.target_site, kt), (self.fam.other_site, ko))]
        out += [self.base(cid, f"HS_{cid}_{lab}", "hess", ch, {"from_unit": u}) for lab, u, ch in (("neutral", f"T2N_{cid}", 0), (self.fam.target_site, kt, 1),
                                                                                                     (self.fam.other_site, ko, 1))]
        out.append(self.base(cid, f"RP_{cid}_{self.fam.target_site}", "opt_replica", 1, {"from_unit": kt, "perturb_seed": REPLICA_SEED, "amp": 0.05},
                             site=self.fam.sites[self.fam.target_site], stability=True, sp=["b3lyp"]))
        return out

    # ------------------------------------------------------------------ evidence
    def norm(self, uid):
        r = self.res(uid)
        if r is None or r.get("status") not in ("DONE",):
            return None
        le, lm = r.get("L_E") or {}, r.get("L_M") or {}
        return {"uid": uid, "E_LE_kJ": le["E_Eh"] * K.HARTREE_KJ if le else None, "E_LM_kJ": lm["E_Eh"] * K.HARTREE_KJ if lm else None,
                "actuator": r.get("actuator"), "clamp": r.get("clamp"), "state_ok": state_ok(r), "conformer": r.get("conformer"),
                "thermo": r.get("thermo"), "minimum": r.get("minimum")}

    def roles(self, cid):
        o = self.t2_outcome(cid)
        if o.get("status") != "DONE":
            return None
        t, s = self.fam.target_site, self.fam.other_site
        kt, ko = o["kept_cations"]["target"], o["kept_cations"]["other"]
        cfn = [x["uid"] for x in self.t3c_specs(cid) if x["uid"].startswith("CFN_")]
        r = {"neutral": self.norm(f"T2N_{cid}"), "rel_t": self.norm(kt), "rel_o": self.norm(ko), "X_t": self.norm(f"CS_{cid}_{t}"), "X_o": self.norm(f"CS_{cid}_{s}"),
             "CF_t": self.norm(f"CF_{cid}_{t}"), "CF_o": self.norm(f"CF_{cid}_{s}"), "CF_neutral": self.norm(cfn[0]) if cfn else None,
             "pb_t": self.norm(f"PB_{cid}_{t}"), "pb_o": self.norm(f"PB_{cid}_{s}"), "hess_neutral": self.norm(f"HS_{cid}_neutral"),
             "hess_t": self.norm(f"HS_{cid}_{t}"), "hess_o": self.norm(f"HS_{cid}_{s}"), "replica_t": self.norm(f"RP_{cid}_{t}"),
             "lowest_declared_conformers": True}
        r["neutral"] = r["neutral"] or self.norm(o["kept_neutral"])
        return r

    def certify(self, cid, qrrho):
        rl = self.roles(cid)
        if rl is None:
            return None
        return EV.assemble(self.fam, rl, qrrho)

    def gate_c(self, cid, qrrho):
        out = self.certify(cid, qrrho)
        if out is None or "decomp" not in out:
            return {"decision": "STOP", "reason": "C block incomplete"}
        V = out["certification"]["criteria"]
        det = out["ev"].get("decomposition_determinate", False)
        if not det:
            return {"decision": "STOP", "reason": "decomposition INDETERMINATE", "consistency": out.get("consistency")}
        v4 = V["V4"]["status"] == CE.PASS
        return {"decision": "CONTINUE" if v4 else "STOP", "V4": V["V4"], "V2_agree": V["V2"].get("agree"), "decomp": out["decomp"]}
