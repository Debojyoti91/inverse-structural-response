"""Q06 anti-methoxy-rotamer sensitivity: write the preregistered unit specs and cost bounds (zero QM; NOT a driver; nothing here launches QM).
-> run/release2/Q06_SENSITIVITY_SPEC.json (written once). Protocol: RELEASE2_Q06_ROTAMER_SENSITIVITY_PROTOCOL.md."""
import json
import math
import sys
from pathlib import Path

S31 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(S31))
from isr31 import config as K, cost as C, release2 as R2  # noqa: E402
from isr31.io import now, read_xyz, rj, wj  # noqa: E402

OUT = S31 / "run/release2/Q06_SENSITIVITY_SPEC.json"
if OUT.exists():
    raise SystemExit(f"{OUT} exists; written once")
camp = R2.campaign_at("G2", R2.PILOT)
fam = camp.fam
frozen_t2 = {s["uid"]: s for s in camp.t2_specs("Q06")}
seed = "T1_Q06_s2"
s2 = rj(R2.PILOT / "units" / seed / "result.json")
s1 = rj(R2.PILOT / "units" / "T1_Q06_s1" / "result.json")
specs = []
for site in (fam.target_site, fam.other_site):
    f = frozen_t2[f"T2_Q06_{site}_s1"]
    sp = json.loads(json.dumps(f))
    sp.update({"uid": f"T2S_Q06_{site}_s2", "seed_neutral": seed, "release": "Q06-SENS"})
    sp["start"] = {"from_unit": seed, "attach_site": fam.sites[site], "from_dir": f"stage31/run/pilot/units/{seed}"}
    specs.append(sp)
m, rows = R2.calibration()
sym = read_xyz(R2.PILOT / "units" / seed / "opt.xyz")[0] + ["H"]
bounds = {s["uid"]: R2.upper_bound(s, sym, m, rows) for s in specs}
cblock = {"CFN": R2.upper_bound({"candidate": "Q06", "charge": 0, "family": "pyrimidine"}, sym[:-1], m, rows),
          "CS_or_CF": R2.upper_bound({"candidate": "Q06", "charge": 1, "family": "pyrimidine"}, sym, m, rows)}
worst = sum(b["ub_core_h"] for b in bounds.values()) + cblock["CFN"]["ub_core_h"] + 4 * cblock["CS_or_CF"]["ub_core_h"]
central = sum(C.unit_cost(m, "opt_full", sym, "central") for _ in specs) + C.unit_cost(m, "opt_clamped", sym[:-1], "central", n_sp=2) \
    + 4 * C.unit_cost(m, "opt_clamped", sym, "central", n_sp=2)
out = {"written": now(), "status": "PREREGISTERED_NOT_APPROVED_NOT_RUN",
       "protocol": "stage31/RELEASE2_Q06_ROTAMER_SENSITIVITY_PROTOCOL.md",
       "frozen_neutral_window_kJ": 10.0, "anti_seed": seed, "anti_minus_syn_Lgeo_kJ": (s2["E_Lgeo_Eh"] - s1["E_Lgeo_Eh"]) * K.HARTREE_KJ,
       "anti_seed_conformer": s2["conformer"], "syn_seed_conformer": s1["conformer"],
       "stage_S1_units": specs, "stage_S1_identical_to_frozen_t2_spec_except": ["uid", "seed_neutral", "release", "start (seed T1_Q06_s2 instead of T1_Q06_s1)"],
       "stage_S2_conditional_rule": "only if a site's lowest distinct L_E cation minimum over {frozen T2_Q06_<site>_s1, T2S_Q06_<site>_s2} is the anti-seeded "
                                    "unit: the frozen Campaign.t3c_specs logic applied to the sensitivity kept cations, uids prefixed SENS_, run in "
                                    "run/q06_sens/; the frozen Release-2 Q06 C-block units are reused for a site whose kept cation is unchanged",
       "upper_bounds_core_h": {"S1": bounds, "S2_per_unit": cblock}, "worst_case_ub_core_h": worst, "central_core_h_frozen_model": central,
       "proposed_budget": {"ceiling": float(math.ceil(worst + 0.5)), "stop": float(math.ceil(worst + 0.5)) - 0.5,
                           "note": "for separate approval; not part of the Release-2 authorization; ceiling = ceil(worst-case UB of S1 + a two-site S2 block + 0.5)"}}
wj(OUT, out)
print(json.dumps({k: out[k] for k in ("anti_minus_syn_Lgeo_kJ", "anti_seed_conformer", "worst_case_ub_core_h", "central_core_h_frozen_model")}, indent=1))
print({u: round(b["ub_core_h"], 3) for u, b in bounds.items()}, {k: round(v["ub_core_h"], 3) for k, v in cblock.items()})
