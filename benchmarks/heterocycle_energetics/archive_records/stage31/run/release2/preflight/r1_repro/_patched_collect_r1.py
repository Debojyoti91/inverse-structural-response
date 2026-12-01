"""Read-only collection of Release-1 results (zero QM). Writes only to the scratchpad."""
import json
import math
import sys
from pathlib import Path

import numpy as np

S31 = Path("/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31")
sys.path.insert(0, str(S31))
from isr31 import config as K  # noqa: E402
from isr31.io import read_jsonl, read_xyz, rj  # noqa: E402
from isr31.release1 import RUN, campaign  # noqa: E402
from isr31.units import state_ok  # noqa: E402

OUT = Path("/Users/ddas/Downloads/SI_GEOMETRIES/Pyscf_calc_run/stage31/run/release2/preflight/r1_repro/r1_collect.json")


def angle(x, i, j, k):
    a, b = np.asarray(x[i]) - np.asarray(x[j]), np.asarray(x[k]) - np.asarray(x[j])
    return math.degrees(math.acos(np.dot(a, b) / np.linalg.norm(a) / np.linalg.norm(b)))


GEOM_ANGLE = {"G1": (0, 1, 2), "G2": (1, 2, 3)}          # ring angle at the target N: N1-N2-C3 (triazine N2), C2-N3-C4 (pyrimidine N3)
out = {"groups": {}}
for grp, fam_name in (("G1", "124triazine"), ("G2", "pyrimidine")):
    fam = K.family(fam_name)
    camp, cand = campaign(grp, fam)
    lib = "group1" if grp == "G1" else "group2"
    preds = rj(K.LIB / lib / "PREDICTIONS.json")["candidates"]
    rows = {r.split(",")[0]: r for r in (K.LIB / lib / "library.csv").read_text().splitlines()[1:]}
    # parent reference angle at the target N (observed L_geo parent)
    if grp == "G1":
        par_ang = None
        p = K.ROOT / "stage27/run/sp/tz"
        for f in ("opt.xyz", "geom.xyz", "final.xyz"):
            if (p / f).exists():
                par_ang = angle(read_xyz(p / f)[1], *GEOM_ANGLE[grp]); break
    else:
        par_ang = None
    g = {"family": {k: getattr(fam, k) for k in ("actuator", "actuator_kind", "c0", "dc_star", "s_B", "tau", "delta_rel_parent", "status")}, "candidates": {}}
    for c in cand:
        rec = {"role": rows[c].split(",")[-4] if c in rows else None, "prediction": preds.get(c)}
        kn = camp.kept_neutral(c)
        rec["kept_neutral"] = kn
        rec["t1_units"] = [s["uid"] for s in camp.t1_specs(c)]
        rec["t1sp_units"] = [s["uid"] for s in camp.t1sp_specs(c)]
        mins, groups = camp.t1_minima(c)
        rec["t1_distinct_minima"] = [(m["uid"], round(m["E_kJ"] - mins[0]["E_kJ"], 3), m["conformer"]) for m in mins]
        if kn:
            sym, x = read_xyz(RUN / "units" / kn / "opt.xyz")
            rec["geom_angle_target_N"] = angle(x, *GEOM_ANGLE[grp])
        rec["isr"] = camp.isr_eval(c)
        o = camp.t2_outcome(c)
        rec["tier2"] = {k: v for k, v in o.items() if k not in ("A_band",)}
        # all Tier-2 unit details
        units = []
        for s in camp.t2_specs(c):
            r = camp.res(s["uid"])
            if r is None:
                units.append({"uid": s["uid"], "status": "MISSING"}); continue
            u = {"uid": s["uid"], "status": r.get("status"), "charge": r.get("charge"), "site": s.get("site"), "seed": s.get("seed_neutral"),
                 "state_ok": state_ok(r) if r.get("status") == "DONE" else None, "opt_steps": r.get("opt_steps"), "conformer": r.get("conformer"),
                 "E_LE_kJ": r["L_E"]["E_Eh"] * K.HARTREE_KJ if r.get("L_E") else None, "gap_eV": (r.get("L_E") or {}).get("homo_lumo_gap_eV"),
                 "stable": r.get("stability"), "graph_preserved": r.get("graph_preserved"), "actuator": r.get("actuator"),
                 "alloc": r.get("alloc_core_h"), "wall_s": r.get("wall_s"), "timing_s": r.get("timing_s")}
            units.append(u)
        rec["tier2_units"] = units
        g["candidates"][c] = rec
    out["groups"][grp] = g
json.dump(out, open(OUT, "w"), indent=1, default=str)
print("written", OUT)
