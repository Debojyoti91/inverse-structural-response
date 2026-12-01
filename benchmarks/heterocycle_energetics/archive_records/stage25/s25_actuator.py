"""Stage 25 Task 2, zero QM: harmonic actuator analysis for every Stage-23 system.

For a set of internal coordinates c = G Q (G: mode-space coordinate gradients from the geomeTRIC Wilson B matrix, plus heavy-atom
separations), clamping c and relaxing every other degree of freedom on the harmonic surface gives Q(c) = K^-1 G^T (G K^-1 G^T)^-1 c.
  retention r = fraction of the ISR-1 property response kept when c is clamped at its ISR-1 value
             = v^T (G K^-1 G^T)^-1 v / kappa,  v = G K^-1 J,  kappa = J K^-1 J      (single coordinate: K^-1-metric cosine squared)
  actuator setting for the full target Delta:  c* = Delta (G K^-1 G^T) ... (min-strain c with J Q(c) = Delta), strain = dE_ISR / r.
This is the ISR-1 minimum-strain solution restricted to the manifold of clamped-coordinate relaxed structures (no new theory).
Writes stage25/run/ACTUATOR_SCREEN.json."""
import itertools, json, os, sys
from pathlib import Path

import numpy as np

S25 = Path(__file__).resolve().parent
ROOT = S25.parent
os.environ["STAGE23_RUN_ROOT"] = str(S25 / "run")
sys.path.insert(0, str(ROOT / "stage23/scripts"))
import s23_core as X   # noqa: E402

MOLS = ("ethyl", "cyano_methyl_aminyl", "acrylonitrile", "butadiene", "imidazole", "triazine124")


def coordinates(S):
    from geometric.internal import PrimitiveInternalCoordinates
    from geometric.molecule import Molecule
    m = Molecule()
    m.elem = list(S["symbols"]); m.xyzs = [np.asarray(S["r0"])]; m.build_topology()
    ic = PrimitiveInternalCoordinates(m, build=True, connect=True, addcart=False)
    xb = (np.asarray(S["r0"]) * X.ANG_TO_BOHR).reshape(-1)
    Bm = np.asarray(ic.wilsonB(xb))
    out = []
    for k, p in enumerate(ic.Internals):
        kind = type(p).__name__
        atoms = [int(a) for a in (getattr(p, "a", None), getattr(p, "b", None), getattr(p, "c", None), getattr(p, "d", None)) if a is not None]
        out.append({"kind": kind, "atoms": atoms, "label": f"{kind}(" + "-".join(f"{S['symbols'][a]}{a + 1}" for a in atoms) + ")", "brow": Bm[k]})
    bonded = {tuple(sorted(o["atoms"])) for o in out if o["kind"] == "Distance"}
    heavy = [i for i, s in enumerate(S["symbols"]) if s != "H"]
    r0 = np.asarray(S["r0"]) * X.ANG_TO_BOHR
    for a, b in itertools.combinations(heavy, 2):
        if (a, b) in bonded:
            continue
        u = (r0[a] - r0[b]) / np.linalg.norm(r0[a] - r0[b])
        row = np.zeros(3 * len(S["symbols"])); row[3 * a:3 * a + 3] = u; row[3 * b:3 * b + 3] = -u
        out.append({"kind": "Separation", "atoms": [a, b], "label": f"Separation({S['symbols'][a]}{a + 1}...{S['symbols'][b]}{b + 1})", "brow": row})
    return out


def analyse(name):
    S = X.system(name)
    app = X.APPS[S["app"]]
    p = app["controlled"]
    K, J, N = np.asarray(S["K"]), np.asarray(S["J"][p]), np.asarray(S["N"])
    kappa = float(J @ (J / K))
    d = app["delta"]
    q1 = X.isr1_Q(S, [p], [d])
    dE1 = float(0.5 * q1 @ (K * q1))
    co = coordinates(S)
    for c in co:
        g = N.T @ c["brow"]
        c["g"] = g
        c["retention"] = float((J @ (g / K)) ** 2 / (kappa * (g @ (g / K)))) if g @ (g / K) > 1e-14 else 0.0
        c["dc_isr1"] = float(g @ q1)
    co = [c for c in co if c["retention"] > 0]
    co.sort(key=lambda c: -c["retention"])
    top = co[:12]
    pairs = []
    for a, b in itertools.combinations(top, 2):
        Gm = np.vstack([a["g"], b["g"]])
        A = (Gm / K) @ Gm.T
        if np.linalg.cond(A) > 1e10:
            continue
        v = Gm @ (J / K)
        pairs.append({"labels": [a["label"], b["label"]], "retention": float(v @ np.linalg.solve(A, v) / kappa)})
    pairs.sort(key=lambda x: -x["retention"])

    def setting(cs):
        Gm = np.vstack([c["g"] for c in cs])
        A = (Gm / K) @ Gm.T
        v = Gm @ (J / K)
        w = np.linalg.solve(A, v)
        r = float(v @ w / kappa)
        cstar = d * v / float(v @ w)                                    # minimum-strain clamp values reaching the full target
        Qc = (Gm.T @ np.linalg.solve(A, cstar)) / K
        lam = np.linalg.solve(A, cstar)                                 # generalised constraint forces (Eh per coordinate unit)
        return {"retention": r, "clamp_change_full_target": cstar.tolist(), "clamp_change_at_isr1": (Gm @ q1).tolist(),
                "dE_harm_full_target_kcal": float(0.5 * Qc @ (K * Qc)) * 627.5095, "constraint_force_Eh_per_unit": lam.tolist(), "Q_full_target": Qc.tolist(),
                "property_change_check": float(J @ Qc)}
    best1 = [{"label": c["label"], "kind": c["kind"], "atoms": c["atoms"], "retention": c["retention"], "dc_isr1": c["dc_isr1"]} for c in co[:8]]
    res = {"name": name, "app": S["app"], "property": p, "delta": d, "kappa": kappa, "dE_isr1_kcal": dE1 * 627.5095, "top_single": best1, "top_pairs": pairs[:5],
           "best_single_setting": setting([co[0]])}
    if pairs:
        lab = pairs[0]["labels"]
        res["best_pair_setting"] = setting([c for c in co if c["label"] in lab])
    return res


if __name__ == "__main__":
    out = {n: analyse(n) for n in MOLS}
    X.wjson(S25 / "run" / "ACTUATOR_SCREEN.json", out)
    for n, r in out.items():
        print(f"== {n} ({r['app']}, {r['property']} {r['delta']:+}) ISR-1 dE {r['dE_isr1_kcal']:.3f} kcal/mol")
        for c in r["top_single"][:5]:
            print(f"   {c['retention']:.3f}  {c['label']}  dc_isr1 {c['dc_isr1']:+.5f}")
        for pr in r["top_pairs"][:3]:
            print(f"   pair {pr['retention']:.3f}  {pr['labels']}")
        s = r["best_single_setting"]
        print(f"   best single: full-target clamp {s['clamp_change_full_target']} dE {s['dE_harm_full_target_kcal']:.3f} kcal/mol")
