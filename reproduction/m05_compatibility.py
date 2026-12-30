"""Table S2A and the cohort statements: electronic compatibility across the 48-request cohort.

Cosines and penalties are recomputed from the archived mode-space force constants and property
derivatives (class 1) and compared with the closed audit (COMPATIBILITY_RESULTS.csv). Request
outcome counts are re-tallied from the archived 48-request ledger (class 3: the per-request
outcomes are archived classifications).
"""
import numpy as np

from isr import selectivity as S
from . import statements
from .common import EV, read

M = "m05_compatibility"
AUD = "ISR_ELECTRONIC_COMPATIBILITY_FINAL_AUDIT/"
PROPS = {"A": ("omega", "eta"), "B": ("gap", "ip"), "C": ("fminus", "ip")}
PRIMARY = {"222trifluoro_1hydroxyethyl", "ethyloxidanyl", "222trifluoroethyl", "methyldisulfanyl_sulfanyl", "vinylacetylene", "nitroethylene",
           "methylenemalononitrile", "acrolein", "1,2,5-oxadiazole", "1,2,3-triazine", "2H-tetrazole", "1,2,5-thiadiazole"}


def system(name, app):
    prim = name in PRIMARY
    if app == "A":
        sd = (f"stage28/phaseB/setup/A/{name}/" if prim else f"stage23/setup/A/{name}/")
        base = f"stage16/radicals/{name}/"
        K = read(base + "stage1/K_modes.npy")
        Ja = read(base + "stage1/b_omega_modes.npy") * EV
        Jb = read(sd + "derivatives.npz")["b_eta_0.003"] * EV
        return K, Ja, Jb
    sd = f"stage28/phaseB/setup/{name}/" if prim else f"stage23/setup/{name}/"
    z = read(sd + "system.npz")
    a, b = PROPS[app]
    return z["K"], z["J_" + a], z["J_" + b]


def run(L):
    loc = "Results: Similar ionization shifts can cost different amounts to suppress; table S2A"
    rows = read(AUD + "03_compatibility_analysis/COMPATIBILITY_RESULTS.csv")
    cs, pis, ret = {}, {}, {}
    for r in rows:
        if not r["c_AB"]:
            continue
        K, Ja, Jb = system(r["molecule"], r["domain"])
        c = S.energy_metric_cosine(K, Ja, Jb)
        cs[r["short"]] = c
        pis[r["short"]] = S.selectivity_penalty_from_cosine(c)
        ret[r["short"]] = 1 - c * c
        L.add(f"CMP.{r['short']}.c", M, "table S2A", f"{r['short']} energy-metric cosine ({r['A']}/{r['B']})", c, None, "", 1,
              "recomputed from archived K and J", archived=float(r["c_AB"]), archived_rtol=1e-9)
    L.add("CMP.n", M, loc, "property pairs with a valid setup", len(cs), "15", "", 1, "")
    L.add("CMP.cmin", M, loc, "most negative signed overlap", min(cs.values()), "-0.99", "", 1, "")
    L.add("CMP.cmax", M, loc, "most positive signed overlap", max(cs.values()), "+0.98", "", 1, "")
    hi = [k for k, v in cs.items() if abs(v) >= 0.90]
    L.add("CMP.nhigh", M, loc, "pairs with |c| >= 0.90", len(hi), "5", "", 1, ", ".join(sorted(hi)))
    L.add("CMP.pihi_lo", M, loc, "smallest penalty among |c| >= 0.90", min(pis[k] for k in hi), "6", "", 1, "roughly 6 to 36", tol=0.5)
    L.add("CMP.pihi_hi", M, loc, "largest penalty among |c| >= 0.90", max(pis[k] for k in hi), "36", "", 1, "", tol=0.5)
    gi = [k for k in ("BD", "VA", "AN", "MMN")]
    L.add("CMP.ret_lo", M, "Results", "lowest gap susceptibility retained at fixed IP (BD, VA, AN, MMN)", 100 * min(ret[k] for k in gi), "5", "%", 1, "", tol=0.5)
    L.add("CMP.ret_hi", M, "Results", "highest gap susceptibility retained at fixed IP (BD, VA, AN, MMN)", 100 * max(ret[k] for k in gi), "16", "%", 1, "", tol=0.5)
    L.add("CMP.ret_acr", M, "Results", "acrolein gap susceptibility retained at fixed IP", 100 * ret["ACR"], "68.1", "%", 1, "")
    statements.frontier_cosines(L, M, "Results: How the frontier levels separate at fixed ionization energy; SI: Frontier levels and selective displacements",
                                "SI: Frontier levels and selective displacements")
    led = read(AUD + "14_final_report/03_COMPLETE_48_REQUEST_LEDGER.csv")
    L.add("CMP.req", M, "Results; table S2A", "requests in the cohort", len(led), "48", "", 3, "archived ledger")
    L.add("CMP.mol", M, "Results; table S2A", "molecules in the cohort", len({r["molecule"] for r in led}), "12", "", 3, "")
    full = [r for r in led if r["final_class_archived"] == "FULL"]
    L.add("CMP.succ", M, "Results; table S2A", "successful requests (FULL)", len(full), "31", "", 3, "archived final classes, re-tallied")
    adm = [r for r in led if r["setup_valid"] == "True"]
    L.add("CMP.adm_mol", M, "Results", "molecules meeting the electronic-state criteria", len({r["molecule"] for r in adm}), "9", "", 3, "")
    L.add("CMP.adm_single", M, "Results", "single requests succeeding (admissible)",
          sum(r["kind"] == "scalar" and r["final_class_archived"] == "FULL" for r in adm), "18", "", 3, "")
    L.add("CMP.adm_pair", M, "Results", "paired requests succeeding (admissible)",
          sum(r["kind"] == "coupled" and r["final_class_archived"] == "FULL" for r in adm), "13", "", 3, "")
    for dom, pub in [("A", "5"), ("B", "4"), ("C", "4")]:
        L.add(f"CMP.sel{dom}", M, "Results", f"paired successes in domain {dom} (of 8, incl. exclusions)",
              sum(r["kind"] == "coupled" and r["domain"] == dom and r["final_class_archived"] == "FULL" for r in led), pub, "", 3, "")
    part = [r for r in adm if r["kind"] == "coupled" and r["final_class_archived"] != "FULL"]
    L.add("CMP.partial", M, "Results", "paired steps reaching partial changes", sum(r["final_class_archived"] == "PARTIAL" for r in part), "3", "", 3,
          "classes: " + ";".join(sorted({r['final_class_archived'] for r in part})))
