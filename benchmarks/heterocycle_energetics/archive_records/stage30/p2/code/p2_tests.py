"""No-QM tests for P2 (no SCF)."""
import inspect, json, re, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p2 as P
import p2_replay as RP
R = {}
def check(n, c, d=""):
    R[n] = {"pass": bool(c), "detail": str(d)[:200]}; print(("PASS " if c else "FAIL ") + n, "" if c else d)
def src(path, name):
    t = Path(path).read_text()
    m = re.search(rf"^def {name}\(.*?(?=^def |^class |^# -{{5,}}|^PRIOR|\Z)", t, re.S | re.M)
    return m.group(0).rstrip() if m else None
for f, n in ((P.ROOT / "stage27/s27_build.py", "attach"), (P.ROOT / "stage27/s27_build.py", "unit"), (P.ROOT / "stage27/s27.py", "hessian_thermo")):
    check(f"identity:{n}", src(f, n) == inspect.getsource(getattr(P, n)).rstrip())
check("delta_tz", abs(P.DELTA_TZ - (-11.07199)) < 1e-3, P.DELTA_TZ)
check("delta_M", abs(P.DELTA_M - (-9.67470)) < 1e-3, P.DELTA_M)
check("dev_M_consistent", abs(RP.DEV["M"]["N_par"] - (P.DELTA_M - P.DELTA_TZ)) < 1e-3)
# cation start construction from a G0 neutral (L05)
d, r, recs = P.kept_neutral("L05")
sym, x = P.G.read_xyz(d / "opt.xyz")
for s, k in P.SITES.items():
    s2, x2 = P.attach(list(sym), x, k, "H")
    dist = np.linalg.norm(x2[-1] - x2[k])
    other = min(np.linalg.norm(x2[-1] - x2[i]) for i, e in enumerate(s2[:-1]) if e != "H" and i != k)
    check(f"attach_L05_{s}", abs(dist - 1.02) < 1e-9 and other > 1.5 and s2[-1] == "H", (dist, other))
# Stage-27 parent cation reproduced from the Stage-27 neutral with this attach (start only)
st, xt = P.G.read_xyz(P.ROOT / "stage27/run/sp/tz/opt.xyz")
s2, x2 = P.attach(list(st), xt, 1, "H")
check("attach_parent_N2", abs(np.linalg.norm(x2[-1] - x2[1]) - 1.02) < 1e-9)
# unit registry
t1 = [u for u, _, _ in P.t1_units()]
check("t1_units", len(t1) == 13 and sorted({u.split('_')[1] for u in t1}) == sorted(P.NEW_T1), t1)
t2 = P.t2_uids()
check("t2_units", len(t2) == 2 * 19 + 4, len(t2))
check("core_19", len(P.CORE) == 19 and "L15" not in P.CORE and not any(c in P.CORE for c in ("L21", "L22", "L23", "L24")))
proj = {u: P.projection(u) for u in t1 + t2}
tot = sum(proj.values())
check("projection_fits", tot <= P.STOP, round(tot, 2))
print("projected T1+T2 central", round(tot, 2), "g0 ratio", round(P.g0_ratio(), 3))
# replay on a synthetic table (structure only)
rng = np.random.default_rng(1)
T = {c: {"cost_t1": 0.2, "cost_t2": 0.8, "valid": True, "N_par": float(rng.normal(-3, 4)), "dtheta_par": float(rng.normal(0.3, 0.8))} for c in P.CORE}
for c in T:
    T[c]["EP1"] = T[c]["N_par"] <= -6.66
    T[c]["EP2"] = T[c]["EP1"] and T[c]["dtheta_par"] / 2.56143 >= 0.5 and (-5.3034 * T[c]["dtheta_par"]) / T[c]["N_par"] >= 0.5
pr = {c: {"t1": 0.2, "t2": 0.8} for c in P.CORE}
cur = RP.run_arm("A4", T, pr)
check("replay_A4_complete", len(cur) == 19 and abs(cur[-1][1] - 19.0) < 1e-9)
cur2 = RP.run_arm("A2", T, pr, seed=3)
check("replay_A2_complete", len(cur2) == 19 and abs(cur2[-1][1] - 19.0) < 1e-9)
cur5 = RP.run_arm("A5", T, pr, seed=3)
check("replay_A5_complete", len(cur5) == 19)
check("replay_counts_equal", cur[-1][2] == cur2[-1][2] == sum(T[c]["EP1"] for c in T))
# leakage test: A2 decision at step k must not change if unseen N_par values are altered
def first_k(arm, T, k, seed=3):
    return [c[0] for c in RP.run_arm(arm, T, pr, seed=seed)[:k]]
for arm in ("A2", "A4", "A5"):
    base = first_k(arm, T, 5)
    T2 = json.loads(json.dumps(T))
    for c in T2:
        if c not in base[:4]:
            T2[c]["N_par"] = -50.0
    check(f"no_leakage_{arm}", first_k(arm, T2, 5)[:5] == base[:5] if True else False, (base, first_k(arm, T2, 5)))
n = sum(v["pass"] for v in R.values()); print(f"{n}/{len(R)} PASS")
P.RUN.mkdir(parents=True, exist_ok=True)
(P.RUN / "NOQM_TESTS.json").write_text(json.dumps({"results": R, "passed": n, "total": len(R)}, indent=1))
