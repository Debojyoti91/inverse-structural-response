"""No-QM tests for G0 (no SCF is run)."""
import inspect, json, re, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import g0 as G
R = {}
def check(n, c, d=""):
    R[n] = {"pass": bool(c), "detail": str(d)[:200]}; print(("PASS " if c else "FAIL ") + n, "" if c else d)
def src(path, name):
    t = Path(path).read_text()
    m = re.search(rf"^def {name}\(.*?(?=^def |^class |^# -{{5,}}|^PRIOR|\Z)", t, re.S | re.M)
    return m.group(0).rstrip() if m else None
S27, B27 = G.ROOT / "stage27/s27.py", G.ROOT / "stage27/s27_build.py"
for n in ("mol_rks", "optimise", "single_point", "stability_lgeo"):
    check(f"identity:s27.{n}", src(S27, n) == inspect.getsource(getattr(G, n)).rstrip())
for n in ("write_xyz", "angle"):
    check(f"identity:s27_build.{n}", src(B27, n) == inspect.getsource(getattr(G, n)).rstrip())
t27 = S27.read_text()
check("OPT_identical", 'OPT = {"convergence_energy": 1e-7, "convergence_grms": 1.5e-4, "convergence_gmax": 2.5e-4, "convergence_drms": 6.0e-4, "convergence_dmax": 9.0e-4}' in t27)
check("MAXMEM_identical", "MAXMEM = 20000" in t27 and G.MAXMEM == 20000)
for f, rid in (("stage27/run/sp/tz", "tz"), ("stage28/phaseA/run/sp/M", "M"), ("stage28/phaseA/run/sp/P5", "P5")):
    sym, x = G.read_xyz(G.ROOT / f / "opt.xyz")
    th = json.loads((G.ROOT / f / "result.json").read_text())["theta_N1N2C3_deg"]
    check(f"angle_reproduces_{rid}", abs(G.angle(x, 0, 1, 2) - th) < 1e-6, (G.angle(x, 0, 1, 2), th))
    check(f"planarity_{rid}", G.ring_planarity(x) < 0.02, G.ring_planarity(x))
check("theta_refs", abs(G.THETA0 - json.loads((G.ROOT / "stage27/run/sp/tz/result.json").read_text())["theta_N1N2C3_deg"]) < 1e-12 and
      abs(G.THETA_M - json.loads((G.ROOT / "stage28/phaseA/run/sp/M/result.json").read_text())["theta_N1N2C3_deg"]) < 1e-12)
check("E0_reg", abs(G.E0_REG - json.loads((G.ROOT / "stage27/run/sp/tz/result.json").read_text())["E_Lgeo_Eh"]) < 1e-12)
rep = json.loads((G.LIB / "BUILD_REPORT.json").read_text())["records"]
for u, c, f in G.UNITS:
    sym, x = G.read_xyz(G.LIB / f)
    ok = (G.LIB / f).exists() and sym[:6] == ["N", "N", "C", "N", "C", "C"]
    if "imino" not in u:
        ok = ok and G.graph(sym, x) == sorted(tuple(b) for b in rep[c]["bonds"])
    check(f"start_ok:{u}", ok)
proj = {u: G.model_projection(u) for u, _, _ in G.UNITS}
check("central_projection_fits_stop", sum(proj.values()) <= G.STOP, round(sum(proj.values()), 3))
print("projections", {k: round(v, 3) for k, v in proj.items()}, "total", round(sum(proj.values()), 3))
check("probe_set_frozen", sorted(G.PROBES) == ["L02", "L03", "L04", "L05", "L09", "L12", "L13", "L14"])
n = sum(v["pass"] for v in R.values()); print(f"{n}/{len(R)} PASS")
(G.G0 / "run").mkdir(parents=True, exist_ok=True)
(G.G0 / "run" / "NOQM_TESTS.json").write_text(json.dumps({"results": R, "passed": n, "total": len(R)}, indent=1))
