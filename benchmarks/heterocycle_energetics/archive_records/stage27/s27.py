"""Stage 27 primary benchmark (STAGE27_CRITERIA.md). rl_cdftrsp python; all writes under stage27/run. Strictly sequential: one QM process at a time.

  unit <id>        one species: L_geo optimisation (optional clamp, optional second methyl conformer), Hessian + thermochemistry (relaxed),
                   L_E B3LYP-D3(BJ)/aug-cc-pVDZ SP + stability, L_M PBE0-D3(BJ)/aug-cc-pVDZ SP
  drive            run the whole protocol in order with budget gates, protocol re-check, Gate A, Stage-B evaluation, PREDICTIONS_C
  estimate         zero QM: projected cost of the remaining protocol with current rates
  status           ledger summary"""
import contextlib, json, os, subprocess, sys, time
from pathlib import Path

import numpy as np

S27 = Path(__file__).resolve().parent
ROOT = S27.parent
RUN = S27 / "run"
PY = sys.executable
os.environ["STAGE23_RUN_ROOT"] = str(RUN)
sys.path[:0] = [str(ROOT / "stage23/scripts"), str(S27)]
import s23_core as X        # noqa: E402  ledger, clock, sha256 (read-only use)
import s27_build as B       # noqa: E402

THREADS = int(os.environ.get("OMP_NUM_THREADS", "4"))
OPT = {"convergence_energy": 1e-7, "convergence_grms": 1.5e-4, "convergence_gmax": 2.5e-4, "convergence_drms": 6.0e-4, "convergence_dmax": 9.0e-4}
DTHETA = 2.56143                                      # deg, Stage-25 ISR actuator change (0.0447054 rad)
CEIL_PRIMARY, STOP_PRIMARY, CEIL_ALL, STOP_ALL = 10.0, 9.5, 12.0, 11.5
MAXMEM = 20000
SEED_REP = 2026102027

# ---------------------------------------------------------------------- species registry (execution order = criteria section 7)
def S(id_, stage, start, charge=1, site=None, add="H", clamp=None, hess=True, conf=False, pbe0=True, tag=None):
    return {"id": id_, "stage": stage, "start": start, "charge": charge, "site": site, "add": add, "clamp": clamp, "hess": hess, "conf": conf,
            "pbe0": pbe0, "tag": tag}


SITES = {"N1": 0, "N2": 1, "N4": 3}
SPECIES = [
    S("lut", "A", "build:lut", 0, conf=True), S("lutH", "A", "lut", site=0, conf=True),
    S("cpp", "A", "build:cpp", 0), S("cppH", "A", "cpp", site=0),
    S("thq", "A", "build:thq", 0), S("thqH", "A", "thq", site=0),
    S("tz", "B", "file:stage23/setup/triazine124/R0.xyz", 0),
    *[S(f"tzH{k[1]}", "B", "tz", site=v) for k, v in SITES.items()],
    S("tzH2_rep", "B", "perturb:tzH2", site=1, hess=False, pbe0=False, tag="u_num"),
    *[S(f"tzsH{k[1]}", "B", "tz", site=v, clamp="theta0", hess=False) for k, v in SITES.items()],
    S("tzp", "B", "tz", 0, clamp="theta_plus", hess=False), *[S(f"tzpH{k[1]}", "B", "tzp", site=v, clamp="theta_plus", hess=False) for k, v in SITES.items()],
    S("tzm", "B", "tz", 0, clamp="theta_minus", hess=False), *[S(f"tzmH{k[1]}", "B", "tzm", site=v, clamp="theta_minus", hess=False) for k, v in SITES.items()],
    S("me", "B", "build:me", 1, tag="MCA"), *[S(f"tzMe{k[1]}", "B", "tz", site=v, add="CH3", tag="MCA") for k, v in SITES.items()],
    S("M", "C", "file:stage26/run/M/opt.xyz", 0, conf=True), *[S(f"MH{k[1]}", "C", "M", site=v, conf=True) for k, v in SITES.items()],
    S("P5", "C", "file:stage26/run/P5/opt.xyz", 0), *[S(f"P5H{k[1]}", "C", "P5", site=v) for k, v in SITES.items()],
    *[S(f"P5sH{k[1]}", "C", "P5", site=v, clamp="theta_P5", hess=False) for k, v in SITES.items()],
    S("CF1", "C", "P5", 0, clamp="theta_M", hess=False), *[S(f"CF1H{k[1]}", "C", "CF1", site=v, clamp="theta_M", hess=False) for k, v in SITES.items()],
    S("T6", "C", "build:T6", 0, tag="T6"), *[S(f"T6H{k[1]}", "C", "T6", site=v, tag="T6") for k, v in SITES.items()],
]
BYID = {s["id"]: s for s in SPECIES}


# ---------------------------------------------------------------------- helpers
def rj(p):
    return json.loads(Path(p).read_text())


def res(id_):
    p = RUN / "sp" / id_ / "result.json"
    return rj(p) if p.exists() else None


def geom_of(id_):
    return B.read_xyz(RUN / "sp" / id_ / "opt.xyz")


def clamp_value(name):
    th = lambda i: B.angle(geom_of(i)[1], 0, 1, 2)
    return {"theta0": lambda: th("tz"), "theta_plus": lambda: th("tz") + DTHETA, "theta_minus": lambda: th("tz") - DTHETA,
            "theta_P5": lambda: th("P5"), "theta_M": lambda: th("M")}[name]()


def mol_rks(sym, x, charge, basis, xc, grid, log=None):
    from pyscf import dft, gto
    mol = gto.M(atom=[(s, tuple(map(float, v))) for s, v in zip(sym, x)], basis=basis, charge=charge, spin=0, unit="Angstrom",
                max_memory=MAXMEM, verbose=4 if log else 0, output=str(log) if log else None)
    mf = dft.RKS(mol)
    mf.xc, mf.disp, mf.grids.level, mf.conv_tol, mf.max_cycle, mf.max_memory = xc, "d3bj", grid, 1e-10, 200, MAXMEM
    return mol, mf


def optimise(sym, x, charge, wd, clamp_deg=None):
    from pyscf.geomopt import geometric_solver
    wd = Path(wd).resolve()
    wd.mkdir(parents=True, exist_ok=True)
    mol, mf = mol_rks(sym, x, charge, "def2-svp", "b3lyp", 4, log=wd / "opt.out")
    kw = dict(OPT)
    if clamp_deg is not None:
        (wd / "constraints.txt").write_text(f"$set\nangle 1 2 3 {clamp_deg:.8f}\n")
        kw["constraints"] = str(wd / "constraints.txt")
    steps, cwd = [], os.getcwd()
    t0 = time.time()
    try:
        os.chdir(wd)
        with (wd / "driver.log").open("w") as fh, contextlib.redirect_stdout(fh), contextlib.redirect_stderr(fh):
            m2 = geometric_solver.optimize(mf, maxsteps=100, assert_convergence=True, callback=lambda env: steps.append(1), **kw)
    finally:
        os.chdir(cwd)
    xo = np.asarray(m2.atom_coords(), float) * 0.52917721092
    # final L_geo energy at the optimised geometry (same settings)
    _, mf2 = mol_rks(sym, xo, charge, "def2-svp", "b3lyp", 4)
    e = float(mf2.kernel())
    return xo, e, len(steps), time.time() - t0, mf2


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


def single_point(sym, x, charge, xc, wd, tag, stability):
    from pyscf.scf import stability as st
    t0 = time.time()
    mol, mf = mol_rks(sym, x, charge, "aug-cc-pvdz", xc, 5, log=wd / f"sp_{tag}.out")
    e = float(mf.kernel())
    out = {"E_Eh": e, "converged": bool(mf.converged), "nbf": int(mol.nao), "incore": bool(mf._eri is not None)}
    occ = np.asarray(mf.mo_occ) > 0
    eps = np.asarray(mf.mo_energy)
    out["homo_lumo_gap_eV"] = float((eps[~occ][0] - eps[occ][-1]) * 27.211386)
    if stability:
        with contextlib.redirect_stdout(open(os.devnull, "w")), contextlib.redirect_stderr(open(os.devnull, "w")):
            r = st.rhf_stability(mf, internal=True, external=True, verbose=0, return_status=True)
        out.update({"internal_stable": bool(r[2]), "external_stable": bool(r[3])})
    out["wall_s"] = time.time() - t0
    return out


def stability_lgeo(mf):
    """Amendment 1: internal + RKS->UKS stability of the converged L_geo (def2-SVP) solution at the optimised geometry."""
    from pyscf.scf import stability as st
    t0 = time.time()
    with contextlib.redirect_stdout(open(os.devnull, "w")), contextlib.redirect_stderr(open(os.devnull, "w")):
        r = st.rhf_stability(mf, internal=True, external=True, verbose=0, return_status=True)
    return {"level": "L_geo", "converged": bool(mf.converged), "internal_stable": bool(r[2]), "external_stable": bool(r[3]), "wall_s": time.time() - t0}


def mapping(sym, x, spec):
    if spec["site"] is None:
        return {"ok": True}
    k, a = spec["site"], len(sym) - (1 if spec["add"] == "H" else 4)   # attached atom index (H, or the CH3 carbon)
    d = np.linalg.norm(x[a] - x[k])
    heavy = [i for i, s in enumerate(sym) if s != "H" and i not in (k, a)]
    other = min((np.linalg.norm(x[a] - x[i]) for i in heavy), default=float('inf'))
    lim = 1.10 if spec["add"] == "H" else 1.60
    return {"ok": bool(d <= lim and d < other), "d_site_A": float(d), "d_nearest_other_heavy_A": float(other), "attached_atom": int(a)}


def start_geometry(spec):
    st = spec["start"]
    if st.startswith("build:"):
        return B.build(st[6:])
    if st.startswith("file:"):
        return B.read_xyz(ROOT / st[5:])
    if st.startswith("perturb:"):
        sym, x = geom_of(st[8:])
        rng = np.random.default_rng(SEED_REP)
        return sym, x + rng.uniform(-0.05, 0.05, x.shape)
    sym, x = geom_of(st)
    if spec["site"] is not None:
        return B.attach(sym, x, spec["site"], spec["add"])
    return sym, x


# ---------------------------------------------------------------------- one species
def unit(id_):
    spec = BYID[id_]
    wd = RUN / "sp" / id_
    if (wd / "result.json").exists():
        sys.exit(f"{id_} already complete; never repeated")
    wd.mkdir(parents=True, exist_ok=True)
    w0, c0 = X.clock()
    sym, x = start_geometry(spec)
    clamp = clamp_value(spec["clamp"]) if spec["clamp"] else None
    xo, e, steps, t_opt, mf = optimise(sym, x, spec["charge"], wd / "opt", clamp)
    conf = None
    if spec["conf"]:
        x2 = B.rotate_methyls(sym, x, 60.0)
        xo2, e2, steps2, t2, mf2 = optimise(sym, x2, spec["charge"], wd / "opt_conf2", clamp)
        conf = {"E_Lgeo_start1_Eh": e, "E_Lgeo_start2_Eh": e2, "kept": "start2" if e2 < e else "start1", "dE_kJ": (e2 - e) * 2625.4996}
        steps, t_opt = steps + steps2, t_opt + t2
        if e2 < e:
            xo, e, mf = xo2, e2, mf2
    B.write_xyz(wd / "opt.xyz", sym, xo, f"Stage-27 {id_} B3LYP-D3(BJ)/def2-SVP{'' if clamp is None else f', clamp N1-N2-C3 = {clamp:.6f} deg'}")
    stab = stability_lgeo(mf)
    hs = hessian_thermo(mf) if spec["hess"] else None
    b3 = single_point(sym, xo, spec["charge"], "b3lyp", wd, "b3lyp", stability=False)
    reduced = (RUN / "REDUCTIONS.json").exists() and "R2" in rj(RUN / "REDUCTIONS.json")["applied"] and spec["stage"] != "A" and spec["id"] not in pbe0_needed()
    pb = single_point(sym, xo, spec["charge"], "pbe0", wd, "pbe0", stability=False) if (spec["pbe0"] and not reduced) else None
    w1, c1 = X.clock()
    rec = {"id": id_, "spec": spec, "symbols": sym, "clamp_deg": clamp, "theta_N1N2C3_deg": B.angle(xo, 0, 1, 2) if len(sym) >= 3 else None,
           "E_Lgeo_Eh": e, "opt_steps": steps, "conformers": conf, "protocol": "A1", "L_geo_stability": stab, "mapping": mapping(sym, xo, spec), "thermo": hs, "L_E": b3, "L_M": pb,
           "pucker": B.pucker(sym, xo), "nbf": {"svp": int(mf.mol.nao), "aug": b3["nbf"]},
           "timing_s": {"opt": t_opt + stab["wall_s"], "hess": hs["wall_s"] if hs else 0.0, "sp_b3lyp": b3["wall_s"], "sp_pbe0": pb["wall_s"] if pb else 0.0}}
    X.wjson(wd / "result.json", rec)
    X.ledger_add(f"sp_{id_}", w1 - w0, c1 - c0, THREADS, -1, "species", stage=spec["stage"], timing_s=rec["timing_s"], nbf=rec["nbf"], opt_steps=steps, protocol="A1")


def stab_fix(id_):
    """Amendment 1: L_geo stability record for species completed under the original protocol (written to a separate file)."""
    out = RUN / "sp" / id_ / "stability_Lgeo.json"
    if out.exists():
        return
    w0, c0 = X.clock()
    r = res(id_)
    sym, x = geom_of(id_)
    _, mf = mol_rks(sym, x, r["spec"]["charge"], "def2-svp", "b3lyp", 4)
    mf.kernel()
    X.wjson(out, stability_lgeo(mf))
    w1, c1 = X.clock()
    X.ledger_add(f"stab_Lgeo_{id_}", w1 - w0, c1 - c0, THREADS, 1, "stability", protocol="A1")


def pbe0_needed():
    """Species whose PBE0 SP enters a site difference (kept under reduction R2)."""
    return {s["id"] for s in SPECIES if s["stage"] in ("B", "C") and s["tag"] not in ("MCA",) and s["id"] != "tzH2_rep"}


# ---------------------------------------------------------------------- cost model (criteria section 7)
PRIOR = {"step": 0.0103 * 1.3, "hess_steps": 15.0, "sp": 0.55 * 0.0132, "stab": 1.5}   # alloc core-h at 161 SVP / 165 aug basis functions


def symbols_of(id_):
    spec = BYID[id_]
    st = spec["start"]
    if st.startswith("build:"):
        return B.build(st[6:])[0]
    if st.startswith("file:"):
        return B.read_xyz(ROOT / st[5:])[0]
    if st.startswith("perturb:"):
        return symbols_of(st[8:])
    base = symbols_of(st)
    if spec["site"] is None:
        return base
    return base + (["H"] if spec["add"] == "H" else ["C", "H", "H", "H"])


def nbf_of(id_):
    spec = BYID[id_]
    sym = symbols_of(id_)
    from pyscf import gto
    x = np.zeros((len(sym), 3)) + np.arange(len(sym))[:, None] * 1.5
    return tuple(gto.M(atom=[(s, tuple(v)) for s, v in zip(sym, x)], basis=b, charge=spec["charge"], spin=0, verbose=0).nao for b in ("def2-svp", "aug-cc-pvdz"))


def rates():
    """Measured per-component rates normalised to 161 SVP / 165 aug basis functions (exponent 3.2; Hessian 4.0); priors until measured."""
    rows = [r for r in X.ledger_rows() if r["kind"] == "species"]
    if not rows:
        return dict(PRIOR, source="prior")
    st = [r["timing_s"]["opt"] * THREADS / 3600 / r["opt_steps"] / (r["nbf"]["svp"] / 161) ** 3.2 for r in rows if r["opt_steps"]]
    hs = [r["timing_s"]["hess"] * THREADS / 3600 / (r["nbf"]["svp"] / 161) ** 4.0 for r in rows if r["timing_s"]["hess"] > 0]
    sp = [r["timing_s"]["sp_pbe0"] * THREADS / 3600 / (r["nbf"]["aug"] / 165) ** 3.2 for r in rows if r["timing_s"]["sp_pbe0"] > 0]
    spb = [r["timing_s"]["sp_b3lyp"] * THREADS / 3600 / (r["nbf"]["aug"] / 165) ** 3.2 for r in rows if r.get("protocol") == "A1"]
    step = float(np.mean(st)) if st else PRIOR["step"]
    out = {"step": step, "hess_abs": float(np.mean(hs)) if hs else PRIOR["hess_steps"] * step, "sp": float(np.mean(sp)) if sp else PRIOR["sp"],
           "sp_b3lyp_stab": float(np.mean(spb)) if spb else (float(np.mean(sp)) if sp else PRIOR["sp"]) + 4 * 0.65 * step,
           "overhead": float(np.mean([r["alloc_core_h"] / max(1e-9, sum(r["timing_s"].values()) * THREADS / 3600) for r in rows])), "source": f"measured ({len(rows)} units)"}
    return out


def unit_estimate(id_, r=None):
    r = r or rates()
    spec = BYID[id_]
    ns, na = nbf_of(id_)
    steps = (18 if spec["start"].startswith(("build:", "perturb:")) else 12) * (2 if spec["conf"] else 1)
    geo = steps * r["step"] * (ns / 161) ** 3.2
    hess = (r.get("hess_abs", PRIOR["hess_steps"] * r["step"]) * (ns / 161) ** 4.0) if spec["hess"] else 0.0
    spb = r.get("sp_b3lyp_stab", r["sp"] * (1 + PRIOR["stab"])) * (na / 165) ** 3.2
    spp = r["sp"] * (na / 165) ** 3.2 if spec["pbe0"] else 0.0
    return (geo + hess + spb + spp) * r.get("overhead", 1.0)


def remaining(applied=()):
    done = {r["unit"][3:] for r in X.ledger_rows() if r["kind"] == "species"}
    ids = [s["id"] for s in SPECIES if s["id"] not in done and allowed(s, applied)]
    return ids


def allowed(spec, applied):
    if "R1" in applied and spec["tag"] == "MCA":
        return False
    if "R3" in applied and spec["tag"] == "T6":
        return False
    if "R4" in applied and spec["stage"] == "C":
        return False
    return True


def projection(applied=()):
    r = rates()
    ids = remaining(applied)
    est = {i: unit_estimate(i, r) for i in ids}
    if "R2" in applied:
        for i in ids:
            if BYID[i]["stage"] != "A" and i not in pbe0_needed() and BYID[i]["pbe0"]:
                ns, na = nbf_of(i)
                est[i] -= r["sp"] * (na / 165) ** 3.2 * r.get("overhead", 1.0)
    return X.spent() + sum(est.values()), est, r


# ---------------------------------------------------------------------- driver
def applied_reductions():
    p = RUN / "REDUCTIONS.json"
    return rj(p)["applied"] if p.exists() else []


def recheck(label):
    applied = applied_reductions()
    tot, est, r = projection(applied)
    log = {"when": X.now(), "after": label, "rates": r, "spent": X.spent(), "projected_total": tot, "applied_before": list(applied)}
    for red in ("R1", "R2", "R3", "R4"):
        if tot <= CEIL_PRIMARY:
            break
        if red not in applied:
            applied.append(red)
            tot, est, r = projection(applied)
    log.update({"applied_after": applied, "projected_total_after": tot, "fits": tot <= CEIL_PRIMARY, "per_unit_estimate": est})
    X.wjson(RUN / "REDUCTIONS.json", {"applied": applied, "history": (rj(RUN / "REDUCTIONS.json")["history"] if (RUN / "REDUCTIONS.json").exists() else []) + [log]})
    if label == "lut":
        X.wjson(RUN / "PROTOCOL_RECHECK.json", log)
    return log


def run_unit(id_):
    est = unit_estimate(id_)
    if X.spent() + est > STOP_PRIMARY:
        X.wjson(RUN / f"STOPPED_{id_}.json", {"unit": id_, "spent": X.spent(), "projected": est, "rule": "spent + projected > 9.5"})
        return False
    (RUN / "running").mkdir(exist_ok=True)
    (RUN / "running" / id_).write_text(json.dumps({"start": X.now(), "reserved_core_h": est}))
    p = subprocess.run([PY, "-B", str(S27 / "s27.py"), "unit", id_], cwd=S27, env={**os.environ, "OMP_NUM_THREADS": str(THREADS)},
                       stdout=open(RUN / "logs" / f"{id_}.log", "w"), stderr=subprocess.STDOUT)
    (RUN / "running" / id_).unlink(missing_ok=True)
    if p.returncode != 0:
        X.wjson(RUN / f"FAILED_{id_}.json", {"unit": id_, "returncode": p.returncode, "time": X.now()})
    return p.returncode == 0


def drive():
    import s27_gates as GT
    for stage in ("A", "B", "C"):
        if stage == "B":
            for i in ("lut", "lutH"):
                if res(i) and res(i).get("protocol") != "A1":
                    subprocess.run([PY, "-B", str(S27 / "s27.py"), "stab_fix", i], cwd=S27, env={**os.environ, "OMP_NUM_THREADS": str(THREADS)},
                                   stdout=open(RUN / "logs" / f"stab_fix_{i}.log", "w"), stderr=subprocess.STDOUT)
            ga = GT.gate_a()
            if ga["gate"] != "PASS":
                X.wjson(RUN / "PRIMARY_STOP.json", {"reason": "Gate A " + ga["gate"], "time": X.now()})
                return
        if stage == "C":
            gb = GT.stage_b()
            if not (RUN / "PREDICTIONS_C.json").exists():
                GT.write_predictions_c()
            if "R4" in applied_reductions():
                return
        for s in SPECIES:
            if s["stage"] != stage or not allowed(s, applied_reductions()) or res(s["id"]):
                continue
            ok = run_unit(s["id"])
            if not ok and (RUN / f"STOPPED_{s['id']}.json").exists():
                X.wjson(RUN / "PRIMARY_STOP.json", {"reason": f"budget stop before {s['id']}", "time": X.now()})
                return
            recheck(s["id"])
    GT.stage_b()
    X.wjson(RUN / "PRIMARY_DONE.json", {"time": X.now(), "spent": X.spent()})


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "unit":
        w0, c0 = X.clock()
        try:
            unit(sys.argv[2])
        except Exception as exc:                      # the cost of a failed unit is always booked
            w1, c1 = X.clock()
            X.ledger_add(f"sp_{sys.argv[2]}_FAILED", w1 - w0, c1 - c0, THREADS, -1, "failed", error=f"{type(exc).__name__}: {exc}"[:500])
            raise
    elif cmd == "stab_fix":
        stab_fix(sys.argv[2])
    elif cmd == "drive":
        drive()
    elif cmd == "estimate":
        tot, est, r = projection(applied_reductions())
        print(json.dumps({"rates": r, "spent": X.spent(), "projected_total": tot, "n_remaining": len(est),
                          "by_stage": {st: sum(v for k, v in est.items() if BYID[k]["stage"] == st) for st in "ABC"}}, indent=1))
    elif cmd == "status":
        for r in X.ledger_rows():
            print(r["unit"], round(r["alloc_core_h"], 3), r.get("opt_steps", ""), r.get("timing_s", ""))
        print("spent", round(X.spent(), 3))
