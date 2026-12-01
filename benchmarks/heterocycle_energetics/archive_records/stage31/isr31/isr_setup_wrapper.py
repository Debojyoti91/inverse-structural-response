"""Run the frozen Stage-23 closed-shell ISR setup (stage23/scripts/s23_setup.py, unchanged) for a new parent molecule under stage31/.
  rl_cdftrsp python -B isr_setup_wrapper.py <name> <target_atom_0based> <ref_dir> [workers threads]
Inputs: <ref_dir>/isr/inputs/<name>.xyz (atom order = Stage-31 core map). Outputs: <ref_dir>/isr_setup/<name>/ (system.json/npz), ledger in
<ref_dir>/isr_run/ledger.jsonl. The only deviation from s23_setup.setup: the ISR target atom is fixed by protocol (the target protonation
site) instead of the automatic max-f- atom; the automatic choice is kept in r0_state.json as react_atom_auto."""
import os
import sys
from pathlib import Path


def main():

    name, target, ref = sys.argv[1], int(sys.argv[2]), Path(sys.argv[3]).resolve()
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    threads = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    os.environ["STAGE23_SETUP_ROOT"] = str(ref / "isr_setup")
    os.environ["STAGE23_RUN_ROOT"] = str(ref / "isr_run")
    (ref / "isr_setup").mkdir(parents=True, exist_ok=True)
    (ref / "isr_run").mkdir(parents=True, exist_ok=True)
    ROOT = Path(__file__).resolve().parents[2]
    sys.path.insert(0, str(ROOT / "stage23/scripts"))
    import s23_core as X      # noqa: E402,F401
    import s23_setup as S     # noqa: E402

    X.S23 = ref / "isr"                                                     # optimise() reads X.S23 / "inputs" / f"{name}.xyz"
    S.APP_OF[name] = "C"
    X.C_SET = tuple(X.C_SET) + (name,)
    sd = X.SETUP / name
    sd.mkdir(parents=True, exist_ok=True)
    if (sd / "system.json").exists():
        print(name, "SETUP already complete")
        return
    if not (sd / "R0.xyz").exists():
        S.optimise(name, sd)
    st = X.rjson(sd / "r0_state.json") if (sd / "r0_state.json").exists() else S.r0_state(name, sd, "C")
    if not st["pass"]:
        X.wjson(sd / "SETUP_INVALID.json", {"name": name, "reason": "R0 state definition failed", "checks": st["checks"], "written": X.now()})
        sys.exit(f"{name} SETUP_INVALID {st['checks']}")
    if st.get("react_atom") != target:
        st["react_atom_auto"], st["react_atom_label_auto"] = st.get("react_atom"), st.get("react_atom_label")
        st["react_atom"], st["react_atom_label"] = target, f"{st['symbols'][target]}{target + 1}"
        st["fminus0"] = float(st["mwfn_r0"]["fminus"][target])
        st["react_atom_override"] = "Stage-31 protocol: ISR target = target protonation site"
        X.wjson(sd / "r0_state.json", st)
    S.run_stencil(name, sd, "C", workers, threads)
    meta = S.assemble(name, sd, "C")
    print(name, "SETUP", "PASS" if meta["all_pass"] else "FAIL", meta["checks"], flush=True)


if __name__ == "__main__":      # required: the Stage-23 stencil uses a spawn-based process pool that re-imports this module
    main()
