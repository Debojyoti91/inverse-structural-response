"""D1 preflight (zero QM). Writes only ../run/PREFLIGHT_D1.json.

Checks: test suite 100 %; D1 freeze manifest present and matching (code, protocol, predictions, specs, upstream inputs); Stage-31 freeze chain
(latest manifests R1-B2, R2, R3 and the scientific files of the original freeze) unchanged; no live QM process; power state readable."""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_common as C  # noqa: E402


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    chk = {}
    p = subprocess.run([C.PY_QM, "-B", str(HERE / "d1_tests.py")], capture_output=True, text=True, cwd=str(C.S31), env={"PYTHONPATH": str(C.S31), "PATH": "/usr/bin:/bin:/usr/sbin:/sbin",
                                                                                                           "D1_TESTS_OUT": str(C.RUN / "PREFLIGHT_TESTS_D1.json")})
    tf = C.RUN / "PREFLIGHT_TESTS_D1.json"
    t = C.rj(tf) if tf.exists() else {"n": 0, "n_pass": -1}
    chk["tests_all_pass"] = {"pass": t["n"] > 0 and t["n_pass"] == t["n"], "detail": f"{t['n_pass']}/{t['n']}", "stderr": p.stderr[-500:]}
    f = C.D1 / "freeze" / "FREEZE_SHA256_D1.json"
    if f.exists():
        man = C.rj(f)
        bad = [k for k, h in {**man["files"], **man["inputs"]}.items() if not (C.ROOT / k).exists() or sha(C.ROOT / k) != h]
        chk["d1_freeze_match"] = {"pass": not bad, "detail": bad}
    else:
        chk["d1_freeze_match"] = {"pass": False, "detail": "freeze manifest missing"}
    bad31 = []
    for m in ("FREEZE_SHA256_R1B2.json", "FREEZE_SHA256_R2.json", "FREEZE_SHA256_R3.json"):
        for k, h in C.rj(C.S31 / "freeze" / m)["files"].items():
            if not (C.ROOT / k).exists() or sha(C.ROOT / k) != h:
                bad31.append(k)
    sci = {k: h for k, h in C.rj(C.S31 / "freeze" / "FREEZE_SHA256.json")["files"].items()
           if any(s in k for s in ("config.py", "isr.py", "decomp.py", "certify.py", "library/"))}
    bad31 += [k for k, h in sci.items() if sha(C.ROOT / k) != h]
    chk["stage31_freeze_chain_unchanged"] = {"pass": not bad31, "detail": bad31}
    ps = subprocess.run(["ps", "-axo", "pid,command"], capture_output=True, text=True).stdout.splitlines()
    live = [l for l in ps if ("d1_desc_unit" in l or "isr31.cli unit" in l or "isr31.release" in l or "geometric" in l) and "d1_preflight" not in l and "ps -axo" not in l]
    chk["no_live_qm_process"] = {"pass": not live, "detail": live}
    sys.path.insert(0, str(C.S31))
    from isr31 import ops2
    st = ops2.power_state2()
    chk["power_state_readable"] = {"pass": bool(st.get("ok")), "detail": st}
    chk["no_existing_D1_units"] = {"pass": not (C.RUN / "units").exists() or not any((C.RUN / "units").glob("*/result.json")),
                                   "detail": "fresh run" if not (C.RUN / "units").exists() else "units present (resume)"}
    ok = all(v["pass"] for k, v in chk.items() if k != "no_existing_D1_units")
    C.wj(C.RUN / "PREFLIGHT_D1.json", {"written": time.strftime("%Y-%m-%dT%H:%M:%S"), "pass": ok, "checks": chk})
    print("PREFLIGHT", "PASS" if ok else "FAIL")
    for k, v in chk.items():
        print(f"  {k}: {'PASS' if v['pass'] else 'FAIL'} {str(v['detail'])[:200]}")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
