"""Family configuration as data (zero QM; no frozen file is edited).

The frozen pipeline keeps its family definitions in isr31/config.py (FAMILIES), isr31/chem.py (FAMILY_SITES) and isr31/cli.py (GROUPS).
This module expresses a family as one JSON file and registers it in those three places at run time, the same pattern the earlier stages
used to redirect frozen modules. It does not change any equation, criterion or QM setting.

  rl_cdftrsp python -B stage31/consolidation/workflow/family_config.py export     # write families/*.json from the frozen definitions
  rl_cdftrsp python -B stage31/consolidation/workflow/family_config.py selftest   # JSON -> Family must equal the frozen objects exactly

JSON layout: {"family": {<isr31.config.Family fields>}, "chem": {"labels": [...], "sites": [1-based core map numbers]},
              "group": {"id": "G3", "lib": "<library dir>", "parent": "<parent id or null>"}}"""
from __future__ import annotations

import json
import sys
from dataclasses import asdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
S31 = HERE.parents[1]
sys.path.insert(0, str(S31))

from isr31 import config as K  # noqa: E402

FAM_DIR = HERE / "families"
REQUIRED_FOR_FROZEN = ("c0", "dc_star", "s_B", "delta_rel_parent", "delta_s_parent", "ddelta_plus", "tau")


def load(path) -> dict:
    d = json.loads(Path(path).read_text())
    fam = K.Family(**d["family"])
    if fam.status in ("FROZEN", "REFERENCE_MEASURED"):
        missing = [k for k in REQUIRED_FOR_FROZEN if getattr(fam, k) is None]
        if missing:
            raise ValueError(f"{fam.name}: status {fam.status} but {missing} are unset")
    if len(fam.core_labels) != 6 or any(i > 5 for i in fam.sites.values()):
        raise ValueError(f"{fam.name}: the frozen pipeline supports a six-atom ring core only (indices 0-5)")
    if fam.actuator_kind and len(fam.actuator) != {"angle": 3, "distance": 2}[fam.actuator_kind]:
        raise ValueError(f"{fam.name}: actuator {fam.actuator} does not match kind {fam.actuator_kind}")
    return {"family": fam, "chem": d.get("chem"), "group": d.get("group")}


def register(cfg: dict):
    """Make a JSON family visible to the frozen modules for this process only."""
    fam = cfg["family"]
    K.FAMILIES[fam.name] = fam
    if cfg.get("chem"):
        try:
            from isr31 import chem
            chem.FAMILY_SITES[fam.name] = cfg["chem"]
        except ImportError:                   # chem.py needs the RDKit environment; Tier 0 registers there
            pass
    if cfg.get("group"):
        from isr31 import cli
        g = cfg["group"]
        cli.GROUPS[g["id"]] = {"family": fam.name, "lib": Path(g["lib"]), "parent": g.get("parent")}
    return fam


def export():
    FAM_DIR.mkdir(exist_ok=True)
    chem_sites = {"124triazine": {"labels": ["N1", "N2", "C3", "N4", "C5", "C6"], "sites": [1, 2, 4]},
                  "pyrimidine": {"labels": ["N1", "C2", "N3", "C4", "C5", "C6"], "sites": [1, 3]}}   # = isr31/chem.py FAMILY_SITES
    groups = {"124triazine": {"id": "G1", "lib": str(K.LIB / "group1"), "parent": None},
              "pyrimidine": {"id": "G2", "lib": str(K.LIB / "group2"), "parent": "Q00"}}            # = isr31/cli.py GROUPS
    for name in ("124triazine", "pyrimidine"):
        fam = K.family(name)                  # pyrimidine: completed from reference/pyrimidine/REFERENCE.json (gate PASS)
        d = {"family": asdict(fam), "chem": chem_sites[name], "group": groups[name],
             "source": "isr31.config.family(name) at export time; values are the frozen / measured ones, not refitted"}
        (FAM_DIR / f"{name}.json").write_text(json.dumps(d, indent=1))
        print("wrote", FAM_DIR / f"{name}.json", fam.status)


def selftest():
    ok = True
    for name in ("124triazine", "pyrimidine"):
        cfg = load(FAM_DIR / f"{name}.json")
        same = asdict(cfg["family"]) == asdict(K.family(name))
        ok &= same
        print(f"{name}: JSON family equals the frozen/measured definition: {same}")
    tpl = load(HERE / "templates" / "family_TEMPLATE.json")
    print(f"template parses: {tpl['family'].name} status {tpl['family'].status}")
    print("SELFTEST", "PASS" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "selftest"
    if cmd == "export":
        export()
    else:
        sys.exit(0 if selftest() else 1)
