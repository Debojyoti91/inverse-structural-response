"""Stage 31 configuration: paths, levels, frozen constants and family specifications.

Nothing here redefines the validated Stage 23/25/27/30 quantities. The 1,2,4-triazine family constants are the frozen Stage-27/30 values
(reproduced by tests/test_regression.py from saved records). A second family is PENDING_REFERENCE until its own QM reference exists."""
from __future__ import annotations

import json
from dataclasses import dataclass, field, asdict
from pathlib import Path

S31 = Path(__file__).resolve().parents[1]
ROOT = S31.parent
RUN = S31 / "run"
LIB = S31 / "library"
REF = S31 / "reference"
PY_QM = "/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python"
PY_RDKIT = "/Users/ddas/opt/stage30_rdkit/bin/python"

HARTREE_KJ = 2625.4996
R_KJ = 8.314462618e-3
THREADS, LANES = 4, 2
TEMPS = (250.0, 298.15, 350.0, 400.0)
U_NUM_FLOOR = 0.05                      # kJ/mol (Stage 27/28 replica floor)
RT_LN10_298 = R_KJ * 298.15 * 2.302585092994046
CONFORMER_LE_MARGIN_KJ = 3.0            # Tier-1/2 efficiency rule: L_E single points for every start within 3 kJ/mol (L_geo) of the lowest
CLAMP_TOL_DEG, CLAMP_TOL_A = 0.01, 1e-4
SAME_STRUCTURE_TOL_A, SAME_ENERGY_TOL_KJ = 2e-3, 0.05
LOW_CPU_OVER_WALL = 3.0                 # 4-thread units below this are flagged (sleep / contention)

LEVELS = {"L_geo": "RKS B3LYP-D3(BJ)/def2-SVP, grid 4, geomeTRIC (Stage-27 criteria)",
          "L_E": "RKS B3LYP-D3(BJ)/aug-cc-pVDZ, grid 5 // L_geo",
          "L_M": "RKS PBE0-D3(BJ)/aug-cc-pVDZ, grid 5 // L_geo",
          "ISR": "RKS B3LYP-D3(BJ)/aug-cc-pVDZ R0 + Cartesian +-0.003 A stencil (Stage 23 setup), actuator screen (Stage 25)"}
OPT = {"convergence_energy": 1e-7, "convergence_grms": 1.5e-4, "convergence_gmax": 2.5e-4, "convergence_drms": 6.0e-4, "convergence_dmax": 9.0e-4}
MAXMEM = 20000


@dataclass
class Family:
    """A scaffold family: fixed core atom map, two protonation sites, the ISR actuator and its frozen reference values.
    delta = E(target-site cation) - E(other-site cation); negative = target site more basic."""
    name: str
    core_labels: list
    sites: dict                          # label -> 0-based core index
    target_site: str
    other_site: str
    actuator: list                       # 0-based atoms (3 = angle, 2 = distance)
    actuator_kind: str                   # "angle" (deg) | "distance" (A)
    status: str                          # FROZEN | PENDING_REFERENCE
    c0: float | None = None              # parent relaxed actuator value at L_geo
    dc_star: float | None = None         # ISR-prescribed actuator change (sign = direction that raises f- at the target site)
    s_B: float | None = None             # kJ/mol per actuator unit, B3LYP (clamp-ladder central difference)
    s_B_pbe0: float | None = None
    delta_rel_parent: float | None = None
    delta_rel_parent_pbe0: float | None = None
    delta_s_parent: float | None = None  # at c0 (both cations clamped)
    delta_s_parent_pbe0: float | None = None
    ddelta_plus: float | None = None     # delta_s(c0 + dc*) - delta_s(c0): the functional target
    tau: float | None = None             # 0.5 * ddelta_plus (frozen rule form of Stage 30)
    parent_records: dict = field(default_factory=dict)
    provenance: str = ""

    def to_json(self):
        return asdict(self)


# frozen Stage-27/30 constants (values as frozen in stage30/p4/code/p4.py; reproduced from records by the regression suite)
TRIAZINE = Family(
    name="124triazine", core_labels=["N1", "N2", "C3", "N4", "C5", "C6"], sites={"N1": 0, "N2": 1, "N4": 3}, target_site="N2", other_site="N1",
    actuator=[0, 1, 2], actuator_kind="angle", status="FROZEN",
    c0=118.41495533453173, dc_star=2.56143, s_B=-5.3034, s_B_pbe0=-5.34, delta_rel_parent=-11.072090867906809, delta_rel_parent_pbe0=-11.521093867534013,
    delta_s_parent=-3.44, delta_s_parent_pbe0=-3.5346720951795514, ddelta_plus=-13.31, tau=-6.66,
    parent_records={"tzH1": "stage27/run/sp/tzH1", "tzH2": "stage27/run/sp/tzH2", "tzsH1": "stage27/run/sp/tzsH1", "tzsH2": "stage27/run/sp/tzsH2",
                    "tzpH1": "stage27/run/sp/tzpH1", "tzpH2": "stage27/run/sp/tzpH2", "tzmH1": "stage27/run/sp/tzmH1", "tzmH2": "stage27/run/sp/tzmH2",
                    "tz": "stage27/run/sp/tz", "isr_setup": "stage23/setup/triazine124",
                    "rel_other": "stage27/run/sp/tzH1", "rel_target": "stage27/run/sp/tzH2",
                    "hess_other": "stage30/p4/run/units/HP_tzH1", "hess_target": "stage30/p4/run/units/HP_tzH2"},
    provenance="Stage 25 actuator (r 0.796, dc* +2.561 deg), Stage 27 ladder (s_B central difference), Stage 30 frozen tau and delta_s(tz) = -3.44 (rounded)")

PYRIMIDINE = Family(
    name="pyrimidine", core_labels=["N1", "C2", "N3", "C4", "C5", "C6"], sites={"N1": 0, "N3": 2}, target_site="N3", other_site="N1",
    actuator=[], actuator_kind="", status="PENDING_REFERENCE",
    provenance="Group 2 (Stage 31). Actuator, dc*, s_B, tau and parent values come only from the Stage-31 reference run (reference/pyrimidine)")

FAMILIES = {"124triazine": TRIAZINE, "pyrimidine": PYRIMIDINE}


def family(name: str) -> Family:
    """Frozen family, or a PENDING family completed from its reference file when that exists."""
    f = FAMILIES[name]
    ref = REF / name / "REFERENCE.json"
    if f.status == "PENDING_REFERENCE" and ref.exists():
        d = json.loads(ref.read_text())
        if d.get("gate", {}).get("pass"):
            return Family(**{**asdict(f), **d["family"], "status": "REFERENCE_MEASURED"})
    return f
