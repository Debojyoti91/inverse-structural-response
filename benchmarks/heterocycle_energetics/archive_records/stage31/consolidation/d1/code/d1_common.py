"""D1 common definitions (zero QM). Frozen before any D1 QM; see ../D1_PROTOCOL.md.

Parents, coordinate selection (fixed in counterfactual/NATURE_EVIDENCE_ASSESSMENT.md section 5 before any D1 data), sites, levels, records."""
from __future__ import annotations

import json
from pathlib import Path

D1 = Path(__file__).resolve().parents[1]
S31 = D1.parents[1]
ROOT = S31.parent
RUN = D1 / "run"
PY_QM = "/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python"
HARTREE_KJ = 2625.4996
KCAL_KJ = 4.184

# Coordinate roles. Labels are the Stage-25 / Stage-31 retention-screen labels (1-based atoms); "atoms" are 0-based.
PARENTS = {
    "triazine124": {
        "setup_root": "stage23/setup", "isr_name": "triazine124", "family": "124triazine",
        "lgeo_neutral": "stage27/run/sp/tz/opt.xyz", "target_site": 1, "other_site": 0, "target_label": "N2", "other_label": "N1",
        "target_angle": "Angle(N1-N2-C3)", "other_angle": "Angle(N2-N1-C6)",
        "coords": [
            {"label": "Angle(N1-N2-C3)", "role": "ISR_TOP=HEURISTIC", "new_qm": False},
            {"label": "Angle(N2-N1-C6)", "role": "ALT_N", "new_qm": True},
            {"label": "Separation(N2...C5)", "role": "MID", "new_qm": True},
            {"label": "Separation(N1...N4)", "role": "LOW", "new_qm": True},
        ],
        # existing top-coordinate ladder (Stage 27, L_geo + L_E/L_M): delta_s = E(target cation) - E(other cation)
        "top_ladder_units": {"minus": ("stage27/run/sp/tzmH2", "stage27/run/sp/tzmH1"), "zero": ("stage27/run/sp/tzsH2", "stage27/run/sp/tzsH1"),
                             "plus": ("stage27/run/sp/tzpH2", "stage27/run/sp/tzpH1")},
        "top_descriptor_record": "stage25/PHYSICAL_CONTROL_RESULTS.json",
    },
    "pyrimidine": {
        "setup_root": "stage31/reference/pyrimidine/isr_setup", "isr_name": "pyrimidine", "family": "pyrimidine",
        "lgeo_neutral": "stage31/run/pilot/units/REF_neutral/opt.xyz", "target_site": 2, "other_site": 0, "target_label": "N3", "other_label": "N1",
        "target_angle": "Angle(C2-N3-C4)", "other_angle": "Angle(C2-N1-C6)",
        "coords": [
            {"label": "Separation(N1...C4)", "role": "ISR_TOP", "new_qm": False},     # cation ladder exists (Stage-31 REF); descriptor arm is new
            {"label": "Angle(C2-N3-C4)", "role": "HEURISTIC", "new_qm": True},
            {"label": "Angle(C2-N1-C6)", "role": "ALT_N", "new_qm": True},
            {"label": "Separation(C2...C6)", "role": "LOW", "new_qm": True},
        ],
        "top_ladder_units": {"minus": ("stage31/run/pilot/units/REF_N3_minus", "stage31/run/pilot/units/REF_N1_minus"),
                             "zero": ("stage31/run/pilot/units/REF_N3_zero", "stage31/run/pilot/units/REF_N1_zero"),
                             "plus": ("stage31/run/pilot/units/REF_N3_plus", "stage31/run/pilot/units/REF_N1_plus")},
        "top_descriptor_record": None,
    },
}

# Frozen numerical conventions reused unchanged from earlier stages (none tuned for D1)
FMINUS_TARGET = 0.010          # e, Stage-23 application C
FMINUS_BAND = 0.0008           # e, Stage-23 certification band (8 %)
STRAIN_RATIO_WINDOW = (0.8, 1.25)   # QM/harmonic, D1 H_map (declared in NATURE_EVIDENCE_ASSESSMENT section 5 before data)
AGREE_FLOOR, AGREE_FRAC = 1.0, 0.25  # kJ/mol; Stage-30 AGREE band max(1, 0.25 |pred|)
CLAMP_TOL_DEG, CLAMP_TOL_A = 0.01, 1e-4


def rj(p):
    return json.loads(Path(p).read_text())


def wj(p, d):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(p.suffix + ".tmp")
    tmp.write_text(json.dumps(d, indent=1, default=float))
    tmp.replace(p)


def label_atoms(label: str) -> tuple[list, str]:
    """'Angle(N1-N2-C3)' -> ([0, 1, 2], 'angle'); 'Separation(N2...C5)' -> ([1, 4], 'distance')."""
    inner = label[label.index("(") + 1:-1]
    parts = inner.split("...") if "..." in inner else inner.split("-")
    atoms = [int("".join(ch for ch in p if ch.isdigit())) - 1 for p in parts]
    kind = "angle" if label.startswith("Angle") else "distance"
    return atoms, kind


def band(pred):
    return max(AGREE_FLOOR, AGREE_FRAC * abs(pred))
