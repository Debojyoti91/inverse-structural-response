"""Fig. 1, Eqs. 1-5: algebraic identities of the framework (schematic panels are not data)."""
import numpy as np

import isr
from isr import selectivity as S
from isr import transfer as T
from .common import read

M = "m01_framework"


def run(L):
    loc = "Fig. 1C; Results: The strain of suppressing an accompanying electronic change"
    L.add("FW.drive08", M, loc, "cost of driving through a coordinate at r = 0.8", 1 / 0.8, "1.25", "", 1, "Eq. 3, 1/r")
    L.add("FW.hold08", M, loc, "cost of holding the coordinate at r = 0.8", S.selectivity_penalty_from_cosine(np.sqrt(0.8)), "5", "", 1, "Eq. 4, 1/(1-r)")
    L.add("FW.cross", M, loc, "crossing of 1/r and 1/(1-r)", 1 / 0.5, "2", "", 1, "r = 0.5")
    rng = np.random.default_rng(20261230)
    A = rng.standard_normal((12, 12))
    H = A @ A.T + 12 * np.eye(12)
    g, b = rng.standard_normal(12), rng.standard_normal(12)
    sol = isr.first_order_response(H, g, 0.3)
    L.add("FW.eq1", M, "Eq. 1", "g^T q* = d (synthetic SPD system)", g @ sol.displacement, "0.3", "", 1, "identity", tol=1e-12)
    L.add("FW.eq1E", M, "Eq. 1", "E* = d^2/(2 chi) equals q*^T H q*/2", 0.5 * sol.displacement @ H @ sol.displacement - sol.energy, "0", "", 1, "identity", tol=1e-12)
    c = S.energy_metric_cosine(H, g, b)
    X = isr.compliance_matrix(H, np.column_stack([g, b]))
    E_sel = isr.multi_property_response(H, np.column_stack([g, b]), [0.3, 0.0]).energy
    L.add("FW.eq4", M, "Eq. 4", "E(A|B)/E(A) equals 1/(1-c^2)", E_sel / sol.energy - 1 / (1 - c * c), "0", "", 1, "identity", tol=1e-10)
    t = T.transfer_terms(H, b, g)
    qa = isr.first_order_response(H, b, 1.0).displacement
    L.add("FW.eq5", M, "Eq. 5", "b^T q*(a)/d equals c(a,b) sqrt(chi_b/chi_a)", g @ qa - t["recovered_fraction"], "0", "", 1, "identity", tol=1e-12)
    L.reference("FW.fig1A", M, "Fig. 1A", "workflow schematic", "schematic", "", 5, "artwork; no data")
    L.reference("FW.fig1B", M, "Fig. 1B", "harmonic-surface schematic with three paths", "schematic", "", 5, "normalised coordinates; see FIGURE_REPRODUCIBILITY_REPORT")
