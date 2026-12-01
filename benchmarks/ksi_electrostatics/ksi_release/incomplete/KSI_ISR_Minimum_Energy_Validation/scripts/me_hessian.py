"""Assemble and validate the projected energy Hessian H_S (Eh per unit^2) from the FD points."""
import csv, json
import numpy as np
import me_core as mc
import wb

h = 0.01
B = np.load(mc.RAW / 'tangent_basis_B.npy')
opt = json.loads((mc.RAW / 'opt_result.json').read_text())
labels = opt['labels']; m = len(labels)
PT = mc.RAW / 'fd_points'
ref = np.load(PT / 'ref.npz'); E0 = float(ref['E']); g0 = B.T @ ref['G'].ravel()
Hraw = np.zeros((m, m)); Ecurv = np.zeros(m); Ep = np.zeros(m); Em = np.zeros(m)
for j in range(m):
    p, q = np.load(PT / f'c{j:02d}p.npz'), np.load(PT / f'c{j:02d}m.npz')
    Hraw[:, j] = B.T @ (p['G'].ravel() - q['G'].ravel()) / (2 * h)
    Ep[j], Em[j] = float(p['E']), float(q['E'])
    Ecurv[j] = (Ep[j] + Em[j] - 2 * E0) / h ** 2
asym = Hraw - Hraw.T
H = 0.5 * (Hraw + Hraw.T)
w, V = np.linalg.eigh(H)
# per-element uncertainty proxy: |asymmetry| (gradient/grid noise) ; eigenvalue uncertainty via first-order perturbation
dH = np.abs(asym) / 2
w_unc = np.array([np.sqrt(np.sum((np.outer(V[:, k], V[:, k]) * dH) ** 2)) for k in range(m)])
# metric-aware (orthonormal-basis) spectrum: generalized eigenproblem H c = w S c with S = B^T B
Smet = B.T @ B
wg = np.linalg.eigvalsh(np.linalg.solve(np.linalg.cholesky(Smet), np.linalg.solve(np.linalg.cholesky(Smet), H).T).T)
np.save(mc.RAW / 'H_S.npy', H); np.save(mc.RAW / 'H_S_raw.npy', Hraw)
rows = []
for i in range(m):
    rows.append(dict(coordinate=labels[i], H_ii_from_gradients=H[i, i], H_ii_from_energies=Ecurv[i],
                     diag_rel_diff=(Ecurv[i] - H[i, i]) / abs(H[i, i]) if H[i, i] != 0 else None,
                     max_row_asymmetry=float(np.abs(asym[i]).max()), g_S_ref=g0[i],
                     eigenvalue_index=i, eigenvalue=w[i], eigenvalue_unc=w_unc[i], eigenvalue_orthonormal_metric=wg[i]))
with open(mc.ME / 'ENERGY_HESSIAN_VALIDATION.csv', 'w', newline='') as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0])); wr.writeheader(); wr.writerows(rows)
summary = dict(m=m, h=h, E0=E0, max_abs_asymmetry=float(np.abs(asym).max()),
               rel_asymmetry=float(np.linalg.norm(asym) / np.linalg.norm(Hraw)),
               eig_min=float(w[0]), eig_min_unc=float(w_unc[0]), eig_max=float(w[-1]), condition=float(w[-1] / w[0]) if w[0] > 0 else None,
               n_negative=int(np.sum(w < 0)), n_negative_beyond_3unc=int(np.sum(w < -3 * w_unc)),
               positive_definite_beyond_3unc=bool(np.all(w > 3 * w_unc)),
               orthonormal_metric_eig_min=float(wg[0]), orthonormal_metric_eig_max=float(wg[-1]),
               energy_vs_gradient_diag_max_rel=float(np.nanmax(np.abs((Ecurv - np.diag(H)) / np.abs(np.diag(H))))),
               ref_gS_max=float(np.abs(g0).max()), ref_gS_rms=float(np.sqrt(np.mean(g0 ** 2))),
               lowest_modes=[dict(eig=float(w[k]), top=[(labels[i], float(V[i, k])) for i in np.argsort(-np.abs(V[:, k]))[:4]]) for k in range(4)])
(mc.RAW / 'hessian_summary.json').write_text(json.dumps(summary, indent=1))
print(json.dumps(summary, indent=1))
