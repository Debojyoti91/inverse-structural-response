"""Minimum-energy ISR solvers (manuscript Eqs. 3-5 and 8-10).

First order : q1 = H^-1 g dP / chi,  chi = g^T H^-1 g,  dE = dP^2 / (2 chi)
Second order: min 1/2 q^T H q  s.t.  g^T q + 1/2 q^T K q = dP
              stationary branch q(l) = l (H - l K)^-1 g; poles at l = 1/Lambda_i (K v = Lambda H v);
              roots of F(l) bracketed on 40,001 points per pole interval (and both outer intervals),
              refined by Brent; classified by the inertia of H - l K on the constraint tangent space;
              production root = real stationary point on the principal branch with lowest energy;
              pole/locality rule (frozen 2026-10-09): unsafe if min|1 - l Lambda_i| < 0.10,
              cond(H - l K) > 1000 or |q2|/|q1| > 1.5. Independent check: SLSQP from several starts."""
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq, minimize


def first_order(H, g, dP):
    Hg = np.linalg.solve(H, g)
    chi = float(g @ Hg)
    q = Hg * dP / chi
    return dict(q=q, chi=chi, dE=dP ** 2 / (2 * chi), field_residual=float(g @ q - dP),
                kkt_residual=float(np.linalg.norm(H @ q - (dP / chi) * g) / np.linalg.norm(H @ q)))


def second_order(H, g, K, dP, q1=None, npts=40001):
    Lam, V = eigh(K, H)                       # K V = H V diag(Lam), V^T H V = I
    gt = V.T @ g
    poles = sorted(1.0 / L for L in Lam if abs(L) > 1e-14)

    def q_of(l):
        return V @ (l * gt / (1 - l * Lam))

    def F(l):
        qq = q_of(l)
        return g @ qq + 0.5 * qq @ K @ qq - dP

    # intervals: (-inf, p1), (p1, p2), ..., (pk, inf); outer intervals truncated at 50x the largest |pole|
    big = 50 * max([abs(p) for p in poles] + [1.0 / max(np.abs(Lam).max(), 1e-12)])
    edges = [-big] + poles + [big]
    roots = []
    for a, b in zip(edges[:-1], edges[1:]):
        eps = 1e-9 * max(1.0, abs(b - a))
        ls = np.linspace(a + eps, b - eps, npts)
        vals = np.array([F(l) for l in ls])
        for i in np.where(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0)[0]:
            try:
                l = brentq(F, ls[i], ls[i + 1], xtol=1e-15, rtol=1e-14, maxiter=500)
            except ValueError:
                continue
            roots.append(l)
    p_lo = max([p for p in poles if p < 0], default=-np.inf)
    p_hi = min([p for p in poles if p > 0], default=np.inf)
    out = []
    for l in roots:
        q = q_of(l)
        c = g + K @ q                          # constraint gradient
        Pt = np.eye(len(g)) - np.outer(c, c) / (c @ c)
        M = H - l * K
        Mt = Pt @ M @ Pt
        ev = np.linalg.eigvalsh(Mt)
        ev_t = np.sort(ev)[1:]                 # drop the null direction along c
        kkt = np.linalg.norm(H @ q - l * c) / max(np.linalg.norm(H @ q), 1e-300)
        rec = dict(lam=float(l), q=q, E=float(0.5 * q @ H @ q), constraint_residual=float(F(l)),
                   kkt_residual=float(kkt), tangent_min_eig=float(ev_t.min()), n_neg_tangent=int(np.sum(ev_t < 0)),
                   principal_branch=bool(p_lo < l < p_hi),
                   pole_margin=float(np.min(np.abs(1 - l * Lam))), cond=float(np.linalg.cond(M)))
        if q1 is not None:
            rec['norm_ratio_q2_q1'] = float(np.linalg.norm(q) / np.linalg.norm(q1))
        rec['unsafe'] = bool(rec['pole_margin'] < 0.10 or rec['cond'] > 1000 or rec.get('norm_ratio_q2_q1', 0) > 1.5)
        rec['certified_local_minimum'] = bool(rec['n_neg_tangent'] == 0)
        out.append(rec)
    prod = [r for r in out if r['principal_branch']]
    prod = min(prod, key=lambda r: r['E']) if prod else None
    return dict(Lambda=Lam, poles=poles, roots=out, production=prod)


def slsqp_check(H, g, K, dP, starts):
    res = []
    for q0 in starts:
        r = minimize(lambda q: 0.5 * q @ H @ q, q0, jac=lambda q: H @ q, method='SLSQP',
                     constraints=[dict(type='eq', fun=lambda q: g @ q + 0.5 * q @ K @ q - dP, jac=lambda q: g + K @ q)],
                     options=dict(ftol=1e-16, maxiter=2000))
        res.append(dict(success=bool(r.success), E=float(r.fun), q=r.x, constraint=float(g @ r.x + 0.5 * r.x @ K @ r.x - dP)))
    return res


def compliance_modes(H, g, Smet):
    """Stiffness modes in the orthonormal (Cartesian) metric: H c = k S c, c^T S c = 1;
    chi = sum_k (c_k^T g)^2 / k_k."""
    k, C = eigh(H, Smet)
    contrib = (C.T @ g) ** 2 / k
    return k, C, contrib


def retention(H, g, u):
    """Compliance retained when internal coordinate with q-space Wilson row u is held fixed:
    chi_fixed = chi - (u^T H^-1 g)^2 / (u^T H^-1 u)."""
    Hg, Hu = np.linalg.solve(H, g), np.linalg.solve(H, u)
    chi = g @ Hg
    return float((chi - (u @ Hg) ** 2 / (u @ Hu)) / chi)
