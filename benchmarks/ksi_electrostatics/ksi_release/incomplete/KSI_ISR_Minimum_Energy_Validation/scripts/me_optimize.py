"""Stationary common reference: trust-region RFO/BFGS minimization of the B3LYP energy over the
30-dimensional allowed subspace S (VALIDATION_PROTOCOL.json). Checkpointed every step; restartable."""
import json, time
import numpy as np
import me_core as mc
import wb

CK = mc.RAW / 'opt_checkpoint.npz'
LOG = mc.RAW / 'opt_history.jsonl'
GMAX, GRMS, SMAX = 1.5e-4, 1.0e-4, 2e-3
sym, x_base = wb.read_xyz(wb.GEO / 'cluster_reference.xyz')
S = mc.Subspace(x_base)


def evaluate(q, dm0, tag):
    x = S.x(q)
    mf, info, G = mc.scf_grad(x, dm0=dm0, log=mc.RAW / f'opt_{tag}_scf.log')
    J = S.jacobian(q)
    gq = J.T @ G.ravel()
    return x, info['energy_Eh'], gq, mf.make_rdm1(), info


def rfo_step(g, Hm, trust):
    m = len(g)
    A = np.zeros((m + 1, m + 1)); A[:m, :m] = Hm; A[:m, m] = A[m, :m] = g
    w, v = np.linalg.eigh(A)
    s = v[:m, 0] / v[m, 0]
    n = np.linalg.norm(s)
    if n > trust:
        s *= trust / n
    return s


if CK.exists():
    c = np.load(CK, allow_pickle=True)
    q, E, g, Hm, trust, it = c['q'], float(c['E']), c['g'], c['Hm'], float(c['trust']), int(c['it'])
    dm = c['dm']
    print('resumed at iteration', it, 'E', E, flush=True)
else:
    q = np.zeros(S.m)
    x, E, g, dm, info = evaluate(q, np.load(wb.RAW / 'scf_s+0.000_dm.npy'), 'it000')
    diag = [0.05 if sp[0] in 'TR' else 0.3 for sp in S.spec]
    Hm = np.diag(diag); trust = 0.05; it = 0
    with open(LOG, 'a') as f:
        f.write(json.dumps(dict(it=0, E=E, gmax=float(np.abs(g).max()), grms=float(np.sqrt(np.mean(g ** 2))), step=0.0, accepted=True, **info)) + '\n')
    np.savez(CK, q=q, E=E, g=g, Hm=Hm, trust=trust, it=it, dm=dm)

last_step = 1.0
while it < 80:
    gmax, grms = np.abs(g).max(), np.sqrt(np.mean(g ** 2))
    if gmax <= GMAX and grms <= GRMS and last_step <= SMAX:
        print('CONVERGED', it, E, gmax, grms, flush=True)
        break
    s = rfo_step(g, Hm, trust)
    pred = g @ s + 0.5 * s @ Hm @ s
    it += 1
    x1, E1, g1, dm1, info = evaluate(q + s, dm, f'it{it:03d}')
    dE = E1 - E
    ratio = dE / pred if pred != 0 else 0.0
    accepted = dE < 1e-8
    if accepted:
        y = g1 - g
        sy = s @ y
        if sy > 1e-10:  # BFGS update of the model Hessian
            Hs = Hm @ s
            Hm = Hm + np.outer(y, y) / sy - np.outer(Hs, Hs) / (s @ Hs)
        q, E, g, dm = q + s, E1, g1, dm1
        last_step = float(np.abs(s).max())
        if ratio > 0.75 and np.linalg.norm(s) > 0.8 * trust:
            trust = min(trust * 1.5, 0.15)
        elif ratio < 0.25:
            trust = max(trust * 0.5, 0.005)
    else:
        trust = max(np.linalg.norm(s) * 0.4, 0.003)
    rec = dict(it=it, E=E1, dE=dE, pred=pred, ratio=ratio, accepted=bool(accepted), step=float(np.linalg.norm(s)),
               trust=trust, gmax=float(np.abs(g1).max()), grms=float(np.sqrt(np.mean(g1 ** 2))), **info)
    with open(LOG, 'a') as f:
        f.write(json.dumps(rec) + '\n')
    print(f"it {it:3d} E {E1:.10f} dE {dE:+.3e} pred {pred:+.3e} acc {accepted} |s| {np.linalg.norm(s):.4f} gmax {rec['gmax']:.2e} grms {rec['grms']:.2e} trust {trust:.3f}", flush=True)
    np.savez(CK, q=q, E=E, g=g, Hm=Hm, trust=trust, it=it, dm=dm)

x = S.x(q)
wb.write_xyz(mc.GEO / 'stationary_reference.xyz', sym, x, f'stationary in S: E={E:.10f} Eh, max|g_S|={np.abs(g).max():.2e}')
np.save(mc.RAW / 'stationary_reference_dm.npy', dm)
(mc.RAW / 'opt_result.json').write_text(json.dumps(dict(iterations=it, energy_Eh=E, q=q.tolist(), labels=S.labels,
                                                        g_S=g.tolist(), gmax=float(np.abs(g).max()), grms=float(np.sqrt(np.mean(g ** 2))),
                                                        converged=bool(np.abs(g).max() <= GMAX and np.sqrt(np.mean(g ** 2)) <= GRMS)), indent=1))
print('DONE', flush=True)
