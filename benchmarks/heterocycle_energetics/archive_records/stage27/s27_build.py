"""Stage 27 (zero QM): start geometries, proton/methyl attachment at a named ring atom, methyl-rotor second starts, ring-pucker metric.
Aromatic ring atoms are always indices 0-5 in ring order (pyridines: N1 C2 C3 C4 C5 C6; triazines: N1 N2 C3 N4 C5 C6)."""
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
Z = np.array([0, 0, 1.0])


def read_xyz(p):
    L = Path(p).read_text().splitlines()
    n = int(L[0])
    return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])


def write_xyz(p, sym, x, comment):
    Path(p).parent.mkdir(parents=True, exist_ok=True)
    Path(p).write_text(f"{len(sym)}\n{comment}\n" + "".join(f"{s:2s} {a:16.10f} {b:16.10f} {c:16.10f}\n" for s, (a, b, c) in zip(sym, x)))


def unit(v):
    return v / np.linalg.norm(v)


def angle(x, i, j, k):
    a, b = x[i] - x[j], x[k] - x[j]
    return float(np.degrees(np.arccos(np.clip(a @ b / np.linalg.norm(a) / np.linalg.norm(b), -1, 1))))


def ring_normal(x):
    c = x[:6] - x[:6].mean(0)
    return np.linalg.svd(c)[2][-1]


def methyl_h(c_parent, c_me, phase, r=1.093):
    a = unit(c_me - c_parent)
    ref = np.array([0, 0, 1.0]) if abs(a[2]) < 0.9 else np.array([1.0, 0, 0])
    p = unit(np.cross(a, ref))
    q = np.cross(a, p)
    th = np.radians(180 - 109.5)
    return [c_me + r * (np.cos(th) * a + np.sin(th) * (np.cos(np.radians(phase + 120 * k)) * p + np.sin(np.radians(phase + 120 * k)) * q)) for k in range(3)]


def ch2_h(c, n1, n2, r=1.095, half=54.0):
    b = unit(-(unit(n1 - c) + unit(n2 - c)))
    z = unit(np.cross(n1 - c, n2 - c))
    return [c + r * (np.cos(np.radians(half)) * b + s * np.sin(np.radians(half)) * z) for s in (1, -1)]


def annulate(x, i, j, n_extra, pucker):
    """n_extra sp3 carbons closing a ring across aromatic atoms i-j, on a circle through x[i], x[j] (side about 1.52 A), outside the aromatic ring;
    puckers (A, along the ring normal) are added to the new carbons in order."""
    n = n_extra + 2
    cen6 = x[:6].mean(0)
    mid = (x[i] + x[j]) / 2
    out = unit(mid - cen6)
    d = np.linalg.norm(x[j] - x[i])
    R = 1.52 / (2 * np.sin(np.pi / n))
    c = mid + out * np.sqrt(max(R ** 2 - (d / 2) ** 2, 0.1))
    e1 = unit(x[i] - c)
    e2 = unit((x[j] - c) - ((x[j] - c) @ e1) * e1)
    alpha = np.arctan2((x[j] - c) @ e2, (x[j] - c) @ e1)
    step = (2 * np.pi - abs(alpha)) / (n - 1) * (-np.sign(alpha))
    nz = ring_normal(x)
    new = [c + R * (np.cos(step * k) * e1 + np.sin(step * k) * e2) + pucker[k - 1] * nz for k in range(1, n_extra + 1)]
    chain = [x[i]] + new + [x[j]]
    hs = []
    for k in range(1, n_extra + 1):
        hs += ch2_h(chain[k], chain[k - 1], chain[k + 1])
    return new, hs


def pyridine_core():
    r = 1.39
    ang = [90, 30, -30, -90, -150, 150]
    ring = np.array([[r * np.cos(np.radians(a)), r * np.sin(np.radians(a)), 0.0] for a in ang])
    hs = [ring[k] + 1.085 * unit(ring[k]) for k in (3, 4, 5)]
    return ["N", "C", "C", "C", "C", "C", "H", "H", "H"], np.vstack([ring, hs])


def build(name):
    if name in ("lut", "cpp", "thq"):
        sym, x = pyridine_core()
        if name == "lut":
            c2, c3 = x[1] + 1.50 * unit(x[1]), x[2] + 1.50 * unit(x[2])
            return sym + ["C", "C"] + ["H"] * 6, np.vstack([x, c2, c3, *methyl_h(x[1], c2, 17.0), *methyl_h(x[2], c3, -41.0)])
        new, hs = annulate(x, 1, 2, 3 if name == "cpp" else 4, [0.0, 0.30, 0.0] if name == "cpp" else [0.0, 0.35, -0.35, 0.0])
        return sym + ["C"] * len(new) + ["H"] * len(hs), np.vstack([x, *new, *hs])
    if name == "T6":
        sym0, x0 = read_xyz(ROOT / "stage23/setup/triazine124/R0.xyz")
        core = x0[:7]
        new, hs = annulate(core, 4, 5, 4, [0.0, 0.35, -0.35, 0.0])
        return sym0[:7] + ["C"] * 4 + ["H"] * 8, np.vstack([core, *new, *hs])
    if name == "me":
        return ["C", "H", "H", "H"], np.array([[0, 0, 0], [1.09, 0, 0], [-0.545, 0.944, 0], [-0.545, -0.944, 0.0]])
    raise KeyError(name)


def attach(sym, x, site, add):
    """Proton (N-H 1.02 A) or methyl (N-C 1.48 A) on ring atom `site`, along the external bisector of its ring angle; appended last."""
    k = site
    v = unit(2 * x[k] - x[(k - 1) % 6] - x[(k + 1) % 6])
    if add == "H":
        return sym + ["H"], np.vstack([x, x[k] + 1.02 * v])
    c = x[k] + 1.48 * v
    return sym + ["C", "H", "H", "H"], np.vstack([x, c, *methyl_h(x[k], c, 30.0)])


def rotate_methyls(sym, x, deg):
    """Second conformer start: every CH3 rotated by `deg` about its C(parent)-C(methyl) axis."""
    x = x.copy()
    for c in [i for i, s in enumerate(sym) if s == "C"]:
        hs = [i for i, s in enumerate(sym) if s == "H" and np.linalg.norm(x[i] - x[c]) < 1.2]
        heavy = [i for i, s in enumerate(sym) if s != "H" and i != c and np.linalg.norm(x[i] - x[c]) < 1.7]
        if len(hs) == 3 and len(heavy) == 1:
            a = unit(x[c] - x[heavy[0]])
            t = np.radians(deg)
            for i in hs:
                v = x[i] - x[c]
                x[i] = x[c] + v * np.cos(t) + np.cross(a, v) * np.sin(t) + a * (a @ v) * (1 - np.cos(t))
    return x


def pucker(sym, x):
    """Signed distances (A) of the sp3 ring carbons (C bonded to >= 2 H, not methyl) from the aromatic ring plane."""
    if len(sym) < 6:
        return []
    n = ring_normal(x)
    c0 = x[:6].mean(0)
    out = []
    for c in [i for i, s in enumerate(sym) if s == "C" and i >= 6]:
        nh = sum(1 for i, s in enumerate(sym) if s == "H" and np.linalg.norm(x[i] - x[c]) < 1.2)
        if nh == 2:
            out.append(round(float((x[c] - c0) @ n), 4))
    return out


if __name__ == "__main__":
    for nm in ("lut", "cpp", "thq", "T6", "me"):
        s, x = build(nm)
        d = np.linalg.norm(x[:, None] - x[None], axis=-1) + np.eye(len(x)) * 9
        cc = [round(float(d[i, j]), 3) for i in range(len(x)) for j in range(i + 1, len(x)) if s[i] != "H" and s[j] != "H" and d[i, j] < 1.75]
        print(nm, "".join(s), "min", round(float(d.min()), 3), "heavy bonds", cc)
