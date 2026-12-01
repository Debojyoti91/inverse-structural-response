"""Checkpointed MK field evaluations (validated protocol, density 40, matched orientation seeds)
on geometries that already have a converged SCF density saved in an .npz (x, dm, E).

Usage: me_field.py <N_orientations> <npz> [<npz> ...]   (npz paths relative to raw/)
Rows: raw/field/<stem>.rows.jsonl ; charges: charges/<stem>/s<seed>.npy"""
import json, sys
from pathlib import Path
import numpy as np
import me_core as mc
import wb

FD = mc.RAW / 'field'; FD.mkdir(exist_ok=True)
N = int(sys.argv[1])
for rel in sys.argv[2:]:
    p = mc.RAW / rel
    stem = p.stem if p.parent.name == 'raw' else f'{p.parent.name}__{p.stem}'
    rows_f = FD / f'{stem}.rows.jsonl'
    done = {json.loads(l)['seed'] for l in rows_f.read_text().splitlines()} if rows_f.exists() else set()
    todo = [s for s in mc.seeds(N) if (-1 if s is None else s) not in done]
    if not todo:
        continue
    d = np.load(p, allow_pickle=True)
    x, dm = d['x'], d['dm']
    mol = wb.cluster_mol(mc.SYM, x)
    cdir = mc.CHG / stem; cdir.mkdir(exist_ok=True)
    for sd in todo:
        r, q = mc.field_row(x, mol, dm, 40, sd)
        r['geometry'] = rel; r['energy_Eh'] = float(d['E'])
        np.save(cdir / f's{r["seed"]}.npy', q)
        with open(rows_f, 'a') as f:
            f.write(json.dumps(r) + '\n')
        print(stem, r['seed'], round(r['Ftot'], 4), round(r['seconds'], 1), flush=True)
print('FIELD_DONE', flush=True)
