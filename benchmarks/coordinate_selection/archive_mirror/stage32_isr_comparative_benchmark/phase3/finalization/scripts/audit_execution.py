"""Independent, read-only audit of the completed Stage-32 Phase-III QM units.

Launches no SCF, optimizer, gradient, Hessian or stability calculation.
It re-parses raw PySCF logs, re-derives every scalar from them with code that
does not import the frozen evaluator, rebuilds AO overlap matrices (one-electron
integrals only) to re-derive S^2, hole identity and occupied/hole overlaps from
the stored orbital arrays, and re-hashes every recorded output and frozen file.

Writes only inside phase3/finalization/data/.
Run from the project root with the archived interpreter:
  /opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python -B \
      stage32_isr_comparative_benchmark/phase3/finalization/scripts/audit_execution.py
"""
import concurrent.futures
import csv
import hashlib
import json
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

FIN = Path(__file__).resolve().parents[1]
P3 = FIN.parent
S32 = P3.parent
P2 = S32 / 'phase2'
ROOT = S32.parent
RUNS = P3 / 'runs'
DATA = FIN / 'data'

EV = 27.211386245988          # same constants as the frozen evaluator
KCAL = 627.509474
BOHR = 0.52917721092
ORIGINAL_MANUSCRIPT = Path('/Users/ddas/Downloads/Inverse Structural Response — Nature Manuscript — '
                           'Numbered Rendered LaTeX Equations — 2026-10-23.docx')
ORIGINAL_MANUSCRIPT_SHA = '6e7be4e56764eb3165c4259cc707e41b008ff0c78d02d6a7c0eecc53df4dc34d'
REVISED_COPY = ROOT / 'stage31/consolidation/isr_three_demonstrations/manuscript_integration/ISR_Nature_Manuscript_REVISED_COPY_2026-10-26.docx'
REVISED_COPY_SHA = '8a24426ba593688599559a22bae911db7f4f345d2bc7dc019fab93c3a579e6bd'


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def verify_map(mapping, base=ROOT):
    def check(item):
        relative, expected = item
        expected = expected['sha256'] if isinstance(expected, dict) else expected
        try:
            actual = sha(base / relative)
        except OSError as exc:
            return {'path': relative, 'error': str(exc)}
        return None if actual == expected else {'path': relative, 'expected': expected, 'actual': actual}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        failures = [f for f in pool.map(check, mapping.items()) if f]
    return {'count': len(mapping), 'mismatches': failures, 'pass': not failures}


# ---------------------------------------------------------------- raw logs
HEADER_END = '#INFO: ******************** input file end ********************'


def parse_log(path):
    text = Path(path).read_text(errors='replace')
    body = text.split(HEADER_END, 1)[1] if HEADER_END in text else text
    # Settings are read from the first (molecular) SCF block. Later blocks in the
    # same file can be PySCF's spherically averaged atomic-HF guess solves.
    def one(pattern, cast=str):
        found = re.findall(pattern, body, flags=re.M)
        return cast(found[0]) if found else None
    geometry = np.array(re.findall(r'^\[INPUT\]\s+\d+\s+[A-Z][a-z]?\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+AA', body, flags=re.M), float)
    energies = re.findall(r'^converged SCF energy = (-?\d+\.\d+)', body, flags=re.M)
    s2 = re.findall(r'^converged SCF energy = -?\d+\.\d+\s+<S\^2> = (\d+\.\d+)', body, flags=re.M)
    return {
        'charge': one(r'^\[INPUT\] charge = (-?\d+)', int),
        'spin_2S': one(r'^\[INPUT\] spin \(= nelec alpha-beta = 2S\) = (\d+)', int),
        'n_electrons': one(r'^\[INPUT\] num. electrons = (\d+)', int),
        'basis': one(r'^basis = (\S+)'),
        'method_class': one(r"^\*+ <class 'pyscf\.dft\.(\w+)\.\w+'> \*+"),
        'xc': one(r'^XC functionals = (\S+)'),
        'grid_level': one(r'^grids dens level: (\d+)', int),
        'dispersion': one(r'^Parameters: xc=\S+ version=(\w+)'),
        'conv_tol': one(r'^SCF conv_tol = (\S+)', float),
        'conv_tol_grad': one(r'^SCF conv_tol_grad = (\S+)', float),
        'max_cycle': one(r'^SCF max_cycles = (\d+)', int),
        'n_converged_lines': len(energies),
        'energy_Eh': float(energies[-1]) if energies else None,
        'S2_log': float(s2[-1]) if s2 else None,
        'not_converged_mentions': len(re.findall(r'SCF not converged', body)),
        'geometry_A': geometry,
    }


def expected_log_settings(log, charge):
    want = {'charge': charge, 'spin_2S': charge, 'basis': 'aug-cc-pvdz', 'xc': 'b3lyp', 'grid_level': 5,
            'dispersion': 'd3bj', 'conv_tol': 1e-10, 'conv_tol_grad': 1e-7, 'max_cycle': 200,
            'method_class': 'rks' if charge == 0 else 'uks'}
    return [f'{key}={log[key]!r}!={value!r}' for key, value in want.items() if log[key] != value]


# ---------------------------------------------------------------- geometry
def kabsch_displacement(reference, geometry, weights=None):
    w = np.ones(len(reference)) if weights is None else np.asarray(weights, float)
    a = reference - np.average(reference, axis=0, weights=w)
    b = geometry - np.average(geometry, axis=0, weights=w)
    u, _, vt = np.linalg.svd(b.T @ (w[:, None] * a))
    d = np.eye(3); d[-1, -1] = np.sign(np.linalg.det(u @ vt))
    return b @ (u @ d @ vt) - a


def bond_angle(x, i, j, k):
    u, v = x[i] - x[j], x[k] - x[j]
    return np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))


def dihedral(x, i, j, k, l):
    b0, b1, b2 = x[i] - x[j], x[k] - x[j], x[l] - x[k]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n
    w = b2 - (b2 @ b1n) * b1n
    return np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w))


def geometry_metrics(model, geometry, atoms, clamp):
    r0 = np.array(model['geometry_A'])
    bonds = [tuple(b) for b in model['reference_bonds_atoms0']]
    disp = kabsch_displacement(r0, geometry)
    radii = {'H': 0.31, 'C': 0.76, 'O': 0.66}
    sym = model['symbols']
    pairs = [(i, j) for i in range(len(sym)) for j in range(i + 1, len(sym))]
    dist = {p: float(np.linalg.norm(geometry[p[0]] - geometry[p[1]])) for p in pairs}
    observed = {p for p in pairs if dist[p] <= 1.25 * (radii[sym[p[0]]] + radii[sym[p[1]]])}
    bond_change = max(abs(dist[b] - np.linalg.norm(r0[b[0]] - r0[b[1]])) for b in bonds)
    angle_change = 0.0
    for c in range(len(sym)):
        nb = [i for i in range(len(sym)) if tuple(sorted((i, c))) in bonds]
        for x in range(len(nb)):
            for y in range(x + 1, len(nb)):
                angle_change = max(angle_change, abs(bond_angle(geometry, nb[x], c, nb[y]) - bond_angle(r0, nb[x], c, nb[y])))
    centered = geometry - geometry.mean(axis=0)
    normal = np.linalg.svd(centered)[2][-1]
    out = {'max_aligned_atom_displacement_A': float(np.linalg.norm(disp, axis=1).max()),
           'aligned_RMS_displacement_A': float(np.sqrt(np.mean(np.sum(disp ** 2, axis=1)))),
           'unaligned_max_atom_difference_A': float(np.linalg.norm(geometry - r0, axis=1).max()),
           'max_reference_bond_change_A': float(bond_change),
           'max_bond_angle_change_deg': float(angle_change),
           'min_pair_distance_A': float(min(dist.values())),
           'connectivity_unchanged': observed == set(bonds),
           'plane_RMS_A': float(np.sqrt(np.mean((centered @ normal) ** 2))),
           'torsion_change_deg': None, 'clamp_distance_A': None, 'clamp_error_A': None}
    if model['torsion_atoms0'] is not None:
        t = model['torsion_atoms0']
        out['torsion_change_deg'] = float((dihedral(geometry, *t) - dihedral(r0, *t) + 180) % 360 - 180)
    if atoms is not None:
        i, j = atoms
        out['clamp_distance_A'] = float(np.linalg.norm(geometry[i] - geometry[j]))
        out['clamp_error_A'] = out['clamp_distance_A'] - clamp
        out['reference_clamp_distance_A'] = float(np.linalg.norm(r0[i] - r0[j]))
    return out


def geometry_failures(metrics, criteria, kind):
    f = []
    if kind == 'reference':
        return f
    if metrics['max_aligned_atom_displacement_A'] > criteria['max_atom_displacement_A']: f.append('MAX_DISPLACEMENT')
    if metrics['max_reference_bond_change_A'] > criteria['max_bond_change_A']: f.append('BOND_CHANGE')
    if metrics['max_bond_angle_change_deg'] > criteria['max_bond_angle_change_deg']: f.append('ANGLE_CHANGE')
    if metrics['min_pair_distance_A'] < criteria['minimum_pair_distance_A']: f.append('SHORT_CONTACT')
    if not metrics['connectivity_unchanged']: f.append('CONNECTIVITY_CHANGE')
    if metrics['plane_RMS_A'] > criteria['plane_RMS_A']: f.append('OUT_OF_PLANE')
    if metrics['torsion_change_deg'] is not None and abs(metrics['torsion_change_deg']) > criteria['max_defined_torsion_change_deg']:
        f.append('CONFORMER_CHANGE')
    if abs(metrics['clamp_error_A']) > criteria['clamp_tolerance_A']: f.append('CLAMP_NOT_HELD')
    return f


# ---------------------------------------------------------------- orbitals
class Orb:
    """Stored orbitals at a geometry; AO overlap from one-electron integrals only."""

    def __init__(self, symbols, geometry, C, occ, charge):
        from pyscf import gto
        mol = gto.Mole()
        mol.atom = [(s, tuple(map(float, x))) for s, x in zip(symbols, geometry)]
        mol.unit, mol.basis, mol.charge, mol.spin, mol.verbose = 'Angstrom', 'aug-cc-pvdz', charge, charge, 0
        mol.build()
        self.mol, self.C, self.occ, self.charge = mol, np.asarray(C), np.asarray(occ), charge
        self.S = mol.intor('int1e_ovlp')

    def channels(self):
        if self.C.ndim == 2:
            return [(self.C, self.occ)]
        return [(self.C[0], self.occ[0]), (self.C[1], self.occ[1])]


def load_orb(symbols, path, charge, geometry=None):
    with np.load(path) as d:
        g = d['geometry_A'] if geometry is None else geometry
        return Orb(symbols, g, d['C'], d['occ'], charge), float(d['E']) if 'E' in d.files else None


def s_squared(cation):
    ca, cb = cation.channels()
    a, b = ca[0][:, ca[1] > 0], cb[0][:, cb[1] > 0]
    na, nb = a.shape[1], b.shape[1]
    sz = (na - nb) / 2
    overlap = a.T @ cation.S @ b
    return float(sz * (sz + 1) + nb - np.sum(overlap ** 2))


def cross_overlap(a, b):
    from pyscf import gto
    return gto.intor_cross('int1e_ovlp', a.mol, b.mol)


def min_occupied_overlap(previous, current):
    x = cross_overlap(previous, current)
    values = []
    for (ca, oa), (cb, ob) in zip(previous.channels(), current.channels()):
        values.append(float(np.linalg.svd(ca[:, oa > 0].T @ x @ cb[:, ob > 0], compute_uv=False).min()))
    return min(values)


def hole(neutral, cation):
    cn, on = neutral.channels()[0]
    occ = np.where(on > 0)[0]
    cb, ob = cation.channels()[1]
    pb = cb[:, ob > 0] @ cb[:, ob > 0].T
    pop = np.array([cn[:, i] @ neutral.S @ pb @ neutral.S @ cn[:, i] for i in occ])
    k = int(occ[np.argmin(pop)])
    return {'index_from_homo': int(occ[-1] - k), 'coeff': cn[:, k], 'population': float(pop.min())}


def hole_overlap(n_prev, h_prev, n_cur, h_cur):
    return float(abs(h_prev['coeff'] @ cross_overlap(n_prev, n_cur) @ h_cur['coeff']))


def state_from_orbitals(prev_n, prev_c, n, c):
    hp, hc = hole(prev_n, prev_c), hole(n, c)
    return {'S2_cation': s_squared(c), 'hole_from_homo': hc['index_from_homo'],
            'neutral_occupied_overlap': min_occupied_overlap(prev_n, n),
            'cation_occupied_overlap': min_occupied_overlap(prev_c, c),
            'hole_overlap': hole_overlap(prev_n, hp, n, hc)}


# ---------------------------------------------------------------- main audit
def main():
    DATA.mkdir(parents=True, exist_ok=True)
    study = json.loads((P2 / 'FROZEN_STUDY.json').read_text())
    criteria = study['criteria']
    predictions = {r['candidate_id']: r for r in csv.DictReader((P2 / 'FROZEN_PREDICTIONS.csv').open())}
    approval = json.loads((P3 / 'HUMAN_AUTHORIZATION.json').read_text())
    approved = datetime.fromisoformat(approval['approved_UTC'])
    records = json.loads((RUNS / 'records.json').read_text())
    by_id = {r['unit_id']: r for r in records}
    planned = [u['unit_id'] for u in study['units']]
    run_dirs = sorted(p.name for p in RUNS.iterdir() if p.is_dir())
    report = {'UTC': datetime.now(timezone.utc).isoformat(), 'new_QM_launched_by_this_audit': 0,
              'planned_units': len(planned), 'records_in_records_json': len(records),
              'record_ids_unique': len(by_id) == len(records),
              'record_ids_equal_planned_set': set(by_id) == set(planned),
              'record_order_equals_frozen_order': [r['unit_id'] for r in records] == planned,
              'run_directories': len(run_dirs), 'run_directories_equal_planned_set': set(run_dirs) == set(planned),
              'paused_file_present': (RUNS / 'PAUSED.json').exists(), 'units': []}
    rows = []
    previous_complete = None
    for spec in study['units']:
        uid = spec['unit_id']
        d = RUNS / uid
        rec = json.loads((d / 'record.json').read_text())
        worker = json.loads((d / 'worker_record.json').read_text())
        status = json.loads((d / 'status.json').read_text())
        manifest = json.loads((d / 'OUTPUT_MANIFEST_SHA256.json').read_text())
        on_disk = {str(p.relative_to(d)) for p in d.rglob('*') if p.is_file() and 'tmp' not in p.relative_to(d).parts}
        unlisted = sorted(on_disk - set(manifest) - {'status.json', 'OUTPUT_MANIFEST_SHA256.json'})
        changed = sorted(k for k, v in manifest.items() if sha(d / k) != v)
        tmp_files = sorted(str(p.relative_to(d)) for p in (d / 'tmp').rglob('*') if p.is_file()) if (d / 'tmp').exists() else []
        cfg_path = P3 / 'inputs' / (uid + '.json')
        cfg = json.loads(cfg_path.read_text())
        problems = []
        if rec != by_id[uid]: problems.append('RECORD_JSON_DIFFERS_FROM_records.json')
        if changed: problems.append('OUTPUT_HASH_CHANGED')
        if sha(cfg_path) != rec['input_sha256']: problems.append('INPUT_HASH_MISMATCH')
        if cfg['unit'] != spec: problems.append('INPUT_UNIT_SPEC_MISMATCH')
        if cfg['configuration'] != study['configuration'] or rec['configuration'] != study['configuration']: problems.append('CONFIGURATION_MISMATCH')
        if cfg['model'] != study['models'][spec['molecule']]: problems.append('INPUT_MODEL_MISMATCH')
        if rec['symbols'] != study['models'][spec['molecule']]['symbols']: problems.append('ATOM_ORDER_MISMATCH')
        if rec['status'] != 'DONE' or status['status'] != 'DONE' or rec['worker_returncode'] != 0: problems.append('NOT_DONE')
        started, completed = datetime.fromisoformat(rec['started_UTC']), datetime.fromisoformat(rec['completed_UTC'])
        if started < approved: problems.append('STARTED_BEFORE_AUTHORIZATION')
        if previous_complete and started < previous_complete: problems.append('OVERLAPS_PREVIOUS_UNIT')
        previous_complete = completed
        events = [json.loads(l) for l in (d / 'scf_calls.jsonl').read_text().splitlines()]
        begins = [e for e in events if e['event'] == 'SCF_BEGIN']
        ends = [e for e in events if e['event'] == 'SCF_END']
        unconverged = [e for e in ends if not e['converged']]
        if len(begins) != rec['n_scf'] or len(ends) != len(begins): problems.append('SCF_EVENT_COUNT')
        if unconverged: problems.append('UNCONVERGED_SCF_EVENT')
        alloc = rec['wall_s'] * rec['threads'] / 3600
        if abs(alloc - rec['allocated_core_h']) > 1e-12 or rec['threads'] != 4: problems.append('ALLOCATION_ARITHMETIC')
        model = study['models'][spec['molecule']]
        r0 = np.array(model['geometry_A'])
        pred = predictions.get(spec['candidate_id'])
        if pred is not None and cfg['prediction'] != pred: problems.append('INPUT_PREDICTION_DIFFERS_FROM_FROZEN_CSV')
        unit = {'unit_id': uid, 'kind': spec['kind'], 'molecule': spec['molecule'], 'order': spec['order'],
                'started_UTC': rec['started_UTC'], 'completed_UTC': rec['completed_UTC'],
                'wall_s': rec['wall_s'], 'allocated_core_h': alloc, 'process_cpu_s': rec['actual_process_cpu_s'],
                'n_scf_events': len(begins), 'unconverged_scf_events': len(unconverged),
                'output_files_hashed': len(manifest), 'changed_outputs': changed, 'unlisted_outputs': unlisted,
                'tmp_files_left': tmp_files, 'points': {}}
        # ---- point logs
        log_points = {}
        if spec['kind'] == 'reference':
            labels = {'endpoint': rec['points']['endpoint']}
        else:
            labels = rec['points']
        for label, point in labels.items():
            nlog, clog = parse_log(ROOT / point['neutral_log']), parse_log(ROOT / point['cation_log'])
            pp = []
            if sha(ROOT / point['neutral_log']) != point['neutral_sha256'] or sha(ROOT / point['cation_log']) != point['cation_sha256']:
                pp.append('LOG_HASH')
            pp += ['neutral:' + x for x in expected_log_settings(nlog, 0)] + ['cation:' + x for x in expected_log_settings(clog, 1)]
            if nlog['n_electrons'] != model['electrons_neutral'] or clog['n_electrons'] != model['electrons_cation']: pp.append('ELECTRON_COUNT')
            if nlog['n_converged_lines'] != 1 or clog['n_converged_lines'] != 1: pp.append('CONVERGED_LINE_COUNT')
            if nlog['not_converged_mentions'] or clog['not_converged_mentions']: pp.append('NOT_CONVERGED_TEXT')
            geom = np.array(point['geometry_A'])
            for tag, log in (('neutral', nlog), ('cation', clog)):
                if log['geometry_A'].shape != geom.shape or np.abs(log['geometry_A'] - geom).max() > 1e-8: pp.append(tag + '_LOG_GEOMETRY')
            if abs(nlog['energy_Eh'] - point['neutral_E_Eh']) > 1e-8 or abs(clog['energy_Eh'] - point['cation_E_Eh']) > 1e-8: pp.append('LOG_ENERGY')
            if abs(clog['S2_log'] - point['state']['S2_cation']) > 1e-6: pp.append('LOG_S2')
            ip = (clog['energy_Eh'] - nlog['energy_Eh']) * EV
            log_points[label] = {'geometry': geom, 'neutral_E_Eh': nlog['energy_Eh'], 'cation_E_Eh': clog['energy_Eh'], 'IP_eV': ip}
            unit['points'][label] = {'neutral_E_Eh_log': nlog['energy_Eh'], 'cation_E_Eh_log': clog['energy_Eh'],
                                     'IP_eV': ip, 'S2_log': clog['S2_log'], 'problems': pp,
                                     'neutral_log': point['neutral_log'], 'cation_log': point['cation_log']}
            problems += [f'{label}:{x}' for x in pp]
        # ---- orbital-based state re-derivation (no SCF)
        sym = model['symbols']
        ref_npz = ROOT / Path(model['source']).parent / 'r0_ref.npz'
        with np.load(ref_npz) as z:
            prev_n = Orb(sym, r0, z['n_C'], z['n_occ'], 0)
            prev_c = Orb(sym, r0, z['c_C'], z['c_occ'], 1)
        if spec['kind'] == 'reference':
            search = json.loads((d / 'reference_state_search.json').read_text())
            chosen = min((k for k in search if search[k]['S2'] <= criteria['SCF_S2_cation_max']), key=lambda k: search[k]['energy_Eh'])
            sequence = [('endpoint', d / 'reference_N.npz', d / f'reference_C_{chosen}.npz')]
            unit['reference_chosen_cation_start'] = chosen
            unit['reference_state_search'] = search
        else:
            sequence = [(label, d / f'{label}_N.npz', d / f'{label}_C.npz') for label in ('half', 'endpoint', 'fresh')]
        endpoint_n = endpoint_c = None
        for label, npath, cpath in sequence:
            n, en = load_orb(sym, npath, 0)
            c, ec = load_orb(sym, cpath, 1)
            if label == 'fresh':
                st = state_from_orbitals(endpoint_n, endpoint_c, n, c)
            else:
                st = state_from_orbitals(prev_n, prev_c, n, c)
            recorded = rec['points'][label]['state']
            diffs = {k: abs(st[k] - recorded[k]) for k in st}
            unit['points'][label]['state_rederived'] = st
            unit['points'][label]['state_max_abs_difference_vs_record'] = max(diffs.values())
            if diffs['hole_from_homo'] != 0 or max(v for k, v in diffs.items() if k != 'hole_from_homo') > 1e-6:
                problems.append(f'{label}:STATE_REDERIVATION_DIFFERS')
            fails = []
            if st['S2_cation'] > criteria['SCF_S2_cation_max']: fails.append('SPIN_STATE')
            if st['hole_from_homo'] != 0: fails.append('WRONG_HOLE')
            if st['neutral_occupied_overlap'] < criteria['occupied_overlap_min']: fails.append('NEUTRAL_OCCUPIED_OVERLAP')
            if st['cation_occupied_overlap'] < criteria['occupied_overlap_min']: fails.append('CATION_OCCUPIED_OVERLAP')
            if st['hole_overlap'] < criteria['hole_overlap_min']: fails.append('HOLE_OVERLAP')
            unit['points'][label]['state_failures'] = fails
            if en is not None and abs(en - log_points[label]['neutral_E_Eh']) > 1e-8: problems.append(f'{label}:NPZ_ENERGY')
            if ec is not None and abs(ec - log_points[label]['cation_E_Eh']) > 1e-8: problems.append(f'{label}:NPZ_ENERGY')
            if label == 'half':
                prev_n, prev_c = n, c
            if label == 'endpoint':
                endpoint_n, endpoint_c = n, c
                prev_n, prev_c = n, c
        # ---- scientific quantities from logs
        ep = log_points['endpoint']
        dE = (ep['neutral_E_Eh'] - model['reference_neutral_Eh']) * KCAL
        dIP = ep['IP_eV'] - model['reference_IP_eV']
        stab = rec['stability']
        stable = all(stab[k] is True for k in ('neutral_internal_stable', 'neutral_external_stable', 'cation_internal_stable'))
        unit_fail = [] if stable else ['STABILITY']
        for label in unit['points']:
            unit_fail += [f'{label}:{x}' for x in unit['points'][label]['state_failures']]
        row = {'unit_id': uid, 'kind': spec['kind'], 'molecule': spec['molecule'], 'candidate_id': spec['candidate_id'],
               'endpoint_neutral_E_Eh': ep['neutral_E_Eh'], 'endpoint_cation_E_Eh': ep['cation_E_Eh'],
               'endpoint_IP_eV': ep['IP_eV'], 'delta_IP_vs_archived_reference_eV': dIP,
               'deformation_vs_archived_reference_kcal': dE, 'stability_all_true': stable}
        if spec['kind'] == 'reference':
            row.update({'neutral_minus_archived_Eh': ep['neutral_E_Eh'] - model['reference_neutral_Eh'],
                        'cation_minus_archived_Eh': ep['cation_E_Eh'] - model['reference_cation_Eh'],
                        'IP_minus_archived_eV': dIP,
                        'cation_state_gap_eV': rec['cation_state_gap_eV'],
                        'neutral_repeat_energy_difference_Eh': rec['neutral_repeat_energy_difference_Eh'],
                        'cation_same_root_energy_difference_Eh': rec['cation_same_root_energy_difference_Eh']})
            gm = geometry_metrics(model, ep['geometry'], None, None)
            if np.abs(ep['geometry'] - r0).max() > 1e-8: unit_fail.append('REFERENCE_GEOMETRY')
            if abs(row['neutral_minus_archived_Eh']) > criteria['root_energy_tolerance_Eh'] or abs(dIP) > criteria['reference_IP_tolerance_eV']: unit_fail.append('REFERENCE_REPRODUCTION')
            if rec['cation_state_gap_eV'] < criteria['reference_cation_state_gap_min_eV']: unit_fail.append('REFERENCE_STATE_GAP')
            if max(abs(rec['neutral_repeat_energy_difference_Eh']), abs(rec['cation_same_root_energy_difference_Eh'])) > criteria['root_energy_tolerance_Eh']:
                unit_fail.append('REFERENCE_GUESS_DEPENDENCE')
            # independent re-derivation of reference diagnostics from the five raw logs
            logs = {p.stem: parse_log(p) for p in sorted(d.glob('reference_*.out'))}
            for p_name, lg in logs.items():
                charge = 0 if p_name.startswith('reference_N') else 1
                bad = expected_log_settings(lg, charge)
                if bad or lg['n_converged_lines'] != 1: problems.append(f'{p_name}:LOG_SETTINGS_OR_CONVERGENCE:{bad}')
            cats = {k.replace('reference_C_', ''): lg['energy_Eh'] for k, lg in logs.items() if k.startswith('reference_C_')}
            if any(abs(cats[k] - search[k]['energy_Eh']) > 1e-8 for k in cats): problems.append('STATE_SEARCH_ENERGY_MISMATCH')
            row['rederived_neutral_repeat_difference_Eh'] = logs['reference_N_atom']['energy_Eh'] - logs['reference_N']['energy_Eh']
            row['rederived_cation_gap_eV'] = (cats['homo1'] - min(cats['minao'], cats['homo'])) * EV
            row['rederived_cation_same_root_difference_Eh'] = abs(cats['minao'] - cats['homo'])
            row['n_reference_logs'] = len(logs)
        else:
            atoms = [int(a) - 1 for a in pred['atoms_1based'].split(';')]
            gm = geometry_metrics(model, ep['geometry'], atoms, float(pred['clamp_value_A']))
            target = float(pred['target_IP_eV'])
            error = dIP - target
            constraint = (d / 'constraints.txt').read_text().split()
            if [int(constraint[2]) - 1, int(constraint[3]) - 1] != atoms or abs(float(constraint[4]) - float(pred['clamp_value_A'])) > 1e-12:
                problems.append('CONSTRAINT_FILE_MISMATCH')
            trace = json.loads((d / 'optimization_trace.json').read_text())
            scf_points = json.loads((d / 'optimization_scf_points.json').read_text())
            final = trace[-1]
            opt_fail = []
            if final['steps'] > criteria['geometry_maxsteps'] or not rec['optimization']['converged']: opt_fail.append('CLAMP_NONCONVERGENCE')
            for k in ('convergence_energy_Eh', 'convergence_grms_Eh_bohr', 'convergence_gmax_Eh_bohr', 'convergence_drms_A', 'convergence_dmax_A'):
                if abs(final[k]) > criteria[k]: opt_fail.append('OPTIMIZATION_TOLERANCE:' + k)
                if final[k] != rec['optimization'][k]: problems.append('TRACE_VS_RECORD:' + k)
            if np.abs(np.array(final['geometry_A']) - ep['geometry']).max() > 1e-8: problems.append('ENDPOINT_NOT_FINAL_OPTIMIZER_GEOMETRY')
            first_geom = np.array(scf_points[0]['geometry_A'])
            start_dev = float(np.abs(first_geom - r0).max())
            if start_dev > 1e-8: problems.append('OPTIMIZATION_DID_NOT_START_AT_R0')
            opt_log = parse_log(d / 'optimization.out')
            stderr = (d / 'worker.stderr.log').read_text(errors='replace')
            geometric_converged = 'Converged!' in stderr
            init_guess = re.findall(r'^initial guess = (\w+)', (d / 'optimization.out').read_text(errors='replace'), flags=re.M)
            # half/fresh geometry relationships
            half_ok = np.abs(log_points['half']['geometry'] - (r0 + ep['geometry']) / 2).max() <= 1e-8
            fresh_ok = np.abs(log_points['fresh']['geometry'] - ep['geometry']).max() <= 1e-8
            if not half_ok: unit_fail.append('VERIFICATION_PATH_GEOMETRY')
            if not fresh_ok: unit_fail.append('VERIFICATION_PATH_GEOMETRY')
            fr = log_points['fresh']
            fresh_dE = fr['neutral_E_Eh'] - ep['neutral_E_Eh']
            fresh_dIP = fr['IP_eV'] - ep['IP_eV']
            if abs(fresh_dE) > criteria['root_energy_tolerance_Eh'] or abs(fresh_dIP) > criteria['reference_IP_tolerance_eV']: unit_fail.append('FRESH_ROOT_MISMATCH')
            unit_fail += opt_fail + geometry_failures(gm, criteria, spec['kind'])
            if dE < criteria['negative_deformation_floor_kcal']: unit_fail.append('NEGATIVE_DEFORMATION')
            target_ok = abs(error) <= criteria['target_tolerance_eV']
            row.update({'role': pred['role'], 'atoms_1based': pred['atoms_1based'], 'target_IP_eV': target,
                        'clamp_value_A': float(pred['clamp_value_A']), 'signed_target_error_eV': error,
                        'absolute_target_error_eV': abs(error), 'target_attained': target_ok,
                        'half_IP_change_eV': log_points['half']['IP_eV'] - model['reference_IP_eV'],
                        'half_deformation_kcal': (log_points['half']['neutral_E_Eh'] - model['reference_neutral_Eh']) * KCAL,
                        'fresh_minus_endpoint_neutral_Eh': fresh_dE, 'fresh_minus_endpoint_IP_eV': fresh_dIP,
                        'predicted_IP_change_eV': float(pred['predicted_IP_change_eV']),
                        'predicted_deformation_kcal': float(pred['harmonic_deformation_kcal']),
                        'optimizer_steps': final['steps'], 'optimizer_scf_points': len(scf_points),
                        'optimizer_converged_lines_in_log': opt_log['n_converged_lines'],
                        'geometric_reports_converged': geometric_converged,
                        'optimizer_initial_guess_logged': init_guess[0] if init_guess else None,
                        'optimization_start_max_dev_from_R0_A': start_dev,
                        **{('final_' + k): final[k] for k in ('convergence_energy_Eh', 'convergence_grms_Eh_bohr', 'convergence_gmax_Eh_bohr', 'convergence_drms_A', 'convergence_dmax_A')}})
            if not target_ok: unit_fail.append('TARGET_MISS')
        row.update(gm)
        row['independent_failures'] = sorted(set(unit_fail))
        row['independent_success'] = not unit_fail
        row['audit_problems'] = problems
        unit['problems'] = problems
        unit['independent_failures'] = row['independent_failures']
        report['units'].append(unit)
        rows.append(row)
    report['all_unit_problems'] = {u['unit_id']: u['problems'] for u in report['units'] if u['problems']}
    report['total_allocated_core_h'] = sum(u['allocated_core_h'] for u in report['units'])
    report['total_process_cpu_core_h'] = sum(u['process_cpu_s'] for u in report['units']) / 3600
    report['total_wall_h'] = sum(u['wall_s'] for u in report['units']) / 3600
    report['total_scf_events'] = sum(u['n_scf_events'] for u in report['units'])
    report['first_start_UTC'] = report['units'][0]['started_UTC']
    report['last_completion_UTC'] = report['units'][-1]['completed_UTC']
    report['authorization_UTC'] = approval['approved_UTC']
    campaign = json.loads((RUNS / 'campaign_cost.json').read_text())
    report['campaign_cost_json_core_h'] = campaign['allocated_core_h']
    report['campaign_cost_matches'] = abs(campaign['allocated_core_h'] - report['total_allocated_core_h']) < 1e-12
    # ---- QM processes currently running (should be none)
    ps = subprocess.run(['ps', '-axo', 'pid,command'], capture_output=True, text=True).stdout
    report['running_stage32_QM_processes'] = [l for l in ps.splitlines() if 'qm_worker.py' in l or 'execute_pilot.py' in l]
    # ---- other QM-like outputs inside Stage 32 outside the 22 run dirs
    stray = [str(p.relative_to(S32)) for p in S32.rglob('*.out')
             if RUNS not in p.parents]
    stray += [str(p.relative_to(S32)) for p in S32.rglob('*.chk') if RUNS not in p.parents]
    report['QM_log_or_chk_files_outside_runs'] = stray
    # ---- reference geometry provenance
    refgeo = {}
    for name, model in study['models'].items():
        src = ROOT / model['source']
        with np.load(src) as z:
            r0_src = np.array(z['r0'])
        xyz = (P2 / 'references' / f'{name}_R0.xyz').read_text().split('\n')
        xyz_geom = np.array([list(map(float, l.split()[1:4])) for l in xyz[2:2 + len(model['symbols'])]])
        refgeo[name] = {'frozen_vs_stage28_system_npz_max_A': float(np.abs(np.array(model['geometry_A']) - r0_src).max()),
                        'frozen_vs_phase2_xyz_max_A': float(np.abs(np.array(model['geometry_A']) - xyz_geom).max())}
    report['reference_geometry_provenance'] = refgeo
    # ---- frozen and historical integrity (hash re-verification, read-only)
    m2 = json.loads((P2 / 'SOURCE_DATA_MANIFEST_SHA256.json').read_text())
    integrity = {'phase2_manifest_sha256': sha(P2 / 'SOURCE_DATA_MANIFEST_SHA256.json'),
                 'phase2_manifest_matches_authorization': sha(P2 / 'SOURCE_DATA_MANIFEST_SHA256.json') == approval['phase2_manifest_sha256'],
                 'phase2_source_data': verify_map(m2['source_data']),
                 'phase2_frozen_artifacts': verify_map(m2['frozen_artifacts'])}
    m1 = json.loads((S32 / 'DELIVERABLE_MANIFEST_SHA256.json').read_text())
    integrity['phase1_deliverables'] = verify_map(m1, base=S32)
    prep = json.loads((P3 / 'PREPARATION_MANIFEST_SHA256.json').read_text())
    integrity['preparation_manifest_sha256'] = sha(P3 / 'PREPARATION_MANIFEST_SHA256.json')
    integrity['preparation_manifest_matches_authorization'] = integrity['preparation_manifest_sha256'] == approval['preparation_manifest_sha256']
    integrity['phase3_preparation_files'] = verify_map(prep['files'], base=P3)
    baseline = json.loads((ROOT / 'stage30/integrity/BASELINE_STAGES_0_29.json').read_text())
    integrity['stages_0_29_baseline'] = verify_map(baseline['sha256'])
    snap = json.loads((ROOT / 'stage31/run/integrity/STAGE30_SNAPSHOT.json').read_text())
    integrity['stage30_snapshot'] = verify_map(snap['sha256'])
    merged = {}
    for name in ('FREEZE_SHA256.json', 'FREEZE_SHA256_R1.json', 'FREEZE_SHA256_R1B2.json', 'FREEZE_SHA256_R2.json', 'FREEZE_SHA256_R3.json'):
        data = json.loads((ROOT / 'stage31/freeze' / name).read_text())
        merged.update(data.get('files', data.get('sha256', {})))
    integrity['stage31_release_freezes'] = verify_map(merged)
    integrity['original_manuscript_path'] = str(ORIGINAL_MANUSCRIPT)
    integrity['original_manuscript_unchanged'] = ORIGINAL_MANUSCRIPT.exists() and sha(ORIGINAL_MANUSCRIPT) == ORIGINAL_MANUSCRIPT_SHA
    integrity['revised_copy_unchanged'] = sha(REVISED_COPY) == REVISED_COPY_SHA
    integrity['evaluator_sha256'] = sha(P2 / 'analysis/evaluate_results.py')
    integrity['evaluator_matches_frozen_manifest'] = integrity['evaluator_sha256'] == m2['frozen_artifacts']['stage32_isr_comparative_benchmark/phase2/analysis/evaluate_results.py']['sha256']
    integrity['all_pass'] = all(v['pass'] for v in integrity.values() if isinstance(v, dict) and 'pass' in v) and all(
        integrity[k] for k in ('phase2_manifest_matches_authorization', 'preparation_manifest_matches_authorization',
                               'original_manuscript_unchanged', 'revised_copy_unchanged', 'evaluator_matches_frozen_manifest'))
    report['integrity'] = integrity
    report['all_execution_checks_pass'] = (not report['all_unit_problems'] and report['record_ids_equal_planned_set']
                                           and report['record_ids_unique'] and report['run_directories_equal_planned_set']
                                           and report['record_order_equals_frozen_order'] and not report['paused_file_present']
                                           and report['campaign_cost_matches'] and not report['running_stage32_QM_processes']
                                           and integrity['all_pass'])

    def clean(x):
        if isinstance(x, dict): return {k: clean(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)): return [clean(v) for v in x]
        if isinstance(x, np.ndarray): return x.tolist()
        if isinstance(x, (np.floating,)): return float(x)
        if isinstance(x, (np.integer,)): return int(x)
        if isinstance(x, np.bool_): return bool(x)
        return x
    (DATA / 'EXECUTION_AUDIT.json').write_text(json.dumps(clean(report), indent=2) + '\n')
    (DATA / 'INDEPENDENT_UNIT_RECOMPUTATION.json').write_text(json.dumps(clean(rows), indent=2) + '\n')
    print(json.dumps({k: clean(v) for k, v in report.items() if k not in ('units', 'integrity')}, indent=1))
    print('integrity', {k: (v['pass'], v['count']) if isinstance(v, dict) and 'pass' in v else v for k, v in integrity.items()})


if __name__ == '__main__':
    main()
