"""Gated scientific adapter. NEVER invoke before explicit human authorization.

No electronic-structure package is imported until both authorization and the
controller's per-unit lease have been verified. Original helpers are vendored.
"""
import json
import os
import sys
import time
import traceback
from pathlib import Path
from pilot_common import HERE, ROOT, atomic_json, now, require_authorization, sha, study


class ScientificFailure(Exception):
    def __init__(self, status, detail):
        super().__init__(detail)
        self.status = status


def main():
    require_authorization()
    frozen = study()
    unit_id = sys.argv[1]
    spec = next(unit for unit in frozen['units'] if unit['unit_id'] == unit_id)
    directory = HERE / 'runs' / unit_id
    lease = json.loads((directory / 'status.json').read_text())
    if lease['status'] != 'RUNNING' or lease['controller_pid'] != os.getppid():
        raise PermissionError('No valid controller lease; direct or duplicate QM execution denied')
    # Imports below this point can only occur in an explicitly authorized unit.
    import numpy as np
    import qm_helpers as Q
    from pyscf import lib
    from pyscf.scf import hf
    lib.num_threads(4)
    lib.param.TMPDIR = str(directory / 'tmp')
    config = json.loads((HERE / 'inputs' / (unit_id + '.json')).read_text())
    if config['unit'] != spec or config['configuration'] != frozen['configuration']:
        raise RuntimeError('Per-unit input differs from frozen study')
    model, symbols = config['model'], config['model']['symbols']
    r0 = np.array(model['geometry_A'])
    original_kernel = hf.kernel
    counter = 0
    cpu_start = time.process_time()

    def event(data):
        with (directory / 'scf_calls.jsonl').open('a') as handle:
            handle.write(json.dumps({'UTC': now(), **data}) + '\n')
            handle.flush(); os.fsync(handle.fileno())

    def counted_kernel(*args, **kwargs):
        nonlocal counter
        counter += 1
        event({'event': 'SCF_BEGIN', 'call': counter})
        result = original_kernel(*args, **kwargs)
        event({'event': 'SCF_END', 'call': counter, 'converged': bool(result[0]), 'E_Eh': float(result[1])})
        return result

    hf.kernel = counted_kernel  # Count actual solves, including scanner calls.

    def save_orbitals(label, point):
        point.mol.stdout.flush()
        np.savez_compressed(directory / (label + '.npz'), C=point.mf.mo_coeff,
                            occ=point.mf.mo_occ, eps=point.mf.mo_energy,
                            dm=point.dm, E=point.e, geometry_A=point.coords)
        if not point.converged:
            raise ScientificFailure('SCF_NONCONVERGENCE', label)

    def scf(label, xyz, charge=0, dm=None, mom=None):
        point = Q.run_scf(symbols, xyz, charge, charge, charge == 0, dm0=dm,
                          log=directory / (label + '.out'), mom_occ=mom)
        save_orbitals(label, point)
        return point

    def archived_reference():
        from types import SimpleNamespace
        with np.load(ROOT / Path(model['source']).parent / 'r0_ref.npz') as data:
            points = []
            for prefix, charge in (('n', 0), ('c', 1)):
                mol = Q.build_mol(symbols, r0, charge, charge)
                points.append(Q.QMPoint(mol=mol, restricted=charge == 0, dm=data[prefix + '_dm'],
                    mf=SimpleNamespace(mo_coeff=data[prefix + '_C'], mo_occ=data[prefix + '_occ'],
                                       mo_energy=data[prefix + '_eps'])))
        return {'n': points[0], 'c': points[1], 'hole': Q.hole(*points)}

    def pack(label, neutral, cation, previous, n_label=None, c_label=None):
        current = {'n': neutral, 'c': cation, 'hole': Q.hole(neutral, cation)}
        state = {'neutral_converged': bool(neutral.converged), 'cation_converged': bool(cation.converged),
                 'S2_cation': Q.s2_of(cation), 'hole_from_homo': int(current['hole']['hole_from_homo']),
                 'neutral_occupied_overlap': min(Q.occupied_overlap(previous['n'], neutral)),
                 'cation_occupied_overlap': min(Q.occupied_overlap(previous['c'], cation)),
                 'hole_overlap': Q.hole_overlap(previous['n'], previous['hole'], neutral, current['hole'])}
        result = {'geometry_A': neutral.coords.tolist(), 'neutral_E_Eh': neutral.e,
                  'cation_E_Eh': cation.e, 'state': state}
        for kind, point_label in (('neutral', n_label or label + '_N'), ('cation', c_label or label + '_C')):
            path = directory / (point_label + '.out')
            result[kind + '_log'] = str(path.relative_to(ROOT))
            result[kind + '_sha256'] = sha(path)
        atomic_json(directory / (label + '_point.json'), result)
        return result, current

    def pair(label, xyz, previous, fresh=False):
        n = scf(label + '_N', xyz, dm=None if fresh else previous['n'].dm)
        c = scf(label + '_C', xyz, charge=1, dm=None if fresh else previous['c'].dm)
        return pack(label, n, c, previous)

    def stable(current):
        n, c = Q.stability(current['n']), Q.stability(current['c'])
        current['n'].mol.stdout.flush()
        current['c'].mol.stdout.flush()
        output = {'neutral_internal_stable': n['internal_stable'],
                  'neutral_external_stable': n['external_stable'],
                  'cation_internal_stable': c['internal_stable']}
        atomic_json(directory / 'stability.json', output)
        return output

    def optimize():
        from pyscf.geomopt import geometric_solver
        from geometric.optimize import Optimizer
        from geometric.step import calc_drms_dmax
        from optimizer_observer import observe
        prediction = config['prediction']
        constraints = directory / 'constraints.txt'
        constraints.write_text('$set\ndistance ' + prediction['atoms_1based'].replace(';', ' ') + ' '
                               + format(float(prediction['clamp_value_A']), '.16g') + '\n')
        mf = Q.make_mf(Q.build_mol(symbols, r0, 0, 0, log=directory / 'optimization.out'), True)
        mf.init_guess = 'atom' if spec['kind'] == 'replica' else 'minao'
        trajectory = []
        native_evaluate = Optimizer.evaluateStep

        def capture(optimizer):
            # Observe native convergence metrics before the native step decision;
            # do not replace the optimizer, projectors or convergence logic.
            trajectory.append(observe(optimizer, calc_drms_dmax, lib.param.BOHR))
            atomic_json(directory / 'optimization_trace.json', trajectory)
            return native_evaluate(optimizer)

        Optimizer.evaluateStep = capture
        native_callback_calls = []
        def callback(env):
            native_callback_calls.append({'energy_Eh': float(env['energy']),
                'gradient_Eh_bohr': np.asarray(env['gradients']).tolist(),
                'geometry_A': (np.asarray(env['coords']) * lib.param.BOHR).tolist()})
            atomic_json(directory / 'optimization_scf_points.json', native_callback_calls)
            if not env['g_scanner'].converged:
                raise ScientificFailure('SCF_NONCONVERGENCE', 'Neutral optimizer SCF did not converge')
        try:
            kw = {key.removesuffix('_Eh_bohr').removesuffix('_Eh').removesuffix('_A'): value
                  for key, value in config['criteria'].items() if key.startswith('convergence_')}
            converged, mol = geometric_solver.kernel(mf, maxsteps=80, assert_convergence=True,
                constraints=str(constraints), callback=callback, prefix=str(directory / 'geometric'), **kw)
        finally:
            Optimizer.evaluateStep = native_evaluate
        if not converged or not trajectory:
            raise ScientificFailure('CLAMP_NONCONVERGENCE', 'Optimizer did not converge within 80 steps')
        details = {key: value for key, value in trajectory[-1].items() if key != 'geometry_A'}
        details['converged'] = bool(converged)
        xyz = np.asarray(mol.atom_coords()) * lib.param.BOHR
        if np.max(np.abs(xyz - np.array(trajectory[-1]['geometry_A']))) > 1e-8:
            raise RuntimeError('Optimizer-return geometry differs from recorded convergence step')
        atomic_json(directory / 'optimization_final.json', details)
        return xyz, details

    record = {'unit_id': unit_id, 'configuration': frozen['configuration'], 'symbols': symbols,
              'points': {}, 'status': 'FAILED_TECHNICAL', 'input_sha256': sha(HERE / 'inputs' / (unit_id + '.json'))}
    try:
        ref = archived_reference()
        if spec['kind'] == 'reference':
            n = scf('reference_N', r0)
            nb = scf('reference_N_atom', r0, dm=n.mf.get_init_guess(n.mol, key='atom'))
            cats = {'minao': scf('reference_C_minao', r0, charge=1)}
            dm, _ = Q.koopmans_cation_guess(n, 0)
            cats['homo'] = scf('reference_C_homo', r0, charge=1, dm=dm)
            dm, mom = Q.koopmans_cation_guess(n, 1)
            cats['homo1'] = scf('reference_C_homo1', r0, charge=1, dm=dm, mom=mom)
            search = {key: {'energy_Eh': point.e, 'S2': Q.s2_of(point),
                            'hole_from_homo': int(Q.hole(n, point)['hole_from_homo']),
                            'converged': bool(point.converged)} for key, point in cats.items()}
            atomic_json(directory / 'reference_state_search.json', search)
            admissible = [key for key in cats if search[key]['S2'] <= frozen['criteria']['SCF_S2_cation_max']]
            if not admissible:
                raise ScientificFailure('STATE_FAIL', 'No spin-admissible cation reference')
            chosen = min(admissible, key=lambda key: cats[key].e)
            alternate = [cats[key].e for key in admissible if search[key]['hole_from_homo'] != search[chosen]['hole_from_homo']]
            same = [cats[key].e for key in admissible if search[key]['hole_from_homo'] == search[chosen]['hole_from_homo']]
            if not alternate or len(same) < 2:
                raise ScientificFailure('STATE_FAIL', 'Missing distinct-hole reference or independent same-root check')
            endpoint, current = pack('endpoint', n, cats[chosen], ref, 'reference_N', 'reference_C_' + chosen)
            record['points']['endpoint'] = endpoint
            record.update({'stability': stable(current),
                'cation_state_gap_eV': (min(alternate) - cats[chosen].e) * Q.EV,
                'neutral_repeat_energy_difference_Eh': nb.e - n.e,
                'cation_same_root_energy_difference_Eh': max(same) - min(same)})
        else:
            xyz, record['optimization'] = optimize()
            half, previous = pair('half', (r0 + xyz) / 2, ref)
            record['points']['half'] = half
            endpoint, current = pair('endpoint', xyz, previous)
            record['points']['endpoint'] = endpoint
            fresh, _ = pair('fresh', xyz, current, fresh=True)
            record['points']['fresh'] = fresh
            record['stability'] = stable(current)
        record['status'] = 'DONE'
    except ScientificFailure as exc:
        record.update({'status': exc.status, 'error': str(exc)})
    except Exception as exc:
        traceback.print_exc()
        record.update({'status': 'FAILED_TECHNICAL', 'error': f'{type(exc).__name__}: {exc}'})
    finally:
        # Stability or diagnostics may append to a log after its point checkpoint.
        # Seal the final log bytes, without editing any scientific log contents.
        for label, point in record['points'].items():
            for kind in ('neutral', 'cation'):
                point[kind + '_sha256'] = sha(ROOT / point[kind + '_log'])
            atomic_json(directory / (label + '_point.json'), point)
        record.update({'n_scf': counter, 'actual_process_cpu_s': time.process_time() - cpu_start,
                       'worker_completed_UTC': now()})
        atomic_json(directory / 'worker_record.json', record)
        hf.kernel = original_kernel


if __name__ == '__main__':
    main()
