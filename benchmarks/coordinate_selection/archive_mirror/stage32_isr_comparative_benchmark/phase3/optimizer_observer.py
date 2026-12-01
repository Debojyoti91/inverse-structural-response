"""Observe geomeTRIC's native projected convergence metrics without rounding."""


def observe(optimizer, displacement_function, bohr_to_angstrom):
    grms, gmax = optimizer.calcGradNorm()
    drms, dmax = displacement_function(optimizer.X, optimizer.Xprev)
    return {'steps': int(optimizer.Iteration),
            'convergence_energy_Eh': abs(float(optimizer.E - optimizer.Eprev)),
            'convergence_grms_Eh_bohr': float(grms), 'convergence_gmax_Eh_bohr': float(gmax),
            'convergence_drms_A': float(drms), 'convergence_dmax_A': float(dmax),
            'geometry_A': (optimizer.X.reshape(-1, 3) * bohr_to_angstrom).tolist()}
