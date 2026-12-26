#!/usr/bin/env python3
"""Independent read-only 48^3 vacuum-grid Helmholtz solver check."""
import json
import sys
import time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import verifier.operators as op

data = np.load(ROOT / 'reference_data_blps/Al4_cluster_box.npz')
rho = np.maximum(np.asarray(data['rho'], dtype=float), 0.0)
grid = {'shape': rho.shape, 'spacing': (0.375, 0.375, 0.375),
        'cell': (18.0, 18.0, 18.0), 'periodic': True}
CF = (3.0*np.pi**2)**(2.0/3.0)
delta = np.sqrt(116.0/135.0)
a1 = 4.0/(4.0/3.0 + delta)
active = rho > 0.0
safe = np.where(active, rho, 1.0)
ell2 = np.where(active, 1.0/(a1*CF*safe**(2.0/3.0)), 0.0)
assert op._load_helmholtz_c_lib() is not None

# Warm up dynamic loader, then compare the C99 path with the exact Python fallback.
op.grid3d_helmholtz_solve(rho, ell2, grid, tol=1e-11, maxiter=3000)
c_times, py_times = [], []
for _ in range(7):
    t = time.perf_counter()
    uc = op.grid3d_helmholtz_solve(rho, ell2, grid, tol=1e-11, maxiter=3000)
    c_times.append(time.perf_counter()-t)
for _ in range(3):
    t = time.perf_counter()
    up = op._grid3d_helmholtz_solve_python(rho, ell2, (0.375,)*3, True, 1e-11, 3000)
    py_times.append(time.perf_counter()-t)
rel = np.linalg.norm(uc-up)/np.linalg.norm(uc)

# Rebuild the public finite-volume coefficients and test adjoint symmetry directly.
hx = hy = hz = 0.375
cx = np.zeros_like(ell2); cy = np.zeros_like(ell2); cz = np.zeros_like(ell2)
cx[:-1] = 0.5*(ell2[:-1]+ell2[1:])/hx**2; cx[-1] = 0.5*(ell2[-1]+ell2[0])/hx**2
cy[:,:-1,:] = 0.5*(ell2[:,:-1,:]+ell2[:,1:,:])/hy**2; cy[:,-1,:] = 0.5*(ell2[:,-1,:]+ell2[:,0,:])/hy**2
cz[:,:,:-1] = 0.5*(ell2[:,:,:-1]+ell2[:,:,1:])/hz**2; cz[:,:,-1] = 0.5*(ell2[:,:,-1]+ell2[:,:,0])/hz**2
L0 = {'shape': rho.shape, 'periodic': True, 'mass': None, 'cx': cx, 'cy': cy, 'cz': cz, 'cho': None}
rng = np.random.default_rng(1729)
x = rng.standard_normal(rho.shape); y = rng.standard_normal(rho.shape)
Ax = op._py_fv_apply(L0, x); Ay = op._py_fv_apply(L0, y)
left = float(np.sum(x*Ay)); right = float(np.sum(Ax*y))
symmetry = abs(left-right)/max(abs(left)+abs(right), 1.0)
# Residual against the same finite-volume operator.
residual = np.linalg.norm(op._py_fv_apply(L0, uc)-rho)/np.linalg.norm(rho)
result = {
    'system': 'Al4_cluster_box', 'grid_shape': list(rho.shape), 'box_bohr': 18.0,
    'tolerance': 1e-11, 'c99_times_s': c_times, 'python_fallback_times_s': py_times,
    'c99_median_s': float(np.median(c_times)),
    'python_fallback_median_s': float(np.median(py_times)),
    'median_speedup_python_over_c99': float(np.median(py_times)/np.median(c_times)),
    'c99_vs_python_relative_L2': float(rel),
    'finite_volume_symmetry_relative_error': symmetry,
    'c99_finite_volume_residual_relative_L2': float(residual),
    'rhs_formula': 'frozen Al4 BLPS rho',
    'ell2_formula': '1/(a1*CF*rho^(2/3)) where rho>0, else zero; a1=4/(4/3+sqrt(116/135))',
    'note': 'Timing is specific to this VM and this frozen 48^3 vacuum grid; not a scaling-law benchmark.'
}
out = ROOT/'manuscript_prb/checks/solver_check.json'
out.write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
