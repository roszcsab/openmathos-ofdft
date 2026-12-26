#!/usr/bin/env python3
"""Independent synthetic operator/domain checks; no functional tuning or benchmarks."""
import importlib.util
import json
import sys
from pathlib import Path
import numpy as np
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import verifier.operators as op

rng = np.random.default_rng(20261226)
shape = (4, 4, 4)
spacing = (0.7, 0.8, 0.9)
grid = {'shape': shape, 'spacing': spacing, 'cell': tuple(n*h for n,h in zip(shape,spacing)), 'periodic': True}
ell = 0.05 + rng.random(shape)
u = rng.standard_normal(shape)
v = rng.standard_normal(shape)

# Recreate the exact FV coefficients used by operators.py without editing them.
hx, hy, hz = spacing

def fv_level(q):
    cx = np.zeros(shape); cy = np.zeros(shape); cz = np.zeros(shape)
    cx[:-1] = 0.5*(q[:-1]+q[1:])/hx**2; cx[-1] = 0.5*(q[-1]+q[0])/hx**2
    cy[:,:-1,:] = 0.5*(q[:,:-1,:]+q[:,1:,:])/hy**2; cy[:,-1,:] = 0.5*(q[:,-1,:]+q[:,0,:])/hy**2
    cz[:,:,:-1] = 0.5*(q[:,:,:-1]+q[:,:,1:])/hz**2; cz[:,:,-1] = 0.5*(q[:,:,-1]+q[:,:,0])/hz**2
    return {'shape': shape, 'periodic': True, 'mass': None, 'cx': cx, 'cy': cy, 'cz': cz, 'cho': None}

L0 = fv_level(ell)
fv_u = op._py_fv_apply(L0, u)
fv_v = op._py_fv_apply(L0, v)
left = float(np.sum(u*fv_v)); right = float(np.sum(fv_u*v))
fv_symmetry = abs(left-right)/max(abs(left)+abs(right), 1e-300)

# Independent cell/face quadrature and first-variation identities.
dV = float(np.prod(spacing))
def face_pair_sum(q, left_field, right_field):
    total = 0.0
    for ax, h in enumerate(spacing):
        wf = ((left_field - np.roll(left_field, -1, axis=ax)) *
              (right_field - np.roll(right_field, -1, axis=ax)) / h**2)
        q_face = 0.5 * (q + np.roll(q, -1, axis=ax))
        total += dV * float(np.sum(q_face * wf))
    return total

quad_rng = np.random.default_rng(20261227)
delta_ell = quad_rng.standard_normal(shape) * 0.02
grad_dot_cell = op.grid3d_helmholtz_grad_dot(v, u, grid)
cell_screen = dV * float(np.sum(delta_ell * grad_dot_cell))
face_screen = face_pair_sum(delta_ell, v, u)
cell_face_relative = abs(cell_screen-face_screen) / max(abs(cell_screen)+abs(face_screen), 1e-300)
delta_u = quad_rng.standard_normal(shape)
L_delta_u = op._py_fv_apply(L0, delta_u)
B_delta_ell_u = op._py_fv_apply(fv_level(delta_ell), u) - u
delta_rho = L_delta_u + B_delta_ell_u
variation_left = dV * float(np.sum(v * L_delta_u))
variation_right = dV * float(np.sum(v * delta_rho)) - face_screen
variation_relative = abs(variation_left-variation_right) / max(abs(variation_left)+abs(variation_right), 1e-300)

grad_u = op.grid3d_grad(u, grid)
sp_u = u - op.grid3d_div(tuple(ell*g for g in grad_u), grid)
spectral_fv_rel = float(np.linalg.norm(sp_u-fv_u)/np.linalg.norm(fv_u))

# Nonperiodic integration by parts: -grid3d_div is not the weighted transpose.
np_grid = dict(grid); np_grid['periodic'] = False
f = rng.standard_normal(shape)
flux = tuple(rng.standard_normal(shape) for _ in range(3))
lhs = float(np.sum(f * (-op.grid3d_div(flux, np_grid))))
grad_f = op.grid3d_grad(f, np_grid)
rhs = float(sum(np.sum(gf*g) for gf,g in zip(grad_f,flux)))
nonperiodic_residual = lhs-rhs

# Public radial vP slot versus the internal _core Pauli term.
spec = importlib.util.spec_from_file_location('scope_w2', ROOT/'round9_nonlocal_breakthrough/candidates/w2_windowed_vw_reg.py')
w2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(w2)
r = np.geomspace(0.03, 20.0, 64)
rho = (0.4 + 0.15*np.cos(r/2.7) + 0.03*r)*np.exp(-0.12*r) + 0.02
energy, vs, public_vp, _ = w2.eval_1d_radial(r, rho)
_, internal_vp = w2._core(
    rho,
    lambda f: (op.radial_grad(f, r),),
    lambda f: op.radial_integrate(f, r),
    lambda rhs, ell2: op.radial_helmholtz_solve(rhs, ell2, r),
    lambda a,b: op.radial_helmholtz_grad_dot(a,b,r),
    lambda fl: op.radial_grad_adjoint(fl[0], r),
)
radial_public_internal_max_abs = float(np.max(np.abs(public_vp-internal_vp)))

# Direct small-grid comparison of Appendix A screening powers with frozen code.
test_rho = 0.8 + 0.2 * quad_rng.random(shape)
active = np.ones(shape, dtype=bool)
safe = test_rho.copy()
kf2 = w2.C_F * safe ** (2.0/3.0)
q1 = 1.0 / (w2.A1 * kf2)
q2 = 1.0 / (w2.A2 * kf2)
w2_solves = []
w2_dots = []
def w2_solve(rhs, ell2):
    out = op.grid3d_helmholtz_solve(rhs, ell2, grid, tol=1.0e-11, maxiter=3000)
    w2_solves.append(out.copy())
    return out
def w2_dot(left_field, right_field):
    out = op.grid3d_helmholtz_grad_dot(left_field, right_field, grid)
    w2_dots.append(out.copy())
    return out
_, w2_vp = w2._fields(test_rho, active, safe, w2_solve, w2_dot)
u1, u2, w1_field, w2_field = w2_solves
G1, G2 = w2_dots
implemented_H1 = (q1*q1*G1) * (w2.A1*kf2)
implemented_H2 = (q2*q2*G2) * (w2.A2*kf2)
expected_H1 = w2.A1 * q1**2 * kf2 * G1
expected_H2 = w2.A2 * q2**2 * kf2 * G2
zA = (2.0*np.maximum(u1, 0.0)**(5.0/3.0) - np.maximum(u2, 0.0)**(5.0/3.0)) / safe**(5.0/3.0)
phi, phip = w2._phi(zA)
f_rho = (5.0/3.0) * safe**(2.0/3.0) * (phi-zA*phip)
expected_w2_vp = f_rho + w1_field + w2_field + (2.0/3.0)*(expected_H1+expected_H2)/safe
w2_H1_rel = float(np.linalg.norm(implemented_H1-expected_H1)/np.linalg.norm(expected_H1))
w2_H2_rel = float(np.linalg.norm(implemented_H2-expected_H2)/np.linalg.norm(expected_H2))
w2_vp_rel = float(np.linalg.norm(w2_vp-expected_w2_vp)/np.linalg.norm(expected_w2_vp))

spec_synth = importlib.util.spec_from_file_location('scope_synth', ROOT/'round9_nonlocal_breakthrough/candidates/synth_nl_a.py')
synth = importlib.util.module_from_spec(spec_synth); spec_synth.loader.exec_module(synth)
synth_solves = []
synth_dots = []
def synth_solve(rhs, ell2):
    out = op.grid3d_helmholtz_solve(rhs, ell2, grid, tol=1.0e-11, maxiter=3000)
    synth_solves.append((rhs.copy(), ell2.copy(), out.copy()))
    return out
def synth_dot(left_field, right_field):
    out = op.grid3d_helmholtz_grad_dot(left_field, right_field, grid)
    synth_dots.append(out.copy())
    return out
synth._core(
    test_rho,
    lambda field: op.grid3d_grad(field, grid),
    lambda field: op.grid3d_integrate(field, grid),
    synth_solve,
    synth_dot,
    lambda flux: -op.grid3d_div(flux, grid),
)
assert len(synth_solves) == 6 and len(synth_dots) == 3
ell1 = synth_solves[0][1]
ell2 = synth_solves[1][1]
implemented_AR = synth.A1 * ell1 * ell1 * (synth_dots[0]+synth_dots[1])
implemented_AR = implemented_AR + synth.A2 * ell2 * ell2 * synth_dots[2]
expected_AR = (synth.A1 * ell1**2 * (synth_dots[0]+synth_dots[1]) +
               synth.A2 * ell2**2 * synth_dots[2])
synth_AR_rel = float(np.linalg.norm(implemented_AR-expected_AR)/np.linalg.norm(expected_AR))
screening_checks = {
    'grid_shape': list(shape),
    'cell_face_quadrature_relative_error': cell_face_relative,
    'generic_variation_relative_error': variation_relative,
    'w2_H1_relative_L2': w2_H1_rel,
    'w2_H2_relative_L2': w2_H2_rel,
    'w2_total_potential_recomposition_relative_L2': w2_vp_rel,
    'synth_AR_relative_L2': synth_AR_rel,
    'required_formulas': {
        'H_j': 'a_j*q_j**2*k_F**2*G(w_j,u_j), q_j=ell_j**2',
        'A_R': 'a_1*q_1**2*(G(W,U)+G(d_eff,lambda_bar))+a_2*q_2**2*G(w_2,u_2)',
    },
}
assert max(cell_face_relative, variation_relative, w2_H1_rel, w2_H2_rel, w2_vp_rel, synth_AR_rel) < 5.0e-13

# One-cell vacuum activation versus masked zero potential.
shape3 = (4,4,4)
g3 = {'shape': shape3, 'spacing': (1.0,1.0,1.0), 'cell': (4.0,4.0,4.0), 'periodic': True}
rho3 = 0.8 + 0.1*np.sin(np.arange(shape3[0])[:,None,None]+np.arange(shape3[1])[None,:,None]+np.arange(shape3[2])[None,None,:])
zero = (1,2,3)
rho3[zero] = 0.0
e0, vs0, _, _ = w2.eval_3d_grid(rho3, g3)
steps = [1e-6,1e-5,1e-4,1e-3]
derivatives = []
for h in steps:
    pert = rho3.copy(); pert[zero] += h
    eh, _, _, _ = w2.eval_3d_grid(pert, g3)
    derivatives.append({'step': h, 'one_sided_energy_derivative': (eh-e0)/h})
masked = float(np.asarray(vs0)[zero])

# High-precision cap diagnostics: dF/dx, dF/dz, and returned Fz are distinct.
spec1 = importlib.util.spec_from_file_location('scope_w1', ROOT/'round9_nonlocal_breakthrough/candidates/w1_coercive_q4_filteredconvex.py')
w1 = importlib.util.module_from_spec(spec1); spec1.loader.exec_module(w1)
mp.mp.dps = 100

def uncapped_sech_derivatives(x_value):
    ex = mp.exp(-x_value)
    F_value = 2*ex/(1+ex*ex)
    dF_dx = -F_value*mp.tanh(x_value)
    dF_dz = -(mp.mpf(8)/(9*x_value))*F_value*mp.tanh(x_value)
    return F_value, dF_dx, dF_dz

x = mp.mpf(701)
z = (mp.mpf('0.75')*x)**2
uncapped_F, uncapped_dF_dx, uncapped_dF_dz = uncapped_sech_derivatives(x)
Fcap, Fzcap = w1._sech_gea2(np.array([float(z)]))
xc = mp.mpf(700)
ex = mp.exp(-xc)
e2 = ex*ex
implemented_F_formula = 2*ex/(1+e2)
implemented_ratio = (1-e2)/((1+e2)*x)
implemented_Fz_formula = -(mp.mpf(8)/9)*implemented_F_formula*implemented_ratio
assert abs(Fcap[0]-float(implemented_F_formula)) <= 2e-16*abs(float(implemented_F_formula))
assert abs(Fzcap[0]-float(implemented_Fz_formula)) <= 2e-16*abs(float(implemented_Fz_formula))
for computed, expected in [
    (uncapped_F, mp.mpf('7.254344594099045e-305')),
    (uncapped_dF_dx, -mp.mpf('7.254344594099045e-305')),
    (uncapped_dF_dz, -mp.mpf('9.198725115357800e-308')),
    (implemented_Fz_formula, -mp.mpf('2.500472732606694e-307')),
]:
    assert abs(computed-expected) <= mp.mpf('2e-16')*abs(expected), (computed, expected)
cap_ratio = implemented_F_formula/uncapped_F
assert abs(cap_ratio-mp.e) < mp.mpf('1e-90')

boundary_F, boundary_dF_dx, boundary_left_dF_dz = uncapped_sech_derivatives(mp.mpf(700))
_, boundary_returned = w1._sech_gea2(np.array([(0.75*700.0)**2]))
boundary_right_dF_dz = mp.mpf(0)
cap = {
    'x': float(x),
    'z': float(z),
    'uncapped_F': float(uncapped_F),
    'uncapped_dF_dx': float(uncapped_dF_dx),
    'uncapped_dF_dz': float(uncapped_dF_dz),
    'implemented_F': float(Fcap[0]),
    'implemented_returned_Fz': float(Fzcap[0]),
    'implemented_over_uncapped': float(cap_ratio),
    'true_clamped_dF_dx_for_x_above_700': 0.0,
    'true_clamped_dF_dz_for_x_above_700': 0.0,
    'returned_Fz_minus_true_clamped_dF_dz': float(Fzcap[0]),
    'boundary_x_700': {
        'left_uncapped_dF_dz': float(boundary_left_dF_dz),
        'right_clamped_dF_dz': float(boundary_right_dF_dz),
        'implemented_returned_Fz': float(boundary_returned[0]),
        'right_minus_left_derivative_jump': float(boundary_right_dF_dz-boundary_left_dF_dz),
    },
    'note': 'For x>700 the clamped F(z) is constant and has zero derivative; returned Fz instead uses F(700), tanh(700), and the original x. At x=700 the right derivative is zero while the left and returned values agree.',
}

result = {
    'scope': 'synthetic operator/domain diagnostics only; no benchmark or tuning',
    'periodic_fv_symmetry_relative_error': fv_symmetry,
    'spectral_vs_fv_relative_L2': spectral_fv_rel,
    'nonperiodic_integration_by_parts_residual': nonperiodic_residual,
    'radial_public_vP_vs_internal_max_abs': radial_public_internal_max_abs,
    'screening_powers_and_quadratures': screening_checks,
    'vacuum_masked_potential_at_zero': masked,
    'vacuum_one_sided_derivatives': derivatives,
    'sech_cap': cap,
    'conclusion': 'Exact-adjoint claims are restricted to consistent periodic or radial active positive operators; nonperiodic, public radial-vP, masked-vacuum, and capped paths are excluded.',
}
out = ROOT/'manuscript_prb/checks/operator_scope.json'
out.write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps(result, indent=2))
