#!/usr/bin/env python3
"""Self-contained SymPy verification for the SR-mGGA candidate (a=b_d, kappa=1).

Run: python3 round1_sr_mgga/verify_r1_sr_mgga.py
Checks:
  1. 1D and 3D Thomas-Fermi constants.
  2. Second-order gradient expansion (1D -vW/3; 3D +vW/9 + total Laplacian).
  3. Full large-gradient von Weizsaecker limit.
  4. Levy-Perdew uniform scaling in 1D and 3D.
  5. Exact Euler-Lagrange derivative for the 1D final a=4 member, compact and
     closed Pauli-potential forms.
  6. Exact Euler-Lagrange derivative for the 3D final member in Cartesian form.
  7. Explicit smooth integrable counterexample to global v_P >= 0 and Gaussian
     tail asymptotics.
All assertions are exact symbolic identities in SymPy.
"""
import sympy as sp

print("SR-mGGA SymPy verification")

# ---------------------------------------------------------------------------
# 1. TF constants
k = sp.symbols("k", positive=True)
rho = sp.symbols("rho", positive=True)
kF1 = sp.pi*rho/2
tau1 = sp.simplify(2*sp.integrate(k**2/2, (k, -kF1, kF1))/(2*sp.pi))
C1 = sp.pi**2/24
assert sp.simplify(tau1 - C1*rho**3) == 0
kF3 = (3*sp.pi**2*rho)**sp.Rational(1,3)
tau3 = sp.simplify(2*sp.integrate(4*sp.pi*k**2*k**2/2, (k, 0, kF3))/(2*sp.pi)**3)
C3 = sp.Rational(3,10)*(3*sp.pi**2)**sp.Rational(2,3)
assert sp.simplify(tau3 - C3*rho**sp.Rational(5,3)) == 0
print("[1] TF constants: C1 =", C1, ", C3 =", C3, "PASS")

# ---------------------------------------------------------------------------
# 2/3. Reduced variables, GEA2 and vW limit
u = sp.symbols("u", real=True)       # 1D derivative rho_x
h = sp.symbols("h", real=True)       # rho_xx or Laplacian
p = sp.symbols("p", nonnegative=True)
q = sp.symbols("q", real=True)

# General final family F = D p + 1/(1+b p) + A q/(1+p)
params = {
    1: dict(C=C1, c=sp.pi/2, gam=sp.Integer(3), A=sp.Integer(0),
            B=sp.Integer(-1), D=sp.Integer(3), b=sp.Integer(4)),
    3: dict(C=C3, c=(3*sp.pi**2)**sp.Rational(1,3), gam=sp.Rational(5,3),
            A=sp.Rational(20,9), B=sp.Rational(5,27), D=sp.Rational(5,3),
            b=sp.Rational(40,27)),
}
for d, z in params.items():
    C, c, gam = z["C"], z["c"], z["gam"]
    F = z["D"]*p + 1/(1+z["b"]*p) + z["A"]*q/(1+p)
    F0 = sp.series(F.subs(q, 0), p, 0, 2).removeO().expand()
    assert sp.simplify(F0 - (1 + z["B"]*p)) == 0
    # coefficient of |grad rho|^2/rho and |grad rho|^2/(8 rho)
    coeff_grad = sp.simplify(z["B"]*C/(4*c**2))
    coeff_vw = sp.simplify(coeff_grad*8)
    expected_vw = sp.Rational(-1,3) if d == 1 else sp.Rational(1,9)
    assert coeff_vw == expected_vw
    # large-p limit: leading term D p gives vW density
    assert sp.simplify(z["D"]*C/(4*c**2) - sp.Rational(1,8)) == 0
    if d == 3:
        # Laplacian coefficient C*A/(4 c^2) = 1/6 (total divergence at GEA2)
        assert sp.simplify(z["A"]*C/(4*c**2) - sp.Rational(1,6)) == 0
    print(f"[2] d={d}: GEA2 coefficient = {expected_vw} T_vW; large-p -> vW PASS")

# ---------------------------------------------------------------------------
# 4. Levy-Perdew scaling
lam, y = sp.symbols("lambda y", positive=True)
Rf = sp.Function("R")
for d, z in params.items():
    rr = lam**d*Rf(y)
    gx = lam**(d+1)*sp.diff(Rf(y), y)
    hh = lam**(d+2)*sp.diff(Rf(y), y, 2)
    p0 = sp.diff(Rf(y), y)**2/(4*z["c"]**2*Rf(y)**(z["gam"]+1))
    q0 = sp.diff(Rf(y), y, 2)/(4*z["c"]**2*Rf(y)**z["gam"])
    ps = gx**2/(4*z["c"]**2*rr**(z["gam"]+1))
    qs = hh/(4*z["c"]**2*rr**z["gam"])
    assert sp.simplify(ps - p0) == 0
    assert sp.simplify(qs - q0) == 0
    assert sp.simplify(d*z["gam"] - d - 2) == 0
    print(f"[3] d={d}: p,q invariant; integrand scales lambda^(d+2), measure lambda^-d -> T=lambda^2 T PASS")

# ---------------------------------------------------------------------------
# 5. 1D exact Euler-Lagrange derivative, final a=4
x = sp.symbols("x", real=True)
r = sp.Function("rho")(x)
rx, rxx = sp.diff(r, x), sp.diff(r, x, 2)
p1 = rx**2/(sp.pi**2*r**4)
F1 = 3*p1 + 1/(1+4*p1)
tau1 = C1*r**3*F1
v_direct = sp.simplify(sp.diff(tau1, r) - sp.diff(sp.diff(tau1, rx), x))
v_vw = rx**2/(8*r**2) - rxx/(4*r)
v_vw_check = sp.simplify(sp.diff(rx**2/(8*r), r) - sp.diff(sp.diff(rx**2/(8*r), rx), x))
assert sp.simplify(v_vw - v_vw_check) == 0

# compact operator: v = vTF + vVW - S4/6
R4 = 1/(1+4*p1)
S4 = (rx**2/r**2)*(12*p1 - 1)*R4**2 - sp.diff(2*rx*R4**2/r, x)
v_compact = sp.pi**2*r**2/8 + v_vw - S4/6
assert sp.simplify(sp.expand(v_direct - v_compact)) == 0

# closed Pauli potential
B = (3*sp.pi**4*r**8 + 8*sp.pi**2*r**5*rxx + 32*sp.pi**2*r**4*rx**2
     - 96*r*rx**2*rxx + 336*rx**4)
vp_closed = sp.pi**4*r**6*B/(24*(sp.pi**2*r**4 + 4*rx**2)**3)
assert sp.simplify(sp.expand((v_direct - v_vw) - vp_closed)) == 0

# equivalent normalized form, z = pi rho^2/(2 rho_x), w = rho rho_xx/rho_x^2
z_sym, w_sym = sp.symbols("z w", real=True)
vp_norm = (sp.pi**2*r**2*z_sym**2/(24*(1+z_sym**2)**3)
           * (3*z_sym**4 + 8*z_sym**2 + 21 + 2*w_sym*(z_sym**2 - 3)))
vp_norm_sub = sp.simplify(vp_norm.subs({z_sym: sp.pi*r**2/(2*rx),
                                       w_sym: r*rxx/rx**2}))
assert sp.simplify(sp.expand(vp_norm_sub - vp_closed)) == 0

# Gaussian tail asymptotic: rho = A exp(-x^2), a=4
Aamp = sp.symbols("Aamp", positive=True)
rhoG = Aamp*sp.exp(-x**2)
vpG = (vp_closed.subs({r: rhoG, rx: sp.diff(rhoG, x),
                       rxx: sp.diff(rhoG, x, 2)}))
lead = sp.limit(vpG/(rhoG**4/x**2), x, sp.oo)
assert sp.simplify(lead - 5*sp.pi**4/128) == 0
print("[4] 1D Euler-Lagrange, compact derivative, closed vP and normalized vP: PASS")
print("    Gaussian tail vP ~ (5*pi^4/128) rho^4/x^2 > 0 PASS")

# Explicit smooth positive integrable counterexample to global v_P >= 0
rho_bad = sp.exp(x + sp.Rational(99,2)*x**2 - x**4)
vp_bad = vp_closed.subs({r: rho_bad, rx: sp.diff(rho_bad, x),
                         rxx: sp.diff(rho_bad, x, 2)})
vp_bad0 = sp.simplify(vp_bad.subs(x, 0))
expected_bad0 = sp.pi**4*(-9264 + 3*sp.pi**4 + 832*sp.pi**2)/(24*(4 + sp.pi**2)**3)
assert sp.simplify(vp_bad0 - expected_bad0) == 0
assert sp.N(vp_bad0, 30) < 0
print("[5] Smooth positive integrable counterexample rho=exp(x+99x^2/2-x^4):")
print("    vP(0) =", sp.N(vp_bad0, 15), "< 0 PASS")

# ---------------------------------------------------------------------------
# 6. 3D Cartesian Euler-Lagrange derivative
X, Y, Z = sp.symbols("X Y Z", real=True)
coords = (X, Y, Z)
R3 = sp.Function("R")(X, Y, Z)
rr, gx, gy, gz, hh = sp.symbols("rr gx gy gz hh", real=True)
z3 = params[3]
C, c, gam, aa = z3["C"], z3["c"], z3["gam"], z3["b"]
p_sym = (gx**2 + gy**2 + gz**2)/(4*c**2*rr**(gam+1))
q_sym = hh/(4*c**2*rr**gam)
F_sym = sp.Rational(5,3)*p_sym + 1/(1+aa*p_sym) + sp.Rational(20,9)*q_sym/(1+p_sym)
tau_sym = C*rr**gam*F_sym

G_fields = (gx, gy, gz)
g = sp.Matrix([sp.diff(R3, ci) for ci in coords])
h3 = sum(sp.diff(R3, ci, 2) for ci in coords)
field_subs = {rr: R3, gx: g[0], gy: g[1], gz: g[2], hh: h3}
# Take partials in independent jet variables first, then substitute the fields
# and only afterwards take the total divergence/Laplacian.
EL_R = sp.diff(tau_sym, rr).subs(field_subs)
EL_G = [sp.diff(tau_sym, G_fields[i]).subs(field_subs) for i in range(3)]
EL_H = sp.diff(tau_sym, hh).subs(field_subs)
EL_direct = sp.expand(EL_R
                      - sum(sp.diff(EL_G[i], coords[i]) for i in range(3))
                      + sum(sp.diff(EL_H, coords[i], 2) for i in range(3)))

# compact 3D expression
p3 = g.dot(g)/(4*c**2*R3**(gam+1))
Rk = 1/(1+p3)
Ra = 1/(1+aa*p3)
vTF = gam*C*R3**(gam-1)
vVW = g.dot(g)/(8*R3**2) - h3/(4*R3)
Jk = ((gam+1)*p3*h3*Rk**2/R3
      + sum(sp.diff(2*h3*Rk**2*g[i]/(4*c**2*R3**(gam+1)), coords[i]) for i in range(3))
      + sum(sp.diff(sp.diff(Rk, coords[i]), coords[i]) for i in range(3)))
Sa = (g.dot(g)/R3**2)*(gam*aa*p3 - 1)*Ra**2 \
     - sum(sp.diff(2*g[i]*Ra**2/R3, coords[i]) for i in range(3))
v_compact3 = vTF + vVW + sp.Rational(1,6)*Jk - sp.Rational(1,9)*Sa

# Replace independent spatial-derivative jets by symbols and clear denominators.
diff3 = EL_direct - v_compact3
deriv_atoms = set()
for expr in (EL_direct, v_compact3):
    for atom in sp.preorder_traversal(expr):
        if isinstance(atom, sp.Derivative):
            deriv_atoms.add(atom)
jet_map = {R3: sp.Symbol("r0")}
for d in deriv_atoms:
    counts = [d.variables.count(ci) for ci in coords]
    jet_map[d] = sp.Symbol("d" + "".join(str(q) for q in counts))
jet_diff = sp.expand(diff3.xreplace(jet_map))
num3, den3 = sp.fraction(sp.together(jet_diff))
assert sp.expand(num3) == 0 and den3 != 0
print("[6] 3D Cartesian Euler-Lagrange derivative matches compact TF+vW+J/S operator: PASS")
print("ALL SR-mGGA SYMBOLIC CHECKS PASSED")
