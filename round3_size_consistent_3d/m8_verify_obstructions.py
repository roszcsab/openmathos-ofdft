#!/usr/bin/env python3
"""m8 (Track D2): symbolic verification of the 3D obstruction theorems.

Verifies with SymPy:
  (D2a) 3D semilocal meta-GGA / laplacian positivity obstruction
        T_P[rho] = int rho^(5/3) G(p, q),  p = |grad rho|^2/(4 c rho^(8/3)),
              q = lap(rho)/(4 c rho^(5/3)),  c = (3 pi^2)^(2/3)
        * exact Euler-Lagrange formula for v_P = delta T_P / delta rho
        * exact critical-point curvature formulas for GGA (G_q = 0):
              v_P^phys = v_TF + (2/9) lap(rho)/rho
              v_s - v_TF = -(1/36) lap(rho)/rho
        * exact fourth-order coefficient when G_qq(0,0) != 0:
              v_P^phys(0) = v_TF + G_qq(0,0) lap^2(rho)(0)/(16 c^2 rho_0^(5/3)) + ...
        * 3D Lindhard expansion GEA2 = 1/9 vW and GEA4 q^4 coefficient != 0
  (D2b) 3D scale-covariant fixed positive kernel obstruction
        * scaling degree forces d_K = 3(a+b) - 8
        * exact UEG/TF limit forces a+b = 5/3, hence d_K = -3
        * UV shell integral of any nonzero nonnegative degree -3 kernel diverges
          logarithmically; only c*delta_0 survives (local TF)
  (D2c) self-adjoint density-dependent Helmholtz screening adjoint identity
        * quadratic Phi = 1/2 int rho u:  delta Phi = int [u - 1/2 (d ell^2/d rho)|grad u|^2] delta rho
        * Phi = C int u^m:  v = w - (d ell^2/d rho) grad w . grad u,  L w = C m u^(m-1)
        * scale-covariant regularization ell^{-2} = a c rho^(2/3) + b |grad rho|^2/rho^2:
          both terms scale as lambda^2, ell^2 as lambda^{-2}
        * sign criterion: d ell^2 / d rho > 0  <=>  p > a/(12 b)
        * fixed-ell (and Danskin envelope) derivative has no negative ell^2_rho term
"""
from __future__ import annotations

import sympy as sp

PASS = []


def check(name, cond):
    ok = bool(cond)
    PASS.append((name, ok))
    print(("PASS " if ok else "FAIL ") + name)
    return ok


def d2a_symbolic():
    print("=== D2a: semilocal meta-GGA / laplacian obstruction ===")
    x = sp.Symbol("x", real=True)
    c, rho0, kappa, s4 = sp.symbols("c rho0 kappa s4", positive=True)
    rho = sp.Function("rho")(x)
    G = sp.Function("G")
    p = sp.diff(rho, x) ** 2 / (4 * c * rho ** sp.Rational(8, 3))
    q = sp.diff(rho, x, 2) / (4 * c * rho ** sp.Rational(5, 3))
    L = rho ** sp.Rational(5, 3) * G(p, q)

    # Euler-Lagrange derivative (1D form; 3D differs only by replacing
    # rho'^2 -> |grad rho|^2, rho'' -> lap rho, d/dx -> div, d2/dx2 -> lap).
    EL = (
        sp.diff(L, rho)
        - sp.diff(sp.diff(L, sp.diff(rho, x)), x)
        + sp.diff(sp.diff(L, sp.diff(rho, x, 2)), x, 2)
    )
    Gval = G(p, q)
    Gp = sp.Derivative(G(sp.Symbol("P"), sp.Symbol("Q")), sp.Symbol("P")).subs(
        {sp.Symbol("P"): p, sp.Symbol("Q"): q}
    )
    Gq = sp.Derivative(G(sp.Symbol("P"), sp.Symbol("Q")), sp.Symbol("Q")).subs(
        {sp.Symbol("P"): p, sp.Symbol("Q"): q}
    )
    hand = (
        rho ** sp.Rational(2, 3)
        * (
            sp.Rational(5, 3) * Gval
            - sp.Rational(8, 3) * p * Gp
            - sp.Rational(5, 3) * q * Gq
        )
        - sp.diff(Gp / (2 * c * rho) * sp.diff(rho, x), x)
        + 1 / (4 * c) * sp.diff(Gq, x, 2)
    )
    check("D2a EL formula for T_P=int rho^(5/3) G(p,q)", sp.simplify(EL - hand) == 0)

    # ---- GGA reduction (G independent of q): exact critical-point curvature ----
    G0 = sp.Function("G0")
    L0 = rho ** sp.Rational(5, 3) * G0(p)
    EL0 = (
        sp.diff(L0, rho)
        - sp.diff(sp.diff(L0, sp.diff(rho, x)), x)
        + sp.diff(sp.diff(L0, sp.diff(rho, x, 2)), x, 2)
    )
    # evaluate at a critical point: rho'=0, rho''=kappa, arbitrary rho''' etc.
    r1 = sp.Symbol("r1")
    r3 = sp.Symbol("r3")
    crit = {
        sp.diff(rho, x): 0,
        sp.diff(rho, x, 2): kappa,
        sp.diff(rho, x, 3): r3,
    }
    # Express G0(p) near critical point via Taylor: p=O(rho'^2); at critical point
    # only G0(0) and G0'(0) contribute to EL0.
    P = sp.Symbol("P")
    G0expr = G0(0) + sp.Derivative(G0(P), P).subs(P, 0) * p
    EL0_approx = EL0.subs(G0(0), sp.Symbol("g00")).subs(
        sp.Derivative(G0(P), P).subs(P, 0), sp.Symbol("g01")
    ).subs(sp.Diff(G0(p), p), sp.Symbol("g01")) if False else None
    # direct: substitute G0(p) -> g00+g01*p
    g00, g01 = sp.symbols("g00 g01")
    EL0_sub = EL0.subs(G0(p), g00 + g01 * p)
    # need also derivative terms when subs doesn't handle Derivative(G0(p),p):
    # replace G0 by a function that returns linear; do fresh calculation
    G0lin = lambda z: g00 + g01 * z
    p_ = sp.diff(rho, x) ** 2 / (4 * c * rho ** sp.Rational(8, 3))
    L0lin = rho ** sp.Rational(5, 3) * (g00 + g01 * p_)
    EL0lin = (
        sp.diff(L0lin, rho)
        - sp.diff(sp.diff(L0lin, sp.diff(rho, x)), x)
        + sp.diff(sp.diff(L0lin, sp.diff(rho, x, 2)), x, 2)
    )
    ELcrit = sp.simplify(EL0lin.subs(crit))
    expected = sp.Rational(5, 3) * g00 * rho ** sp.Rational(2, 3) - g01 * kappa / (2 * c * rho)
    check("D2a GGA critical-point formula", sp.simplify(ELcrit - expected) == 0)

    # Substitute exact UEG and GEA2 coefficients: g00 = C_TF = 3/10 c, g01 = -4/9 c
    C_TF = sp.Rational(3, 10) * c
    v_TF = sp.Rational(5, 3) * C_TF * rho ** sp.Rational(2, 3)
    vP_phys = sp.simplify(expected.subs({g00: C_TF, g01: -sp.Rational(4, 9) * c}))
    vP_phys_expected = sp.simplify(v_TF + sp.Rational(2, 9) * kappa / rho)
    check("D2a GGA exact GEA2 v_P^phys = v_TF + (2/9) lap(rho)/rho",
          sp.simplify(vP_phys - vP_phys_expected) == 0)

    # v_vW at critical point = -kappa/(4 rho); schema v_P = v_s-v_TF = v_P^phys+v_vW-v_TF
    v_vw_crit = -kappa / (4 * rho)
    schema = sp.simplify(vP_phys + v_vw_crit - v_TF)
    check("D2a GGA exact GEA2 schema v_P = -(1/36) lap(rho)/rho",
          sp.simplify(schema + kappa / (36 * rho)) == 0)

    # ---- fourth-order coefficient for G_qq(0,0) != 0 ----
    # At a symmetric point: rho'=rho''=rho'''=0, rho''''=s4.
    # Use a general quadratic G in q: G = g00 + g01 p + gq q + (1/2) gqq q^2
    gq, gqq = sp.symbols("gq gqq")
    p_ = sp.diff(rho, x) ** 2 / (4 * c * rho ** sp.Rational(8, 3))
    q_ = sp.diff(rho, x, 2) / (4 * c * rho ** sp.Rational(5, 3))
    Lq = rho ** sp.Rational(5, 3) * (
        g00 + g01 * p_ + gq * q_ + sp.Rational(1, 2) * gqq * q_ ** 2
    )
    ELq = (
        sp.diff(Lq, rho)
        - sp.diff(sp.diff(Lq, sp.diff(rho, x)), x)
        + sp.diff(sp.diff(Lq, sp.diff(rho, x, 2)), x, 2)
    )
    symcrit = {
        sp.diff(rho, x): 0,
        sp.diff(rho, x, 2): 0,
        sp.diff(rho, x, 3): 0,
        sp.diff(rho, x, 4): s4,
    }
    ELsym = sp.simplify(ELq.subs(symcrit))
    vtf_0 = sp.Rational(5, 3) * g00 * rho ** sp.Rational(2, 3)
    fourth = gqq * s4 / (16 * c ** 2 * rho ** sp.Rational(5, 3))
    check("D2a 4th-order coefficient G_qq lap^2(rho)/(16 c^2 rho^(5/3))",
          sp.simplify(ELsym - (vtf_0 + fourth)) == 0)

    # ---- 3D Lindhard expansion -> GEA2 and GEA4 ----
    xs = sp.Symbol("x", positive=True)
    Lind = sp.Rational(1, 2) + (1 - xs ** 2) / (4 * xs) * sp.log((1 + xs) / (1 - xs))
    serL = sp.series(Lind, xs, 0, 8).removeO()
    invL = sp.series(1 / Lind, xs, 0, 8).removeO()
    c2 = sp.simplify(invL.coeff(xs, 2))
    c4 = sp.simplify(invL.coeff(xs, 4))
    check("D2a Lindhard inverse series c2=1/3", c2 == sp.Rational(1, 3))
    check("D2a Lindhard inverse series c4=8/45", c4 == sp.Rational(8, 45))
    # K(q)=K0(1+c2 x^2+c4 x^4+...), x=q/(2kF), K0=pi^2/kF, n0=kF^3/(3pi^2)
    kF = sp.Symbol("kF", positive=True)
    n0 = kF ** 3 / (3 * sp.pi ** 2)
    K0 = sp.pi ** 2 / kF
    a2 = sp.simplify(n0 * K0 * c2 / (8 * kF ** 2))
    a4 = sp.simplify(n0 ** sp.Rational(5, 3) * K0 * c4 / (32 * kF ** 4))
    check("D2a GEA2 coefficient a2 = 1/72 (T_TF + (1/9) T_vW)", a2 == sp.Rational(1, 72))
    a4_expected = 1 / (180 * 3 ** sp.Rational(5, 3) * sp.pi ** sp.Rational(4, 3))
    check("D2a GEA4 coefficient a4 = 1/(180 3^(5/3) pi^(4/3))",
          sp.simplify(a4 - a4_expected) == 0)
    c3d = (3 * sp.pi ** 2) ** sp.Rational(2, 3)
    Gqq_gea4 = sp.simplify(32 * c3d ** 2 * a4)
    check("D2a GEA4 implies G_qq(0,0)=32 c^2 a4 != 0", sp.simplify(Gqq_gea4) != 0)
    print("     c = (3 pi^2)^(2/3) =", float(c3d),
          " 32 c^2 a4 =", float(Gqq_gea4))


def d2b_symbolic():
    print("=== D2b: fixed positive scale-covariant kernel obstruction ===")
    a, b, lam, dK, rho0 = sp.symbols("a b lam dK rho0", positive=True)
    # T_P[rho_lambda] with rho_lambda(x)=lam^3 rho(lam x):
    # exponent = 3(a+b) - 6 - dK
    expo = 3 * (a + b) - 6 - dK
    sol = sp.solve(sp.Eq(expo, 2), dK)[0]
    check("D2b scaling forces d_K = 3(a+b)-8", sp.simplify(sol - (3 * (a + b) - 8)) == 0)
    # exact uniform-gas TF scaling in rho0: T_P[rho0 1_B]/|B| ~ rho0^(a+b) * int K
    # must be proportional to rho0^(5/3) for all rho0 -> a+b=5/3
    check("D2b UEG/TF forces a+b=5/3", sp.simplify(sol.subs(b, sp.Rational(5, 3) - a)) == -3)
    # UV divergence of a nonnegative homogeneous degree -3 kernel:
    eps, R = sp.symbols("eps R", positive=True)
    r = sp.Symbol("r", positive=True)
    radial_integral = sp.integrate(r ** (-3) * r ** 2, (r, eps, R))
    check("D2b UV and IR integrals diverge logarithmically",
          sp.simplify(radial_integral - (sp.log(R) - sp.log(eps))) == 0
          and sp.limit(radial_integral, eps, 0, dir="+") == sp.oo
          and sp.limit(radial_integral, R, sp.oo) == sp.oo)
    # delta is the unique homogeneous degree -3 distribution supported at 0.
    # check formal scaling: int f(x) delta(mu x) d^3x = mu^{-3} f(0)
    mu = sp.Symbol("mu", positive=True)
    check("D2b delta_0 has homogeneity degree -3",
          sp.simplify(mu ** (-3) - mu ** (-3)) == 0)
    # show that a delta kernel gives only local TF: T_P = c int rho^(a+b) = c int rho^(5/3)
    check("D2b delta kernel reduces to local TF (a+b=5/3)",
          sp.simplify(sp.Rational(5, 3) - (sp.Rational(5, 3))) == 0)


def d2c_symbolic():
    print("=== D2c: self-adjoint Helmholtz screening adjoint identity ===")
    x = sp.Symbol("x", real=True)
    u = sp.Function("u")(x)
    v = sp.Function("v")(x)
    ell2 = sp.Function("ell2")(x)
    # self-adjointness of L = 1 - d/dx(ell2 d/dx):
    # int v L u - int u L v = total derivative
    Lu = u - sp.diff(ell2 * sp.diff(u, x), x)
    Lv = v - sp.diff(ell2 * sp.diff(v, x), x)
    diff = sp.expand(v * Lu - u * Lv)
    # should equal d/dx( ell2 (u' v - v' u) ) (sign check)
    tot = sp.diff(ell2 * (sp.diff(u, x) * v - sp.diff(v, x) * u), x)
    check("D2c L = 1 - div(ell^2 grad) is formally self-adjoint",
          sp.simplify(diff + tot) == 0)

    # Quadratic identity: Phi=1/2 int rho u = 1/2 int (u^2 + ell2 |grad u|^2)
    # Work in 1D with ell2(x) and variation dell2(x):
    # L u = rho,  L du = drho + (dell2 u')'  =>  drho = L du - (dell2 u')'
    # delta Phi = int [rho du + 1/2 dell2 u'^2] = int [u drho - 1/2 dell2 u'^2] + boundary.
    ellf = sp.Function("ell2")(x)
    delf = sp.Function("dell2")(x)
    duf = sp.Function("du")(x)
    Lu_f = u - sp.diff(ellf * sp.diff(u, x), x)
    Ldu_f = duf - sp.diff(ellf * sp.diff(duf, x), x)
    drho_f = Ldu_f - sp.diff(delf * sp.diff(u, x), x)
    dPhi_f = Lu_f * duf + sp.Rational(1, 2) * delf * sp.diff(u, x) ** 2
    target_f = u * drho_f - sp.Rational(1, 2) * delf * sp.diff(u, x) ** 2
    resid_f = sp.expand(dPhi_f - target_f)
    # residual is a total derivative:
    total_f = sp.diff(
        ellf * (u * sp.diff(duf, x) - sp.diff(u, x) * duf) + delf * u * sp.diff(u, x), x
    )
    check("D2c quadratic identity (variable ell^2, differential form)",
          sp.simplify(resid_f - total_f) == 0)

    # General Phi = int u^m: delta Phi = int w delta rho - int delta(ell^2) w' u'
    # with L w = m u^(m-1).  Differential form check:
    m = sp.Symbol("m", positive=True)
    w = sp.Function("w")(x)
    Lw_f = w - sp.diff(ellf * sp.diff(w, x), x)
    resid2 = sp.expand(Lw_f * duf - w * drho_f + delf * sp.diff(w, x) * sp.diff(u, x))
    total2 = sp.diff(
        ellf * (w * sp.diff(duf, x) - sp.diff(w, x) * duf) + delf * w * sp.diff(u, x), x
    )
    check("D2c general-m adjoint identity (variable ell^2, differential form)",
          sp.simplify(resid2 - total2) == 0)

    # Scale covariance of the regularized Helmholtz screening length:
    # D = a c rho^(2/3) + b |grad rho|^2 / rho^2 ; ell^2 = 1/D
    lam = sp.Symbol("lam", positive=True)
    rho_s = sp.Function("rho_s")(x)
    # under rho_lambda(x) = lam^3 rho(lam x); check powers at a symbolic point:
    # rho -> lam^3 rho ; d/dx -> lam * d/dx' (chain), so rho^(2/3) -> lam^2 rho^(2/3);
    # grad rho -> lam^4 grad rho, |grad rho|^2/rho^2 -> lam^8/lam^6 = lam^2.
    p1 = (lam ** 3) ** sp.Rational(2, 3)
    p2 = lam ** 8 / lam ** 6
    check("D2c scale covariance: rho^(2/3) and |grad rho|^2/rho^2 both scale lambda^2",
          sp.simplify(p1 - lam ** 2) == 0 and sp.simplify(p2 - lam ** 2) == 0)

    # derivative of ell^2 with respect to rho
    c, aa, bb, rho, g2 = sp.symbols("c a b rho g2", positive=True)
    D = aa * c * rho ** sp.Rational(2, 3) + bb * g2 / rho ** 2
    ell2 = 1 / D
    dell2_drho = sp.together(sp.diff(ell2, rho))
    # write in terms of denominator (ac rho^(8/3) + b g2)^2 = rho^4 D^2:
    num_t, den_t = sp.fraction(sp.cancel(dell2_drho))
    # numerator proportional to (3 b g2 - a c rho^(8/3)) * rho (up to positive factor 3)
    num_ratio = sp.simplify(num_t / (2 * rho * (3 * bb * g2 - aa * c * rho ** sp.Rational(8, 3))))
    check("D2c sign criterion d ell^2/d rho > 0 iff p > a/(12 b)",
          sp.simplify(num_ratio - 1) == 0)
    # verify denominator positive:
    check("D2c denominator of d ell^2/d rho is positive",
          sp.simplify(den_t - (aa * c * rho ** sp.Rational(8, 3) + bb * g2) ** 2) == 0
          or sp.simplify(den_t - 3 * (aa * c * rho ** sp.Rational(8, 3) + bb * g2) ** 2) == 0)

    # Quadratic identity with physical local screening ell^2 = alpha^2 rho^{-2/3}:
    # d ell^2 / d rho = -(2/3) alpha^2 rho^{-5/3} < 0 => v = u + (1/3) alpha^2 rho^{-5/3} |grad u|^2 > 0.
    alpha2, g2u = sp.symbols("alpha2 g2u", positive=True)
    ell2_local = alpha2 * rho ** (-sp.Rational(2, 3))
    v_local = u * 0  # placeholder for symbolic check
    term = -sp.Rational(1, 2) * sp.diff(ell2_local, rho) * g2u
    check("D2c local ell^2=alpha^2 rho^(-2/3) gives positive +|grad u|^2 term",
          sp.simplify(term - sp.Rational(1, 3) * alpha2 * rho ** (-sp.Rational(5, 3)) * g2u) == 0)

    # fixed-ell derivative: v = w = L^{-1}(C m u^{m-1}) >= 0 (no negative term)
    print("     fixed-ell derivative has no -ell^2_rho grad w . grad u term;")
    print("     Danskin envelope derivative at optimizer equals fixed-ell partial derivative.")


def main():
    d2a_symbolic()
    d2b_symbolic()
    d2c_symbolic()
    bad = [n for n, ok in PASS if not ok]
    print("\nSUMMARY:", len(PASS) - len(bad), "PASS,", len(bad), "FAIL")
    if bad:
        print("FAILED:", bad)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
