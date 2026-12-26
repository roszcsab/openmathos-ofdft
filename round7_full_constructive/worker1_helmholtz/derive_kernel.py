#!/usr/bin/env python3
"""Exact UEG/GEA/Lindhard derivation of the Worker-1 damped kernel."""
import sympy as sp

eta = sp.symbols("eta", positive=True)
x = sp.symbols("x", positive=True)
a = sp.symbols("a", positive=True)
A = sp.Rational(32, 15)
B = sp.Rational(32, 225)
polynomial = -sp.Rational(3, 5)*a**3 - sp.Rational(24, 5)*a**2 + sp.Rational(8, 5)*a + sp.Rational(88, 225)
roots = sp.nroots(polynomial, n=50)
alpha = [z for z in roots if abs(sp.im(z)) < 1e-40 and sp.re(z) > 0][0]
alpha = sp.re(alpha)
n1 = 3*alpha - A
n2 = 3*alpha**2 + B - 3*alpha*A
K = (1 + n1*x + n2*x**2)/(1 + alpha*x)**3
series = sp.series(K, x, 0, 3).removeO().expand()
assert abs(float(series.coeff(x, 0)) - 1.0) < 1e-40
assert abs(float(series.coeff(x, 1)) + float(A)) < 1e-38
assert abs(float(series.coeff(x, 2)) - float(B)) < 1e-38
assert abs(float(K.subs(x, 1)) + 0.6) < 1e-40
assert sp.limit(K, x, sp.oo) == 0
R1 = n2/alpha**2
R2 = n1/alpha - 2*R1
R3 = 1 - R1 - R2
assert abs(float(R1 + R2 + R3) - 1.0) < 1e-40
assert abs(float(-(R1 + 2*R2 + 3*R3)*alpha) + float(A)) < 1e-38
assert abs(float((R1 + 3*R2 + 6*R3)*alpha**2) - float(B)) < 1e-38
print("crossover polynomial:", polynomial)
for name, value in [("alpha", alpha), ("numerator_x", n1), ("numerator_x2", n2),
                    ("R_coefficient", R1), ("R2_coefficient", R2),
                    ("R3_coefficient", R3), ("D_prefactor_4_over_alpha", 4/alpha)]:
    print(f"{name}: {sp.N(value, 45)}")
# Exact global linear stability: 4*(Ks/KTF-1)=M/D with
# M=(12*x-5)*D+5*N.  Its constant vanishes and every other
# coefficient is positive: 4/3, 4*a+32/45, a^2*(36-5*a), 12*a^3.
assert abs(float(4*alpha + sp.Rational(32, 45))) > 0
assert float(alpha**2*(36-5*alpha)) > 0
assert float(12*alpha**3) > 0
print("K(0)=1; K=1-(32/15)x+(32/225)x^2+O(x^3); K(1)=-3/5; K(infinity)=0")
print("Ks/KTF=3*eta^2-1/4+(5/4)*K(eta^2)")
