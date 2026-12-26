#!/usr/bin/env python3
"""m8 (Track D2): numerical counterexamples and adjoint-identity checks.

All proofs are in m8_notes.md / m8_verify_obstructions.py; this script supplies
concrete 3D (and reduced 1D/planar) numerical illustrations:
  * D2a quartic: a smooth positive density family with tunable lap^2 rho(0)
    drives v_P(0) -> -infinity with the symbolic coefficient
    G_qq(0,0)/(16 c^2 rho_0^(5/3)).
  * D2a GGA: T_s = T_TF + (1/9) T_vW confirms
        v_P^phys(0) = v_TF + (2/9) lap(rho)/rho   (negative at sharp maxima)
        v_s - v_TF(0) = -(1/36) lap(rho)/rho       (negative at sharp minima).
  * D2b: log divergence of the nonnegative homogeneous degree -3 kernel shell
    integral, and failure of lambda^2 scaling for a fixed Gaussian kernel.
  * D2c: 3D self-adjoint Helmholtz adjoint identity (FD check), negative v_P
    pocket for a density-dependent screening length, positive fixed-ell
    derivative, and the Danskin envelope (positive exemption).
"""
from __future__ import annotations

import math

import numpy as np
from scipy import sparse
from scipy.optimize import minimize_scalar
from scipy.sparse.linalg import LinearOperator, cg, splu

C3D = (3.0 * math.pi ** 2) ** (2.0 / 3.0)
CTF = 0.3 * C3D
VTF_PREF = (5.0 / 3.0) * CTF


def _grid3d(N, L):
    h = L / N
    idx = np.arange(N)
    x = np.where(idx < N // 2, idx, idx - N) * h
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    k = 2.0 * np.pi * np.fft.fftfreq(N, d=h)
    return h, X, Y, Z, k


def _lap3d(f, k, N):
    KX = k.reshape(-1, 1, 1)
    KY = k.reshape(1, -1, 1)
    KZ = k.reshape(1, 1, -1)
    return np.fft.ifftn(-(KX * KX + KY * KY + KZ * KZ) * np.fft.fftn(f)).real


def _grad3d(f, k, N):
    KX = k.reshape(-1, 1, 1)
    KY = k.reshape(1, -1, 1)
    KZ = k.reshape(1, 1, -1)
    hat = np.fft.fftn(f)
    return (
        np.fft.ifftn(1j * KX * hat).real,
        np.fft.ifftn(1j * KY * hat).real,
        np.fft.ifftn(1j * KZ * hat).real,
    )


def d2a_quartic():
    print("=== D2a numerical: quartic meta-GGA obstruction ===")
    N, L = 128, 8.0
    h, X, Y, Z, k = _grid3d(N, L)
    r = np.sqrt(X * X + Y * Y + Z * Z)
    floor = 0.01
    g = np.exp(-(r ** 4))
    rho0 = 1.0
    A = 1.0  # G(p,q) = CTF + (A/2) q^2
    eps = -0.45
    print(" sigma    rho(0)     lap^2 rho(0)     v_P(0)      formula     ratio")
    for sig in [0.5, 0.4, 0.35, 0.3, 0.27, 0.25]:
        w = (r / sig) ** 4 * np.exp(-(r / sig) ** 2)
        rho = floor + (rho0 - floor) * g + eps * w
        if rho.min() <= 0:
            print(f"  {sig:.2f}   skipped (nonpositive)")
            continue
        gx, gy, gz = _grad3d(rho, k, N)
        g2 = gx * gx + gy * gy + gz * gz
        Lp = _lap3d(rho, k, N)
        rp = rho
        p = g2 / (4.0 * C3D * rp ** (8.0 / 3.0))
        q = Lp / (4.0 * C3D * rp ** (5.0 / 3.0))
        G = CTF + 0.5 * A * q * q
        Gq = A * q
        local = rp ** (2.0 / 3.0) * ((5.0 / 3.0) * G - (5.0 / 3.0) * q * Gq)
        lapGq = _lap3d(Gq, k, N)
        vP = local + lapGq / (4.0 * C3D)
        lap2 = _lap3d(Lp, k, N)
        pred = VTF_PREF * rp[0, 0, 0] ** (2.0 / 3.0) + A * lap2[0, 0, 0] / (
            16.0 * C3D ** 2 * rp[0, 0, 0] ** (5.0 / 3.0)
        )
        ratio = (vP[0, 0, 0] - VTF_PREF * rp[0, 0, 0] ** (2.0 / 3.0)) * sig ** 4 / (
            A * eps * 120.0 / (16.0 * C3D ** 2)
        )
        print(
            f"  {sig:.2f}   {rp[0,0,0]:.6f}   {lap2[0,0,0]:12.4g}   {vP[0,0,0]:11.5g}"
            f"   {pred:11.5g}   {ratio:.4f}"
        )
    print("  (ratio -> 1 as sigma -> 0; v_P(0) becomes negative at small sigma)\n")


def d2a_gga():
    print("=== D2a numerical: GGA exact GEA2 critical-point curvature ===")
    N, L = 128, 8.0
    h, X, Y, Z, k = _grid3d(N, L)
    r = np.sqrt(X * X + Y * Y + Z * Z)
    floor = 0.01
    print(" sharp maxima: rho = floor + (1-floor) exp(-r^2/(2 sigma^2))")
    for sig in [0.8, 0.6, 0.5, 0.4, 0.35, 0.3]:
        rho = floor + (1.0 - floor) * np.exp(-r * r / (2.0 * sig * sig))
        psi = np.sqrt(rho)
        vvw = -_lap3d(psi, k, N) / (2.0 * psi)
        vtf = VTF_PREF * rho ** (2.0 / 3.0)
        vphys = vtf - (8.0 / 9.0) * vvw  # delta T_P / delta rho
        schema = vvw / 9.0               # v_s - v_TF
        laprho = _lap3d(rho, k, N)
        pred_phys = vtf[0, 0, 0] + (2.0 / 9.0) * laprho[0, 0, 0] / rho[0, 0, 0]
        pred_schema = -laprho[0, 0, 0] / (36.0 * rho[0, 0, 0])
        print(
            f"  sigma={sig:.2f}: vP_phys(0)={vphys[0,0,0]:.6g} (pred {pred_phys:.6g}),"
            f" schema(0)={schema[0,0,0]:.6g} (pred {pred_schema:.6g})"
        )
    N2, L2 = 128, 20.0
    h2, X2, Y2, Z2, k2 = _grid3d(N2, L2)
    r2 = np.sqrt(X2 * X2 + Y2 * Y2 + Z2 * Z2)
    print(" sharp local minima: rho = floor + (1 + a r^2) exp(-r^2/2)")
    for a in [1.0, 3.0, 10.0]:
        rho = floor + (1.0 + a * r2 * r2) * np.exp(-r2 * r2 / 2.0)
        psi = np.sqrt(rho)
        vvw = -_lap3d(psi, k2, N2) / (2.0 * psi)
        vtf = VTF_PREF * rho ** (2.0 / 3.0)
        schema = vvw / 9.0
        vphys = vtf - (8.0 / 9.0) * vvw
        laprho = _lap3d(rho, k2, N2)
        pred_schema = -laprho[0, 0, 0] / (36.0 * rho[0, 0, 0])
        print(
            f"  a={a:4.1f}: schema(0)={schema[0,0,0]:.6g} (pred {pred_schema:.6g}),"
            f" vP_phys(0)={vphys[0,0,0]:.6g}"
        )
    print()


def d2b_numeric():
    print("=== D2b numerical: degree -3 UV divergence and fixed-kernel scaling ===")
    for eps in [1e-1, 1e-2, 1e-3, 1e-4, 1e-6]:
        print(f"  4 pi int_eps^1 r^-1 dr, eps={eps:.0e}: {4*math.pi*math.log(1.0/eps):.6f}")
    # fixed Gaussian kernel K(r)=exp(-r^2/lam^2): check lambda^2 scaling fails
    N, L = 32, 12.0
    h, X, Y, Z, k = _grid3d(N, L)
    r = np.sqrt(X * X + Y * Y + Z * Z)
    lamK = 1.0
    K = np.exp(-(r / lamK) ** 2)
    # Fourier transform of K (continuous approx): use numerical convolution via FFT
    Khat = np.fft.fftn(K) * h ** 3
    a = b = 5.0 / 6.0
    vals = []
    for s in [0.5, 0.7, 1.0]:
        rho = s ** (-3) * np.exp(-0.5 * (r / s) ** 2)
        ra = rho ** a
        rb = rho ** b
        conv = np.fft.ifftn(np.fft.fftn(rb) * Khat).real
        T = float(np.sum(ra * conv) * h ** 3)
        vals.append((s, T, T * s ** 2))  # lambda = 1/s, so lambda^2 T(1)=T(1)/s^2
        print(f"  fixed Gaussian K, scale s={s:.1f}: T={T:.6g}, T*s^2={T*s**2:.6g}")
    spread = max(v[2] for v in vals) / min(v[2] for v in vals)
    print(f"  T*s^2 varies by factor {spread:.4f} (exact scaling would require 1.0)\n")


def _make_periodic_D(N, h):
    rows, cols, vals = [], [], []
    for i in range(N):
        rows += [i, i]
        cols += [(i + 1) % N, (i - 1) % N]
        vals += [1.0 / (2.0 * h), -1.0 / (2.0 * h)]
    return sparse.csr_matrix((vals, (rows, cols)), shape=(N, N))


def d2c_numeric():
    print("=== D2c numerical: Helmholtz adjoint identity, negative pockets, envelope ===")
    # ---- 3D planar-extended (rho depends on x only) exact 3D reduction ----
    Nx, Ny, Nz = 256, 4, 4
    L = 2.0 * math.pi
    h = L / Nx
    x = np.arange(Nx) * h
    a, b = 0.01, 1.0
    Dmat = _make_periodic_D(Nx, h)

    def Dx(f):
        return Dmat @ f

    rho1 = 1.0 + 6.0 * np.exp(-0.5 * ((x - math.pi) / 0.18) ** 2)
    rx = Dx(rho1)
    Dn = a * C3D * rho1 ** (2.0 / 3.0) + b * rx ** 2 / rho1 ** 2
    ell2 = 1.0 / Dn
    ell2_rho = (2.0 * b * rx ** 2 / rho1 ** 3 - (2.0 / 3.0) * a * C3D * rho1 ** (-1.0 / 3.0)) / Dn ** 2
    ell2_rx = (-2.0 * b * rx / rho1 ** 2) / Dn ** 2

    def solve_1d(e2, rhs):
        lu = splu((sparse.eye(Nx, format="csc") - (Dmat @ sparse.diags(e2) @ Dmat).tocsc()).tocsc())
        return lu.solve(rhs)

    u = solve_1d(ell2, rho1)
    m = 5.0 / 3.0
    f = CTF * m * np.maximum(u, 1e-300) ** (m - 1.0)
    w = solve_1d(ell2, f)
    g = Dx(w) * Dx(u)
    v = w - ell2_rho * g + Dx(ell2_rx * g)

    def T_3d_planar(rho_x):
        rx_ = Dx(rho_x)
        Dn_ = a * C3D * rho_x ** (2.0 / 3.0) + b * rx_ ** 2 / rho_x ** 2
        e2_ = 1.0 / Dn_
        uu = solve_1d(e2_, rho_x)
        return float(h * np.sum(CTF * np.maximum(uu, 1e-300) ** m))

    delta = 0.05 * np.exp(-0.5 * ((x - 3.0) / 0.3) ** 2)
    epsfd = 1e-4
    vals = [T_3d_planar(rho1 + s * delta) for s in [2 * epsfd, epsfd, -epsfd, -2 * epsfd]]
    fd = (-vals[0] + 8 * vals[1] - 8 * vals[2] + vals[3]) / (12 * epsfd)
    integ = float(h * np.sum(v * delta))
    print(f"  3D planar-extended Phi=int C u^(5/3): min v={v.min():.5g} at x={x[np.argmin(v)]:.3f}, max v={v.max():.5g}")
    print(f"  adjoint FD check: FD={fd:.9g}, integral={integ:.9g}, rel={abs(fd-integ)/max(abs(fd),1e-30):.2e}")
    idx = int(np.argmin(v))
    print(f"  at argmin: rho={rho1[idx]:.4f}, p={rx[idx]**2/(4*C3D*rho1[idx]**(8/3)):.4g},"
          f" ell2_rho={ell2_rho[idx]:.4g} (positive), v<0 => negative pocket")

    # ---- 3D full non-planar adjoint check on a smooth bump (N=16) ----
    N = 16
    Lb = 2.0 * math.pi
    hb = Lb / N
    ax = np.arange(N) * hb
    X, Y, Z = np.meshgrid(ax, ax, ax, indexing="ij")
    c3 = C3D

    def Dxyz(f):
        return (
            (np.roll(f, -1, 0) - np.roll(f, 1, 0)) / (2 * hb),
            (np.roll(f, -1, 1) - np.roll(f, 1, 1)) / (2 * hb),
            (np.roll(f, -1, 2) - np.roll(f, 1, 2)) / (2 * hb),
        )

    def div3(vx, vy, vz):
        return (
            (np.roll(vx, -1, 0) - np.roll(vx, 1, 0)) / (2 * hb)
            + (np.roll(vy, -1, 1) - np.roll(vy, 1, 1)) / (2 * hb)
            + (np.roll(vz, -1, 2) - np.roll(vz, 1, 2)) / (2 * hb)
        )

    x0 = np.array([math.pi, math.pi, math.pi])
    dx = (X - x0[0] + Lb / 2) % Lb - Lb / 2
    dy = (Y - x0[1] + Lb / 2) % Lb - Lb / 2
    dz = (Z - x0[2] + Lb / 2) % Lb - Lb / 2
    R = np.sqrt(dx * dx + dy * dy + dz * dz)
    rho3 = 1.0 + 3.0 * np.exp(-0.5 * (R / 0.5) ** 2)
    gx, gy, gz = Dxyz(rho3)
    g2 = gx * gx + gy * gy + gz * gz
    Dn3 = a * c3 * rho3 ** (2.0 / 3.0) + b * g2 / rho3 ** 2
    e23 = 1.0 / Dn3
    e23_rho = (2.0 * b * g2 / rho3 ** 3 - (2.0 / 3.0) * a * c3 * rho3 ** (-1.0 / 3.0)) / Dn3 ** 2
    e23_grad = -2.0 * b / (rho3 ** 2 * Dn3 ** 2)
    kk = [2.0 * np.pi * np.fft.fftfreq(N, d=hb) for _ in range(3)]
    KX = kk[0].reshape(-1, 1, 1)
    KY = kk[1].reshape(1, -1, 1)
    KZ = kk[2].reshape(1, 1, -1)
    sym4 = 4.0 * (np.sin(KX * hb / 2) ** 2 + np.sin(KY * hb / 2) ** 2 + np.sin(KZ * hb / 2) ** 2) / (hb * hb)

    def solve3(rhs, e2):
        def mv(flat):
            uu = flat.reshape(N, N, N)
            gx_, gy_, gz_ = Dxyz(uu)
            return (uu - div3(e2 * gx_, e2 * gy_, e2 * gz_)).ravel()

        Aop = LinearOperator((N ** 3, N ** 3), matvec=mv, dtype=float)
        lm = float(np.mean(e2))
        Pinv = 1.0 / (1.0 + lm * sym4)

        def pv(flat):
            vv = flat.reshape(N, N, N)
            return np.fft.ifftn(np.fft.fftn(vv) * Pinv).real.ravel()

        Pop = LinearOperator((N ** 3, N ** 3), matvec=pv, dtype=float)
        sol, info = cg(Aop, rhs.ravel(), rtol=1e-11, atol=1e-13, maxiter=400, M=Pop)
        return sol.reshape(N, N, N), info

    u3, i1 = solve3(rho3, e23)
    f3 = CTF * m * np.maximum(u3, 1e-300) ** (m - 1.0)
    w3, i2 = solve3(f3, e23)
    gwx, gwy, gwz = Dxyz(w3)
    gux, guy, guz = Dxyz(u3)
    gdot = gwx * gux + gwy * guy + gwz * guz
    v3 = w3 - e23_rho * gdot + div3(e23_grad * gdot * gx, e23_grad * gdot * gy, e23_grad * gdot * gz)
    delta3 = 0.4 * np.exp(
        -0.5 * ((((X - 0.8 - x0[0] + Lb / 2) % Lb - Lb / 2) ** 2 + dy ** 2 + dz ** 2) / 0.35 ** 2)
    )

    def T3fun(rh):
        gx_, gy_, gz_ = Dxyz(rh)
        g2_ = gx_ * gx_ + gy_ * gy_ + gz_ * gz_
        Dn_ = a * c3 * np.maximum(rh, 1e-300) ** (2.0 / 3.0) + b * g2_ / rh ** 2
        uu, _ = solve3(rh, 1.0 / Dn_)
        return float(hb ** 3 * np.sum(CTF * np.maximum(uu, 1e-300) ** m))

    eps3 = 1e-4
    vals3 = [T3fun(rho3 + s * delta3) for s in [2 * eps3, eps3, -eps3, -2 * eps3]]
    fd3 = (-vals3[0] + 8 * vals3[1] - 8 * vals3[2] + vals3[3]) / (12 * eps3)
    int3 = float(hb ** 3 * np.sum(v3 * delta3))
    print(f"  full 3D bump (N=16): CG info {i1},{i2}; min v={v3.min():.4g};"
          f" adjoint FD={fd3:.8g} integral={int3:.8g} rel={abs(fd3-int3)/max(abs(fd3),1e-30):.2e}")

    # ---- fixed independent ell and Danskin envelope ----
    Ns = 512
    Ls = 2.0 * math.pi
    hs = Ls / Ns
    xs = np.arange(Ns) * hs
    Ds = _make_periodic_D(Ns, hs)
    rho_s = 1.0 + 6.0 * np.exp(-0.5 * ((xs - math.pi) / 0.18) ** 2)
    ell0 = 0.15
    kappa = 0.05
    delta_s = 0.05 * np.exp(-0.5 * ((xs - 3.0) / 0.3) ** 2)

    def solve_s(e2, rhs):
        lu = splu((sparse.eye(Ns, format="csc") - (Ds @ sparse.diags(e2) @ Ds).tocsc()).tocsc())
        return lu.solve(rhs)

    def Tlam(rh, lam):
        uu = solve_s(np.full(Ns, (lam * ell0) ** 2), rh)
        return float(hs * np.sum(CTF * np.maximum(uu, 1e-300) ** m))

    def obj(rh, lam):
        return Tlam(rh, lam) - kappa / lam ** 2

    res = minimize_scalar(lambda ll: -obj(rho_s, math.exp(ll)), bounds=(math.log(1e-3), math.log(20)),
                          method="bounded", options={"xatol": 1e-12})
    lamstar = math.exp(res.x)
    ell2s = np.full(Ns, (lamstar * ell0) ** 2)
    us = solve_s(ell2s, rho_s)
    ws = solve_s(ell2s, CTF * m * np.maximum(us, 1e-300) ** (m - 1.0))

    def Tenv(rh):
        rr = minimize_scalar(lambda ll: -obj(rh, math.exp(ll)), bounds=(math.log(1e-3), math.log(20)),
                             method="bounded", options={"xatol": 1e-12})
        return -rr.fun

    eeps = 1e-5
    vals_e = [Tenv(rho_s + s * delta_s) for s in [2 * eeps, eeps, -eeps, -2 * eeps]]
    fd_e = (-vals_e[0] + 8 * vals_e[1] - 8 * vals_e[2] + vals_e[3]) / (12 * eeps)
    int_e = float(hs * np.sum(ws * delta_s))
    print(f"  fixed independent ell: min v=w={ws.min():.4g} >= 0 (positivity preserving)")
    print(f"  Danskin envelope (lam*={lamstar:.5f}): FD={fd_e:.9g}, integral={int_e:.9g},"
          f" rel={abs(fd_e-int_e)/max(abs(fd_e),1e-30):.2e}, min w={ws.min():.4g}")


if __name__ == "__main__":
    t0 = __import__("time").time()
    d2a_quartic()
    d2a_gga()
    d2b_numeric()
    d2c_numeric()
    print(f"\nTotal time {__import__('time').time()-t0:.1f} s")
