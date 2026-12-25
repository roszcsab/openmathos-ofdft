/* Strictly stateless, deterministic, SPD-preconditioned 3D FV Helmholtz PCG.
 *
 * Solves (I - div_FV(ell^2 grad_FV)) u = rhs on periodic or zero-flux Neumann
 * 3D grids using the exact 7-point symmetric finite-volume operator matching
 * verifier/operators.py::grid3d_helmholtz_grad_dot.
 *
 * Preconditioner: geometric-scaled (c_scale = 0.55) 2x2x2 aggregation V-cycle
 * with symmetric 2-step Chebyshev smoother on [0.40, 2.0] and exact dense
 * Cholesky on coarsest grids (N_c <= 512).  Unconditionally strictly SPD for
 * all nonnegative ell^2(r) (including exact vacuum ell^2 = 0 and extreme jumps)
 * and all grid shapes (even or odd, periodic or non-periodic).
 *
 * Zero static mutable state: every scratch buffer is allocated and freed inside
 * helmholtz_mg_pcg(), guaranteeing bit-identical deterministic results for FD4.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int nx, ny, nz, N;
    int periodic;
    double *mass;    /* NULL on level 0 (mass == 1.0) */
    double *cx, *cy, *cz;
    double *diag, *inv_diag;
    double *x, *x2, *r, *rc;
    double *cho_L;
} Level;

static inline int idx3(int i, int j, int k, int ny, int nz) {
    return (i * ny + j) * nz + k;
}

/* Branchless flux-difference matvec: out = A * u */
static void apply_fv(const Level *L, const double *restrict u, double *restrict out) {
    const int nx = L->nx, ny = L->ny, nz = L->nz;
    const int sy = nz, sx = ny * nz;
    const int per = L->periodic;
    const double *restrict mass = L->mass;
    const double *restrict cx = L->cx;
    const double *restrict cy = L->cy;
    const double *restrict cz = L->cz;

    for (int i = 0; i < nx; ++i) {
        const int im = (i > 0) ? (i - 1) : (per ? nx - 1 : -1);
        const int ip = (i + 1 < nx) ? (i + 1) : (per ? 0 : -1);
        const int bi = i * sx, bim = im * sx, bip = ip * sx;
        for (int j = 0; j < ny; ++j) {
            const int jm = (j > 0) ? (j - 1) : (per ? ny - 1 : -1);
            const int jp = (j + 1 < ny) ? (j + 1) : (per ? 0 : -1);
            const int bij = bi + j * sy;
            const double *restrict u0 = u + bij;
            const double *restrict u_im = (im >= 0) ? (u + bim + j * sy) : NULL;
            const double *restrict u_ip = (ip >= 0) ? (u + bip + j * sy) : NULL;
            const double *restrict u_jm = (jm >= 0) ? (u + bi + jm * sy) : NULL;
            const double *restrict u_jp = (jp >= 0) ? (u + bi + jp * sy) : NULL;
            const double *restrict cx_m = (im >= 0) ? (cx + bim + j * sy) : NULL;
            const double *restrict cx_p = (ip >= 0) ? (cx + bij) : NULL;
            const double *restrict cy_m = (jm >= 0) ? (cy + bi + jm * sy) : NULL;
            const double *restrict cy_p = (jp >= 0) ? (cy + bij) : NULL;
            const double *restrict cz0 = cz + bij;
            const double *restrict m0 = mass ? (mass + bij) : NULL;
            double *restrict o0 = out + bij;

            if (im >= 0 && ip >= 0 && jm >= 0 && jp >= 0) {
                if (m0 == NULL) {
                    for (int k = 1; k < nz - 1; ++k) {
                        double up = u0[k];
                        o0[k] = up
                            + cx_m[k] * (up - u_im[k]) + cx_p[k] * (up - u_ip[k])
                            + cy_m[k] * (up - u_jm[k]) + cy_p[k] * (up - u_jp[k])
                            + cz0[k - 1] * (up - u0[k - 1]) + cz0[k] * (up - u0[k + 1]);
                    }
                } else {
                    for (int k = 1; k < nz - 1; ++k) {
                        double up = u0[k];
                        o0[k] = m0[k] * up
                            + cx_m[k] * (up - u_im[k]) + cx_p[k] * (up - u_ip[k])
                            + cy_m[k] * (up - u_jm[k]) + cy_p[k] * (up - u_jp[k])
                            + cz0[k - 1] * (up - u0[k - 1]) + cz0[k] * (up - u0[k + 1]);
                    }
                }
                {
                    double up = u0[0];
                    double val = (m0 ? m0[0] : 1.0) * up
                        + cx_m[0] * (up - u_im[0]) + cx_p[0] * (up - u_ip[0])
                        + cy_m[0] * (up - u_jm[0]) + cy_p[0] * (up - u_jp[0]);
                    if (nz > 1) val += cz0[0] * (up - u0[1]);
                    if (per) val += cz0[nz - 1] * (up - u0[nz - 1]);
                    o0[0] = val;
                }
                if (nz > 1) {
                    int k = nz - 1;
                    double up = u0[k];
                    double val = (m0 ? m0[k] : 1.0) * up
                        + cx_m[k] * (up - u_im[k]) + cx_p[k] * (up - u_ip[k])
                        + cy_m[k] * (up - u_jm[k]) + cy_p[k] * (up - u_jp[k])
                        + cz0[k - 1] * (up - u0[k - 1]);
                    if (per) val += cz0[k] * (up - u0[0]);
                    o0[k] = val;
                }
            } else {
                for (int k = 0; k < nz; ++k) {
                    double up = u0[k];
                    double val = (m0 ? m0[k] : 1.0) * up;
                    if (im >= 0) val += cx_m[k] * (up - u_im[k]);
                    if (ip >= 0) val += cx_p[k] * (up - u_ip[k]);
                    if (jm >= 0) val += cy_m[k] * (up - u_jm[k]);
                    if (jp >= 0) val += cy_p[k] * (up - u_jp[k]);
                    if (k > 0) val += cz0[k - 1] * (up - u0[k - 1]);
                    else if (per) val += cz0[nz - 1] * (up - u0[nz - 1]);
                    if (k + 1 < nz) val += cz0[k] * (up - u0[k + 1]);
                    else if (per) val += cz0[k] * (up - u0[0]);
                    o0[k] = val;
                }
            }
        }
    }
}

/* Fused Jacobi/Chebyshev step: x_out = x + (omega * inv_diag) * (b - A x) */
static void jacobi_step(const Level *L, const double *restrict x, const double *restrict b,
                        double omega, double *restrict x_out) {
    const int nx = L->nx, ny = L->ny, nz = L->nz;
    const int sy = nz, sx = ny * nz;
    const int per = L->periodic;
    const double *restrict mass = L->mass;
    const double *restrict cx = L->cx;
    const double *restrict cy = L->cy;
    const double *restrict cz = L->cz;
    const double *restrict inv_d = L->inv_diag;

    for (int i = 0; i < nx; ++i) {
        const int im = (i > 0) ? (i - 1) : (per ? nx - 1 : -1);
        const int ip = (i + 1 < nx) ? (i + 1) : (per ? 0 : -1);
        const int bi = i * sx, bim = im * sx, bip = ip * sx;
        for (int j = 0; j < ny; ++j) {
            const int jm = (j > 0) ? (j - 1) : (per ? ny - 1 : -1);
            const int jp = (j + 1 < ny) ? (j + 1) : (per ? 0 : -1);
            const int bij = bi + j * sy;
            const double *restrict u0 = x + bij;
            const double *restrict b0 = b + bij;
            const double *restrict id0 = inv_d + bij;
            const double *restrict u_im = (im >= 0) ? (x + bim + j * sy) : NULL;
            const double *restrict u_ip = (ip >= 0) ? (x + bip + j * sy) : NULL;
            const double *restrict u_jm = (jm >= 0) ? (x + bi + jm * sy) : NULL;
            const double *restrict u_jp = (jp >= 0) ? (x + bi + jp * sy) : NULL;
            const double *restrict cx_m = (im >= 0) ? (cx + bim + j * sy) : NULL;
            const double *restrict cx_p = (ip >= 0) ? (cx + bij) : NULL;
            const double *restrict cy_m = (jm >= 0) ? (cy + bi + jm * sy) : NULL;
            const double *restrict cy_p = (jp >= 0) ? (cy + bij) : NULL;
            const double *restrict cz0 = cz + bij;
            const double *restrict m0 = mass ? (mass + bij) : NULL;
            double *restrict o0 = x_out + bij;

            if (im >= 0 && ip >= 0 && jm >= 0 && jp >= 0) {
                if (m0 == NULL) {
                    for (int k = 1; k < nz - 1; ++k) {
                        double up = u0[k];
                        double ax = up
                            + cx_m[k] * (up - u_im[k]) + cx_p[k] * (up - u_ip[k])
                            + cy_m[k] * (up - u_jm[k]) + cy_p[k] * (up - u_jp[k])
                            + cz0[k - 1] * (up - u0[k - 1]) + cz0[k] * (up - u0[k + 1]);
                        o0[k] = up + omega * id0[k] * (b0[k] - ax);
                    }
                } else {
                    for (int k = 1; k < nz - 1; ++k) {
                        double up = u0[k];
                        double ax = m0[k] * up
                            + cx_m[k] * (up - u_im[k]) + cx_p[k] * (up - u_ip[k])
                            + cy_m[k] * (up - u_jm[k]) + cy_p[k] * (up - u_jp[k])
                            + cz0[k - 1] * (up - u0[k - 1]) + cz0[k] * (up - u0[k + 1]);
                        o0[k] = up + omega * id0[k] * (b0[k] - ax);
                    }
                }
                {
                    double up = u0[0];
                    double ax = (m0 ? m0[0] : 1.0) * up
                        + cx_m[0] * (up - u_im[0]) + cx_p[0] * (up - u_ip[0])
                        + cy_m[0] * (up - u_jm[0]) + cy_p[0] * (up - u_jp[0]);
                    if (nz > 1) ax += cz0[0] * (up - u0[1]);
                    if (per) ax += cz0[nz - 1] * (up - u0[nz - 1]);
                    o0[0] = up + omega * id0[0] * (b0[0] - ax);
                }
                if (nz > 1) {
                    int k = nz - 1;
                    double up = u0[k];
                    double ax = (m0 ? m0[k] : 1.0) * up
                        + cx_m[k] * (up - u_im[k]) + cx_p[k] * (up - u_ip[k])
                        + cy_m[k] * (up - u_jm[k]) + cy_p[k] * (up - u_jp[k])
                        + cz0[k - 1] * (up - u0[k - 1]);
                    if (per) ax += cz0[k] * (up - u0[0]);
                    o0[k] = up + omega * id0[k] * (b0[k] - ax);
                }
            } else {
                for (int k = 0; k < nz; ++k) {
                    double up = u0[k];
                    double ax = (m0 ? m0[k] : 1.0) * up;
                    if (im >= 0) ax += cx_m[k] * (up - u_im[k]);
                    if (ip >= 0) ax += cx_p[k] * (up - u_ip[k]);
                    if (jm >= 0) ax += cy_m[k] * (up - u_jm[k]);
                    if (jp >= 0) ax += cy_p[k] * (up - u_jp[k]);
                    if (k > 0) ax += cz0[k - 1] * (up - u0[k - 1]);
                    else if (per) ax += cz0[nz - 1] * (up - u0[nz - 1]);
                    if (k + 1 < nz) ax += cz0[k] * (up - u0[k + 1]);
                    else if (per) ax += cz0[k] * (up - u0[0]);
                    o0[k] = up + omega * id0[k] * (b0[k] - ax);
                }
            }
        }
    }
}

/* Fused residual + 2x2x2 restriction: rc = P_0^T (b - A x) */
static void residual_and_restrict(const Level *L, const double *restrict x, const double *restrict b,
                                  double *restrict rc) {
    apply_fv(L, x, L->r);
    const int nxc = L->nx >> 1, nyc = L->ny >> 1, nzc = L->nz >> 1;
    const int nyf = L->ny, nzf = L->nz;
    const int sxf = nyf * nzf;
    const double *restrict ax = L->r;
    for (int ic = 0; ic < nxc; ++ic) {
        int b0 = (2 * ic) * sxf, b1 = b0 + sxf;
        for (int jc = 0; jc < nyc; ++jc) {
            int j0 = 2 * jc * nzf, j1 = j0 + nzf;
            const double *restrict a00 = ax + b0 + j0, *restrict b00 = b + b0 + j0;
            const double *restrict a01 = ax + b0 + j1, *restrict b01 = b + b0 + j1;
            const double *restrict a10 = ax + b1 + j0, *restrict b10 = b + b1 + j0;
            const double *restrict a11 = ax + b1 + j1, *restrict b11 = b + b1 + j1;
            double *restrict rc_row = rc + (ic * nyc + jc) * nzc;
            for (int kc = 0; kc < nzc; ++kc) {
                int k0 = 2 * kc, k1 = k0 + 1;
                rc_row[kc] =
                    (b00[k0] - a00[k0]) + (b00[k1] - a00[k1]) +
                    (b01[k0] - a01[k0]) + (b01[k1] - a01[k1]) +
                    (b10[k0] - a10[k0]) + (b10[k1] - a10[k1]) +
                    (b11[k0] - a11[k0]) + (b11[k1] - a11[k1]);
            }
        }
    }
}

static void build_diag(Level *L) {
    const int nx = L->nx, ny = L->ny, nz = L->nz, N = L->N;
    const int sy = nz, sx = ny * nz;
    const int per = L->periodic;
    const double *mass = L->mass;
    const double *cx = L->cx, *cy = L->cy, *cz = L->cz;
    double *d = L->diag;
    if (mass == NULL) {
        for (int p = 0; p < N; ++p) d[p] = 1.0;
    } else {
        memcpy(d, mass, (size_t)N * sizeof(double));
    }
    for (int i = 0; i < nx; ++i) {
        int ip = (i + 1 < nx) ? (i + 1) : (per ? 0 : -1);
        for (int j = 0; j < ny; ++j) {
            int jp = (j + 1 < ny) ? (j + 1) : (per ? 0 : -1);
            int bij = i * sx + j * sy;
            for (int k = 0; k < nz; ++k) {
                int p = bij + k;
                if (ip >= 0) { double c = cx[p]; d[p] += c; d[ip * sx + j * sy + k] += c; }
                if (jp >= 0) { double c = cy[p]; d[p] += c; d[i * sx + jp * sy + k] += c; }
                if (k + 1 < nz) { double c = cz[p]; d[p] += c; d[p + 1] += c; }
                else if (per) { double c = cz[p]; d[p] += c; d[bij] += c; }
            }
        }
    }
    for (int p = 0; p < N; ++p) L->inv_diag[p] = 1.0 / d[p];
}

static int build_cholesky(Level *L) {
    const int n = L->N;
    double *A = (double *)calloc((size_t)n * (size_t)n, sizeof(double));
    if (!A) return 0;
    const int nx = L->nx, ny = L->ny, nz = L->nz;
    const int sy = nz, sx = ny * nz;
    const int per = L->periodic;
    for (int p = 0; p < n; ++p) A[(size_t)p * n + p] = L->diag[p];
    for (int i = 0; i < nx; ++i) {
        int ip = (i + 1 < nx) ? (i + 1) : (per ? 0 : -1);
        for (int j = 0; j < ny; ++j) {
            int jp = (j + 1 < ny) ? (j + 1) : (per ? 0 : -1);
            int bij = i * sx + j * sy;
            for (int k = 0; k < nz; ++k) {
                int p = bij + k;
                if (ip >= 0) { int q = ip * sx + j * sy + k; double c = L->cx[p]; A[(size_t)p*n+q] -= c; A[(size_t)q*n+p] -= c; }
                if (jp >= 0) { int q = i * sx + jp * sy + k; double c = L->cy[p]; A[(size_t)p*n+q] -= c; A[(size_t)q*n+p] -= c; }
                if (k + 1 < nz) { int q = p + 1; double c = L->cz[p]; A[(size_t)p*n+q] -= c; A[(size_t)q*n+p] -= c; }
                else if (per) { int q = bij; double c = L->cz[p]; A[(size_t)p*n+q] -= c; A[(size_t)q*n+p] -= c; }
            }
        }
    }
    for (int i = 0; i < n; ++i) {
        double *row_i = A + (size_t)i * n;
        for (int j = 0; j <= i; ++j) {
            double *row_j = A + (size_t)j * n;
            double s = row_i[j];
            for (int k = 0; k < j; ++k) s -= row_i[k] * row_j[k];
            if (i == j) {
                if (s <= 0.0) { free(A); return 0; }
                row_i[j] = sqrt(s);
            } else {
                row_i[j] = s / row_j[j];
            }
        }
    }
    L->cho_L = A;
    return 1;
}

static void solve_cholesky(const Level *L, const double *restrict b, double *restrict x) {
    const int n = L->N;
    const double *restrict A = L->cho_L;
    for (int i = 0; i < n; ++i) {
        const double *restrict row_i = A + (size_t)i * n;
        double s = b[i];
        for (int k = 0; k < i; ++k) s -= row_i[k] * x[k];
        x[i] = s / row_i[i];
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = x[i];
        for (int k = i + 1; k < n; ++k) s -= A[(size_t)k * n + i] * x[k];
        x[i] = s / A[(size_t)i * n + i];
    }
}

static void free_levels(Level *levels, int n_levels) {
    for (int l = 0; l < n_levels; ++l) {
        free(levels[l].mass);
        free(levels[l].cx); free(levels[l].cy); free(levels[l].cz);
        free(levels[l].diag); free(levels[l].inv_diag);
        free(levels[l].x); free(levels[l].x2); free(levels[l].r); free(levels[l].rc);
        free(levels[l].cho_L);
    }
}

static int coarsen_level(const Level *F, Level *C, double c_scale) {
    const int nxf = F->nx, nyf = F->ny, nzf = F->nz;
    if ((nxf & 1) || (nyf & 1) || (nzf & 1)) return 0;
    const int nxc = nxf >> 1, nyc = nyf >> 1, nzc = nzf >> 1;
    const int Nc = nxc * nyc * nzc;
    memset(C, 0, sizeof(Level));
    C->nx = nxc; C->ny = nyc; C->nz = nzc; C->N = Nc; C->periodic = F->periodic;
    C->mass = (double *)malloc((size_t)Nc * sizeof(double));
    C->cx = (double *)malloc((size_t)Nc * sizeof(double));
    C->cy = (double *)malloc((size_t)Nc * sizeof(double));
    C->cz = (double *)malloc((size_t)Nc * sizeof(double));
    C->diag = (double *)malloc((size_t)Nc * sizeof(double));
    C->inv_diag = (double *)malloc((size_t)Nc * sizeof(double));
    C->x = (double *)malloc((size_t)Nc * sizeof(double));
    C->x2 = (double *)malloc((size_t)Nc * sizeof(double));
    C->r = (double *)malloc((size_t)Nc * sizeof(double));
    C->rc = NULL;
    if (!C->mass || !C->cx || !C->cy || !C->cz || !C->diag || !C->inv_diag || !C->x || !C->x2 || !C->r) {
        free_levels(C, 1);
        memset(C, 0, sizeof(Level));
        return 0;
    }

    for (int ic = 0; ic < nxc; ++ic) {
        int i0 = 2 * ic, i1 = i0 + 1;
        for (int jc = 0; jc < nyc; ++jc) {
            int j0 = 2 * jc, j1 = j0 + 1;
            for (int kc = 0; kc < nzc; ++kc) {
                int k0 = 2 * kc, k1 = k0 + 1;
                int pc = idx3(ic, jc, kc, nyc, nzc);
                if (F->mass == NULL) {
                    C->mass[pc] = 8.0;
                } else {
                    C->mass[pc] =
                        F->mass[idx3(i0, j0, k0, nyf, nzf)] + F->mass[idx3(i0, j0, k1, nyf, nzf)] +
                        F->mass[idx3(i0, j1, k0, nyf, nzf)] + F->mass[idx3(i0, j1, k1, nyf, nzf)] +
                        F->mass[idx3(i1, j0, k0, nyf, nzf)] + F->mass[idx3(i1, j0, k1, nyf, nzf)] +
                        F->mass[idx3(i1, j1, k0, nyf, nzf)] + F->mass[idx3(i1, j1, k1, nyf, nzf)];
                }
                C->cx[pc] = c_scale * (
                    F->cx[idx3(i1, j0, k0, nyf, nzf)] + F->cx[idx3(i1, j0, k1, nyf, nzf)] +
                    F->cx[idx3(i1, j1, k0, nyf, nzf)] + F->cx[idx3(i1, j1, k1, nyf, nzf)]
                );
                C->cy[pc] = c_scale * (
                    F->cy[idx3(i0, j1, k0, nyf, nzf)] + F->cy[idx3(i0, j1, k1, nyf, nzf)] +
                    F->cy[idx3(i1, j1, k0, nyf, nzf)] + F->cy[idx3(i1, j1, k1, nyf, nzf)]
                );
                C->cz[pc] = c_scale * (
                    F->cz[idx3(i0, j0, k1, nyf, nzf)] + F->cz[idx3(i0, j1, k1, nyf, nzf)] +
                    F->cz[idx3(i1, j0, k1, nyf, nzf)] + F->cz[idx3(i1, j1, k1, nyf, nzf)]
                );
            }
        }
    }
    build_diag(C);
    return 1;
}

static void vcycle_cheb2(Level *levels, int n_levels, int lvl, const double *restrict b,
                         double *restrict out_x, double w1, double w2) {
    Level *L = &levels[lvl];
    if (lvl == n_levels - 1) {
        if (L->cho_L != NULL) {
            solve_cholesky(L, b, out_x);
        } else {
            const double *restrict id = L->inv_diag;
            for (int p = 0; p < L->N; ++p) L->x2[p] = w1 * id[p] * b[p];
            jacobi_step(L, L->x2, b, w2, out_x);
            jacobi_step(L, out_x, b, w1, L->x2);
            memcpy(out_x, L->x2, (size_t)L->N * sizeof(double));
        }
        return;
    }

    const int N = L->N;
    const double *restrict id = L->inv_diag;
    double *restrict x2 = L->x2;

    for (int p = 0; p < N; ++p) x2[p] = w1 * id[p] * b[p];
    jacobi_step(L, x2, b, w2, out_x);

    Level *C = &levels[lvl + 1];
    residual_and_restrict(L, out_x, b, L->rc);

    vcycle_cheb2(levels, n_levels, lvl + 1, L->rc, C->x, w1, w2);

    const int nxc = C->nx, nyc = C->ny, nzc = C->nz;
    const int nyf = L->ny, nzf = L->nz;
    const int sxf = nyf * nzf;
    const double *restrict ec = C->x;
    for (int ic = 0; ic < nxc; ++ic) {
        int b0 = (2 * ic) * sxf, b1 = b0 + sxf;
        for (int jc = 0; jc < nyc; ++jc) {
            int j0 = 2 * jc * nzf, j1 = j0 + nzf;
            double *restrict x00 = out_x + b0 + j0, *restrict x01 = out_x + b0 + j1;
            double *restrict x10 = out_x + b1 + j0, *restrict x11 = out_x + b1 + j1;
            const double *restrict ec_row = ec + (ic * nyc + jc) * nzc;
            for (int kc = 0; kc < nzc; ++kc) {
                double v = ec_row[kc];
                int k0 = 2 * kc, k1 = k0 + 1;
                x00[k0] += v; x00[k1] += v;
                x01[k0] += v; x01[k1] += v;
                x10[k0] += v; x10[k1] += v;
                x11[k0] += v; x11[k1] += v;
            }
        }
    }

    jacobi_step(L, out_x, b, w2, x2);
    jacobi_step(L, x2, b, w1, out_x);
}

int helmholtz_mg_pcg(
    int nx, int ny, int nz,
    double hx, double hy, double hz,
    int periodic,
    const double *rhs,
    const double *ell2,
    double tol,
    int maxiter,
    double *x_out,
    int *iters_out
) {
    if (nx <= 0 || ny <= 0 || nz <= 0 || hx <= 0.0 || hy <= 0.0 || hz <= 0.0 || maxiter <= 0) {
        return -1;
    }
    const int N = nx * ny * nz;
    const int sy = nz, sx = ny * nz;
    const double lam_a = 0.40, lam_b = 2.0;
    const double cc = 0.5 * (lam_a + lam_b);
    const double dd = 0.5 * (lam_b - lam_a) / 1.4142135623730951;
    const double w1 = 1.0 / (cc + dd);
    const double w2 = 1.0 / (cc - dd);

    Level levels[12];
    memset(levels, 0, sizeof(levels));

    Level *L0 = &levels[0];
    L0->nx = nx; L0->ny = ny; L0->nz = nz; L0->N = N; L0->periodic = periodic;
    L0->mass = NULL;
    L0->cx = (double *)calloc((size_t)N, sizeof(double));
    L0->cy = (double *)calloc((size_t)N, sizeof(double));
    L0->cz = (double *)calloc((size_t)N, sizeof(double));
    L0->diag = (double *)malloc((size_t)N * sizeof(double));
    L0->inv_diag = (double *)malloc((size_t)N * sizeof(double));
    L0->x2 = (double *)malloc((size_t)N * sizeof(double));
    L0->r = (double *)malloc((size_t)N * sizeof(double));
    if (!L0->cx || !L0->cy || !L0->cz || !L0->diag || !L0->inv_diag || !L0->x2 || !L0->r) {
        free_levels(levels, 1);
        return -2;
    }

    const double inv2hx2 = 0.5 / (hx * hx), inv2hy2 = 0.5 / (hy * hy), inv2hz2 = 0.5 / (hz * hz);
    for (int i = 0; i < nx; ++i) {
        int ip = (i + 1 < nx) ? (i + 1) : (periodic ? 0 : -1);
        for (int j = 0; j < ny; ++j) {
            int jp = (j + 1 < ny) ? (j + 1) : (periodic ? 0 : -1);
            int bij = i * sx + j * sy;
            for (int k = 0; k < nz; ++k) {
                int p = bij + k;
                double ep = ell2[p];
                if (ip >= 0) L0->cx[p] = inv2hx2 * (ep + ell2[ip * sx + j * sy + k]);
                if (jp >= 0) L0->cy[p] = inv2hy2 * (ep + ell2[i * sx + jp * sy + k]);
                if (k + 1 < nz) L0->cz[p] = inv2hz2 * (ep + ell2[p + 1]);
                else if (periodic) L0->cz[p] = inv2hz2 * (ep + ell2[bij]);
            }
        }
    }
    build_diag(L0);

    int n_levels = 1;
    while (n_levels < 10) {
        Level *cur = &levels[n_levels - 1];
        int mdim = cur->nx < cur->ny ? cur->nx : cur->ny;
        if (cur->nz < mdim) mdim = cur->nz;
        if (mdim <= 6 || (cur->nx & 1) || (cur->ny & 1) || (cur->nz & 1)) break;
        if (!coarsen_level(cur, &levels[n_levels], 0.55)) break;
        cur->rc = (double *)malloc((size_t)levels[n_levels].N * sizeof(double));
        if (!cur->rc) {
            free_levels(levels, n_levels + 1);
            return -2;
        }
        n_levels++;
    }
    if (levels[n_levels - 1].N <= 512) {
        build_cholesky(&levels[n_levels - 1]);
    }

    double *r = (double *)malloc((size_t)N * sizeof(double));
    double *z = (double *)malloc((size_t)N * sizeof(double));
    double *p = (double *)malloc((size_t)N * sizeof(double));
    double *Ap = (double *)malloc((size_t)N * sizeof(double));
    if (!r || !z || !p || !Ap) {
        free(r); free(z); free(p); free(Ap);
        free_levels(levels, n_levels);
        return -2;
    }

    double bnorm2 = 0.0;
    for (int i = 0; i < N; ++i) {
        x_out[i] = 0.0;
        r[i] = rhs[i];
        bnorm2 += rhs[i] * rhs[i];
    }
    const double tol2 = tol * tol * bnorm2;
    int it = 0;
    if (bnorm2 > 0.0) {
        vcycle_cheb2(levels, n_levels, 0, r, z, w1, w2);
        double rz = 0.0;
        for (int i = 0; i < N; ++i) { p[i] = z[i]; rz += r[i] * z[i]; }
        if (rz > 0.0) {
            for (it = 1; it <= maxiter; ++it) {
                apply_fv(L0, p, Ap);
                double pAp = 0.0;
                for (int i = 0; i < N; ++i) pAp += p[i] * Ap[i];
                if (pAp <= 0.0) break;
                double alpha = rz / pAp;
                double r2 = 0.0;
                for (int i = 0; i < N; ++i) {
                    x_out[i] += alpha * p[i];
                    double ri = r[i] - alpha * Ap[i];
                    r[i] = ri;
                    r2 += ri * ri;
                }
                if (r2 <= tol2) break;
                vcycle_cheb2(levels, n_levels, 0, r, z, w1, w2);
                double rz_new = 0.0;
                for (int i = 0; i < N; ++i) rz_new += r[i] * z[i];
                if (rz_new <= 0.0) break;
                double beta = rz_new / rz;
                for (int i = 0; i < N; ++i) p[i] = z[i] + beta * p[i];
                rz = rz_new;
            }
        }
    }
    if (iters_out) *iters_out = it;

    free(r); free(z); free(p); free(Ap);
    free_levels(levels, n_levels);
    return 0;
}
