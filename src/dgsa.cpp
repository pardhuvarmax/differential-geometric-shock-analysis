// dgsa.cpp - two-dimensional compressible Euler solver on structured grids, written to ask which part of a
// shock-capturing scheme bends the shock. Steady cases with an exact or shock-fitted reference shape.
//
// usage: dgsa case=NAME out=STEM [key=value ...]      (cases/cases.txt lists every run of this repository)
//
//   case     sod     shock tube along x, against the exact Riemann solution (T1)
//            vortex  isentropic vortex on a periodic square, prints the error and writes no field (T2)
//            tube    Riemann problem or moving shock, at an angle to the grid (T1, T3)
//            wedge   attached oblique shock on a ramp, in axes that follow the ramp (T5)
//            cyl     blunt circular cylinder, front half, symmetric about y = 0 (T6)
//   rec      0 first order, 1 MUSCL in primitive variables, 2 WENO5-JS, 3 WENO5-Z, 4 TENO5
//            (2-4 in local characteristic variables)
//   lim      limiter of MUSCL: 0 minmod, 1 van Leer, 2 van Albada
//   flux     0 HLLC, 1 HLLE
//   n, nj    cells along the wall (cyl: over 90 degrees) and away from it
//   M        Mach number            th       wedge: ramp angle in degrees
//   grid     wedge: 0 square cells, 1 rays from the leading edge, one family parallel to the shock
//   shape    cyl: file with a front that the grid lines follow (data/reference/front_6.txt)
//   off      position of the shock in its cell, 0 to 1 (cyl: grid shift in radial cells; wedge grid=1)
//   cfl      Courant number (0.5)   it       largest number of steps      tol   density residual to stop at
//   start    first-order steps at the beginning
//   ns, ds   number of density snapshots at the end and the steps between them
//   t        end time (sod, vortex, tube)
//   rl ul pl rr ur pr   tube: left and right states; Ms > 0 replaces them by a shock of that Mach number that
//                       runs into gas at rest with rho = 1 and p = 1 / 1.4
//   a, b     tube: the front is turned by atan(a / b); nj must be a multiple of b
//   L, x0    tube: length of the domain and where the front meets y = 0 (n is cells per unit length)
//   noise    tube: relative amplitude of random density disturbances ahead of the front
//
// Method: finite volumes with one flux per face, third-order strong-stability-preserving Runge-Kutta, local
// time steps for the steady cases. A face falls back to first order if a reconstructed density or pressure is
// not positive, and a cell to first-order HLLE fluxes if a stage would leave it so; both are counted and printed
// ("repaired" only if it happened). Reconstruction and HLLC are those of the shock-interactions repository.
// The tube writes ns snapshots at equal times from the fraction "from" of the end time (0.5) to the end.
// Output: STEM.bin (field), STEM.snap (snapshots), STEM.log (step, residual, fallbacks). See docs/data_format.md.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <string>
#include <vector>
using namespace std;
typedef double D;
static const D g = 1.4;
static int REC = 1, LIM = 2;
static bool HLL = true;
static const D CT = 1e-5; // cut-off of the TENO weights
struct V4 {
    D v[4];
    D &operator[](int i) {
        return v[i];
    }
    const D &operator[](int i) const {
        return v[i];
    }
};
static inline D pres(const V4 &U) {
    return (g - 1) * (U[3] - 0.5 * (U[1] * U[1] + U[2] * U[2]) / U[0]);
}
static inline V4 prim(const V4 &U) {
    return {{U[0], U[1] / U[0], U[2] / U[0], pres(U)}};
}
static inline V4 cons(D r, D u, D v, D p) {
    return {{r, r * u, r * v, p / (g - 1) + 0.5 * r * (u * u + v * v)}};
}
// fifth-order value at the right face of cell c from the averages a..e of five cells
static inline D rec5(D a, D b, D c, D d, D e) {
    D q0 = (2 * a - 7 * b + 11 * c) / 6, q1 = (-b + 5 * c + 2 * d) / 6, q2 = (2 * c + 5 * d - e) / 6;
    D b0 = 13. / 12 * (a - 2 * b + c) * (a - 2 * b + c) + .25 * (a - 4 * b + 3 * c) * (a - 4 * b + 3 * c);
    D b1 = 13. / 12 * (b - 2 * c + d) * (b - 2 * c + d) + .25 * (b - d) * (b - d);
    D b2 = 13. / 12 * (c - 2 * d + e) * (c - 2 * d + e) + .25 * (3 * c - 4 * d + e) * (3 * c - 4 * d + e);
    D w0, w1, w2;
    if (REC == 2) {
        const D ep = 1e-6;
        w0 = .1 / ((ep + b0) * (ep + b0));
        w1 = .6 / ((ep + b1) * (ep + b1));
        w2 = .3 / ((ep + b2) * (ep + b2));
    } else if (REC == 3) {
        D t = fabs(b0 - b2);
        const D ep = 1e-40;
        D r0 = t / (b0 + ep), r1 = t / (b1 + ep), r2 = t / (b2 + ep);
        w0 = .1 * (1 + r0 * r0);
        w1 = .6 * (1 + r1 * r1);
        w2 = .3 * (1 + r2 * r2);
    } else {
        D t = fabs(b0 - b2);
        const D ep = 1e-40;
        auto p6 = [](D x) {
            D y = x * x * x;
            return y * y;
        };
        // scaled to avoid overflow
        D r0 = 1 + t / (b0 + ep), r1 = 1 + t / (b1 + ep), r2 = 1 + t / (b2 + ep);
        D m = max(r0, max(r1, r2));
        D g0 = p6(r0 / m), g1 = p6(r1 / m), g2 = p6(r2 / m);
        D s = CT * (g0 + g1 + g2);
        w0 = g0 < s ? 0 : .1;
        w1 = g1 < s ? 0 : .6;
        w2 = g2 < s ? 0 : .3;
    }
    D s = w0 + w1 + w2;
    return (w0 * q0 + w1 * q1 + w2 * q2) / s;
}
static inline D slope(D a, D b) {
    D p = a * b;
    if (p <= 0)
        return 0;
    if (LIM == 0)
        return fabs(a) < fabs(b) ? a : b;
    if (LIM == 1)
        return 2 * p / (a + b);
    return p * (a + b) / (a * a + b * b); // van Albada
}
static long long NFB = 0;
static inline bool okst(const V4 &U) {
    return U[0] > 1e-10 && pres(U) > 1e-10;
}
// reconstruct states at the face between c[2] and c[3] of six cells
static inline void recon(const V4 *c, D nx, D ny, V4 &L, V4 &R) {
    if (REC == 0) {
        L = c[2];
        R = c[3];
        return;
    }
    if (REC == 1) {
        V4 a = prim(c[1]), b = prim(c[2]), d = prim(c[3]), e = prim(c[4]);
        V4 l, r;
        for (int k = 0; k < 4; k++) {
            l[k] = b[k] + .5 * slope(b[k] - a[k], d[k] - b[k]);
            r[k] = d[k] - .5 * slope(d[k] - b[k], e[k] - d[k]);
        }
        L = cons(l[0], l[1], l[2], l[3]);
        R = cons(r[0], r[1], r[2], r[3]);
    } else {
        V4 a = prim(c[2]), b = prim(c[3]);
        D s = sqrt(b[0] / a[0]), w = 1 / (1 + s);
        D u = (a[1] + s * b[1]) * w, v = (a[2] + s * b[2]) * w,
          H = ((c[2][3] + a[3]) / a[0] + s * (c[3][3] + b[3]) / b[0]) * w;
        D k2 = .5 * (u * u + v * v), A = sqrt(max((g - 1) * (H - k2), 1e-12)), un = u * nx + v * ny,
          ut = -u * ny + v * nx, b1 = (g - 1) / (A * A), b2 = k2 * b1;
        D l[4][4] = {{.5 * (b2 + un / A), -.5 * (b1 * u + nx / A), -.5 * (b1 * v + ny / A), .5 * b1},
                     {1 - b2, b1 * u, b1 * v, -b1},
                     {-ut, -ny, nx, 0},
                     {.5 * (b2 - un / A), -.5 * (b1 * u - nx / A), -.5 * (b1 * v - ny / A), .5 * b1}};
        D r[4][4] = {{1, 1, 0, 1},
                     {u - A * nx, u, -ny, u + A * nx},
                     {v - A * ny, v, nx, v + A * ny},
                     {H - un * A, k2, ut, H + un * A}};
        D W[6][4];
        for (int m = 0; m < 6; m++)
            for (int k = 0; k < 4; k++)
                W[m][k] = l[k][0] * c[m][0] + l[k][1] * c[m][1] + l[k][2] * c[m][2] + l[k][3] * c[m][3];
        D wl[4], wr[4];
        for (int k = 0; k < 4; k++) {
            wl[k] = rec5(W[0][k], W[1][k], W[2][k], W[3][k], W[4][k]);
            wr[k] = rec5(W[5][k], W[4][k], W[3][k], W[2][k], W[1][k]);
        }
        for (int k = 0; k < 4; k++) {
            L[k] = R[k] = 0;
            for (int m = 0; m < 4; m++) {
                L[k] += r[k][m] * wl[m];
                R[k] += r[k][m] * wr[m];
            }
        }
    }
    if (!okst(L) || !okst(R)) {
        L = c[2];
        R = c[3];
#pragma omp atomic
        NFB++;
    }
}
static inline V4 pflux(const V4 &U, D nx, D ny) {
    V4 w = prim(U);
    D un = w[1] * nx + w[2] * ny;
    return {{U[0] * un, U[1] * un + w[3] * nx, U[2] * un + w[3] * ny, (U[3] + w[3]) * un}};
}
static inline V4 riem(const V4 &L, const V4 &R, D nx, D ny, bool hll) {
    V4 a = prim(L), b = prim(R);
    D uL = a[1] * nx + a[2] * ny, uR = b[1] * nx + b[2] * ny, aL = sqrt(g * a[3] / a[0]),
      aR = sqrt(g * b[3] / b[0]);
    D s = sqrt(b[0] / a[0]), w = 1 / (1 + s), u = (a[1] + s * b[1]) * w, v = (a[2] + s * b[2]) * w,
      H = ((L[3] + a[3]) / a[0] + s * (R[3] + b[3]) / b[0]) * w;
    D A = sqrt(max((g - 1) * (H - .5 * (u * u + v * v)), 1e-12)), un = u * nx + v * ny,
      SL = min(uL - aL, un - A), SR = max(uR + aR, un + A);
    if (SL >= 0)
        return pflux(L, nx, ny);
    if (SR <= 0)
        return pflux(R, nx, ny);
    if (hll) {
        V4 f = pflux(L, nx, ny), h = pflux(R, nx, ny), o;
        for (int k = 0; k < 4; k++)
            o[k] = (SR * f[k] - SL * h[k] + SL * SR * (R[k] - L[k])) / (SR - SL);
        return o;
    }
    D SM =
        (b[3] - a[3] + a[0] * uL * (SL - uL) - b[0] * uR * (SR - uR)) / (a[0] * (SL - uL) - b[0] * (SR - uR));
    const V4 &U = SM >= 0 ? L : R;
    V4 q = SM >= 0 ? a : b;
    D S = SM >= 0 ? SL : SR, uk = SM >= 0 ? uL : uR;
    V4 f = pflux(U, nx, ny);
    D c = q[0] * (S - uk) / (S - SM);
    V4 st = {{c, c * (q[1] + (SM - uk) * nx), c * (q[2] + (SM - uk) * ny),
              c * (U[3] / q[0] + (SM - uk) * (SM + q[3] / (q[0] * (S - uk))))}};
    for (int k = 0; k < 4; k++)
        f[k] += S * (st[k] - U[k]);
    return f;
}

struct Sim {
    int ni, nj, cas = 0; // cas: 0 vortex 1 sod 2 wedge 3 cylinder 4 tube
    int shift = 0;       // tube: cells by which the flow moves along x over the height of the domain
    vector<D> x, y, vol, ilx, ily, jlx, jly, dt;
    vector<V4> U, U0, Us, Rh, Fi, Gj;
    long long NFIX = 0; // cell updates repaired because density or pressure was not positive
    vector<V4> left; // wedge, grid=1: inflow state of each row
    V4 inf;
    int id(int i, int j) const {
        return (j + 3) * (ni + 6) + i + 3;
    }
    int nd(int i, int j) const {
        return j * (ni + 1) + i;
    }
    void init(int a, int b) {
        ni = a;
        nj = b;
        x.resize((ni + 1) * (nj + 1));
        y = x;
        U.resize((ni + 6) * (nj + 6));
        U0 = Rh = U;
        Fi.resize((ni + 1) * nj);
        Gj.resize(ni * (nj + 1));
        dt.resize(ni * nj);
    }
    void metrics() {
        vol.resize(ni * nj);
        ilx.resize((ni + 1) * nj);
        ily = ilx;
        jlx.resize(ni * (nj + 1));
        jly = jlx;
        for (int j = 0; j < nj; j++)
            for (int i = 0; i <= ni; i++) {
                int a = nd(i, j), b = nd(i, j + 1);
                ilx[j * (ni + 1) + i] = y[b] - y[a];
                ily[j * (ni + 1) + i] = -(x[b] - x[a]);
            }
        for (int j = 0; j <= nj; j++)
            for (int i = 0; i < ni; i++) {
                int a = nd(i, j), b = nd(i + 1, j);
                jlx[j * ni + i] = -(y[b] - y[a]);
                jly[j * ni + i] = x[b] - x[a];
            }
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < ni; i++) {
                int a = nd(i, j), b = nd(i + 1, j), c = nd(i + 1, j + 1), d = nd(i, j + 1);
                vol[j * ni + i] = .5 * ((x[c] - x[a]) * (y[d] - y[b]) - (x[d] - x[b]) * (y[c] - y[a]));
            }
    }
    static V4 mirror(V4 b, D nx, D ny) {
        D m = b[1] * nx + b[2] * ny;
        b[1] -= 2 * m * nx;
        b[2] -= 2 * m * ny;
        return b;
    }
    void bc() {
        if (cas == 0) {
            for (int j = 0; j < nj; j++)
                for (int k = 1; k <= 3; k++) {
                    U[id(-k, j)] = U[id(ni - k, j)];
                    U[id(ni - 1 + k, j)] = U[id(k - 1, j)];
                }
            for (int i = 0; i < ni; i++)
                for (int k = 1; k <= 3; k++) {
                    U[id(i, -k)] = U[id(i, nj - k)];
                    U[id(i, nj - 1 + k)] = U[id(i, k - 1)];
                }
            return;
        }
        if (cas == 4) { // the flow repeats itself along the front, which needs no boundary condition there
            for (int j = 0; j < nj; j++)
                for (int k = 1; k <= 3; k++) {
                    U[id(-k, j)] = U[id(0, j)];
                    U[id(ni - 1 + k, j)] = U[id(ni - 1, j)];
                }
            for (int i = 0; i < ni; i++)
                for (int k = 1; k <= 3; k++) {
                    U[id(i, -k)] = U[id(min(ni - 1, max(0, i - shift)), nj - k)];
                    U[id(i, nj - 1 + k)] = U[id(min(ni - 1, max(0, i + shift)), k - 1)];
                }
            return;
        }
        for (int j = 0; j < nj; j++)
            for (int k = 1; k <= 3; k++) {
                U[id(-k, j)] = cas == 3   ? mirror(U[id(k - 1, j)], 0, 1)
                               : cas == 2 ? (left.empty() ? inf : left[j])
                                          : U[id(0, j)];
                U[id(ni - 1 + k, j)] = U[id(ni - 1, j)];
            }
        for (int i = 0; i < ni; i++) {
            D l = hypot(jlx[i], jly[i]), nx = jlx[i] / l, ny = jly[i] / l;
            for (int k = 1; k <= 3; k++) {
                U[id(i, -k)] = mirror(U[id(i, min(k, nj) - 1)], nx, ny);
                U[id(i, nj - 1 + k)] = cas == 1 ? U[id(i, nj - 1)] : inf;
            }
        }
    }
    void rhs() {
        bc();
#pragma omp parallel
        {
#pragma omp for
            for (int j = 0; j < nj; j++)
                for (int i = 0; i <= ni; i++) {
                    int q = j * (ni + 1) + i;
                    D l = hypot(ilx[q], ily[q]), nx = ilx[q] / l, ny = ily[q] / l;
                    V4 L, R;
                    recon(&U[id(i - 3, j)], nx, ny, L, R);
                    V4 f = riem(L, R, nx, ny, HLL);
                    for (int k = 0; k < 4; k++)
                        Fi[q][k] = f[k] * l;
                }
#pragma omp for
            for (int j = 0; j <= nj; j++)
                for (int i = 0; i < ni; i++) {
                    int q = j * ni + i;
                    D l = hypot(jlx[q], jly[q]), nx = jlx[q] / l, ny = jly[q] / l;
                    V4 s[6], L, R;
                    for (int m = 0; m < 6; m++)
                        s[m] = U[id(i, j - 3 + m)];
                    recon(s, nx, ny, L, R);
                    V4 f = riem(L, R, nx, ny, HLL);
                    if ((cas == 2 || cas == 3) && j == 0) { // slip wall: pressure only, from the symmetric Riemann problem
                        D p = nx * f[1] + ny * f[2];
                        f = {{0, p * nx, p * ny, 0}};
                    }
                    for (int k = 0; k < 4; k++)
                        Gj[q][k] = f[k] * l;
                }
#pragma omp for
            for (int j = 0; j < nj; j++)
                for (int i = 0; i < ni; i++)
                    for (int k = 0; k < 4; k++)
                        Rh[id(i, j)][k] = -(Fi[j * (ni + 1) + i + 1][k] - Fi[j * (ni + 1) + i][k] +
                                            Gj[(j + 1) * ni + i][k] - Gj[j * ni + i][k]) /
                                          vol[j * ni + i];
        }
    }
    // largest stable step of every cell; returns the smallest
    D steps(D cfl) {
        D m = 1e99;
        if (!isfinite(U[id(0, 0)][0]))
            return NAN;
#pragma omp parallel for reduction(min : m)
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < ni; i++) {
                V4 w = prim(U[id(i, j)]);
                int e = j * (ni + 1) + i, f = j * ni + i;
                D a = sqrt(g * w[3] / w[0]), ax = .5 * (ilx[e] + ilx[e + 1]), ay = .5 * (ily[e] + ily[e + 1]),
                  bx = .5 * (jlx[f] + jlx[f + ni]), by = .5 * (jly[f] + jly[f + ni]);
                dt[f] = cfl * vol[f] /
                        (fabs(w[1] * ax + w[2] * ay) + a * hypot(ax, ay) + fabs(w[1] * bx + w[2] * by) +
                         a * hypot(bx, by));
                m = min(m, dt[f]);
            }
        return m;
    }
    // Cells that a stage leaves with a non-positive density or pressure get first-order HLLE fluxes on all four
    // faces, and the stage is repeated for them and their neighbours. Conservative; the same for every scheme.
    void repair(D a0, D fixed) {
        for (int pass = 0; pass < 20; pass++) {
            vector<int> bad;
            for (int j = 0; j < nj; j++)
                for (int i = 0; i < ni; i++)
                    if (!(U[id(i, j)][0] > 1e-10) || !(pres(U[id(i, j)]) > 1e-10))
                        bad.push_back(j * ni + i);
            if (bad.empty())
                return;
            NFIX += bad.size();
            vector<char> redo(ni * nj, 0);
            auto face = [&](V4 &F, int a, int b, D lx, D ly) {
                D l = hypot(lx, ly);
                F = riem(Us[a], Us[b], lx / l, ly / l, true);
                for (int k = 0; k < 4; k++)
                    F[k] *= l;
            };
            auto mark = [&](int i, int j) {
                if (i >= 0 && j >= 0 && i < ni && j < nj)
                    redo[j * ni + i] = 1;
            };
            for (int c : bad) {
                int i = c % ni, j = c / ni;
                for (int e = 0; e < 2; e++) {
                    int q = j * (ni + 1) + i + e;
                    face(Fi[q], id(i + e - 1, j), id(i + e, j), ilx[q], ily[q]);
                    q = (j + e) * ni + i;
                    if (j + e > 0 || (cas != 2 && cas != 3)) // the wall flux stays
                        face(Gj[q], id(i, j + e - 1), id(i, j + e), jlx[q], jly[q]);
                }
                mark(i, j);
                mark(i - 1, j);
                mark(i + 1, j);
                mark(i, j - 1);
                mark(i, j + 1);
            }
            for (int j = 0; j < nj; j++)
                for (int i = 0; i < ni; i++)
                    if (redo[j * ni + i]) {
                        int a = id(i, j);
                        D h = (fixed > 0 ? fixed : dt[j * ni + i]) / vol[j * ni + i];
                        for (int k = 0; k < 4; k++)
                            U[a][k] = a0 * U0[a][k] +
                                      (1 - a0) * (Us[a][k] - h * (Fi[j * (ni + 1) + i + 1][k] - Fi[j * (ni + 1) + i][k] +
                                                                  Gj[(j + 1) * ni + i][k] - Gj[j * ni + i][k]));
                    }
        }
    }
    // one Runge-Kutta step; fixed > 0 is a common step, otherwise local steps; returns the density residual
    D step(D fixed) {
        U0 = U;
        D res = 0;
        const D A[3] = {0, .75, 1. / 3};
        for (int s = 0; s < 3; s++) {
            rhs();
            Us = U;
#pragma omp parallel for reduction(+ : res)
            for (int j = 0; j < nj; j++)
                for (int i = 0; i < ni; i++) {
                    int a = id(i, j);
                    D h = fixed > 0 ? fixed : dt[j * ni + i];
                    for (int k = 0; k < 4; k++)
                        U[a][k] = A[s] * U0[a][k] + (1 - A[s]) * (U[a][k] + h * Rh[a][k]);
                    if (s == 0)
                        res += Rh[a][0] * Rh[a][0];
                }
            repair(A[s], fixed);
        }
        return sqrt(res / (ni * nj));
    }
    void dump(string f) {
        FILE *o = fopen((f + ".bin").c_str(), "wb");
        int h[2] = {ni, nj};
        fwrite(h, 4, 2, o);
        fwrite(x.data(), 8, x.size(), o);
        fwrite(y.data(), 8, y.size(), o);
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < ni; i++) {
                V4 w = prim(U[id(i, j)]);
                fwrite(w.v, 8, 4, o);
            }
        fclose(o);
    }
};
// angle of the weak oblique shock for a ramp of th radians, by bisection between the Mach angle and the maximum
static D shock_angle(D M, D th) {
    auto turn = [&](D b) {
        D m = M * M * sin(b) * sin(b);
        return atan(2 / tan(b) * (m - 1) / (M * M * (g + cos(2 * b)) + 2));
    };
    D a = asin(1 / M), b = a;
    while (b < M_PI / 2 && turn(b + 1e-4) > turn(b))
        b += 1e-4;
    for (int k = 0; k < 100; k++) {
        D c = .5 * (a + b);
        (turn(c) < th ? a : b) = c;
    }
    return a;
}
// Riemann problem or moving shock whose front is turned by atan(a / b). The start is the exact cell average.
static int tube(Sim &S, int n, D cfl, const string &out, const function<D(string, D)> &G) {
    int a = G("a", 0), b = G("b", 1), nj = G("nj", 4 * b), ni = lround(n * G("L", 1)), ns = G("ns", 10);
    if (nj % b || nj < 4) {
        fprintf(stderr, "nj must be a multiple of b and at least 4\n");
        return 2;
    }
    D t0 = G("from", .5), ca = b / hypot(a, b), sa = a / hypot(a, b), x0 = G("x0", .5) * n, T = G("t", .2), Ms = G("Ms", 0);
    D l[3] = {G("rl", 1), G("ul", 0), G("pl", 1)}, r[3] = {G("rr", .125), G("ur", 0), G("pr", .1)};
    if (Ms > 0) {
        r[0] = 1;
        r[1] = 0;
        r[2] = 1 / g;
        l[0] = (g + 1) * Ms * Ms / ((g - 1) * Ms * Ms + 2);
        l[1] = Ms * (1 - 1 / l[0]);
        l[2] = (1 + 2 * g / (g + 1) * (Ms * Ms - 1)) / g;
    }
    S.cas = 4;
    S.shift = nj / b * a;
    S.init(ni, nj);
    for (int j = 0; j <= nj; j++)
        for (int i = 0; i <= ni; i++) {
            S.x[S.nd(i, j)] = (D)i / n;
            S.y[S.nd(i, j)] = (D)j / n;
        }
    S.metrics();
    V4 A = cons(l[0], l[1] * ca, l[1] * sa, l[2]), B = cons(r[0], r[1] * ca, r[1] * sa, r[2]);
    unsigned long long seed = 1;
    D noise = G("noise", 0);
    for (int j = 0; j < nj; j++)
        for (int i = 0; i < ni; i++) {
            D f = 0, c = x0 - (D)((long)i * b + (long)j * a) / b; // same number in all cells that see the same flow
            for (int k = 0; k < 1000; k++)
                f += min(1., max(0., c - (k + .5) / 1000 * a / b)) / 1000;
            V4 &u = S.U[S.id(i, j)];
            for (int k = 0; k < 4; k++)
                u[k] = f * A[k] + (1 - f) * B[k];
            if (noise > 0 && f == 0) {
                seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
                V4 w = prim(u);
                u = cons(w[0] * (1 + noise * ((D)(seed >> 33) / (1ULL << 30) - 1)), w[1], w[2], w[3]);
            }
        }
    FILE *sn = fopen((out + ".snap").c_str(), "wb");
    int it = 0;
    D t = 0;
    for (int k = 1; k <= ns; k++) {
        D te = T * (t0 + (1 - t0) * k / ns);
        while (t < te - 1e-12) {
            D d = min(S.steps(cfl), te - t);
            if (!(d > 0)) {
                printf("NaN at step %d\n", it);
                return 1;
            }
            S.step(d);
            t += d;
            it++;
        }
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < ni; i++) {
                float q = S.U[S.id(i, j)][0];
                fwrite(&q, 4, 1, sn);
            }
    }
    fclose(sn);
    S.dump(out);
    printf("%s it=%d residual=0 fallbacks=%lld snapshots=%d cells=%d", out.c_str(), it, NFB, ns, ni * nj);
    printf(S.NFIX ? " repaired=%lld\n" : "\n", S.NFIX);
    for (int j = 0; j < nj; j++)
        for (int i = 0; i < ni; i++)
            if (!okst(S.U[S.id(i, j)])) {
                printf("NaN in the final field\n");
                return 1;
            }
    return 0;
}
static int vortex(Sim &S, int n, D cfl) {
    S.init(n, n);
    for (int j = 0; j <= n; j++)
        for (int i = 0; i <= n; i++) {
            S.x[S.nd(i, j)] = 10. * i / n;
            S.y[S.nd(i, j)] = 10. * j / n;
        }
    S.metrics();
    const D gx[5] = {0, .5384693101056831, -.5384693101056831, .9061798459386640, -.9061798459386640},
            gw[5] = {.5688888888888889, .4786286704993665, .4786286704993665, .2369268850561891,
                     .2369268850561891},
            h = 10. / n;
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++) {
            V4 A = {{0, 0, 0, 0}};
            for (int a = 0; a < 5; a++)
                for (int b = 0; b < 5; b++) {
                    D X = (i + .5 + .5 * gx[a]) * h - 5, Y = (j + .5 + .5 * gx[b]) * h - 5, r2 = X * X + Y * Y,
                      e = exp(.5 * (1 - r2)), T = 1 - (g - 1) * 25 / (8 * g * M_PI * M_PI) * exp(1 - r2),
                      r = pow(T, 1 / (g - 1));
                    V4 q = cons(r, 1 - 5 / (2 * M_PI) * e * Y, 1 + 5 / (2 * M_PI) * e * X, r * T);
                    for (int k = 0; k < 4; k++)
                        A[k] += .25 * gw[a] * gw[b] * q[k];
                }
            S.U[S.id(i, j)] = A;
        }
    vector<V4> E = S.U;
    for (D t = 0; t < 10 - 1e-12;) {
        D d = min(S.steps(cfl) * pow(20. / n, 2. / 3), 10 - t); // keeps the error in time below that in space
        S.step(d);
        t += d;
    }
    D e1 = 0;
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++)
            e1 += fabs(S.U[S.id(i, j)][0] - E[S.id(i, j)][0]) / n / n;
    printf("vortex rec=%d n=%d L1=%.6e\n", REC, n, e1);
    return 0;
}
int main(int c, char **v) {
    map<string, string> o;
    for (int i = 1; i < c; i++) {
        string s = v[i];
        auto p = s.find('=');
        if (p == string::npos)
            continue;
        o[s.substr(0, p)] = s.substr(p + 1);
    }
    auto G = [&](string k, D d) { return o.count(k) ? atof(o[k].c_str()) : d; };
    string cs = o["case"], out = o["out"];
    if ((cs != "vortex" && cs != "sod" && cs != "wedge" && cs != "cyl" && cs != "tube") || (cs != "vortex" && out.empty())) {
        fprintf(stderr, "usage: dgsa case=sod|vortex|tube|wedge|cyl out=STEM [key=value ...], see src/dgsa.cpp\n");
        return 2;
    }
    const int rec = REC = G("rec", 1);
    LIM = G("lim", 2);
    HLL = G("flux", 1);
    Sim S;
    D cfl = G("cfl", .5), M = G("M", 6);
    int n = G("n", 48), nj;
    if (cs == "vortex") {
        HLL = G("flux", 0);
        return vortex(S, n, cfl);
    }
    if (cs == "tube")
        return tube(S, n, cfl, out, G);
    if (cs == "sod") {
        S.cas = 1;
        S.init(n, 1);
        for (int j = 0; j <= 1; j++)
            for (int i = 0; i <= n; i++) {
                S.x[S.nd(i, j)] = (D)i / n;
                S.y[S.nd(i, j)] = (D)j / n;
            }
        S.metrics();
        for (int i = 0; i < n; i++)
            S.U[S.id(i, 0)] = i < n / 2 ? cons(1, 0, 0, 1) : cons(.125, 0, 0, .1);
        for (D t = 0, T = G("t", .2); t < T - 1e-12;) {
            D d = min(S.steps(cfl), T - t);
            S.step(d);
            t += d;
        }
        S.dump(out);
        printf("sod rec=%d n=%d fallbacks=%lld\n", REC, n, NFB);
        return 0;
    }
    if (cs == "wedge") { // axes along and normal to the ramp, leading edge at the origin
        S.cas = 2;
        D th = G("th", 20) * M_PI / 180, be = shock_angle(M, th), ph = be - th, off = G("off", 0);
        nj = G("nj", n / 4);
        S.init(n, nj);
        bool rays = G("grid", 0);
        D H = (D)nj / n, dph = ph / (nj / 2 + off);
        for (int j = 0; j <= nj; j++)
            for (int i = 0; i <= n; i++) {
                D s = (D)i / n, r = .25 + s;
                S.x[S.nd(i, j)] = rays ? r * cos(j * dph) : s;
                S.y[S.nd(i, j)] = rays ? r * sin(j * dph) : H * j / nj;
            }
        S.metrics();
        S.inf = cons(1, M * cos(th), -M * sin(th), 1 / g);
        D m = M * sin(be), pr = 1 + 2 * g / (g + 1) * (m * m - 1), rr = (g + 1) * m * m / ((g - 1) * m * m + 2),
          un = m / rr, ut = M * cos(be);
        V4 ps = cons(rr, ut * cos(ph) + un * sin(ph), 0, pr / g);
        if (rays)
            for (int j = 0; j < nj; j++) { // exact inflow; the cell that holds the shock gets the average
                D f = min(1., max(0., ph / dph - j));
                V4 w;
                for (int k = 0; k < 4; k++)
                    w[k] = f * ps[k] + (1 - f) * S.inf[k];
                S.left.push_back(w);
            }
        for (auto &u : S.U)
            u = S.inf;
        printf("shock angle %.6f to the ramp %.6f, density ratio %.6f, pressure ratio %.6f\n", be * 180 / M_PI,
               ph * 180 / M_PI, rr, pr);
    } else {
        S.cas = 3;
        nj = G("nj", 5 * n);
        S.init(n, nj);
        D rm = G("rmax", M < 8 ? 4 : 5), off = G("off", 0), e2 = exp(2.) - 1;
        vector<D> r(nj + 1), q;
        for (int j = 0; j <= nj; j++)
            r[j] = 1 + (rm - 1) * (exp(2. * j / nj) - 1) / e2; // the grid of the bow-shock pilot
        vector<D> front; // shape=FILE: range of angles and Chebyshev coefficients of a front for the grid to follow
        if (o.count("shape")) {
            FILE *fs = fopen(o["shape"].c_str(), "r");
            for (D z; fs && fscanf(fs, "%lf", &z) == 1;)
                front.push_back(z);
            if (front.empty()) {
                fprintf(stderr, "cannot read %s\n", o["shape"].c_str());
                return 2;
            }
        }
        auto radius = [&](D a) { // continued along its tangent in (angle, log radius) beyond the range
            auto in = [&](D b) {
                D v = 0;
                for (size_t k = 1; k < front.size(); k++)
                    v += front[k] * cos((k - 1) * acos(min(1., max(-1., b / front[0]))));
                return 1 + v;
            };
            D e = front[0], t = 1e-3;
            return a <= e ? in(a) : in(e) * exp((a - e) * log(in(e) / in(e - t)) / t);
        };
        q = r;
        for (int j = 1; j < nj; j++)
            q[j] += off * (r[j + 1] - r[j]);
        for (int j = 0; j <= nj; j++)
            for (int i = 0; i <= n; i++) {
                D a = M_PI / 2 * i / n, z = front.empty() ? q[j] : 1 + (q[j] - 1) * (radius(a) - 1) / (radius(0) - 1);
                S.x[S.nd(i, j)] = -z * cos(a);
                S.y[S.nd(i, j)] = i ? z * sin(a) : 0;
            }
        S.metrics();
        S.inf = cons(1, M, 0, 1 / g);
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < n; i++) { // free stream, brought to rest smoothly at the wall
                D f = tanh((.5 * (q[j] + q[j + 1]) - 1) / .1);
                S.U[S.id(i, j)] = cons(1, M * f, 0, 1 / g);
            }
    }
    auto T0 = chrono::steady_clock::now();
    int itmax = G("it", 20000), start = G("start", 500), ns = G("ns", 10), ds = G("ds", 500), it = 0, got = 0;
    D tol = G("tol", 1e-9), res = 0;
    FILE *lg = fopen((out + ".log").c_str(), "w"), *sn = fopen((out + ".snap").c_str(), "wb");
    while (it < itmax) {
        REC = it < start ? 0 : rec;
        S.steps(cfl);
        res = S.step(0);
        it++;
        if (!(res < 1e30)) {
            printf("NaN at step %d\n", it);
            return 1;
        }
        bool conv = it > start && res < tol;
        if (it % 200 == 0 || conv)
            fprintf(lg, "%d %.6e %lld\n", it, res, NFB);
        if (it > itmax - ns * ds && (itmax - it) % ds == 0) {
            for (int j = 0; j < nj; j++)
                for (int i = 0; i < n; i++) {
                    float q = S.U[S.id(i, j)][0];
                    fwrite(&q, 4, 1, sn);
                }
            got++;
        }
        if (conv)
            break;
    }
    fclose(lg);
    fclose(sn);
    if (res < tol) // steady: the final field says everything
        got = 0;
    if (!got)
        remove((out + ".snap").c_str());
    S.dump(out);
    D w = chrono::duration<D>(chrono::steady_clock::now() - T0).count();
    printf("%s it=%d residual=%.3e fallbacks=%lld snapshots=%d cells=%d Mcellstage/s=%.2f", out.c_str(), it, res,
           NFB, got, n * nj, 3e-6 * it * n * nj / w);
    printf(S.NFIX ? " repaired=%lld\n" : "\n", S.NFIX);
}
