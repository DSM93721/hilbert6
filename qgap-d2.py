"""
qgap-d2.py -- quantum Boltzmann (weak coupling) linearized operator spectral gap
================================================================================
Role: verify-qgap (round 8, line B, sub-attack (a))
Model: spatially homogeneous Uehling-Uhlenbeck / Nordheim operator Q(f) on T^d,
       dispersion eps(k)=|k|^2, two-body potential |V_hat|^2 = 1 (contact),
       Bose (sigma=+1) / Fermi (sigma=-1).
Equilibrium: f_eq(k) = z e^{-beta|k|^2} / (1 - sigma z e^{-beta|k|^2}), z=e^{beta mu}.
Linearization (paper arXiv:2212.03531, Yang-Zhou JFA 2024):
    F = M + N f,  N = sqrt(M (1 + sigma M)) = sqrt(z) e^{-beta|k|^2/2}/(1 - sigma z e^{-beta|k|^2})
    (L f)(k) = sum_{k1,k2,k3} [k+k1=k2+k3][|k|^2+|k1|^2=|k2|^2+|k3|^2] N(k1)N(k2)N(k3)
               * [f(k)/N(k) + f(k1)/N(k1) - f(k2)/N(k2) - f(k3)/N(k3)]
    L is self-adjoint, non-negative, kernel = span{ N, N k_x, N k_y, N |k|^2 } (d=2).
Discretization: k in Z^2, box [-K,K]^2, exact integer momentum+energy Kronecker.
This script assembles the operator matrix L (dense MxM), runs the three assembly
gates (symmetry, null-space pointwise, nullres after QR projection), and reports
the spectral gap = smallest positive eigenvalue after projecting out the kernel.

NOT a proof: numerical SUPPORT only.
"""

import numpy as np
import itertools
import sys

# ------------------------------------------------------------------------------
# geometry helpers
# ------------------------------------------------------------------------------

def sphere_table(dim, K):
    """u-table: R2 -> list of integer u (tuples) with |u|^2 = R2, |u_i| <= 2K."""
    maxc = 2 * K
    tab = {}
    for u in itertools.product(range(-maxc, maxc + 1), repeat=dim):
        R2 = sum(x * x for x in u)
        tab.setdefault(R2, []).append(u)
    return tab


def build_grid(dim, K):
    rng = range(-K, K + 1)
    ks = np.array([p for p in itertools.product(rng, repeat=dim)], dtype=np.float64)
    M = ks.shape[0]
    k_to_idx = {tuple(int(c) for c in k): i for i, k in enumerate(ks)}
    return ks, M, k_to_idx


def equilibrium(ks, sigma, z, beta=1.0):
    """f_eq and N = sqrt(f_eq (1 + sigma f_eq)) on the grid."""
    ksq = (ks ** 2).sum(axis=1)
    e = np.exp(-beta * ksq)
    f = z * e / (1.0 - sigma * z * e)
    N = np.sqrt(f * (1.0 + sigma * f))
    return f, N, ksq


def assemble_operator(ks, M, k_to_idx, N, dim, K, u_tab):
    """Assemble the operator matrix L (dense MxM) via sphere enumeration.

    (L f)(k) = sum_{collisions through k} N(k1)N(k2)N(k3)
               [f(k)/N(k) + f(k1)/N(k1) - f(k2)/N(k2) - f(k3)/N(k3)]
    """
    L = np.zeros((M, M))
    invN = 1.0 / N
    # precompute integer coords and per-axis range check data
    coords = np.round(ks).astype(np.int64)
    xmin, xmax = -K, K
    for i in range(M):
        k = coords[i]
        Ni_inv = invN[i]
        for j in range(M):
            k1 = coords[j]
            # P = k + k1 ; d = k - k1
            P = k + k1
            d = k - k1
            R2 = int(d[0] * d[0] + d[1] * d[1])
            for u in u_tab[R2]:
                # parity: u must satisfy u == P (mod 2) componentwise
                if (u[0] - P[0]) % 2 or (u[1] - P[1]) % 2:
                    continue
                k2x = (P[0] + u[0]) // 2
                k2y = (P[1] + u[1]) // 2
                k3x = (P[0] - u[0]) // 2
                k3y = (P[1] - u[1]) // 2
                if not (xmin <= k2x <= xmax and xmin <= k2y <= xmax):
                    continue
                if not (xmin <= k3x <= xmax and xmin <= k3y <= xmax):
                    continue
                m = k_to_idx[(k2x, k2y)]
                n = k_to_idx[(k3x, k3y)]
                # W0 = N(k1) N(k2) N(k3)
                W0 = N[j] * N[m] * N[n]
                # g(k)   term -> L[i,i]
                L[i, i] += W0 * Ni_inv
                # g(k1)  term -> L[i,j]
                L[i, j] += W0 * invN[j]
                # g(k2)  term -> L[i,m]
                L[i, m] -= W0 * invN[m]
                # g(k3)  term -> L[i,n]
                L[i, n] -= W0 * invN[n]
    return L


def null_vectors(ks, N, ksq, dim):
    """Null vectors of L: N * (collision invariants). d=2 -> {1, kx, ky, |k|^2}."""
    basis = []
    basis.append(N.copy())                       # mass
    for d_ in range(dim):                        # momentum
        basis.append(N * ks[:, d_])
    basis.append(N * ksq)                        # energy
    return [b.reshape(-1, 1) for b in basis]


def orthonormalize(cols):
    """QR of a list of column vectors -> orthonormal basis Q (M x n)."""
    A = np.hstack(cols)
    Q, R = np.linalg.qr(A, mode='reduced')
    return Q


def spectral_gap(L, ks, N, ksq, dim, verbose=True):
    """Run the three gates and return gap + diagnostics."""
    M = L.shape[0]
    out = {}

    # Gate 0: symmetry (self-adjointness)
    sym_err = np.abs(L - L.T).max()
    out['sym_err'] = sym_err
    Lsym = 0.5 * (L + L.T)

    # Gate 1: pointwise null-space conservation  L . (N * invariant) == 0
    cols = null_vectors(ks, N, ksq, dim)
    pointwise = []
    for c in cols:
        res = Lsym @ c
        pointwise.append(np.abs(res).max())
    out['pointwise'] = pointwise   # should be ~ machine eps * scale

    # scale for relative comparison
    scale = np.abs(Lsym).max()

    # Gate 2: explicit QR projection of null space
    Q = orthonormalize(cols)
    nullres = np.abs(Lsym @ Q).max()
    out['nullres'] = nullres
    P = np.eye(M) - Q @ Q.T
    Lproj = P.T @ Lsym @ P
    Lproj = 0.5 * (Lproj + Lproj.T)

    # eigenvalues
    ev = np.linalg.eigvalsh(Lproj)
    ev_sorted = np.sort(ev)
    # non-null eigenvalues (those not ~0)
    tol_zero = 1e-9 * max(1.0, scale)
    positive = ev[ev > tol_zero]
    out['n_zeros'] = int(np.sum(ev <= tol_zero))
    out['lambda_min'] = float(positive.min()) if positive.size else np.nan
    out['ev_min'] = float(ev.min())
    out['ev_max'] = float(ev.max())
    out['scale'] = float(scale)
    out['M'] = M

    if verbose:
        print(f"  M={M}  sym_err={sym_err:.3e}  nullres={nullres:.3e}  "
              f"n_zeros={out['n_zeros']}  lambda_min={out['lambda_min']:.6e}")
        print(f"  pointwise null residuals = {['%.2e' % p for p in pointwise]}")
        print(f"  ev range [{ev.min():.3e}, {ev.max():.3e}]")
    return out


def density_of(z, sigma, K, beta=1.0):
    """Discrete density rho = sum_k f_eq(k) on grid [-K,K]^2."""
    rng = range(-K, K + 1)
    s = 0.0
    for k in itertools.product(rng, repeat=2):
        ksq = k[0] ** 2 + k[1] ** 2
        e = np.exp(-beta * ksq)
        s += z * e / (1.0 - sigma * z * e)
    return s


def solve_fugacity_for_density(target_rho, sigma, K, beta=1.0):
    """Bisection in z to hit target density (fermions: rho in (0, M))."""
    lo, hi = 1e-12, 1e6
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        rho = density_of(mid, sigma, K, beta)
        if rho < target_rho:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-12 * hi:
            break
    return np.sqrt(lo * hi)


# ------------------------------------------------------------------------------
# main
# ------------------------------------------------------------------------------

if __name__ == "__main__":
    dim = 2
    beta = 1.0
    mode = sys.argv[1] if len(sys.argv) > 1 else "selftest"

    if mode == "selftest":
        # single point: Fermi, z chosen so rho ~ 0.5, K=8
        K = 8
        sigma = -1
        z = solve_fugacity_for_density(0.5, sigma, K, beta)
        ks, M, k_to_idx = build_grid(dim, K)
        f, N, ksq = equilibrium(ks, sigma, z, beta)
        u_tab = sphere_table(dim, K)
        print(f"selftest Fermi rho~0.5: z={z:.4f}  rho={density_of(z,sigma,K,beta):.4f}  M={M}")
        L = assemble_operator(ks, M, k_to_idx, N, dim, K, u_tab)
        out = spectral_gap(L, ks, N, ksq, dim, verbose=True)

    elif mode == "scale":
        # scale re-run: Fermi rho=0.5 at K = 6,8,10,12
        sigma = -1
        target = 0.5
        print(f"scale re-run: Fermi rho={target}")
        for K in [6, 8, 10, 12]:
            z = solve_fugacity_for_density(target, sigma, K, beta)
            ks, M, k_to_idx = build_grid(dim, K)
            f, N, ksq = equilibrium(ks, sigma, z, beta)
            u_tab = sphere_table(dim, K)
            L = assemble_operator(ks, M, k_to_idx, N, dim, K, u_tab)
            out = spectral_gap(L, ks, N, ksq, dim, verbose=False)
            print(f"K={K}: z={z:.4f} rho={density_of(z,sigma,K,beta):.4f} "
                  f"lambda_min={out['lambda_min']:.6e} nullres={out['nullres']:.1e} "
                  f"sym={out['sym_err']:.1e}")

    elif mode == "fermi_scan":
        K = 8
        sigma = -1
        print("Fermi scan (d=2, beta=1, K=8, |V|^2=1)")
        print("rho_target  z        rho_actual  lambda_min   nullres")
        for rho_t in [0.05, 0.1, 0.2, 0.5, 1.0, 2.0]:
            z = solve_fugacity_for_density(rho_t, sigma, K, beta)
            rho_a = density_of(z, sigma, K, beta)
            ks, M, k_to_idx = build_grid(dim, K)
            f, N, ksq = equilibrium(ks, sigma, z, beta)
            u_tab = sphere_table(dim, K)
            L = assemble_operator(ks, M, k_to_idx, N, dim, K, u_tab)
            out = spectral_gap(L, ks, N, ksq, dim, verbose=False)
            print(f"{rho_t:9.2f}  {z:8.4f}  {rho_a:10.4f}  {out['lambda_min']:10.4e}  {out['nullres']:.1e}")

    elif mode == "bose_scan":
        K = 8
        sigma = +1
        print("Bose scan (d=2, beta=1, K=8, |V|^2=1)")
        print("z          rho         lambda_min   nullres")
        for z in [0.3, 0.6, 0.9, 0.95, 0.98]:
            rho_a = density_of(z, sigma, K, beta)
            ks, M, k_to_idx = build_grid(dim, K)
            f, N, ksq = equilibrium(ks, sigma, z, beta)
            u_tab = sphere_table(dim, K)
            L = assemble_operator(ks, M, k_to_idx, N, dim, K, u_tab)
            out = spectral_gap(L, ks, N, ksq, dim, verbose=False)
            print(f"{z:8.3f}  {rho_a:10.4f}  {out['lambda_min']:10.4e}  {out['nullres']:.1e}")

    else:
        print(f"unknown mode {mode}")
