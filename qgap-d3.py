"""
qgap-d3.py -- quantum Boltzmann linearized operator spectral gap, d=3 (vectorized)
===============================================================================
Same model as qgap-d2.py but d=3. Collision events precomputed once per K
(geometry is z-independent), then per-z assembly is vectorized scatter-add.
NOT a proof: numerical SUPPORT only.
"""
import numpy as np
import itertools
import sys


def sphere_table(dim, K):
    maxc = 2 * K
    tab = {}
    for u in itertools.product(range(-maxc, maxc + 1), repeat=dim):
        R2 = sum(x * x for x in u)
        tab.setdefault(R2, []).append(u)
    # convert each list to np array for vectorization
    return {R2: np.array(lst, dtype=np.int64) for R2, lst in tab.items()}


def build_grid(dim, K):
    rng = range(-K, K + 1)
    ks = np.array([p for p in itertools.product(rng, repeat=dim)], dtype=np.float64)
    M = ks.shape[0]
    coords = np.round(ks).astype(np.int64)
    idx_arr = np.full((2 * K + 1,) * dim, -1, dtype=np.int32)
    for i, c in enumerate(coords):
        idx_arr[tuple((c + K).tolist())] = i
    return ks, M, coords, idx_arr


def equilibrium(ks, sigma, z, beta=1.0):
    ksq = (ks ** 2).sum(axis=1)
    e = np.exp(-beta * ksq)
    f = z * e / (1.0 - sigma * z * e)
    N = np.sqrt(f * (1.0 + sigma * f))
    return f, N, ksq


def precompute_events(coords, M, idx_arr, dim, K, u_tab):
    Is, Js, Ms, Ns = [], [], [], []
    for i in range(M):
        k = coords[i]
        for j in range(M):
            k1 = coords[j]
            P = k + k1
            d = k - k1
            R2 = int((d * d).sum())
            U = u_tab[R2]
            if U.size == 0:
                continue
            parity = ((U - P) % 2).sum(axis=1) == 0
            k2 = (P[None, :] + U) // 2
            k3 = (P[None, :] - U) // 2
            inb = (np.abs(k2) <= K).all(axis=1) & (np.abs(k3) <= K).all(axis=1)
            valid = parity & inb
            if not valid.any():
                continue
            k2v = k2[valid] + K
            k3v = k3[valid] + K
            m = idx_arr[tuple(k2v.T)]
            n = idx_arr[tuple(k3v.T)]
            ok = (m >= 0) & (n >= 0)
            m = m[ok]
            n = n[ok]
            if m.size == 0:
                continue
            Is.append(np.full(m.shape, i, dtype=np.int32))
            Js.append(np.full(m.shape, j, dtype=np.int32))
            Ms.append(m.astype(np.int32))
            Ns.append(n.astype(np.int32))
    I = np.concatenate(Is)
    J = np.concatenate(Js)
    Mm = np.concatenate(Ms)
    Nn = np.concatenate(Ns)
    return I, J, Mm, Nn


def assemble_from_events(I, J, Mm, Nn, N, M):
    invN = 1.0 / N
    L = np.zeros((M, M))
    W0 = N[J] * N[Mm] * N[Nn]          # N(k1) N(k2) N(k3)
    np.add.at(L, (I, I), W0 * invN[I])
    np.add.at(L, (I, J), W0 * invN[J])
    np.add.at(L, (I, Mm), -W0 * invN[Mm])
    np.add.at(L, (I, Nn), -W0 * invN[Nn])
    return L


def null_vectors(ks, N, ksq, dim):
    cols = [N.copy()]
    for d_ in range(dim):
        cols.append(N * ks[:, d_])
    cols.append(N * ksq)
    return [c.reshape(-1, 1) for c in cols]


def spectral_gap(L, ks, N, ksq, dim):
    M = L.shape[0]
    sym_err = np.abs(L - L.T).max()
    Lsym = 0.5 * (L + L.T)
    cols = null_vectors(ks, N, ksq, dim)
    pointwise = [np.abs(Lsym @ c).max() for c in cols]
    scale = np.abs(Lsym).max()
    A = np.hstack(cols)
    Q, _ = np.linalg.qr(A, mode='reduced')
    nullres = np.abs(Lsym @ Q).max()
    P = np.eye(M) - Q @ Q.T
    Lproj = P.T @ Lsym @ P
    Lproj = 0.5 * (Lproj + Lproj.T)
    ev = np.linalg.eigvalsh(Lproj)
    tol_zero = 1e-9 * max(1.0, scale)
    positive = ev[ev > tol_zero]
    return dict(sym_err=sym_err, nullres=nullres, pointwise=pointwise,
                n_zeros=int(np.sum(ev <= tol_zero)),
                lambda_min=float(positive.min()) if positive.size else np.nan,
                ev_min=float(ev.min()), ev_max=float(ev.max()), scale=float(scale), M=M)


def density_of(z, sigma, K, beta=1.0, dim=3):
    rng = range(-K, K + 1)
    s = 0.0
    for k in itertools.product(rng, repeat=dim):
        ksq = sum(x * x for x in k)
        e = np.exp(-beta * ksq)
        s += z * e / (1.0 - sigma * z * e)
    return s


if __name__ == "__main__":
    dim = 3
    sigma = +1
    beta = 1.0
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    zs = [float(x) for x in sys.argv[2:]] if len(sys.argv) > 2 else [0.3, 0.6, 0.8, 0.9, 0.95, 0.98]
    print(f"d=3 Bose scan, K={K}, beta=1, |V|^2=1")
    ks, M, coords, idx_arr = build_grid(dim, K)
    u_tab = sphere_table(dim, K)
    I, J, Mm, Nn = precompute_events(coords, M, idx_arr, dim, K, u_tab)
    print(f"grid M={M}, collision events={I.size}")
    print("z          rho         lambda_min   nullres   sym_err   n_zeros")
    for z in zs:
        f, N, ksq = equilibrium(ks, sigma, z, beta)
        rho_a = density_of(z, sigma, K, beta, dim)
        L = assemble_from_events(I, J, Mm, Nn, N, M)
        out = spectral_gap(L, ks, N, ksq, dim)
        print(f"{z:8.3f}  {rho_a:10.4f}  {out['lambda_min']:10.4e}  {out['nullres']:.1e}  {out['sym_err']:.1e}  {out['n_zeros']}")
