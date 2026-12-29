"""
mathcompress-verify.py -- lead verification of mathematical efficiency compressions
for the quantum frozen-gap oracle (companion to MATH-COMPRESSION.md).

Verified claims:
  V1  Z2 parity blocking (bimodal IC): L_f parity-preserving; w-orthonormal sector
      bases give blockwise g_fov = dense g_fov to machine precision.
  V2  Positive-basin boundary along f_a = (1-a) f0 + a f_eq (bisection in a):
      g_fov(a*) = 0 crossing; at a > a*: 1-D resolvent bound s_min(iyI - B) >= g_fov
      (numerical-range monopoly: pseudospectrum audit collapses to g_fov).
  V3  Lanczos (min eigenvalue of symmetrized B) vs dense eigvalsh: agreement;
      timing of the eigenvalue step only, at K=6 and K=8.
  V4  Vectorized event generation vs reference loop: identical event set + timing.
"""
import numpy as np
import itertools
import time
import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("qgap_d2", os.path.join(HERE, "qgap-d2.py"))
_qg = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_qg)

K = 6
sigma = -1
ks, M, k_to_idx = _qg.build_grid(2, K)
ksq = (ks ** 2).sum(axis=1)


def build_events_loop(ks, M, k_to_idx, K):
    maxc = 2 * K
    u_tab = {}
    for u in itertools.product(range(-maxc, maxc + 1), repeat=2):
        u_tab.setdefault(u[0] ** 2 + u[1] ** 2, []).append(u)
    coords = np.round(ks).astype(np.int64)
    ei, ej, em, en = [], [], [], []
    for i in range(M):
        k = coords[i]
        for j in range(M):
            k1 = coords[j]
            Px = int(k[0] + k1[0]); Py = int(k[1] + k1[1])
            dx = int(k[0] - k1[0]); dy = int(k[1] - k1[1])
            for (ux, uy) in u_tab.get(dx * dx + dy * dy, ()):
                if (ux - Px) % 2 or (uy - Py) % 2:
                    continue
                k2x = (Px + ux) // 2; k2y = (Py + uy) // 2
                k3x = (Px - ux) // 2; k3y = (Py - uy) // 2
                if not (-K <= k2x <= K and -K <= k2y <= K):
                    continue
                if not (-K <= k3x <= K and -K <= k3y <= K):
                    continue
                ei.append(i); ej.append(j)
                em.append(k_to_idx[(k2x, k2y)]); en.append(k_to_idx[(k3x, k3y)])
    return tuple(np.asarray(a, dtype=np.int64) for a in (ei, ej, em, en))


def build_events_vec(ks, M, k_to_idx, K):
    coords = np.round(ks).astype(np.int64)
    kx = coords[:, 0]; ky = coords[:, 1]
    Px = kx[:, None] + kx[None, :]
    Py = ky[:, None] + ky[None, :]
    dx = kx[:, None] - kx[None, :]
    dy = ky[:, None] - ky[None, :]
    R2 = dx * dx + dy * dy
    maxc = 2 * K
    ux = np.arange(-maxc, maxc + 1)
    Ux, Uy = np.meshgrid(ux, ux, indexing='ij')
    Ux = Ux.ravel(); Uy = Uy.ravel()
    UR2 = Ux * Ux + Uy * Uy
    order = np.argsort(UR2, kind='stable')
    UR2s = UR2[order]; Uxs = Ux[order]; Uys = Uy[order]
    uniq, start = np.unique(UR2s, return_index=True)
    end = np.append(start[1:], UR2s.size)
    W2 = 2 * K + 1
    ei, ej, em, en = [], [], [], []
    for i in range(M):
        for j in range(M):
            r = int(R2[i, j])
            pos = np.searchsorted(uniq, r)
            if pos >= uniq.size or uniq[pos] != r:
                continue
            sl = slice(start[pos], end[pos])
            uxx = Uxs[sl]; uyy = Uys[sl]
            Pxx = int(Px[i, j]); Pyy = int(Py[i, j])
            mask = ((uxx - Pxx) % 2 == 0) & ((uyy - Pyy) % 2 == 0)
            uxx = uxx[mask]; uyy = uyy[mask]
            if uxx.size == 0:
                continue
            k2x = (Pxx + uxx) // 2; k2y = (Pyy + uyy) // 2
            k3x = (Pxx - uxx) // 2; k3y = (Pyy - uyy) // 2
            ok = (-K <= k2x) & (k2x <= K) & (-K <= k2y) & (k2y <= K) & \
                 (-K <= k3x) & (k3x <= K) & (-K <= k3y) & (k3y <= K)
            if not ok.any():
                continue
            k2x = k2x[ok]; k2y = k2y[ok]; k3x = k3x[ok]; k3y = k3y[ok]
            m = (k2x + K) * W2 + (k2y + K)
            n = (k3x + K) * W2 + (k3y + K)
            # validate mapping against k_to_idx
            assert all(k_to_idx[(int(k2x[t]), int(k2y[t]))] == m[t] for t in range(0, m.size, 37))
            assert all(k_to_idx[(int(k3x[t]), int(k3y[t]))] == n[t] for t in range(0, n.size, 37))
            ei.extend([i] * m.size); ej.extend([j] * m.size)
            em.extend(m.tolist()); en.extend(n.tolist())
    return tuple(np.asarray(a, dtype=np.int64) for a in (ei, ej, em, en))


t0 = time.time()
evs_ref = build_events_loop(ks, M, k_to_idx, K)
t_loop = time.time() - t0
t0 = time.time()
evs_vec = build_events_vec(ks, M, k_to_idx, K)
t_vec = time.time() - t0
set_ref = set(zip(*map(tuple, evs_ref)))
set_vec = set(zip(*map(tuple, evs_vec)))
print(f"V4 events: loop {len(evs_ref[0])} ({t_loop:.2f}s) | vec {len(evs_vec[0])} ({t_vec:.2f}s)"
      f" | set equal: {set_ref == set_vec}")
evs = evs_ref


def L_mat(f, sigma, evs, M):
    fb = 1.0 + sigma * f
    i, j, m, n = evs
    L = np.zeros((M, M))
    np.add.at(L, (i, m), f[n] * fb[j] * fb[i])
    np.add.at(L, (i, n), f[m] * fb[j] * fb[i])
    np.add.at(L, (i, j), sigma * f[m] * f[n] * fb[i])
    np.add.at(L, (i, i), sigma * f[m] * f[n] * fb[j])
    np.add.at(L, (i, i), -f[j] * fb[m] * fb[n])
    np.add.at(L, (i, j), -f[i] * fb[m] * fb[n])
    np.add.at(L, (i, m), -sigma * f[i] * f[j] * fb[n])
    np.add.at(L, (i, n), -sigma * f[i] * f[j] * fb[m])
    return L


def w_gs(A, w, m):
    """w-orthonormalize columns of A (m x m) in metric w (vector)."""
    Q = np.zeros_like(A)
    for a in range(A.shape[1]):
        v = A[:, a].astype(float).copy()
        for _ in range(2):
            for b in range(a):
                v -= float(Q[:, b] @ (w * v)) * Q[:, b]
        nrm = np.sqrt(float(v @ (w * v)))
        Q[:, a] = v / nrm
    return Q


def w_proj(f, sigma, ks, ksq, M):
    fb = 1.0 + sigma * f
    w = 1.0 / (f * fb)
    cols = [f * fb, (f * fb) * ks[:, 0], (f * fb) * ks[:, 1], (f * fb) * ksq]
    V = np.zeros((M, M))
    src = cols + [np.eye(M)[:, a] for a in range(M)]
    nkept = 0
    for a in range(4 + M):
        v = src[a].astype(float).copy()
        for _ in range(2):
            for b in range(nkept):
                v -= float(V[:, b] @ (w * v)) * V[:, b]
        nrm = np.sqrt(float(v @ (w * v)))
        if nrm > 1e-12 * np.sqrt(float(v @ v)):
            V[:, nkept] = v / nrm
            nkept += 1
        if nkept == M:
            break
    return V[:, 4:], w


def g_fov_dense(f, sigma, ks, ksq, evs, M):
    L = L_mat(f, sigma, evs, M)
    U, w = w_proj(f, sigma, ks, ksq, M)
    B = U.T @ (w[:, None] * (-L)) @ U
    return float(np.linalg.eigvalsh(0.5 * (B + B.T)).min()), L, U, w, B


# ---------------- V1: Z2 parity blocking ----------------
k0 = np.array([2.0, 1.0])
g = np.exp(-((ks - k0) ** 2).sum(axis=1) / (2 * 1.2 ** 2)) + \
    np.exp(-((ks + k0) ** 2).sum(axis=1) / (2 * 1.2 ** 2))
f0 = g / g.sum() * 0.5

gf_dense, L, U, w, B = g_fov_dense(f0, sigma, ks, ksq, evs, M)

# parity-preservation direct check
rng = np.random.default_rng(1)
h = rng.standard_normal(M)
neg = np.array([k_to_idx[(-int(k[0]), -int(k[1]))] for k in np.round(ks).astype(np.int64)])
h_even = h + h[neg]
Lh = L @ h_even
parity_res = np.abs(Lh - Lh[neg]).max()
print(f"V1 parity preservation: max|Lh_even(k) - Lh_even(-k)| = {parity_res:.3e} (should be ~0)")

# sector bases (w-orthonormalized); origin k=(0,0) is a parity FIXED point and
# belongs to the EVEN sector only; odd sector = orbit pairs {r,-r}, r != origin
even_mask = np.array([i <= neg[i] for i in range(M)])
rep_all = np.where(even_mask)[0]
origin = np.where((np.round(ks).astype(np.int64) == 0).all(axis=1))[0][0]
rep_odd = np.array([r for r in rep_all if r != origin])
nE, nO = rep_all.size, rep_odd.size
Eraw = np.zeros((M, nE)); Oraw = np.zeros((M, nO))
for a, r in enumerate(rep_all):
    Eraw[r, a] = 1.0
    Eraw[neg[r], a] = 1.0
for a, r in enumerate(rep_odd):
    Oraw[r, a] = 1.0
    Oraw[neg[r], a] = -1.0
E = w_gs(Eraw, w, M)
O = w_gs(Oraw, w, M)
print(f"V1 sectors: n_even={nE}, n_odd={nO} (M={M}); O col oddness "
      f"max|O+O[neg]|={np.abs(Oraw + Oraw[neg]).max():.2e}")

L_E = E.T @ (w[:, None] * (L @ E))
L_O = O.T @ (w[:, None] * (L @ O))
L_EO = E.T @ (w[:, None] * (L @ O))
print(f"V1 blocking: (nE,nO)=({nE},{nO}), ||E^T W L O||={np.abs(L_EO).max():.3e} (should be ~0)")

# sector gaps: project out sector null dirs (even: 1,|k|^2; odd: kx,ky)
def sector_gap(Ls, null_coords):
    Q = w_gs(np.array(null_coords).T, np.ones(Ls.shape[0]), Ls.shape[0])
    P = np.eye(Ls.shape[0]) - Q @ Q.T
    Lp = P.T @ Ls @ P
    Asym = 0.5 * ((-Lp) + (-Lp).T)      # dissipation = -L in sector coordinates
    return float(np.linalg.eigvalsh(Asym).min())


fb0 = 1.0 + sigma * f0
w0 = 1.0 / (f0 * fb0)
null_E = [E.T @ (w0 * (f0 * fb0)), E.T @ (w0 * (f0 * fb0) * ksq)]
null_O = [O.T @ (w0 * (f0 * fb0) * ks[:, 0]), O.T @ (w0 * (f0 * fb0) * ks[:, 1])]
g_E = sector_gap(L_E, null_E)
g_O = sector_gap(L_O, null_O)
g_blk = min(g_E, g_O)
print(f"V1 blockwise gaps: even={g_E:.9e} odd={g_O:.9e} min={g_blk:.9e} "
      f"(dense={gf_dense:.9e})  rel diff {abs(g_blk - gf_dense) / max(abs(gf_dense), 1e-30):.2e}")

# ---------------- V2: positive-basin boundary + monopoly bound ----------------
zF = _qg.solve_fugacity_for_density(0.5, -1, K, beta=1.0)
fF, NF, _ = _qg.equilibrium(ks, -1, zF, beta=1.0)


def g_fov_of(f):
    return g_fov_dense(f, sigma, ks, ksq, evs, M)[0]


lo, hi = 0.0, 1.0
g_lo, g_hi = g_fov_of(f0), g_fov_of(fF)
assert g_lo < 0 < g_hi
for _ in range(24):
    mid = 0.5 * (lo + hi)
    if g_fov_of((1 - mid) * f0 + mid * fF) < 0:
        lo = mid
    else:
        hi = mid
a_star = 0.5 * (lo + hi)
f_star = (1 - a_star) * f0 + a_star * fF
g_star = g_fov_of(f_star)
print(f"V2 basin boundary on line f0->f_eq: a* = {a_star:.6f} (g_fov(a*) = {g_star:.3e}), "
      f"L1 distance ||f*-f_eq|| = {np.abs(f_star - fF).sum():.6e}")

# monopoly bound at a point with g_fov > 0: min_y s_min(iyI - B) >= g_fov
f_plus = (1 - min(a_star + 0.05, 1.0)) * f0 + min(a_star + 0.05, 1.0) * fF
g_plus, _, U_, w_, B_ = g_fov_dense(f_plus, sigma, ks, ksq, evs, M)
ys = np.linspace(-4.0, 4.0, 161)
smin = np.inf
for y in ys:
    Mz = complex(0, y) * np.eye(B_.shape[0]) + B_
    s2 = float(np.linalg.eigvalsh(np.real(Mz.conj().T @ Mz)).min())
    smin = min(smin, np.sqrt(max(s2, 0.0)))
print(f"V2 monopoly: g_fov = {g_plus:.6e};  min_y s_min(iyI-B) = {smin:.6e};  "
      f"bound smin >= g_fov: {smin >= g_plus - 1e-10}")

# ---------------- V3: Lanczos vs dense (eigenvalue step only) ----------------
def lanczos_min(A, n_iter=120):
    n = A.shape[0]
    v = np.random.default_rng(0).standard_normal(n)
    v /= np.linalg.norm(v)
    alphas = np.zeros(n_iter); betas = np.zeros(n_iter)
    v_prev = np.zeros(n)
    b = 0.0
    k = 0
    for j in range(n_iter):
        w = A @ v - b * v_prev
        a = float(v @ w)
        alphas[j] = a
        w = w - a * v
        b = np.linalg.norm(w)
        k = j + 1
        if b < 1e-13:
            break
        betas[j] = b
        v_prev = v
        v = w / b
    T = np.diag(alphas[:k]) + np.diag(betas[:k - 1], 1) + np.diag(betas[:k - 1], -1)
    return float(np.linalg.eigvalsh(T).min())


for KK in (6, 8):
    ksk, Mk, k2ik = _qg.build_grid(2, KK)
    ksqk = (ksk ** 2).sum(axis=1)
    evsk = build_events_loop(ksk, Mk, k2ik, KK)
    gk = np.exp(-((ksk - k0) ** 2).sum(axis=1) / (2 * 1.2 ** 2)) + \
        np.exp(-((ksk + k0) ** 2).sum(axis=1) / (2 * 1.2 ** 2))
    fk = gk / gk.sum() * 0.5
    t0 = time.time()
    _, Lk, Uk, wk, Bk = g_fov_dense(fk, sigma, ksk, ksqk, evsk, Mk)
    t_assem = time.time() - t0
    Bh = 0.5 * (Bk + Bk.T)
    t0 = time.time()
    gd = float(np.linalg.eigvalsh(Bh).min())
    t_dense_eig = time.time() - t0
    t0 = time.time()
    gl = lanczos_min(Bh, 120)
    t_lanc = time.time() - t0
    print(f"V3 K={KK} (dim {Bk.shape[0]}): dense eig {t_dense_eig:.3f}s -> {gd:.9e}; "
          f"lanczos {t_lanc:.3f}s -> {gl:.9e}; abs diff {abs(gd - gl):.2e}; "
          f"assembly+proj {t_assem:.3f}s; eig speedup {t_dense_eig / max(t_lanc, 1e-9):.1f}x")
