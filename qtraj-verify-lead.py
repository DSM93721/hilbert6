"""
qtraj-verify-lead.py -- lead's independent re-check of the REFUTED core number:
at the Fermi bimodal IC (tau=0), g_fov = min eig(sym part of -L_f in w-metric,
invariant complement) is reported by qtraj-num as NEGATIVE (-7.846 at K=6),
while g_sym (min Re spectrum) = 0.655.  Same conventions as qtraj-gap.py:
events via qgap sphere enumeration, w = 1/(f fbar), U = w-orthonormal basis of
{h: sum h m = 0}, B = U^T W (-L) U, g_fov = min eig((B+B^T)/2), g_sym = min Re eig(B).
"""
import numpy as np
import itertools
import importlib.util
import os

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "qgap_d2", os.path.join(HERE, "qgap-d2.py"))
_qg = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_qg)


def build_events(ks, M, k_to_idx, K):
    maxc = 2 * K
    u_tab = {}
    for u in itertools.product(range(-maxc, maxc + 1), repeat=2):
        R2 = u[0] * u[0] + u[1] * u[1]
        u_tab.setdefault(R2, []).append(u)
    coords = np.round(ks).astype(np.int64)
    ei, ej, em, en = [], [], [], []
    for i in range(M):
        k = coords[i]
        for j in range(M):
            k1 = coords[j]
            Px = int(k[0] + k1[0]); Py = int(k[1] + k1[1])
            dx = int(k[0] - k1[0]); dy = int(k[1] - k1[1])
            R2 = dx * dx + dy * dy
            for (ux, uy) in u_tab.get(R2, ()):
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


for K in (5, 6):
    ks, M, k_to_idx = _qg.build_grid(2, K)
    ksq = (ks ** 2).sum(axis=1)
    evs = build_events(ks, M, k_to_idx, K)
    sigma = -1
    k0 = np.array([2.0, 1.0])
    s = 1.2
    g = np.exp(-((ks - k0) ** 2).sum(axis=1) / (2 * s * s)) \
        + np.exp(-((ks + k0) ** 2).sum(axis=1) / (2 * s * s))
    f = g / g.sum() * 0.5
    L = L_mat(f, sigma, evs, M)
    U, w = w_proj(f, sigma, ks, ksq, M)
    B = U.T @ (w[:, None] * (-L)) @ U
    Bh = 0.5 * (B + B.T)
    evh = np.linalg.eigvalsh(Bh)
    eigB = np.linalg.eigvals(B)
    g_fov = float(evh.min())
    g_sym = float(eigB.real.min())
    nsym = float(np.linalg.norm(B - B.T, 2) / max(np.linalg.norm(B, 2), 1e-300))
    # conservation gate: sum (L h) m = 0
    rng = np.random.default_rng(20261229)
    h = rng.standard_normal(M)
    ms = [np.ones(M), ks[:, 0], ks[:, 1], ksq]
    g1 = max(abs(float(mi @ (L @ h))) for mi in ms)
    print(f"K={K} M={M} n_events={len(evs[0])}: g_fov={g_fov:.6e}  g_sym={g_sym:.6e}"
          f"  nsym_rel={nsym:.3e}  max|sum (Lh) m|={g1:.2e}")
    print(f"    sym part eig range [{evh.min():.4e}, {evh.max():.4e}], "
          f"n_neg={int((evh < -1e-12).sum())}")
