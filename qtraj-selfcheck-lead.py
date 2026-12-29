"""
qtraj-selfcheck-lead.py -- lead's pre-flight algebra check for route (c), round 9.
Checks two independent assembly paths of the linearized quadratic form
    <h, L_f h>_w = sum_k h(k) (L_f h)(k) w(k),  w(k) = 1/(f(k) fbar(k)),
at equilibrium (Fermi, d=2, grid [-K,K]^2, eps=|k|^2, |V_hat|^2 = 1):
  path1: direct 8-term linearization of Q at f (raw bracket),
  path2: collected bracket  L_f h = -sum W M [A + A1 - A2 - A3],  A = h/(f fbar),
  path3: full dense matrix L (rows from the 8-term form) -> h^T W L h.
All three must agree to machine precision. Also checks the collision-sum identity
  2*sigma * sum W M [A A2 f2 + A A3 f3] == 0
(implied by path1 == path2 at equilibrium).
"""
import numpy as np
import itertools

dim = 2
K = 4
beta = 1.0
sigma = -1  # Fermi
z = 0.4

rng = range(-K, K + 1)
ks = np.array([p for p in itertools.product(rng, repeat=dim)], dtype=float)
M = ks.shape[0]
k_to_idx = {tuple(int(c) for c in k): i for i, k in enumerate(ks)}

ksq = (ks ** 2).sum(axis=1)
e = np.exp(-beta * ksq)
f = z * e / (1.0 - sigma * z * e)
fb = 1.0 + sigma * f
w = 1.0 / (f * fb)
N2 = f * fb  # = 1/w

# sphere table
maxc = 2 * K
u_tab = {}
for u in itertools.product(range(-maxc, maxc + 1), repeat=dim):
    R2 = sum(x * x for x in u)
    u_tab.setdefault(R2, []).append(u)

coords = np.round(ks).astype(np.int64)
xmin, xmax = -K, K

# Assemble dense matrix L from the raw 8-term linearization:
# (L_f h)(k) = sum W [ h2 f3 fb1 fb + f2 h3 fb1 fb + s f2 f3 h1 fb + s f2 f3 fb1 h
#                      - h f1 fb2 fb3 - f h1 fb2 fb3 + s f f1 h2 fb3 + s f f1 fb2 h3 ]
L = np.zeros((M, M))
for i in range(M):
    k = coords[i]
    for j in range(M):
        k1 = coords[j]
        P = k + k1
        d = k - k1
        R2 = int(d[0] * d[0] + d[1] * d[1])
        for u in u_tab[R2]:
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
            # 8 terms: h at index j(=k1), m(=k2), n(=k3), i(=k)
            L[i, m] += f[n] * fb[j] * fb[i]           # h2 f3 fb1 fb
            L[i, n] += f[m] * fb[j] * fb[i]           # f2 h3 fb1 fb
            L[i, j] += sigma * f[m] * f[n] * fb[i]    # s f2 f3 h1 fb
            L[i, i] += sigma * f[m] * f[n] * fb[j]    # s f2 f3 fb1 h
            L[i, i] -= f[j] * fb[m] * fb[n]           # -h f1 fb2 fb3
            L[i, j] -= f[i] * fb[m] * fb[n]           # -f h1 fb2 fb3
            L[i, m] -= sigma * f[i] * f[j] * fb[n]    # -s f f1 h2 fb3
            L[i, n] -= sigma * f[i] * f[j] * fb[m]    # -s f f1 fb2 h3

# random test function
rng_np = np.random.default_rng(7)
h = rng_np.standard_normal(M)
A = h * w  # A = h/(f fbar)

# path3: matrix form
path3 = float(h @ np.diag(w) @ L @ h)

# path1: raw 8-term sum (independent of matrix assembly)
S1 = 0.0
for i in range(M):
    k = coords[i]
    for j in range(M):
        k1 = coords[j]
        P = k + k1
        d = k - k1
        R2 = int(d[0] * d[0] + d[1] * d[1])
        for u in u_tab[R2]:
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
            h2, h3, h1v = h[m], h[n], h[j]
            S1 += A[i] * (h2 * f[n] * fb[j] * fb[i]
                          + f[m] * h3 * fb[j] * fb[i]
                          + sigma * f[m] * f[n] * h1v * fb[i]
                          + sigma * f[m] * f[n] * fb[j] * h[i]
                          - h[i] * f[j] * fb[m] * fb[n]
                          - f[i] * h1v * fb[m] * fb[n]
                          - sigma * f[i] * f[j] * h2 * fb[n]
                          - sigma * f[i] * f[j] * fb[m] * h3)

# path2: collected form at equilibrium:
#   L_f h(k) = -sum W M [A + A1 - A2 - A3],  M = f f1 fb2 fb3
S2 = 0.0
for i in range(M):
    k = coords[i]
    for j in range(M):
        k1 = coords[j]
        P = k + k1
        d = k - k1
        R2 = int(d[0] * d[0] + d[1] * d[1])
        for u in u_tab[R2]:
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
            Mv = f[i] * f[j] * fb[m] * fb[n]
            S2 -= A[i] * Mv * (A[i] + A[j] - A[m] - A[n])

# collision-sum identity: T = 2*sigma*sum W M [A A2 f2 + A A3 f3]
T = 0.0
for i in range(M):
    k = coords[i]
    for j in range(M):
        k1 = coords[j]
        P = k + k1
        d = k - k1
        R2 = int(d[0] * d[0] + d[1] * d[1])
        for u in u_tab[R2]:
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
            Mv = f[i] * f[j] * fb[m] * fb[n]
            T += Mv * (A[i] * A[m] * f[m] + A[i] * A[n] * f[n])
T *= 2.0 * sigma

print(f"path3 (matrix)     = {path3:.12e}")
print(f"path1 (raw 8-term) = {S1:.12e}   diff vs path3 = {abs(S1-path3):.3e}")
print(f"path2 (collected)  = {S2:.12e}   diff vs path3 = {abs(S2-path3):.3e}")
print(f"identity T         = {T:.12e}   (should be ~0)")
scale = abs(path3)
print(f"rel diffs: p1 {abs(S1-path3)/max(scale,1e-300):.2e}  p2 {abs(S2-path3)/max(scale,1e-300):.2e}  T/scale {abs(T)/max(scale,1e-300):.2e}")
