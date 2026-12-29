"""
qtraj-theory-check-lead.py -- lead's verification of route (c) theory identities
at a NON-equilibrium f (Fermi two-peak), complementing qtraj-num's audit:
  T1  (gauge identity / quantum p-13):  d/dtau E  via weight derivative equals
       - 1/2 sum A^2 (1+2 sigma f) Q(f),  where A = h/(f fbar).
  T2  (general-f decomposition):  <h, L_f h>_w + (1/4) sum W G S(A)^2  =: R,
       with R(M,h) = 0 at equilibrium (already machine-checked) and R != 0 generally.
  T3  (exchange-symmetrized form):  2 <h, L_f h>_w  equals the G/Ltilde collected
       expression (validates the symmetrization algebra at general f).
  T4  (8-term matrix at general f, finite-difference cross-check).
Conventions identical to qtraj-selfcheck-lead.py (direct sum, |Vhat|^2 = 1).
"""
import numpy as np
import itertools

dim = 2
K = 5
beta = 1.0
sigma = -1  # Fermi

rng = range(-K, K + 1)
ks = np.array([p for p in itertools.product(rng, repeat=dim)], dtype=float)
M = ks.shape[0]
k_to_idx = {tuple(int(c) for c in k): i for i, k in enumerate(ks)}
coords = np.round(ks).astype(np.int64)
xmin, xmax = -K, K

# sphere table
maxc = 2 * K
u_tab = {}
for u in itertools.product(range(-maxc, maxc + 1), repeat=dim):
    R2 = sum(x * x for x in u)
    u_tab.setdefault(R2, []).append(u)


def iter_events():
    """Yield (i, j, m, n) for all collision events in direct convention."""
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
                yield i, j, k_to_idx[(k2x, k2y)], k_to_idx[(k3x, k3y)]


EVENTS = list(iter_events())


def Qf(f):
    fb = 1.0 + sigma * f
    out = np.zeros(M)
    for i, j, m, n in EVENTS:
        out[i] += f[m] * f[n] * fb[j] * fb[i] - f[i] * f[j] * fb[m] * fb[n]
    return out


def Lf_mat(f):
    fb = 1.0 + sigma * f
    L = np.zeros((M, M))
    for i, j, m, n in EVENTS:
        L[i, m] += f[n] * fb[j] * fb[i]
        L[i, n] += f[m] * fb[j] * fb[i]
        L[i, j] += sigma * f[m] * f[n] * fb[i]
        L[i, i] += sigma * f[m] * f[n] * fb[j]
        L[i, i] -= f[j] * fb[m] * fb[n]
        L[i, j] -= f[i] * fb[m] * fb[n]
        L[i, m] -= sigma * f[i] * f[j] * fb[n]
        L[i, n] -= sigma * f[i] * f[j] * fb[m]
    return L


# non-equilibrium Fermi two-peak profile
ksq = (ks ** 2).sum(axis=1)
k0 = np.array([2.0, 1.0])
g = lambda k: np.exp(-((k - k0) ** 2).sum(axis=1) / (2 * 1.2 ** 2)) + \
              np.exp(-((k + k0) ** 2).sum(axis=1) / (2 * 1.2 ** 2))
f = g(ks)
f /= f.sum() * 0.5  # mass rho = 0.5
f *= 0.5  # keep f < 1 comfortably
fb = 1.0 + sigma * f
w = 1.0 / (f * fb)
assert (f * fb > 0).all() and (f < 1).all()

rng_np = np.random.default_rng(11)
h = rng_np.standard_normal(M)
A = h * w
Q = Qf(f)
L = Lf_mat(f)

# ---- T4: finite-difference cross-check at general f ----
eps = 1e-6
fd = (Qf(f + eps * h) - Qf(f - eps * h)) / (2 * eps)
fd2 = (Qf(f + 0.5 * eps * h) - Qf(f - 0.5 * eps * h)) / eps
err1 = np.abs(L @ h - fd).max()
err2 = np.abs(fd - fd2).max()
print(f"T4 FD: |L h - FD(eps)| = {err1:.3e}   FD self-consistency O(eps^2) = {err2:.3e}")

# ---- T1: gauge identity ----
dot_w = float(np.sum(h * (L @ h) * w))  # <h, L_f h>_w
dEdt_direct = dot_w - 0.5 * float(np.sum(h * h * (1 + 2 * sigma * f) * Q * w * w))
# note: dE/dt = <h,Lh>_w - 1/2 sum h^2 (1+2 sigma f) Q(f) / (f fbar)^2
#       and  h^2 w^2 = A^2, so  = <h,Lh>_w - 1/2 sum A^2 (1+2 sigma f) Q(f)
dEdt_Aform = dot_w - 0.5 * float(np.sum(A * A * (1 + 2 * sigma * f) * Q))
print(f"T1 gauge: dE/dt (weight-deriv form) = {dEdt_direct:.12e}")
print(f"          dE/dt (A-form)           = {dEdt_Aform:.12e}   diff = {abs(dEdt_direct-dEdt_Aform):.3e}")

# ---- T2: decomposition <h,Lh>_w = -(1/4) sum G S(A)^2 + R ----
G = np.zeros(len(EVENTS))
Lt = np.zeros(len(EVENTS))
S2 = np.zeros(len(EVENTS))
for ei, (i, j, m, n) in enumerate(EVENTS):
    G[ei] = f[m] * f[n] * fb[j] * fb[i]
    Lt[ei] = f[i] * f[j] * fb[m] * fb[n]
    S = A[i] + A[j] - A[m] - A[n]
    S2[ei] = S * S
R = dot_w + 0.25 * float(G @ S2)
print(f"T2 decomp: <h,Lh>_w = {dot_w:.12e};  -(1/4)SG S^2 = {-0.25*float(G@S2):.12e};  R = {R:.12e}")

# ---- T3: exchange-symmetrized collected form ----
# corrected 8-term signs -> exchange-symmetrized collected form:
# 2<h,Lh>_w = sum W { G.A[A2 fb2 + A3 fb3 + s A1 f1 + s A f]
#        - G.A2[A2 fb2 + A3 fb3 + s A f + s A1 f1]
#        + Lt.A2[A fb + A1 fb1 + s A3 f3 + s A2 f2]
#        - Lt.A[A fb + A1 fb1 + s A2 f2 + s A3 f3] }
T3 = 0.0
for ei, (i, j, m, n) in enumerate(EVENTS):
    T3 += G[ei] * A[i] * (A[m] * fb[m] + A[n] * fb[n] + sigma * A[j] * f[j] + sigma * A[i] * f[i])
    T3 -= G[ei] * A[m] * (A[m] * fb[m] + A[n] * fb[n] + sigma * A[i] * f[i] + sigma * A[j] * f[j])
    T3 += Lt[ei] * A[m] * (A[i] * fb[i] + A[j] * fb[j] + sigma * A[n] * f[n] + sigma * A[m] * f[m])
    T3 -= Lt[ei] * A[i] * (A[i] * fb[i] + A[j] * fb[j] + sigma * A[m] * f[m] + sigma * A[n] * f[n])
print(f"T3 symm:  2<h,Lh>_w = {2*dot_w:.12e};  collected = {T3:.12e};  diff = {abs(2*dot_w-T3):.3e}")

# ---- T3b: diagnostic -- direct loop vs exchanged loop vs matrix ----
Dloop = 0.0
for ei, (i, j, m, n) in enumerate(EVENTS):
    Dloop += G[ei] * A[i] * (A[m] * fb[m] + A[n] * fb[n] + sigma * A[j] * f[j] + sigma * A[i] * f[i])
    Dloop -= Lt[ei] * A[i] * (A[i] * fb[i] + A[j] * fb[j] + sigma * A[m] * f[m] + sigma * A[n] * f[n])
Dexch = 0.0
for ei, (i, j, m, n) in enumerate(EVENTS):
    Dexch += Lt[ei] * A[m] * (A[i] * fb[i] + A[j] * fb[j] + sigma * A[n] * f[n] + sigma * A[m] * f[m])
    Dexch -= G[ei] * A[m] * (A[m] * fb[m] + A[n] * fb[n] + sigma * A[i] * f[i] + sigma * A[j] * f[j])
print(f"T3b: dot_w = {dot_w:.12e};  Dloop = {Dloop:.12e} (diff {abs(dot_w-Dloop):.3e});"
      f"  Dexch = {Dexch:.12e} (diff vs Dloop {abs(Dexch-Dloop):.3e})")

# equilibrium R check (should be 0)
e = np.exp(-beta * ksq)
z = 0.4
feq = z * e / (1.0 - sigma * z * e)
fbeq = 1.0 + sigma * feq
weq = 1.0 / (feq * fbeq)
Aeq = h * weq
Geq = np.zeros(len(EVENTS))
S2eq = np.zeros(len(EVENTS))
for ei, (i, j, m, n) in enumerate(EVENTS):
    Geq[ei] = feq[m] * feq[n] * fbeq[j] * fbeq[i]
    S = Aeq[i] + Aeq[j] - Aeq[m] - Aeq[n]
    S2eq[ei] = S * S
doteq = float(np.sum(h * (Lf_mat(feq) @ h) * weq))
Req = doteq + 0.25 * float(Geq @ S2eq)
print(f"T2 eq-check: R(M,h) = {Req:.12e}  (should be ~0); scale = {abs(doteq):.3e}")
