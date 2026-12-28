import importlib.util
import numpy as np

spec = importlib.util.spec_from_file_location("pg", "research-hilbert6/pseudo-f-gap.py")
pg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pg)

pairs = pg.basis_pairs(8)
idx = {p: i for i, p in enumerate(pairs)}
Vnull = np.zeros((45, 5))
Vnull[idx[(0, 0)], 0] = 1.0
Vnull[idx[(1, 0)], 1] = 1.0
Vnull[idx[(0, 1)], 2] = 1.0
Vnull[idx[(0, 0)], 3] = 2.0
Vnull[idx[(2, 0)], 3] = 1.0
Vnull[idx[(0, 2)], 3] = 1.0
# 5th: r2 - 4 (orthogonal complement of span{1} inside null space, for stability)
Vnull[idx[(0, 0)], 4] = -2.0
Vnull[idx[(2, 0)], 4] = 1.0
Vnull[idx[(0, 2)], 4] = 1.0

def constrained_gap(f, nmax=8, cq=0.5, nv=32, nth=8):
    D, N = pg.assemble(f, nmax, cq, nv, nth)
    pairs_ = pg.basis_pairs(nmax)
    Nb = len(pairs_)
    Vn = np.zeros((Nb, 5))
    ix = {p: i for i, p in enumerate(pairs_)}
    Vn[ix[(0, 0)], 0] = 1.0
    Vn[ix[(1, 0)], 1] = 1.0
    Vn[ix[(0, 1)], 2] = 1.0
    Vn[ix[(0, 0)], 3] = 2.0
    Vn[ix[(2, 0)], 3] = 1.0
    Vn[ix[(0, 2)], 3] = 1.0
    Vn[ix[(0, 0)], 4] = -2.0
    Vn[ix[(2, 0)], 4] = 1.0
    Vn[ix[(0, 2)], 4] = 1.0
    L = np.linalg.cholesky(N)
    A = np.linalg.solve(L, D)
    A = np.linalg.solve(L, A.T).T
    Z = L.T @ Vn
    # orthonormalize Z
    Q, _ = np.linalg.qr(Z)
    P = np.eye(Nb) - Q @ Q.T
    Ap = P @ A @ P
    w = np.linalg.eigh(Ap)[0]
    # after projection: 5 near-zero, then gap
    wpos = w[w > 1e-10]
    gap = float(wpos[0]) if len(wpos) else float("nan")
    nullres = float(np.max(np.abs(w[:5])))
    return gap, nullres

for name, f in [("P0-M", pg.maxw),
                ("P0-M(T=1/2)", lambda v: pg.maxw(v, 0.5)),
                ("two-peak u=2", pg.two_peak(2.0)),
                ("two-peak u=4", pg.two_peak(4.0)),
                ("E1 floor+4pk u=2", pg.normalize(pg.floor_peaks(2.0))),
                ("E1 floor+4pk u=3", pg.normalize(pg.floor_peaks(3.0))),
                ("thick eps=2", pg.thick(2.0)),
                ("aniso s=4", pg.aniso(4.0))]:
    g, nr = constrained_gap(f)
    print(f"{name:16s} constrained-gap={g:.6e}  nullres={nr:.2e}")
