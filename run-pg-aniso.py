"""run-pg-aniso.py — 双尺度求积重跑各向异性高斯（x 尺度 c=1/32, y 尺度 c=1/2），
裁定 aniso s=4 的 gap~1e-10 是求积尾截断假象还是真实退化。"""
import importlib.util
import numpy as np

spec = importlib.util.spec_from_file_location("pg", "research-hilbert6/pseudo-f-gap.py")
pg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pg)

def quad_grid2(cx, cy, nx, ny):
    xx, wx = pg.gh(cx, nx)
    xy, wy = pg.gh(cy, ny)
    X, Y = np.meshgrid(xx, xy, indexing="ij")
    W = np.outer(wx, wy) * np.exp(cx * X**2 + cy * Y**2)
    return np.stack([X.ravel(), Y.ravel()], axis=1), W.ravel()

def assemble2(f, nmax, cx, cy, nvx, nvy, nth, chunk=32):
    V, wv = quad_grid2(cx, cy, nvx, nvy)
    nv2 = len(wv)
    th = np.linspace(0.0, 2.0 * np.pi, nth, endpoint=False)
    Wdir = np.stack([np.cos(th), np.sin(th)], axis=1)
    fv = np.asarray(f(V), dtype=float)
    Psi = pg.herm_vals(nmax, V)
    Nb = Psi.shape[0]
    N = (Psi * (wv * fv)) @ Psi.T
    D = np.zeros((Nb, Nb))
    for s in range(0, nv2, chunk):
        vc = V[s:s + chunk]
        fc = fv[s:s + chunk]
        psivc = Psi[:, s:s + chunk]
        dist = np.linalg.norm(vc[:, None, :] - V[None, :, :], axis=2)
        vp, vsp = pg.post_coll(vc, V, Wdir)
        psivp = pg.herm_vals(nmax, vp.reshape(-1, 2)).reshape(Nb, vp.shape[0], nv2, nth)
        psivsp = pg.herm_vals(nmax, vsp.reshape(-1, 2)).reshape(Nb, vsp.shape[0], nv2, nth)
        Delta = psivp + psivsp - psivc[:, :, None, None] - Psi[:, None, :, None]
        w = (wv[s:s + chunk][:, None, None] * wv[None, :, None] * dist[:, :, None] / nth) \
            * (fc[:, None, None] * fv[None, :, None]) / 4.0
        D += np.einsum("icvt,cvt,ncvt->in", Delta, w, Delta, optimize=False)
    return D, N

def constrained_gap(f, nmax=8, cx=0.5, cy=0.5, nvx=32, nvy=32, nth=8):
    D, N = assemble2(f, nmax, cx, cy, nvx, nvy, nth)
    pairs = pg.basis_pairs(nmax)
    ix = {p: i for i, p in enumerate(pairs)}
    Nb = len(pairs)
    Vn = np.zeros((Nb, 5))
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
    Q, _ = np.linalg.qr(Z)
    P = np.eye(Nb) - Q @ Q.T
    Ap = P @ A @ P
    w = np.linalg.eigh(Ap)[0]
    wpos = w[w > 1e-10]
    gap = float(wpos[0]) if len(wpos) else float("nan")
    return gap

f = pg.aniso(4.0)
# 1) 原单一尺度 cq=0.5 对照
g0 = constrained_gap(f, cx=0.5, cy=0.5)
# 2) 双尺度：x 宽 (c=1/32), y 窄 (c=0.5)
g2 = constrained_gap(f, cx=1.0 / 32.0, cy=0.5, nvx=40, nvy=32)
# 3) 中等：cx=1/8 对照（截断敏感性）
g3 = constrained_gap(f, cx=1.0 / 8.0, cy=0.5)
print(f"aniso s=4: cq=(0.5,0.5) gap={g0:.6e}")
print(f"aniso s=4: cq=(1/32,0.5) gap={g2:.6e}")
print(f"aniso s=4: cq=(1/8,0.5)  gap={g3:.6e}")
