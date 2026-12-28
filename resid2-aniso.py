r"""resid2-aniso.py — verify-numerics2 残余2：aniso(σ)=maxw(x/σ,y)/σ 的 λ 高精度复跑。

判据：λ(σ) 随 σ 的衰减标度（σ^{-p}）；σ=4 时 λ<1e-6 且 deg 收敛 -> 真退化确认；
λ 回升 >=1e-3 -> 原 2e-9 为假象。
嫌疑机制（待验证）：deg-8 Hermite 装配 D 的 (Δψ)² 是 θ-三角多项式 deg<=16，
nth=8 梯形律只精确到 deg 7，混叠可制造伪近零方向（原三组复跑全部 nth=8）。
本脚本：双尺度求积 cx=1/(2σ²), cy=1/2, nx=ny=40；nth∈{8,16}；deg 8 与 10 对照；
mass/nullres 自检；RR 特征向量经独立商路径 (test_quotient2) 复核；Mbar 网格增长演示（类外证据）。
"""
import importlib.util
import sys
import time

import numpy as np

spec = importlib.util.spec_from_file_location("pg", "research-hilbert6/pseudo-f-gap.py")
pg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pg)


def quad_grid2(cx, cy, nx, ny):
    xx, wx = pg.gh(cx, nx)
    xy, wy = pg.gh(cy, ny)
    X, Y = np.meshgrid(xx, xy, indexing="ij")
    W = np.outer(wx, wy) * np.exp(cx * X ** 2 + cy * Y ** 2)
    return np.stack([X.ravel(), Y.ravel()], axis=1), W.ravel()


def assemble2(f, nmax, cx, cy, nx, ny, nth, chunk=32):
    V, wv = quad_grid2(cx, cy, nx, ny)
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


def constrained_gap2(f, nmax=8, cx=0.5, cy=0.5, nx=40, ny=40, nth=8, want_vec=False):
    D, N = assemble2(f, nmax, cx, cy, nx, ny, nth)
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
    w, U = np.linalg.eigh(Ap)
    wpos = w[w > 1e-10]
    gap = float(wpos[0]) if len(wpos) else float("nan")
    nullres = float(np.max(np.abs(w[:5])))
    V, wv = quad_grid2(cx, cy, nx, ny)
    mass = float(np.sum(wv * np.asarray(f(V), dtype=float)))
    if not want_vec:
        return gap, nullres, mass
    i0 = int(np.argmin(np.abs(w - gap)))
    u = U[:, i0]
    xh = np.linalg.solve(L.T, u)
    h_eig = lambda v: np.tensordot(xh, pg.herm_vals(nmax, v), axes=1)
    return gap, nullres, mass, h_eig


def test_quotient2(f, h, cx, cy, nx, ny, nth, chunk=32):
    V, wv = quad_grid2(cx, cy, nx, ny)
    nv2 = len(wv)
    fv = np.asarray(f(V), dtype=float)
    hv = np.asarray(h(V), dtype=float)
    inv = [lambda v: np.ones(v.shape[0]), lambda v: v[:, 0], lambda v: v[:, 1],
           lambda v: v[:, 0] ** 2 + v[:, 1] ** 2]
    vals = [np.asarray(fn(V), dtype=float) for fn in inv]
    G = np.array([[np.sum(wv * fv * a * b) for b in vals] for a in vals])
    rhs = np.array([np.sum(wv * fv * hv * a) for a in vals])
    c = np.linalg.solve(G, rhs)
    ht = hv - sum(ci * vi for ci, vi in zip(c, vals))
    norm2 = float(np.sum(wv * fv * ht * ht))
    th = np.linspace(0.0, 2.0 * np.pi, nth, endpoint=False)
    Wdir = np.stack([np.cos(th), np.sin(th)], axis=1)
    D = 0.0
    for s in range(0, nv2, chunk):
        vc = V[s:s + chunk]
        dist = np.linalg.norm(vc[:, None, :] - V[None, :, :], axis=2)
        vp, vsp = pg.post_coll(vc, V, Wdir)
        hvp = np.asarray(h(vp.reshape(-1, 2)), dtype=float).reshape(vp.shape)
        hvsp = np.asarray(h(vsp.reshape(-1, 2)), dtype=float).reshape(vsp.shape)
        Delta = hvp + hvsp - hv[s:s + chunk][:, None, None] - hv[None, :, None]
        w = (wv[s:s + chunk][:, None, None] * wv[None, :, None] * dist[:, :, None] / nth) \
            * (fv[s:s + chunk][:, None, None] * fv[None, :, None]) / 4.0
        D += float(np.sum(w * Delta * Delta))
    return D / norm2, norm2


def main():
    t0 = time.time()
    print("# resid2 aniso high-precision rerun (verify-numerics2)")
    smoke = "--smoke" in sys.argv

    sigmas = (4.0,) if smoke else (2.0, 3.0, 4.0, 6.0)

    # --- 1) 主表：σ x nth x deg8 ---
    for s in sigmas:
        f = pg.aniso(s)
        cx = 1.0 / (2.0 * s * s)
        for nth in (8, 16):
            g, nr, mass = constrained_gap2(f, nmax=8, cx=cx, cy=0.5, nx=40, ny=40, nth=nth)
            print(f"sig={s:3.1f} cx=1/{2*s*s:.0f} nth={nth:2d} deg8 gap={g:.6e} nullres={nr:.1e} mass={mass:.8f}")
        if smoke:
            break

    if smoke:
        print("SMOKE-OK")
        return

    # --- 2) σ=4 细化：deg10 对照 + RR 特征向量独立商 + 物理测试模 ---
    s = 4.0
    f = pg.aniso(s)
    cx = 1.0 / 32.0
    g10, nr10, mass10 = constrained_gap2(f, nmax=10, cx=cx, cy=0.5, nx=40, ny=40, nth=16)
    print(f"sig=4.0 nth=16 deg10 gap={g10:.6e} nullres={nr10:.1e} mass={mass10:.8f}")
    g8, nr8, mass8, h_eig = constrained_gap2(f, nmax=8, cx=cx, cy=0.5, nx=40, ny=40, nth=16, want_vec=True)
    q_eig, n2 = test_quotient2(f, h_eig, cx, 0.5, 40, 40, 16)
    print(f"sig=4.0 RR eigvec independent quotient q_eig={q_eig:.6e} (RR gap={g8:.6e}) norm2={n2:.4e}")
    q_xy, _ = test_quotient2(f, lambda v: v[:, 0] * v[:, 1], cx, 0.5, 40, 40, 16)
    print(f"sig=4.0 test quotient h=xy: q_xy={q_xy:.6e}")

    # --- 3) Mbar 网格增长（类外证据：Mbar=sup f e^{|v|^2/2}=+inf, σ>1） ---
    print("# Mbar grid-growth (class escape): max_v f*exp(|v|^2/2) vs grid extent")
    for s in (2.0, 4.0):
        f = pg.aniso(s)
        cx = 1.0 / (2.0 * s * s)
        for nx in (16, 24, 32, 40):
            V, wv = quad_grid2(cx, 0.5, nx, 24)
            fv = np.asarray(f(V))
            M = float(np.max(fv * np.exp(np.sum(V * V, axis=1) / 2.0)))
            print(f"  sig={s:3.1f} nx={nx:2d} xmax={np.max(np.abs(V[:, 0])):6.2f} max(f*exp(r2/2))={M:.3e} log10={np.log10(M):.2f}")

    print(f"# resid2 total wall {time.time()-t0:.0f} s")


if __name__ == "__main__":
    main()
