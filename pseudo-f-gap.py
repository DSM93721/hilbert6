r"""
pseudo-f-gap.py — 数值检验 p-5 子引理 (A)：d=2 空间均匀 (k=0) 硬球(硬盘)线性化算子
在一致包络类 F(m,M,a,b,Q) 内的谱隙。

方法：Rayleigh–Ritz (Galerkin) 张量 Hermite 基，自伴二次型（L_f 在 L^2(f^{-1}dv) 中自伴，
其 Dirichlet 型即线性化熵产生）：
    D_f(g) = -<L_f g, g>_{L^2(f^{-1}dv)}
           = (1/4) \int\int\int B f f_* [Δh]^2 dω dv dv_* ,  h = g/f,  Δh = h' + h_*' - h - h_*
硬球核 B = |v-v_*|/(2π)（d=2 均匀角律），碰撞几何
    v' = (v+v_*)/2 + (|v-v_*|/2) ω(θ),  v_*' = (v+v_*)/2 - (|v-v_*|/2) ω(θ).
谱隙估计：广义特征问题 (D, N) 的第 6 个特征值（前 5 个 = 五守恒量零空间），
Rayleigh–Ritz 上界：lam_RR >= λ(f) >= 0。检验用：
  * 显式测试模 Dirichlet 商（严格上界，可证伪用）
  * 零空间残差、网格/角度/阶数收敛、a^{-1/2} 标度律（M_a 基线校准）
  * 固定权重 L^2(e^{-|v|^2}) 的数值域商对照（空间量化敏感性）
"""
import json
import time
import numpy as np
from numpy.polynomial.hermite_e import hermegauss

# ---------------- 几何 ----------------

def post_coll(vc, vs, w):
    """vc (c,2), vs (n,2), w (t,2) 单位方向 -> vp, vsp (c,n,t,2)"""
    center = (vc[:, None, None, :] + vs[None, :, None, :]) / 2.0
    rel = vc[:, None, None, :] - vs[None, :, None, :]
    half = 0.5 * np.linalg.norm(rel, axis=-1)[:, :, None] * w[None, None, :, :]
    return center + half, center - half

# ---------------- Hermite 基 ----------------

def basis_pairs(nmax):
    return [(n, m) for n in range(nmax + 1) for m in range(nmax + 1 - n)]

def herm_vals(nmax, X):
    """X (...,2) -> (Nb, ...) 概率论 Hermite H_n(x)H_m(y)"""
    # 三阶递推（向量化）：H_0=1, H_1=t, H_{n+1}=t H_n - n H_{n-1}
    def allH(t):
        out = [np.ones_like(t)]
        if nmax >= 1:
            out.append(t.copy())
        for n in range(1, nmax):
            out.append(t * out[n] - n * out[n - 1])
        return out
    Hx = allH(X[..., 0])
    Hy = allH(X[..., 1])
    return np.stack([Hx[n] * Hy[m] for (n, m) in basis_pairs(nmax)], axis=0)

NULL_PAIRS = {
    "1":  {(0, 0): 1.0},
    "x":  {(1, 0): 1.0},
    "y":  {(0, 1): 1.0},
    "r2": {(0, 0): 2.0, (2, 0): 1.0, (0, 2): 1.0},
}

def null_matrix(nmax):
    pairs = basis_pairs(nmax)
    idx = {p: i for i, p in enumerate(pairs)}
    A = np.zeros((4, len(pairs)))
    for r, key in enumerate(["1", "x", "y", "r2"]):
        for p, c in NULL_PAIRS[key].items():
            A[r, idx[p]] = c
    return A

# ---------------- 求积 ----------------

def gh(c, n):
    xi, wi = hermegauss(n)          # 权重 e^{-x^2/2}
    return xi / np.sqrt(2.0 * c), wi / np.sqrt(2.0 * c)   # 权重 e^{-c x^2}

def quad_grid(c, n):
    """节点 x=xi/sqrt(2c)（xi: e^{-xi^2/2} Gauss 节点），Lebesgue 权重 w = wi * e^{+c x^2}。

    gh() 返回的是"带 e^{-c x^2} 权重"的 (x, wx)；乘 e^{+c x^2} 后 w 成为普通
    Lebesgue 权重：sum_k w_k F(x_k) ~ int F dx。与 wx 的 e^{-xi^2/2} 因子精确抵消
    （w = wbar，Hermite 纯多项式权重因子），无指数放大。调用方（assemble /
    test_quotient / mass / Q）都把 profile 含的高斯显式写进 f 内，因此必须用
    Lebesgue 权重，否则高斯被双重计数（mass=0.5 的根因）。"""
    x, wx = gh(c, n)
    X, Y = np.meshgrid(x, x, indexing="ij")
    W = np.outer(wx, wx) * np.exp(c * (X**2 + Y**2))
    return np.stack([X.ravel(), Y.ravel()], axis=1), W.ravel()

# ---------------- 装配 ----------------

def assemble(f, nmax, cq, nv, nth, chunk=32):
    V, wv = quad_grid(cq, nv)
    nv2 = len(wv)
    th = np.linspace(0.0, 2.0 * np.pi, nth, endpoint=False)
    Wdir = np.stack([np.cos(th), np.sin(th)], axis=1)
    fv = np.asarray(f(V), dtype=float)
    Psi = herm_vals(nmax, V)
    Nb = Psi.shape[0]
    N = (Psi * (wv * fv)) @ Psi.T          # N_ij = \int f psi_i psi_j dv
    D = np.zeros((Nb, Nb))
    for s in range(0, nv2, chunk):
        vc = V[s:s + chunk]
        fc = fv[s:s + chunk]
        psivc = Psi[:, s:s + chunk]
        dist = np.linalg.norm(vc[:, None, :] - V[None, :, :], axis=2)
        vp, vsp = post_coll(vc, V, Wdir)
        psivp = herm_vals(nmax, vp.reshape(-1, 2)).reshape(Nb, vp.shape[0], nv2, nth)
        psivsp = herm_vals(nmax, vsp.reshape(-1, 2)).reshape(Nb, vsp.shape[0], nv2, nth)
        Delta = psivp + psivsp - psivc[:, :, None, None] - Psi[:, None, :, None]
        # w = w_v w_v* (2π/nth) * (|v-v*|/(2π)) * f f* / 4  =  w_v w_v* dist/nth f f* / 4
        w = (wv[s:s + chunk][:, None, None] * wv[None, :, None] * dist[:, :, None] / nth) \
            * (fc[:, None, None] * fv[None, :, None]) / 4.0
        d = Delta.reshape(Nb, -1)
        wfull = np.broadcast_to(w, (w.shape[0], w.shape[1], nth)).ravel()
        D += d @ (d * wfull).T
    return D, N

def gen_eigh(D, N):
    """广义特征值 D x = lam N x（仅 numpy：Cholesky 变换 + 对称 eigh）"""
    L = np.linalg.cholesky(N)
    A = np.linalg.solve(L, D)
    A = np.linalg.solve(L, A.T).T
    return np.linalg.eigh(A)[0]

# ---------------- 测试模商（自然权重 L^2(f^{-1})，Rayleigh 上界） ----------------

def test_quotient(f, h, cq, nv, nth, chunk=32):
    V, wv = quad_grid(cq, nv)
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
        vp, vsp = post_coll(vc, V, Wdir)
        hvp = np.asarray(h(vp.reshape(-1, 2)), dtype=float).reshape(vp.shape)
        hvsp = np.asarray(h(vsp.reshape(-1, 2)), dtype=float).reshape(vsp.shape)
        Delta = hvp + hvsp - hv[s:s + chunk][:, None, None] - hv[None, :, None]
        w = (wv[s:s + chunk][:, None, None] * wv[None, :, None] * dist[:, :, None] / nth) \
            * (fv[s:s + chunk][:, None, None] * fv[None, :, None]) / 4.0
        D += float(np.sum(w * Delta * Delta))
    return D / norm2, norm2, c

# ---------------- 固定权重 L^2(e^{-|v|^2}) 数值域商（对照） ----------------

def test_quotient_fixedw(f, h, cq, nv, nth, chunk=32):
    V, wv = quad_grid(cq, nv)
    nv2 = len(wv)
    fv = np.asarray(f(V), dtype=float)
    hv = np.asarray(h(V), dtype=float)
    wgt = np.exp(-np.sum(V * V, axis=1))
    g = fv * hv
    invf = [fv, fv * V[:, 0], fv * V[:, 1], fv * (V[:, 0] ** 2 + V[:, 1] ** 2)]
    G = np.array([[np.sum(wv * wgt * a * b) for b in invf] for a in invf])
    rhs = np.array([np.sum(wv * wgt * g * a) for a in invf])
    c = np.linalg.solve(G, rhs)
    gt = g - sum(ci * ai for ci, ai in zip(c, invf))
    n2 = float(np.sum(wv * wgt * gt * gt))
    th = np.linspace(0.0, 2.0 * np.pi, nth, endpoint=False)
    Wdir = np.stack([np.cos(th), np.sin(th)], axis=1)
    S = 0.0
    for s in range(0, nv2, chunk):
        vc = V[s:s + chunk]
        dist = np.linalg.norm(vc[:, None, :] - V[None, :, :], axis=2)
        vp, vsp = post_coll(vc, V, Wdir)
        fvp = np.asarray(f(vp.reshape(-1, 2)), dtype=float).reshape(vp.shape)
        hvp = np.asarray(h(vp.reshape(-1, 2)), dtype=float).reshape(vp.shape)
        wvp = np.exp(-np.sum(vp * vp, axis=3))
        wq = wv[s:s + chunk][:, None, None] * wv[None, :, None] * dist[:, :, None] / nth
        S += float(np.sum(wq * (hv[s:s + chunk][:, None, None] + hv[None, :, None])
                          * (fvp * hvp * wvp
                             - fv[s:s + chunk][:, None, None] * hv[s:s + chunk][:, None, None]
                             * wgt[s:s + chunk][:, None, None])))
    return -S / n2, n2, c

# ---------------- profiles ----------------

def maxw(v, T=1.0):
    r2 = np.sum(v * v, axis=-1)
    return np.exp(-r2 / (2.0 * T)) / (2.0 * np.pi * T)

def two_peak(u):
    e = np.array([u, 0.0])
    def f(v):
        return 0.5 * (maxw(v - e) + maxw(v + e))
    return f

def aniso(s):
    def f(v):
        vv = np.stack([v[:, 0] / s, v[:, 1]], axis=1)
        return maxw(vv) / s
    return f

def thick(eps):
    def f(v):
        r2 = np.sum(v * v, axis=1)
        return maxw(v) * (1.0 + eps * r2 * r2) / (1.0 + 8.0 * eps)
    return f

def floor_peaks(u, m0=0.05, b=0.5):
    P = 0.5 * np.exp(-b * u * u)
    es = [np.array([1.0, 0.0]), np.array([-1.0, 0.0]), np.array([0.0, 1.0]), np.array([0.0, -1.0])]
    def raw(v):
        r2 = np.sum(v * v, axis=1)
        out = m0 * np.exp(-r2)
        for e in es:
            out = out + P * np.exp(-0.5 * np.sum((v - u * e) ** 2, axis=1))
        return out
    return raw

def multi_scale():
    def raw(v):
        r2 = np.sum(v * v, axis=1)
        return 0.1 * np.exp(-r2) + 0.5 * np.exp(-0.5 * np.sum((v - np.array([1.0, 0.0])) ** 2, axis=1)) \
            + 0.4 * np.exp(-4.5) * np.exp(-0.5 * np.sum((v - np.array([0.0, 3.0])) ** 2, axis=1))
    return raw

def oscill():
    def raw(v):
        return maxw(v) * (1.0 + 0.3 * np.sin(2.0 * v[:, 0]) * np.cos(v[:, 1]))
    return raw

def wide(b):
    def f(v):
        r2 = np.sum(v * v, axis=1)
        return (b / np.pi) * np.exp(-b * r2)
    return f

# ---------------- 驱动 ----------------

def normalize(raw, cq=0.5, nv=32):
    V, wv = quad_grid(cq, nv)
    Z = float(np.sum(wv * np.asarray(raw(V), dtype=float)))
    def f(v):
        return raw(v) / Z
    return f

def main():
    t0 = time.time()
    out = {}
    print("# d=2 hard-disk linearized operator: spectral gap test of sub-lemma (A)")
    print("# kernel B = |v-v*|/(2pi); gap = 6th generalized eigenvalue of (D,N) in L^2(f^{-1}dv)")
    print("# mbar = min f e^{|v|^2} (envelope a=1), Mbar = max f e^{|v|^2/2} (envelope b=1/2)")

    def run(name, f, cq=0.5, nv=32, nth=8, nmax=8, modes=(), gap12=False):
        t = time.time()
        D, N = assemble(f, nmax, cq, nv, nth)
        lam = gen_eigh(D, N)
        nullres = float(np.max(np.abs(lam[:5])))
        gap = float(lam[5])
        V, wv = quad_grid(cq, nv)
        fv = np.asarray(f(V), dtype=float)
        r2 = np.sum(V * V, axis=1)
        mbar = float(np.min(fv * np.exp(r2)))
        Mbar = float(np.max(fv * np.exp(r2 / 2.0)))
        Q = float(np.sum(wv * fv * r2))
        mass = float(np.sum(wv * fv))
        row = dict(name=name, mass=round(mass, 6), Q=round(Q, 5), mbar_a1=mbar, Mbar_b05=Mbar,
                   null_residual=nullres, gap=gap, t_sec=round(time.time() - t, 1), modes={})
        for (mn, mf) in modes:
            q, n2, _ = test_quotient(f, mf, cq, nv, nth)
            row["modes"][mn] = float(q)
        if gap12:
            t = time.time()
            D12, N12 = assemble(f, 12, cq, nv, nth, chunk=16)
            lam12 = gen_eigh(D12, N12)
            row["gap12"] = float(lam12[5])
            row["null_residual12"] = float(np.max(np.abs(lam12[:5])))
            row["t12_sec"] = round(time.time() - t, 1)
        out[name] = row
        print(f"{name:14s} mass={row['mass']:.4f} Q={row['Q']:.3f} mbar={row['mbar_a1']:.3e} "
              f"Mbar={row['Mbar_b05']:.3e} nullres={row['null_residual']:.1e} "
              f"gap={row['gap']:.4e}" + (f" gap12={row['gap12']:.4e}" if gap12 else "") +
              "".join(f" [{mn}:{v:.3e}]" for mn, v in row["modes"].items()))
        return row

    # ---- 基线校准 ----
    run("P0-M", maxw, gap12=True)
    run("P0-M2(T=1/2)", lambda v: maxw(v, 0.5), gap12=False)

    # ---- ① 两峰/位移高斯 ----
    for u in (2.0, 3.0, 4.0):
        f = two_peak(u)
        hpk = lambda v, uu=u: np.exp(-0.5 * np.sum((v - np.array([uu, 0.0])) ** 2, axis=1)) \
            - np.exp(-0.5 * np.sum((v + np.array([uu, 0.0])) ** 2, axis=1))
        run(f"two-peak u={u:g}", f, modes=[("q_peak", hpk)])

    # ---- ② 各向异性高斯 ----
    for s in (2.0, 4.0):
        f = aniso(s)
        hq = lambda v: v[:, 0] ** 2 - v[:, 1] ** 2
        run(f"aniso s={s:g}", f, modes=[("q_x2y2", hq)])

    # ---- ③ 厚尾修正 ----
    for eps in (0.5, 2.0):
        f = thick(eps)
        hL = lambda v: (np.sum(v * v, axis=1)) ** 2 - 8.0 * np.sum(v * v, axis=1) + 8.0
        run(f"thick eps={eps:g}", f, modes=[("q_L2", hL)])

    # ---- ④ 包络边界 ----
    # E1: 地板 + 4 峰（固定类 (m,M,a,b,Q) 内把结构推向无穷 —— 关键 SUPPORT 测试）
    for u in (2.0, 3.0):
        raw = floor_peaks(u)
        f = normalize(raw)
        h4 = lambda v, uu=u: (
            np.exp(-0.5 * np.sum((v - np.array([uu, 0.0])) ** 2, axis=1))
            + np.exp(-0.5 * np.sum((v + np.array([uu, 0.0])) ** 2, axis=1))
            - np.exp(-0.5 * np.sum((v - np.array([0.0, uu])) ** 2, axis=1))
            - np.exp(-0.5 * np.sum((v + np.array([0.0, uu])) ** 2, axis=1)))
        run(f"E1 floor+4pk u={u:g}", f, modes=[("q_4pk", h4)])
    # E2: 收缩 Maxwellian（a -> inf 方向）
    run("E2 tight T=0.25", lambda v: maxw(v, 0.25))
    # E3: 展宽 Maxwellian（b -> 0 方向，cq=b）
    run("E3 wide b=0.25", wide(0.25), cq=0.25)

    # ---- 固定类内稳健性 ----
    run("fixed multi-scale", normalize(multi_scale()))
    run("fixed oscill", normalize(oscill()))

    # ---- 截断收敛性（网格翻倍/角度/阶数）----
    print("# convergence (P0-M):")
    for (nv, nth, nmax) in [(24, 8, 8), (32, 12, 8), (32, 8, 10)]:
        D, N = assemble(maxw, nmax, 0.5, nv, nth, chunk=32)
        lam = gen_eigh(D, N)
        print(f"  nv={nv} nth={nth} deg={nmax}: nullres={np.max(np.abs(lam[:5])):.1e} gap={lam[5]:.6e}")

    # ---- k != 0 冻结抽查（f=M）----
    print("# k!=0 frozen check (f=M):")
    D, N = assemble(maxw, 8, 0.5, 32, 8)
    V, wv = quad_grid(0.5, 32)
    fv = np.asarray(maxw(V))
    Psi = herm_vals(8, V)
    Cx = (Psi * (wv * fv * V[:, 0])) @ Psi.T
    H = D + 1j * 0.1 * Cx
    lam = np.linalg.eigh(H)[0]
    reals = np.sort(lam.real)
    print(f"  k=0.1: 8 largest Re(lam) = {np.round(reals[-8:], 6)}")

    with open("research-hilbert6/pseudo-f-gap-results.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"total wall {time.time()-t0:.0f} s; results -> research-hilbert6/pseudo-f-gap-results.json")

if __name__ == "__main__":
    main()
