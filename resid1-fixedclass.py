r"""resid1-fixedclass.py — verify-numerics2 残余1：固定类内极端化扫描（地板+峰同步补偿）。

类参数 (m,M,a,b,Q) 固定化设计（解析）：
  f_u(v) = c0 e^{-|v|^2} + c(u)(e^{-|v-u e|^2} + e^{-|v+u e|^2}),  c(u)=t(u) c0 e^{-u^2}
  t(u) = (1-e^{-2u^2}) / (1+e^{-8u^2}-2e^{-2u^2}),  c0 = 1/[pi (1+2t e^{-u^2})]
=> mbar(u)=min f e^{|v|^2} = c0(1+2t e^{-2u^2})            (x=0)
   Mbar(u)=max f e^{|v|^2/2} = c0(e^{-2u^2}+t(1+e^{-8u^2})) (x=±2u)
   t 使 mbar(u)=Mbar(u) 对每个 u 成立；Q(u)=(c0+2c(u)(u^2+1))/(c0+2c(u)) 漂移 <1.5x。
任务书原定候选（峰率 1/2）: f=c0 e^{-|v|^2}+c(u)Σ e^{-|v±u e|^2/2} 的 Mbar=sup f e^{|v|^2/2}=+inf
（峰项 e^{-|v-ue|^2/2+|v|^2/2}=e^{u x-u^2/2} 沿 x->inf 增长；峰顶点非最大值），族逃逸 F 类外，
本脚本以网格最大值随网格扩展的增长演示之（对比修正族 Mbar 稳定）。
"""
import importlib.util
import sys
import time

import numpy as np

spec = importlib.util.spec_from_file_location("pg", "research-hilbert6/pseudo-f-gap.py")
pg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pg)


def constrained_gap(f, nmax=8, cq=0.5, nv=40, nth=12):
    D, N = pg.assemble(f, nmax, cq, nv, nth)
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
    nullres = float(np.max(np.abs(w[:5])))
    return gap, nullres


def fixed_family(u):
    e2 = float(np.exp(-2.0 * u * u))
    e8 = float(np.exp(-8.0 * u * u))
    t = (1.0 - e2) / (1.0 + e8 - 2.0 * e2)
    c0 = 1.0 / (np.pi * (1.0 + 2.0 * t * np.exp(-u * u)))
    cu = t * c0 * np.exp(-u * u)
    e = np.array([1.0, 0.0])

    def f(v):
        r2 = np.sum(v * v, axis=1)
        d1 = np.sum((v - u * e) ** 2, axis=1)
        d2 = np.sum((v + u * e) ** 2, axis=1)
        return c0 * np.exp(-r2) + cu * (np.exp(-d1) + np.exp(-d2))

    pred = dict(
        mbar=c0 * (1.0 + 2.0 * t * e2),
        Mbar=c0 * (e2 + t * (1.0 + e8)),
        Q=(c0 + 2.0 * cu * (u * u + 1.0)) / (c0 + 2.0 * cu),
        t=t, c0=c0, cu=cu)
    return f, pred


def measure(f, cq=0.5, nv=40):
    V, wv = pg.quad_grid(cq, nv)
    fv = np.asarray(f(V), dtype=float)
    r2 = np.sum(V * V, axis=1)
    return dict(
        mass=float(np.sum(wv * fv)),
        mbar=float(np.min(fv * np.exp(r2))),
        Mbar=float(np.max(fv * np.exp(r2 / 2.0))),
        Q=float(np.sum(wv * fv * r2)))


def main():
    t0 = time.time()
    print("# resid1 fixed-class extremalization scan (verify-numerics2)")
    smoke = "--smoke" in sys.argv

    # --- 0) 逃逸演示：任务书原定峰率 1/2 族（u=2, 峰顶点贡献固定） ---
    print("# escape demo: prescribed rate-1/2 family (u=2), grid max of f*exp(|v|^2/2):")
    nvs = (24, 32) if smoke else (24, 32, 40)
    for nv in nvs:
        V, wv = pg.quad_grid(0.5, nv)
        e2 = np.exp(-2.0)
        e1 = np.array([1.0, 0.0])
        fv = 0.3 * np.exp(-np.sum(V * V, axis=1)) \
            + 0.3 * e2 * (np.exp(-0.5 * np.sum((V - 2.0 * e1) ** 2, axis=1))
                          + np.exp(-0.5 * np.sum((V + 2.0 * e1) ** 2, axis=1)))
        M = float(np.max(fv * np.exp(np.sum(V * V, axis=1) / 2.0)))
        print(f"  nv={nv:3d} xmax={np.max(np.abs(V[:, 0])):6.2f} max(f*exp(r2/2))={M:.3e} log10={np.log10(M):.2f}")

    # --- 1) 修正族（峰率 1）：类参数固定验证 + 谱隙扫描 ---
    print("# corrected family (peak rate 1): fixed-class validation")
    us = (1.0, 2.0) if smoke else (1.0, 1.5, 2.0, 3.0, 4.0)
    for u in us:
        f, pred = fixed_family(u)
        m = measure(f)
        g, nr = constrained_gap(f, nmax=8, cq=0.5, nv=40, nth=12)
        print(f"u={u:4.1f} mass={m['mass']:.6f} mbar={m['mbar']:.4f}(pred {pred['mbar']:.4f}) "
              f"Mbar={m['Mbar']:.4f}(pred {pred['Mbar']:.4f}) Q={m['Q']:.4f}(pred {pred['Q']:.4f}) "
              f"nullres={nr:.1e} gap8={g:.4e}")

    # --- 2) 基准锚 ---
    gM, nrM = constrained_gap(pg.maxw, nmax=8, cq=0.5, nv=40, nth=12)
    tight = lambda v: np.exp(-np.sum(v * v, axis=1)) / np.pi
    gT, nrT = constrained_gap(tight, nmax=8, cq=0.5, nv=40, nth=12)
    print(f"anchor P0-M gap={gM:.4e} nullres={nrM:.1e}")
    print(f"anchor tight-M(T=1/2) gap={gT:.4e} nullres={nrT:.1e}")

    if smoke:
        print("SMOKE-OK")
        return

    # --- 3) 收敛/robustness 抽查 ---
    for u in (1.0, 4.0):
        f, _ = fixed_family(u)
        g16, _ = constrained_gap(f, nmax=8, cq=0.5, nv=40, nth=16)
        g10, nr10 = constrained_gap(f, nmax=10, cq=0.5, nv=40, nth=12)
        print(f"u={u:4.1f} nth16 gap={g16:.4e} | deg10 gap={g10:.4e} nullres={nr10:.1e}")

    # --- 4) 修正族 Mbar 网格稳定性（类内证据：Mbar 不随网格增长） ---
    print("# corrected family u=2: Mbar grid stability (contrast with escape demo):")
    f, pred = fixed_family(2.0)
    for nv in (36, 40, 44):
        m = measure(f, nv=nv)
        print(f"  nv={nv:3d} Mbar={m['Mbar']:.4f} (pred {pred['Mbar']:.4f})")

    print(f"# resid1 total wall {time.time()-t0:.0f} s")


if __name__ == "__main__":
    main()
