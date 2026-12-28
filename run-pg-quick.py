"""run-pg-quick.py — 修复 quad_grid 后的一次性快速驱动：基线校准 + 关键 profile 子集。"""
import time
import importlib.util
import numpy as np

spec = importlib.util.spec_from_file_location("pg", "research-hilbert6/pseudo-f-gap.py")
pg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pg)

def gap_of(f, nmax=8, cq=0.5, nv=32, nth=8):
    D, N = pg.assemble(f, nmax, cq, nv, nth)
    lam = pg.gen_eigh(D, N)
    V, wv = pg.quad_grid(cq, nv)
    fv = np.asarray(f(V), dtype=float)
    r2 = np.sum(V * V, axis=1)
    mass = float(np.sum(wv * fv))
    Q = float(np.sum(wv * fv * r2))
    mbar = float(np.min(fv * np.exp(r2)))
    Mbar = float(np.max(fv * np.exp(r2 / 2.0)))
    return mass, Q, mbar, Mbar, float(np.max(np.abs(lam[:5]))), float(lam[5])

t0 = time.time()

# 基线校准
m, Q, mb, Mb, nr, g = gap_of(pg.maxw)
print(f"P0-M   mass={m:.6f} Q={Q:.5f} mbar={mb:.3e} Mbar={Mb:.3e} nullres={nr:.2e} gap={g:.5e}")

# 标度律自检 lambda(M_T) ~ T^{-1/2} lambda(M)
m2, Q2, mb2, Mb2, nr2, g2 = gap_of(lambda v: pg.maxw(v, 0.5))
print(f"P0-M(T=1/2)  mass={m2:.6f} nullres={nr2:.2e} gap={g2:.5e}  ratio g2/g={g2/g:.4f} (expect 1/sqrt(2)=0.7071)")

# 两峰族（关键退化方向）
for u in (2.0, 4.0):
    m, Q, mb, Mb, nr, g = gap_of(pg.two_peak(u))
    print(f"two-peak u={u:g} mass={m:.6f} Q={Q:.4f} mbar={mb:.3e} Mbar={Mb:.3e} nullres={nr:.2e} gap={g:.5e}")

# E1 地板+四峰（固定类内，SUPPORT 关键）
for u in (2.0, 3.0):
    f = pg.normalize(pg.floor_peaks(u))
    m, Q, mb, Mb, nr, g = gap_of(f)
    print(f"E1 floor+4pk u={u:g} mass={m:.6f} Q={Q:.4f} mbar={mb:.3e} Mbar={Mb:.3e} nullres={nr:.2e} gap={g:.5e}")

# 厚尾 / 各向异性 / 展宽
for name, f, cq in [("thick eps=2", pg.thick(2.0), 0.5),
                    ("aniso s=4", pg.aniso(4.0), 0.5),
                    ("E3 wide b=0.25", pg.wide(0.25), 0.25)]:
    m, Q, mb, Mb, nr, g = gap_of(f, cq=cq)
    print(f"{name:14s} mass={m:.6f} Q={Q:.4f} mbar={mb:.3e} Mbar={Mb:.3e} nullres={nr:.2e} gap={g:.5e}")

# 收敛抽查（P0-M）：deg 10/12
for deg in (10, 12):
    t = time.time()
    D, N = pg.assemble(pg.maxw, deg, 0.5, 32, 8, chunk=16 if deg == 12 else 32)
    lam = pg.gen_eigh(D, N)
    print(f"conv deg={deg}: nullres={np.max(np.abs(lam[:5])):.2e} gap={lam[5]:.5e} t={time.time()-t:.0f}s")

print(f"total wall {time.time()-t0:.0f}s")
