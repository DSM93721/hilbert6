import numpy as np
from numpy.polynomial.hermite_e import hermegauss

print("hermegauss(8) checks:")
x, w = hermegauss(8)
print(" sum w            =", w.sum())
print(" sum w e^{-x^2/2} =", np.sum(w * np.exp(-x * x / 2)))
print(" sum w e^{-x^2}   =", np.sum(w * np.exp(-x * x)))

import importlib.util
spec = importlib.util.spec_from_file_location("pg", "research-hilbert6/pseudo-f-gap.py")
pg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pg)

f = pg.maxw
nmax, nv, nth = 4, 12, 8
D, N = pg.assemble(f, nmax, 0.5, nv, nth)
print("D shape:", D.shape, "min eig D:", np.linalg.eigh(D)[0].min())
pairs = pg.basis_pairs(nmax)
idx = {p: i for i, p in enumerate(pairs)}
nullv = {}
nullv["1"] = np.zeros(len(pairs)); nullv["1"][idx[(0, 0)]] = 1.0
nullv["x"] = np.zeros(len(pairs)); nullv["x"][idx[(1, 0)]] = 1.0
nullv["y"] = np.zeros(len(pairs)); nullv["y"][idx[(0, 1)]] = 1.0
nullv["r2"] = np.zeros(len(pairs))
nullv["r2"][idx[(0, 0)]] = 2.0; nullv["r2"][idx[(2, 0)]] = 1.0; nullv["r2"][idx[(0, 2)]] = 1.0
for k, v in nullv.items():
    print(f" ||D*null[{k}]|| = {np.linalg.norm(D @ v):.3e}   ||N*null[{k}]|| = {np.linalg.norm(N @ v):.3e}")

# direct pointwise check of geometry at one quadrature point set
V, wv = pg.quad_grid(0.5, nv)
th = np.linspace(0, 2 * np.pi, nth, endpoint=False)
Wdir = np.stack([np.cos(th), np.sin(th)], axis=1)
vc = V[:1]
vs = V[2:3]
vp, vsp = pg.post_coll(vc, vs, Wdir)
d1 = np.max(np.abs(vp[..., 0] + vsp[..., 0] - (vc[:, 0][:, None, None] + vs[:, 0][None, :, None])))
d2 = np.max(np.abs(vp[..., 1] + vsp[..., 1] - (vc[:, 1][:, None, None] + vs[:, 1][None, :, None])))
e1 = np.max(np.abs((vp * vp + vsp * vsp).sum(-1) - (vc * vc).sum(-1)[:, None, None] - (vs * vs).sum(-1)[None, :, None]))
print("momentum err:", d1, d2, " energy err:", e1)
print("V[0]:", V[0], "V[2]:", V[2])
print("vp[0,0,:3]:", vp[0, 0, :3], "vsp[0,0,:3]:", vsp[0, 0, :3])
