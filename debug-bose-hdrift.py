"""debug-bose-hdrift.py: why is the bose hdrift ~0.5 in the sqrt(2E) metric?"""
import numpy as np
import importlib.util, os
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("qf", os.path.join(HERE, "qgap-fast.py"))
qf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qf)

ks, M, ksq, evs = qf._prep(6)
f0 = qf._q.ic_bose(ks, 1, 6, z=0.6)
U = qf.make_U_euc(ks, ksq, M)
fz = qf.frozen_fast(f0, 1, evs, M, U, need_hstar=True)
h = fz["hstar"]
w = fz["w"]
E = 0.5 * float(h @ (w * h))
print(f"bose tau=0: E={E:.6e} (should be 0.5)")
ms = [np.ones(M), ks[:, 0], ks[:, 1], ksq]
names = ["1", "kx", "ky", "|k|^2"]
for m, nm in zip(ms, names):
    print(f"  sum {nm}*h = {float(m @ h):+.6e}   /sqrt(2E) = "
          f"{float(m @ h) / np.sqrt(2.0 * E):+.3e}")
print(f"  h range: [{h.min():.3e}, {h.max():.3e}]  "
      f"|h|max at idx {np.argmax(np.abs(h))}  w range "
      f"[{w.min():.3e}, {w.max():.3e}]")
print(f"  min f = {f0.min():.3e} at k={tuple(ks[f0.argmin()].astype(int))}")

# also check the conserved moment of h from the bose JSON's LAST record
import json
d = json.load(open("qstage2-bose.json", encoding="utf-8"))
rec = d["rec"]
worst = max(rec, key=lambda r: r["hdrift"])
print(f"\nworst hdrift record: tau={worst['tau']:.4f} E={worst['E']:.3e} "
      f"hdrift={worst['hdrift']:.3e}")
# recompute that record's h from H? H not stored -- instead check L1/quad there
print(f"  at that tau: E_rel={worst['E_rel']:.3e} quad={worst['quad']:.3e} "
      f"g_fov={worst['g_fov']:.3e}")
# approximate: hdrift*|sqrt(2E)| gives the raw moment sum magnitude
print(f"  implied raw |sum m*h| ~ {worst['hdrift']*np.sqrt(2.0*max(worst['E'],1e-300)):.3e}")
