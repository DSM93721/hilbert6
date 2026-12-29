"""fresh-verify-r10.py (verify-fresh-r10): independent recomputation of the
stage-2 verdict quantities straight from qstage2-bimodal.json `rec`, plus an
independent anchor check via frozen_fast (bypasses the crashing selftest path
and does NOT trust qgap-fast's stored `res`).
"""
import json
import numpy as np

# import qgap-fast as a module without running __main__
import importlib.util
spec = importlib.util.spec_from_file_location(
    "qgf", "qgap-fast.py")
qgf = importlib.util.module_from_spec(spec)
import sys
sys.modules["qgf"] = qgf
spec.loader.exec_module(qgf)

HERE = __file__.rsplit("\\", 1)[0] if "\\" in __file__ else "."

# ---------------- Part 1: JSON independent recompute ----------------
d = json.load(open("qstage2-bimodal.json", encoding="utf-8"))
rec, res = d["rec"], d["res"]
tau = np.array([x["tau"] for x in rec])
E_rel = np.array([x["E_rel"] for x in rec])
g_fov = np.array([x["g_fov"] for x in rec])
L1 = np.array([x["L1"] for x in rec])
E0 = res["E0"]

print("== Part 1: independent recompute from rec ==")
peak = E_rel.max()
print(f"peak E_rel       = {peak!r}   (stored res: {res['peak_E']!r})")
ih = int(np.argmax(E_rel <= 0.5))
print(f"tau_half         = {tau[ih]!r}  (stored: {res['tau_half']!r}; E_rel there = {E_rel[ih]:.6e})")
ic = int(np.argmax(g_fov > 1e-3))
print(f"first g_fov>1e-3: tau = {tau[ic]!r} (stored {res['tau_cross']!r}), "
      f"L1 = {L1[ic]!r} (stored {res['L1_cross']!r})")
print(f"g_fov(0) from rec = {g_fov[0]!r}  (stored g0 = {res['g0']!r})")
m = (tau >= 2.0) & (tau <= 22.8) & (E_rel > 1e-10)
A = np.vstack([tau[m], np.ones(m.sum())]).T
slope, intercept = np.linalg.lstsq(A, np.log(E_rel[m]), rcond=None)[0]
print(f"log-slope fit tau in [2,22.8], n={m.sum()} pts: rate = {-slope!r} "
      f"(stored final_rate {res['final_rate']!r}); 2*lam_attr = {2*res['lam_attr']!r}")
r0 = rec[0]
print(f"tau=0 record (tau={r0['tau']!r}):")
for k in ("quad", "Dir", "R", "WT"):
    print(f"  {k}/E0 = {r0[k]/E0:+.6f}   (E0 = {E0!r})")
mono = bool((np.diff(E_rel) <= 1e-12).all())
print(f"E_rel non-increasing across all {len(tau)} records (tol 1e-12): {mono}")

# ---------------- Part 2: independent anchors (frozen_fast, no selftest) ----------------
print("== Part 2: independent anchor check (frozen_fast, need_gsym=True) ==")
K = 6
ks, M, ksq, evs = qgf._prep(K)
U_euc = qgf.make_U_euc(ks, ksq, M)
f_bim = qgf._q.ic_bimodal(ks, -1)
z_ref = qgf._q._qg.solve_fugacity_for_density(0.5, -1, K, beta=1.0)
f_eq, _, _ = qgf._q._qg.equilibrium(ks, -1, z_ref, beta=1.0)
a_bim = qgf.frozen_fast(f_bim, -1, evs, M, U_euc, need_gsym=True)
a_eq = qgf.frozen_fast(f_eq, -1, evs, M, U_euc, need_gsym=True)
print(f"bimodal g_fov(0) = {a_bim['g_fov']:+.9e}  (lead anchor: -7.845517316e+00)")
print(f"eq      g_fov(0) = {a_eq['g_fov']:+.9e}  (lead anchor: +3.090417108e-01)")
print(f"bimodal g_sym(0) = {a_bim['g_sym']:+.9e} ; eq g_sym(0) = {a_eq['g_sym']:+.9e}")

# ---------------- Part 3: scalecorner numbers, independent ----------------
print("== Part 3: scalecorner g_fov(0)/g_sym(0), K = 6,7,8 (frozen_fast direct) ==")
for K in (6, 7, 8):
    ks, M, ksq, evs = qgf._prep(K)
    U = qgf.make_U_euc(ks, ksq, M)
    f0 = qgf._q.ic_bimodal(ks, -1)
    fz = qgf.frozen_fast(f0, -1, evs, M, U, need_hstar=True, need_gsym=True)
    print(f"K={K}: g_fov(0) = {fz['g_fov']:+.6e}   g_sym(0) = {fz['g_sym']:+.6e}")
