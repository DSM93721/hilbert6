"""debug-s2.py: isolate the (star)(star) identity bug in qgap-fast."""
import numpy as np
import importlib.util, os
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("qgap_fast", os.path.join(HERE, "qgap-fast.py"))
qf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qf)

ks, M, ksq, evs = qf._prep(6)
sigma = -1
f0 = qf._q.ic_bimodal(ks, sigma)
U_euc = qf.make_U_euc(ks, ksq, M)
fz0 = qf.frozen_fast(f0, sigma, evs, M, U_euc, need_hstar=True)
h = fz0["hstar"]
f = f0.copy()
H = h[:, None]

ep = qf.energy_parts(f, h, sigma, evs, M)
print(f"tau=0: E={ep['E']:.6e} quad={ep['quad']:.6e} Dir={ep['Dir']:.6e} "
      f"R={ep['R']:.6e} WT={ep['WT']:.6e} dE={ep['dE']:.6e}")
print(f"  -quad/2E (eff rate) = {-ep['quad']/(2*ep['E']):.6e}  (g_fov={fz0['g_fov']:.6e})")

# FD check of WT: E with h FROZEN, f advanced by eps*Q(f)
def w_of(f):
    return 1.0 / (f * (1.0 + sigma * f))
eps = 1e-7
Qf = qf._q.Q_eval(f, sigma, evs, M)
f_adv = f + eps * Qf
E_f0 = 0.5 * float(h @ (w_of(f) * h))
E_f1 = 0.5 * float(h @ (w_of(f_adv) * h))
wt_fd = (E_f1 - E_f0) / eps
print(f"FD check WT: ({E_f1:.9e}-{E_f0:.9e})/{eps} = {wt_fd:.6e}  vs formula {ep['WT']:.6e}  "
      f"rel {(wt_fd-ep['WT'])/max(abs(ep['WT']),1e-300):.2e}")

# FD check quad: h advanced by eps*Lh with f frozen
Lh = qf.L_apply(f, h, sigma, evs, M)
h_adv = h + eps * Lh
E_q0 = 0.5 * float(h @ (w_of(f) * h))
E_q1 = 0.5 * float(h_adv @ (w_of(f) * h_adv))
quad_fd = (E_q1 - E_q0) / eps
print(f"FD check quad: ({E_q1:.9e}-{E_q0:.9e})/{eps} = {quad_fd:.6e}  vs formula {ep['quad']:.6e}  "
      f"rel {(quad_fd-ep['quad'])/max(abs(ep['quad']),1e-300):.2e}")

# ---- contribution map of WT at tau=0 ----
fb = 1.0 + sigma * f
w0 = w_of(f)
A = h * w0
contrib = -0.5 * A * A * (1.0 + 2.0 * sigma * f) * Qf   # per-point WT contribution
order = np.argsort(np.abs(contrib))[::-1]
print("\ntop-15 |WT| contributors (idx, k, f, Q, h^2 w mass, contrib):")
for o in order[:15]:
    kk = ks[o].astype(int)
    print(f"  idx={o:3d} k=({kk[0]:2d},{kk[1]:2d}) f={f[o]:.3e} Q={Qf[o]:+.3e} "
          f"h2w={(h[o]**2*w0[o]):.3e} contrib={contrib[o]:+.3e}")
print(f"  sum over all = {contrib.sum():+.6e}  (WT formula = {ep['WT']:+.6e})")
# h^2 w mass by f-band
bands = [1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1.0]
mass = np.zeros(len(bands) - 1)
for b in range(len(bands) - 1):
    sel = (f >= bands[b]) & (f < bands[b + 1])
    mass[b] = (h[sel] ** 2 * w0[sel]).sum()
print("h^2 w mass by f-band:")
for b in range(len(bands) - 1):
    print(f"  f in [{bands[b]:.0e},{bands[b+1]:.0e}): mass = {mass[b]:.6e}")
print(f"  total mass = {mass.sum():.6e} (should be 1)")

# joint 20 steps, print each step
E_int = ep["E"]
print("\nstep  E_dir      E_int      dE(ep)     quad       WT        rel err")
for k in range(20):
    f, H = qf.rk4_joint(f, H, 0.005, sigma, evs, M)
    f = np.clip(f, 1e-14, 1.0 - 1e-14)
    ep = qf.energy_parts(f, H[:, 0], sigma, evs, M)
    E_int += ep["dE"] * 0.005
    rel = abs(E_int - ep["E"]) / max(ep["E"], 1e-300)
    print(f"{k+1:3d}  {ep['E']:.6e}  {E_int:.6e}  {ep['dE']:.4e}  "
          f"{ep['quad']:.4e}  {ep['WT']:.4e}  {rel:.2e}")
