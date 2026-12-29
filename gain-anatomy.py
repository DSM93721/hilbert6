"""gain-anatomy.py: enumerate the gain events feeding k=(-3,6) (top WT
contributor at K=6) and print the dominant (k1,k2,k3) configurations."""
import numpy as np
import importlib.util
import os
import itertools

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("qgap_fast",
                                              os.path.join(HERE, "qgap-fast.py"))
qf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qf)

K = 6
ks, M, ksq, evs = qf._prep(K)
sigma = -1
f0 = qf._q.ic_bimodal(ks, sigma)
i_arr, j_arr, m_arr, n_arr = evs

# locate k=(-3,6)
coords = np.round(ks).astype(np.int64)
target = np.array([-3, 6])
ic = int(np.where((coords == target).all(axis=1))[0][0])
print(f"k=(-3,6): idx={ic} f={f0[ic]:.6e}")

# all events with output i == ic
mi = (i_arr == ic)
gains = f0[m_arr[mi]] * f0[n_arr[mi]] * (1.0 - f0)[j_arr[mi]] * (1.0 - f0)[i_arr[mi]]
order = np.argsort(gains)[::-1][:25]
G = gains.sum()
loss = (f0[i_arr[mi]] * f0[j_arr[mi]] * (1.0 - f0)[m_arr[mi]] * (1.0 - f0)[n_arr[mi]]).sum()
print(f"total gain={G:.6e}  loss={loss:.6e}  Q={G-loss:+.6e}  Q/f={G-loss:.3e}")
print("top gain events (k1, k2, k3, f(k2), f(k3), gain):")
for o in order:
    k1 = coords[j_arr[mi][o]]
    k2 = coords[m_arr[mi][o]]
    k3 = coords[n_arr[mi][o]]
    print(f"  k1=({k1[0]:3d},{k1[1]:3d})  k2=({k2[0]:3d},{k2[1]:3d})  "
          f"k3=({k3[0]:3d},{k3[1]:3d})  f2={f0[m_arr[mi][o]]:.3e}  "
          f"f3={f0[n_arr[mi][o]]:.3e}  g={gains[o]:.3e}")
# geometric check: |k-k1| == |k2-k3| and k+k1 == k2+k3
o = order[0]
k1 = coords[j_arr[mi][o]]; k2 = coords[m_arr[mi][o]]; k3 = coords[n_arr[mi][o]]
print(f"check top event: |k-k1|={np.linalg.norm(target-k1):.4f} "
      f"|k2-k3|={np.linalg.norm(k2-k3):.4f}  k+k1={target+k1}  k2+k3={k2+k3}")
print(f"  (k-k2).(k-k3) = {np.dot(target-k2, target-k3)}")
