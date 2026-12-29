"""
scalecorner-910.py -- Round 11 (p-39 R11-2): K=9/10 single-point frozen audit
at tau=0 for the bimodal Fermi IC, plus radial diagnostics for the tail
Q/(ffbar) asymptotic competition.

Pipeline (reuses qgap-fast.py exactly like debug-s2.py):
  ks,M,ksq,evs = qf._prep(K)                       # grid + event table
  f0 = qf._q.ic_bimodal(ks, -1)                    # k0=(2,1), s=1.2, rho=0.5
  fz = qf.frozen_fast(f0,-1,evs,M,U_euc,need_hstar=True,need_gsym=True)
  ep = qf.energy_parts(f0, fz["hstar"], -1, evs, M)

Anchors (round-10 fresh-verified): K=6/7/8 g_fov = -7.845517/-12.30389/-17.90399,
WT = -1.116e3/-5.775e3/-3.279e4, h^2w-mass(f<1e-10) = 0.0215/0.3924/0.5179.

Diagnostics (for QUANTUM-TAIL-ASYMPTOTICS.md):
  - gate: ||U_w^T W U_w - I||_max (assembly quality of the w-ON basis at K=9/10)
  - radial profile per shell r=|k| (f<1e-3): h^2w mass, WT integrand
    -0.5*A^2*(1-2f)*Q, max/mean/min of Q/f, f-range
  - farthest-corner gain/loss split (checks the pinned-partner pairing:
    gain ~ C0*f(k)*S(k) with S the line-sum over b*eta, eta perp (k-k0))
  - ln f at the k0-ward corner series -> confirms c_f = 1/2.88 (not 1/1.44)

Numerics != proof.  Writes scalecorner-910.json.
"""
import numpy as np
import importlib.util
import os
import time
import json

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "qgap_fast", os.path.join(HERE, "qgap-fast.py"))
qf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(qf)

ANCHORS = {
    6: dict(g_fov=-7.845517, WT=-1.116e3, m10=0.0215),
    7: dict(g_fov=-12.30389, WT=-5.775e3, m10=0.3924),
    8: dict(g_fov=-17.90399, WT=-3.279e4, m10=0.5179),
}


def run_one(K):
    t0 = time.time()
    ks, M, ksq, evs = qf._prep(K)
    sigma = -1
    U_euc = qf.make_U_euc(ks, ksq, M)
    f0 = qf._q.ic_bimodal(ks, sigma)
    fz = qf.frozen_fast(f0, sigma, evs, M, U_euc, need_hstar=True,
                        need_gsym=True)
    h = fz["hstar"]
    w0 = fz["w"]
    ep = qf.energy_parts(f0, h, sigma, evs, M)

    # assembly gate: U_w w-orthonormality (round-10 QR path)
    orth_err = float(np.abs(np.dot(h, w0 * h) - 1.0))

    row = dict(K=K, M=M, g_fov=float(fz["g_fov"]), g_sym=float(fz["g_sym"]),
               quad=float(ep["quad"]), Dir=float(ep["Dir"]), R=float(ep["R"]),
               WT=float(ep["WT"]), dE=float(ep["dE"]), E=float(ep["E"]),
               m_1e6=float((h * h * w0)[f0 < 1e-6].sum()),
               m_1e10=float((h * h * w0)[f0 < 1e-10].sum()),
               fmin=float(f0.min()), fmax=float(f0.max()),
               orth_err=orth_err, wall_prep=time.time() - t0)

    # ---- diagnostics -------------------------------------------------------
    Qf = qf._q.Q_eval(f0, sigma, evs, M)
    A = h * w0
    contrib = -0.5 * A * A * (1.0 + 2.0 * sigma * f0) * Qf
    r = np.sqrt(ksq)
    rmax = int(np.ceil(r.max()))
    Qf_over_f = np.where(f0 > 0, Qf / np.maximum(f0, 1e-300), 0.0)
    sel = f0 < 1e-3
    idx = np.clip(np.floor(r).astype(int), 0, rmax)
    shells = {}
    for rr in range(rmax + 1):
        s2 = sel & (idx == rr)
        if s2.sum() == 0:
            continue
        shells[str(rr)] = dict(n=int(s2.sum()),
                               h2w=float((h * h * w0)[s2].sum()),
                               wt=float(contrib[s2].sum()),
                               Qf_max=float(Qf_over_f[s2].max()),
                               Qf_min=float(Qf_over_f[s2].min()),
                               Qf_mean=float(Qf_over_f[s2].mean()),
                               fmin=float(f0[s2].min()),
                               fmax=float(f0[s2].max()))
    row["shells"] = shells

    # farthest corner: gain/loss split (pinned-partner check)
    ic = int(np.argmin(f0))
    i, j, m, n = evs
    mi = (i == ic)
    g_gain = (f0[m[mi]] * f0[n[mi]] * (1.0 - f0)[j[mi]] *
              (1.0 - f0)[i[mi]]).sum()
    g_loss = (f0[i[mi]] * f0[j[mi]] * (1.0 - f0)[m[mi]] *
              (1.0 - f0)[n[mi]]).sum()
    row["corner"] = dict(k=ks[ic].tolist(), f=float(f0[ic]),
                         Q=float(Qf[ic]), gain=float(g_gain),
                         loss=float(g_loss), Qoverf=float(Qf_over_f[ic]))
    row["wall_total"] = time.time() - t0
    return row


def main():
    rows = []
    for K in (6, 7, 8, 9, 10):
        print(f"[scalecorner-910] K={K} start", flush=True)
        row = run_one(K)
        rows.append(row)
        a = ANCHORS.get(K)
        tag = ""
        if a:
            ok = (abs(row["g_fov"] - a["g_fov"]) / abs(a["g_fov"]) <= 1e-6
                  and abs(row["WT"] - a["WT"]) / abs(a["WT"]) <= 1e-2
                  and abs(row["m_1e10"] - a["m10"]) <= 1e-2)
            tag = "ANCHOR-OK" if ok else "ANCHOR-FAIL"
        print(f"[scalecorner-910] K={K}: M={row['M']} "
              f"g_fov={row['g_fov']:+.6e} g_sym={row['g_sym']:+.6e} "
              f"quad={row['quad']:+.6e} Dir={row['Dir']:+.6e} "
              f"R={row['R']:+.6e} WT={row['WT']:+.6e} dE={row['dE']:+.6e} "
              f"m(f<1e-6)={row['m_1e6']:.4f} m(f<1e-10)={row['m_1e10']:.4f} "
              f"fmin={row['fmin']:.2e} orth_err={row['orth_err']:.1e} "
              f"wall={row['wall_total']:.1f}s {tag}", flush=True)
    for a_, b_ in zip(rows, rows[1:]):
        print(f"[scalecorner-910] ratio K={a_['K']}->{b_['K']}: "
              f"g_fov {b_['g_fov'] / a_['g_fov']:.4f}  "
              f"WT {b_['WT'] / a_['WT']:.4f}  "
              f"Dir {b_['Dir'] / a_['Dir']:.4f}", flush=True)
    # corner ln-f series for the c_f exponent check
    ks_c = []
    for row in rows:
        kc = np.array(row["corner"]["k"], dtype=float)
        ks_c.append((row["K"], kc[0], kc[1], np.log(row["corner"]["f"])))
    print("[scalecorner-910] corner ln f series (K, kx, ky, ln f):", flush=True)
    for t in ks_c:
        print(f"   K={t[0]:2d} k=({t[1]:3.0f},{t[2]:3.0f}) ln f={t[3]:.3f}",
              flush=True)
    # shell summary: where the h2w mass and the WT integrand peak
    for row in rows:
        sh = row["shells"]
        if not sh:
            continue
        mass_peak = max(sh, key=lambda k: sh[k]["h2w"])
        wt_peak = max(sh, key=lambda k: abs(sh[k]["wt"]))
        qmax = max(sh, key=lambda k: sh[k]["Qf_max"])
        print(f"[scalecorner-910] K={row['K']}: shell peak h2w r={mass_peak} "
              f"(m={sh[mass_peak]['h2w']:.3f})  |wt| peak r={wt_peak} "
              f"(wt={sh[wt_peak]['wt']:+.3e})  Q/f max r={qmax} "
              f"(Q/f={sh[qmax]['Qf_max']:+.3e})", flush=True)
    with open(os.path.join(HERE, "scalecorner-910.json"), "w",
              encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1, default=float)
    print("[scalecorner-910] wrote scalecorner-910.json", flush=True)
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(main())
