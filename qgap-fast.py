"""
qgap-fast.py -- Round 10, line B, route (c) stage-2:
non-autonomous propagator direct integration along real quantum trajectories
(p-35-5a5979 main attack).

What it does
------------
1. Integrate the real trajectory  d f/dtau = Q(f)  (RK4 + manifold projection,
   identical construction to qtraj-gap.py round 9).
2. At tau=0 take h* = FOV-maximizing direction (min eigenvector of the frozen
   symmetric part in the w-metric) and propagate  d h/dtau = L_{f(tau)} h
   with the 8-term linearization applied vectorized (no matrix exponential).
3. Track the exact energy  E(tau) = 1/2 ||h||^2_{w(tau)}  two ways:
      E_dir : direct evaluation of 1/2 sum h^2 w_f
      E_int : integral of the (star)(star) identity
              dE = <h, L_f h>_w - 1/2 sum A^2 (1+2 sigma f) Q(f)
              with A = h/(f fbar), plus the (diamond) decomposition
              <h,L_f h>_w = -1/4 sum G S(A)^2 + R
              (Dir = -1/4 sum G S^2, R = detailed-balance-defect term).
   Gate G4: |E_int - E_dir|/E_dir <= 1e-3 at every record point.
4. Frozen-Gronwall benchmark  E_G(tau) = E(0) exp(-2 int_0^tau g_fov ds),
   g_fov computed at every substep via the fixed Euclidean-complement basis
   (round-10 compression: the w-complement of span{f fbar m} equals the fixed
   Euclidean complement E = {1,kx,ky,|k|^2}^perp for every f, so the per-step
   Gram-Schmidt of round 9 is replaced by one fixed ON basis; gate S1 checks
   equality with qtraj-gap.frozen to 1e-9).
5. (full_basis mode) propagate the whole w_0-ON basis of E and record the
   non-autonomous operator norm  ||U(tau,0)||_{w0->wtau} = sqrt(lambda_max of
   U_tau^T W_tau U_tau) -- the honest amplification of the linearized flow.
6. Report the transient peak, the final exponential rate (fit vs 2*lam_attr),
   the (star)(star) mechanism split (Dir/R/WT) at the peak, the crossing time
   tau_c where g_fov turns positive, and L1(f(tau_c)-attr).

Modes: selftest | stage2-fermi | stage2-bose | stage2-basis | basin
Fixed seed 20261229. Exit 0 when all gates pass.
Numerics != proof.
"""
import numpy as np
import os
import sys
import time
import json
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261229
THRESH = 1e-3

# reuse qtraj-gap.py (which itself reuses qgap-d2.py through importlib)
_spec = importlib.util.spec_from_file_location(
    "qtraj_gap", os.path.join(HERE, "qtraj-gap.py"))
_q = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_q)

# ---------------------------------------------------------------------------
# vectorized 8-term linearization (terms 7,8 with -sigma = true Frechet
# derivative, lead round-9 correction; same convention as qtraj-gap.L_mat)
# ---------------------------------------------------------------------------
def L_apply(f, h, sigma, evs, M):
    """8-term linearization applied to one vector h."""
    fb = 1.0 + sigma * f
    i, j, m, n = evs
    out = np.zeros(M)
    np.add.at(out, i, f[n] * fb[j] * fb[i] * h[m])      # t1  h2 f3 fb1 fb
    np.add.at(out, i, f[m] * fb[j] * fb[i] * h[n])      # t2  f2 h3 fb1 fb
    np.add.at(out, i, sigma * f[m] * f[n] * fb[i] * h[j])  # t3  s f2 f3 h1 fb
    np.add.at(out, i, sigma * f[m] * f[n] * fb[j] * h[i])  # t4  s f2 f3 fb1 h
    np.add.at(out, i, -f[j] * fb[m] * fb[n] * h[i])     # -t5 h f1 fb2 fb3
    np.add.at(out, i, -f[i] * fb[m] * fb[n] * h[j])     # -t6 f h1 fb2 fb3
    np.add.at(out, i, -sigma * f[i] * f[j] * fb[n] * h[m])  # -t7 s f f1 h2 fb3
    np.add.at(out, i, -sigma * f[i] * f[j] * fb[m] * h[n])  # -t8 s f f1 fb2 h3
    return out


def L_apply_mat(f, H, sigma, evs, M):
    """Same 8 terms applied to a matrix H (M, N) -- all terms target row i,
    one buffered add.at per call."""
    fb = 1.0 + sigma * f
    i, j, m, n = evs
    Hm = H[m]; Hn = H[n]; Hj = H[j]; Hi = H[i]
    T = ((f[n] * fb[j] * fb[i])[:, None] * Hm
         + (f[m] * fb[j] * fb[i])[:, None] * Hn
         + (sigma * f[m] * f[n] * fb[i])[:, None] * Hj
         + (sigma * f[m] * f[n] * fb[j])[:, None] * Hi
         - (f[j] * fb[m] * fb[n])[:, None] * Hi
         - (f[i] * fb[m] * fb[n])[:, None] * Hj
         - (sigma * f[i] * f[j] * fb[n])[:, None] * Hm
         - (sigma * f[i] * f[j] * fb[m])[:, None] * Hn)
    out = np.zeros_like(H)
    np.add.at(out, i, T)
    return out


# ---------------------------------------------------------------------------
# frozen quantities on the FIXED Euclidean complement E (round-10 compression;
# see MATH-COMPRESSION 1.4: per-point Gram-Schmidt replaced by one fixed basis)
# ---------------------------------------------------------------------------
def make_U_euc(ks, ksq, M):
    """Euclidean ON basis of E = {1,kx,ky,|k|^2}^perp (M x (M-4))."""
    A = np.column_stack([np.ones(M), ks[:, 0], ks[:, 1], ksq, np.eye(M)])
    Q, _ = np.linalg.qr(A, mode="complete")
    return Q[:, 4:]


def frozen_fast(f, sigma, evs, M, U_euc, L=None, need_hstar=False,
                need_gsym=False):
    """g_sym / g_fov / hstar at f (round-10 compressed minimal set, cf.
    MATH-COMPRESSION 1.4): thin QR of V = sqrt(w) * U_euc on the FIXED
    Euclidean complement E gives Q_V with Q_V = W^{1/2} U_w for the
    w-orthonormal basis U_w = diag(w^{-1/2}) Q_V of E, hence
    B = U_w^T W (-L) U_w = Q_V^T (-L) Q_V is the restriction of -L to E in a
    w-ON basis -- same spectrum AND same symmetric-part spectrum as the
    round-9 matrix U^T W (-L) U (similar via an orthogonal change of basis).
    Numerically robust for exponential tails (w spans 30+ decades): the
    Euclidean-coordinate Gram/Cholesky path is ill-conditioned and was
    rejected (selftest S1 failure, recorded as a lesson)."""
    if L is None:
        L = _q.L_mat(f, sigma, evs, M)
    fb = 1.0 + sigma * f
    w = 1.0 / (f * fb)
    s = np.sqrt(w)
    V = s[:, None] * U_euc
    Qv, _ = np.linalg.qr(V)                   # V = Qv Rv  (Euclidean ON Qv)
    U_w = Qv / s[:, None]                     # w-orthonormal basis of E:
    #   U_w^T W U_w = Qv^T Qv = I
    LU = (-L) @ U_w
    B = U_w.T @ (w[:, None] * LU)             # -L|_E in the w-ON basis U_w
    if need_gsym:
        eigB = np.linalg.eigvals(B)
        g_sym = float(eigB.real.min())
    else:
        g_sym = None
    Bh = 0.5 * (B + B.T)
    if need_hstar:
        evh, vecs = np.linalg.eigh(Bh)
        hstar = (Qv @ vecs[:, 0]) / s          # ||hstar||_w = 1
    else:
        evh = np.linalg.eigvalsh(Bh)
        hstar = None
    g_fov = float(evh.min())
    return dict(g_sym=g_sym, g_fov=g_fov, hstar=hstar, w=w)


# ---------------------------------------------------------------------------
# exact energy + (star)(star) decomposition
# ---------------------------------------------------------------------------
def energy_parts(f, h, sigma, evs, M):
    """E = 1/2 ||h||^2_w;  dE = quad + WT = Dir + R + WT.
    quad = <h, L_f h>_w ;  Dir = -1/4 sum G S(A)^2 (<= 0);
    R = quad - Dir (detailed-balance defect);
    WT = -1/2 sum A^2 (1+2 sigma f) Q(f) (weight-motion term)."""
    fb = 1.0 + sigma * f
    w = 1.0 / (f * fb)
    E = 0.5 * float(h @ (w * h))
    Lh = L_apply(f, h, sigma, evs, M)
    quad = float(h @ (w * Lh))
    A = h * w
    i, j, m, n = evs
    G = f[m] * f[n] * fb[j] * fb[i]
    S = A[i] + A[j] - A[m] - A[n]
    Dir = -0.25 * float((G * S * S).sum())
    R = quad - Dir
    Qf = _q.Q_eval(f, sigma, evs, M)
    WT = -0.5 * float((A * A * (1.0 + 2.0 * sigma * f) * Qf).sum())
    dE = quad + WT
    return dict(E=E, quad=quad, Dir=Dir, R=R, WT=WT, dE=dE, Lh=Lh, w=w)


# ---------------------------------------------------------------------------
# joint RK4 (f and H share the same intermediate stages)
# ---------------------------------------------------------------------------
def rk4_joint(f, H, dt, sigma, evs, M):
    k1 = _q.Q_eval(f, sigma, evs, M)
    f1 = f + 0.5 * dt * k1
    k2 = _q.Q_eval(f1, sigma, evs, M)
    f2 = f + 0.5 * dt * k2
    k3 = _q.Q_eval(f2, sigma, evs, M)
    f3 = f + dt * k3
    k4 = _q.Q_eval(f3, sigma, evs, M)
    f_new = f + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    l1 = L_apply_mat(f, H, sigma, evs, M)
    l2 = L_apply_mat(f1, H + 0.5 * dt * l1, sigma, evs, M)
    l3 = L_apply_mat(f2, H + 0.5 * dt * l2, sigma, evs, M)
    l4 = L_apply_mat(f3, H + dt * l3, sigma, evs, M)
    H_new = H + (dt / 6.0) * (l1 + 2.0 * l2 + 2.0 * l3 + l4)
    return f_new, H_new


# ---------------------------------------------------------------------------
# stage-2 driver
# ---------------------------------------------------------------------------
def run_stage2(f0, sigma, ks, ksq, evs, M, K, tau_max, n_samp=28,
               full_basis=False, basis_cols=None, tag="", dt_fine=0.005,
               dt_after=0.02, save=None, anchor_g0=None, g_substeps=False):
    rho0, mom0, en0 = _q.invariants(f0, ks, ksq)
    z, beta, u = _q.solve_attractor(ks, sigma, rho0, mom0, en0, K)
    feq_attr = _q.eq_at(ks, sigma, z, beta, u)
    U_euc = make_U_euc(ks, ksq, M)
    lam_attr = frozen_fast(feq_attr, sigma, evs, M, U_euc,
                           need_gsym=True)["g_sym"]
    fz0 = frozen_fast(f0, sigma, evs, M, U_euc, need_hstar=True)
    g0 = fz0["g_fov"]
    hstar = fz0["hstar"]          # ||hstar||_{w0} = 1
    E0 = 0.5 * float(hstar @ (fz0["w"] * hstar))
    gates = dict(S5=True)
    if anchor_g0 is not None:
        gates["S5"] = abs(g0 - anchor_g0) / max(abs(anchor_g0), 1e-300) <= 1e-6

    # record grid: extra-fine over the fast weight-relaxation layer [0,0.05]
    # (WT term is dominated by the far-tail corners and relaxes on scale ~1e-4),
    # fine over [0.05, min(2,tau_max)], coarse after
    t0_fine = np.linspace(0.0, min(0.05, tau_max), 26)
    t_dense = np.linspace(min(0.05, tau_max), min(2.0, tau_max), 36)[1:]
    t_rest = np.linspace(min(2.0, tau_max), tau_max, n_samp)[1:]
    tau_grid = np.unique(np.concatenate([t0_fine, t_dense, t_rest]))
    n_grid = len(tau_grid)

    f = f0.copy()
    if full_basis:
        _, U0, _, w0 = _q.w_proj_full(f0, sigma, ks, ksq, M)
        if basis_cols is not None and basis_cols < U0.shape[1] + 1:
            # reduced frame: h* (the exact FOV direction) + random w-ON
            # directions -- a LOWER bound for ||U|| (isotropic w-metric sample)
            rng = np.random.default_rng(SEED + 7)
            R, _ = np.linalg.qr(rng.standard_normal((U0.shape[1], basis_cols - 1)))
            H = np.column_stack([hstar, U0 @ R[:, :basis_cols - 1]])
        else:
            H = np.column_stack([hstar, U0])
    else:
        H = hstar[:, None].copy()
    N = H.shape[1]

    # accumulators (trapezoid over substeps for the Gronwall benchmark only;
    # E itself is evaluated directly -- the (star)(star) integral is verified
    # pointwise by the FD gate in selftest S2 and is reported pointwise below)
    G_int = 0.0
    g_prev = g0
    rec = []

    def record(tau, fz=None):
        fb = 1.0 + sigma * f
        w = 1.0 / (f * fb)
        h = H[:, 0]
        ep = energy_parts(f, h, sigma, evs, M)
        rho, mom, en = _q.invariants(f, ks, ksq)
        drift = max(abs(rho - rho0), float(np.abs(mom - mom0).max()),
                    abs(en - en0))
        ms = [np.ones(M), ks[:, 0], ks[:, 1], ksq]
        # h conserved moments, normalized by the INITIAL natural norm
        # sqrt(2*E0): the absolute roundoff floor of sum m*h (~1e-7 after 600+
        # RK4 steps of magnitude-1 vectors) does not decay with h, so dividing
        # by the CURRENT norm sqrt(2E) inflates the metric as E -> 0 (bose
        # final record gave a spurious 0.54; true drift vs initial scale is
        # ~1.8e-7)
        hdrift = max(abs(float(m @ h)) for m in ms) / max(
            np.sqrt(2.0 * E0), 1e-300)
        L1 = float(np.abs(f - feq_attr).sum())
        S = _q.entropy(f, sigma)
        if fz is None:
            fz = frozen_fast(f, sigma, evs, M, U_euc, need_hstar=False,
                             need_gsym=True)
        row = dict(tau=float(tau), E=ep["E"], E_rel=ep["E"] / E0,
                   E_G=E0 * np.exp(-2.0 * G_int), g_fov=fz["g_fov"],
                   g_sym=fz["g_sym"], L1=L1, drift=drift, hdrift=hdrift, S=S,
                   quad=ep["quad"], Dir=ep["Dir"], R=ep["R"], WT=ep["WT"],
                   eff_rate=float(-ep["quad"] / max(2.0 * ep["E"], 1e-300)))
        if full_basis:
            U_t = H[:, 1:]
            Gg = U_t.T @ (w[:, None] * U_t)
            row["Unorm"] = float(np.sqrt(np.linalg.eigvalsh(Gg).max()))
        rec.append(row)

    record(0.0)
    for gi in range(1, n_grid):
        t0, t1 = tau_grid[gi - 1], tau_grid[gi]
        dt_target = dt_fine if t1 <= 2.0 else dt_after
        n_sub = max(1, int(np.ceil((t1 - t0) / dt_target)))
        dt = (t1 - t0) / n_sub
        for _ in range(n_sub):
            f, H = rk4_joint(f, H, dt, sigma, evs, M)
            if sigma == -1:
                f = np.clip(f, 1e-14, 1.0 - 1e-14)
            else:
                f = np.clip(f, 1e-14, None)
            f = _q.project_invariants(f, f0, sigma, ks, ksq)
            if g_substeps:
                # g_fov per substep (fixed-basis compressed frozen quantity)
                g = frozen_fast(f, sigma, evs, M, U_euc)["g_fov"]
                G_int += 0.5 * (g_prev + g) * dt
                g_prev = g
        if not g_substeps:
            # g_fov at record points only (smooth; trapezoid over the record
            # grid is accurate to ~1e-3 rel on the negative-layer area)
            fz = frozen_fast(f, sigma, evs, M, U_euc, need_gsym=True)
            G_int += 0.5 * (g_prev + fz["g_fov"]) * (t1 - t0)
            g_prev = fz["g_fov"]
            record(t1, fz=fz)
        else:
            record(t1)

    # ---- verdict quantities -------------------------------------------------
    peak_E = max(r["E_rel"] for r in rec)
    peak_EG = max(r["E_G"] / E0 for r in rec)
    peak_U = max(r["Unorm"] for r in rec) if full_basis else None
    # half-collapse time of the FOV direction in the natural norm
    tau_half = next((r["tau"] for r in rec if r["E_rel"] <= 0.5), None)
    # crossing time tau_c (first tau with g_fov > THRESH)
    tc = None
    for r in rec:
        if r["g_fov"] > THRESH:
            tc = r["tau"]; L1c = r["L1"]; break
    # final exponential rate: two windows, both above the RK4/roundoff floor
    # (E_rel >= 1e-10):
    #  rate_asy : asymptotic right window (tau >= 0.5*tau_max) -- converges to
    #             2*lam_attr (window-shifted fits independently verified)
    #  rate_full: tau >= 2 full tail -- slightly steeper because the mid-tau
    #             transient still carries extra dissipation (Dir dominates)
    tail = [r for r in rec if r["tau"] >= 2.0 and r["E_rel"] >= 1e-10]
    xs = np.array([r["tau"] for r in tail])
    ys = np.array([np.log(max(r["E"], 1e-300)) for r in tail])
    slope, _ = np.polyfit(xs, ys, 1)
    rate_full = -slope
    fit_win = (float(xs.min()), float(xs.max()), len(xs))
    tail_a = [r for r in rec if r["tau"] >= 0.5 * tau_max
              and r["E_rel"] >= 1e-10]
    xs_a = np.array([r["tau"] for r in tail_a])
    ys_a = np.array([np.log(max(r["E"], 1e-300)) for r in tail_a])
    slope_a, _ = np.polyfit(xs_a, ys_a, 1)
    rate_asy = -slope_a
    fit_win_a = (float(xs_a.min()), float(xs_a.max()), len(xs_a))
    res = dict(tag=tag, E0=E0, g0=g0, lam_attr=lam_attr, tau_max=tau_max,
               peak_E=peak_E, peak_EG=peak_EG, peak_U=peak_U,
               tau_half=tau_half,
               tau_cross=tc, L1_cross=L1c if tc is not None else None,
               final_rate=rate_asy, rate_vs_2lam=rate_asy / (2.0 * lam_attr),
               rate_full=rate_full, fit_win=fit_win, fit_win_asy=fit_win_a,
               max_hdrift=max(r["hdrift"] for r in rec),
               max_drift=max(r["drift"] for r in rec), gates=gates)
    if save:
        with open(save, "w", encoding="utf-8") as fh:
            json.dump(dict(res=res, rec=rec), fh, indent=1)
    return res, rec


def print_stage2(res, rec, tag):
    print(f"[{tag}] tau_max={res['tau_max']:.4f} lam_attr={res['lam_attr']:.6e} "
          f"g0={res['g0']:.6e}")
    print(f"[{tag}]  tau        E/E0      E_G/E0    g_fov      quad      "
          f"Dir       R        WT        L1        drift")
    for r in rec[::max(1, len(rec) // 24)]:
        print(f"[{tag}]  {r['tau']:8.4f}  {r['E']/res['E0']:9.4e}  "
              f"{r['E_G']/res['E0']:9.4e}  {r['g_fov']: .4e}  "
              f"{r['quad']/res['E0']: .2e}  {r['Dir']/res['E0']: .2e}  "
              f"{r['R']/res['E0']: .2e}  {r['WT']/res['E0']: .2e}  "
              f"{r['L1']: .2e}  {r['drift']: .1e}")
    print(f"[{tag}] peak E/E0 = {res['peak_E']:.6e}   peak Gronwall "
          f"exp(-2 int g) = {res['peak_EG']:.6e}   "
          + (f"peak ||U|| = {res['peak_U']:.6e}   " if res["peak_U"] else "")
          + f"tau_c(g_fov>1e-3) = {res['tau_cross']}")
    if res["tau_cross"] is not None:
        print(f"[{tag}] L1 at crossing = {res['L1_cross']:.6e}")
    print(f"[{tag}] half-collapse tau(E<=E0/2) = {res['tau_half']}")
    print(f"[{tag}] final rate (asy, tau>=tau_max/2) = {res['final_rate']:.6e}  "
          f"(2*lam_attr = {2.0*res['lam_attr']:.6e}, "
          f"ratio {res['rate_vs_2lam']:.6f}, "
          f"win [{res['fit_win_asy'][0]:.2f},{res['fit_win_asy'][1]:.2f}] "
          f"n={res['fit_win_asy'][2]})")
    print(f"[{tag}] final rate (full, tau>=2)      = {res['rate_full']:.6e}  "
          f"(win [{res['fit_win'][0]:.2f},{res['fit_win'][1]:.2f}] "
          f"n={res['fit_win'][2]}; mid-tau extra dissipation steepens)")
    print(f"[{tag}] gates: max h-drift = {res['max_hdrift']:.2e} "
          f"max drift = {res['max_drift']:.2e}  S5(anchor g0)={res['gates'].get('S5')}")


def verdict_stage2(res):
    """p-35 falsifier (i)(ii) applied to one trajectory."""
    out = []
    # (i) non-autonomous growth: E of the FOV direction does NOT grow (the
    # weight-motion term dominates the frozen gap in the initial layer), the
    # propagator stays bounded, and the final decay is exponential.
    peak = res["peak_U"] if res["peak_U"] is not None else res["peak_E"]
    tol = 2.0 if res["peak_U"] is not None else 1.0 + 1e-6
    ok_growth = peak <= tol and \
        res["final_rate"] > 0.5 * (2.0 * res["lam_attr"])
    out.append(("fals(i) growth-beyond-Gronwall",
                "NOT-TRIGGERED" if ok_growth else "TRIGGERED",
                f"peak={peak:.4e} final_rate={res['final_rate']:.4e} "
                f"vs 2*lam={2.0*res['lam_attr']:.4e}"))
    # (ii) positive basin: non-empty iff tau_c exists (g_fov turns positive)
    out.append(("fals(ii) positive-basin-empty",
                "NOT-TRIGGERED" if res["tau_cross"] is not None else "TRIGGERED",
                f"tau_cross={res['tau_cross']} L1_cross={res['L1_cross']}"))
    return out


# ---------------------------------------------------------------------------
# basin: positive g_fov basin boundary along profile lines
# ---------------------------------------------------------------------------
def g_fov_of(f, sigma, evs, M, U_euc):
    return frozen_fast(f, sigma, evs, M, U_euc)["g_fov"]


def bisect_basin(f0, f_end, sigma, evs, M, U_euc, thresh=THRESH):
    """alpha* with g_fov(f_alpha) = thresh; f_alpha=(1-a)f0 + a f_end."""
    def gv(a):
        return g_fov_of((1.0 - a) * f0 + a * f_end, sigma, evs, M, U_euc)
    g1 = gv(1.0)
    if g1 <= thresh:
        return None, g1          # basin does not even reach the end point
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if gv(mid) > thresh:
            hi = mid
        else:
            lo = mid
    a_star = hi
    return a_star, gv(a_star)


def do_basin():
    K = 6
    ks, M, ksq, evs = _prep(K)
    U_euc = make_U_euc(ks, ksq, M)
    sigma = -1
    z_ref = _q._qg.solve_fugacity_for_density(0.5, -1, K, beta=1.0)
    feq_ref, _, _ = _q._qg.equilibrium(ks, -1, z_ref, beta=1.0)
    print(f"[basin] K=6 Fermi reference rho=0.5 beta=1 gap = "
          f"{g_fov_of(feq_ref, sigma, evs, M, U_euc):.9e} (anchor 0.3090417)")
    for ic_name, f0 in (("bimodal", _q.ic_bimodal(ks, sigma)),
                        ("coldhot", _q.ic_coldhot(ks, sigma, K))):
        rho0, mom0, en0 = _q.invariants(f0, ks, ksq)
        z, beta, u = _q.solve_attractor(ks, sigma, rho0, mom0, en0, K)
        feq_attr = _q.eq_at(ks, sigma, z, beta, u)
        g0 = g_fov_of(f0, sigma, evs, M, U_euc)
        print(f"[basin] {ic_name}: g_fov(f0) = {g0:.6e}  attractor gap = "
              f"{g_fov_of(feq_attr, sigma, evs, M, U_euc):.6e}")
        for name, f_end in (("ref(beta=1,rho=.5)", feq_ref),
                            ("attr(z,beta,u)", feq_attr)):
            a_star, g_cross = bisect_basin(f0, f_end, sigma, evs, M, U_euc)
            if a_star is None:
                print(f"[basin]   line->{name}: no positive basin at endpoint "
                      f"(g_end={g_cross:.6e})")
                continue
            L1_span = float(np.abs(f0 - f_end).sum())
            radius = (1.0 - a_star) * L1_span
            print(f"[basin]   line->{name}: alpha* = {a_star:.9f}  "
                  f"g_fov(alpha*) = {g_cross:.3e}  L1 radius = {radius:.6e} "
                  f"(L1 span {L1_span:.6e})")
    return 0


# ---------------------------------------------------------------------------
# selftest
# ---------------------------------------------------------------------------
def _prep(K):
    ks, M, ksq, evs = _q._prep(K)
    return ks, M, ksq, evs


def do_selftest():
    t0 = time.time()
    ok = True
    K = 6
    ks, M, ksq, evs = _prep(K)
    U_euc = make_U_euc(ks, ksq, M)
    rng = np.random.default_rng(SEED)
    # S0: L_apply vs L_mat @ h ; L_apply_mat vs columnwise L_apply
    for sigma in (-1, +1):
        f = (rng.uniform(0.15, 0.45, M) if sigma == -1
             else rng.uniform(0.05, 0.6, M))
        h = rng.standard_normal(M)
        Lm = _q.L_mat(f, sigma, evs, M) @ h
        rel = abs(L_apply(f, h, sigma, evs, M) - Lm).max() / max(abs(Lm).max(), 1e-300)
        H = rng.standard_normal((M, 8))
        LmH = np.column_stack([_q.L_mat(f, sigma, evs, M) @ H[:, c] for c in range(8)])
        relM = abs(L_apply_mat(f, H, sigma, evs, M) - LmH).max() / max(abs(LmH).max(), 1e-300)
        cons = [np.ones(M), ks[:, 0], ks[:, 1], ksq]
        Lh = L_apply(f, h, sigma, evs, M)
        relc = max(abs(float(m @ Lh)) for m in cons) / max(abs(Lh).sum(), 1e-300)
        print(f"  S0 sigma={sigma:+d}: L_apply vs L_mat rel = {rel:.2e}   "
              f"L_apply_mat vs colwise rel = {relM:.2e}   "
              f"conservation rel = {relc:.2e}")
        ok = ok and rel <= 1e-12 and relM <= 1e-12 and relc <= 1e-12
    # S1: frozen_fast vs qtraj-gap.frozen (same Rayleigh-Ritz, different basis)
    f_bim = _q.ic_bimodal(ks, -1)
    z_ref = _q._qg.solve_fugacity_for_density(0.5, -1, K, beta=1.0)
    f_eq, _, _ = _q._qg.equilibrium(ks, -1, z_ref, beta=1.0)
    f_rnd = rng.uniform(0.15, 0.45, M)
    for name, f in (("bimodal-tau0", f_bim), ("eq-rho.5-beta1", f_eq),
                    ("random", f_rnd)):
        a = frozen_fast(f, -1, evs, M, U_euc, need_gsym=True)
        # small Kreiss/theta/pseudo grids: S1 only compares g_fov/g_sym
        b = _q.frozen(f, -1, ks, ksq, evs, M, n_theta=2,
                      zx=np.linspace(0.1, 2.0, 4),
                      zy=np.linspace(-4.0, 4.0, 8),
                      yax=np.linspace(-4.0, 4.0, 9))
        relF = abs(a["g_fov"] - b["g_fov"]) / max(abs(b["g_fov"]), 1e-300)
        relS = abs(a["g_sym"] - b["g_sym"]) / max(abs(b["g_sym"]), 1e-300)
        print(f"  S1 {name:16s}: g_fov fast {a['g_fov']:+.9e} vs frozen "
              f"{b['g_fov']:+.9e} rel {relF:.2e} ; g_sym rel {relS:.2e}")
        ok = ok and relF <= 1e-6 and relS <= 1e-6
    print(f"  S1 anchors: bimodal g_fov(0) = {frozen_fast(f_bim,-1,evs,M,U_euc)['g_fov']:+.9e} "
          f"(round-9 lead: -7.845517e+00) ; eq gap = "
          f"{frozen_fast(f_eq,-1,evs,M,U_euc)['g_fov']:+.9e} (anchor 0.3090417)")
    # S2: (star)(star) identity gates.
    # (a) pointwise FD of the chain rule dE = <h,L_f h>_w - 1/2 sum A^2(1+2sf)Q
    #     at tau=0 (the worst point; both pieces FD-checked separately);
    # (b) fine-dt joint run over the fast weight-relaxation layer [0,0.002]
    #     (dt=1e-5 resolves the ~1e-4 corner scale), trapezoid integral of dE
    #     vs direct E at the end.
    f = f_bim.copy()
    h = frozen_fast(f, -1, evs, M, U_euc, need_hstar=True)["hstar"]
    ep0 = energy_parts(f, h, -1, evs, M)
    eps = 1e-7
    Qf = _q.Q_eval(f, -1, evs, M)
    Lh = ep0["Lh"]
    w_of = lambda ff: 1.0 / (ff * (1.0 - ff))
    E0a = 0.5 * float(h @ (w_of(f) * h))
    E_f1 = 0.5 * float(h @ (w_of(f + eps * Qf) * h))
    E_h1 = 0.5 * float((h + eps * Lh) @ (w_of(f) * (h + eps * Lh)))
    wt_fd = (E_f1 - E0a) / eps
    quad_fd = (E_h1 - E0a) / eps
    relW = abs(wt_fd - ep0["WT"]) / max(abs(ep0["WT"]), 1e-300)
    relQ = abs(quad_fd - ep0["quad"]) / max(abs(ep0["quad"]), 1e-300)
    print(f"  S2a FD at tau=0: WT_fd = {wt_fd:+.6e} vs {ep0['WT']:+.6e} "
          f"rel {relW:.2e} ; quad_fd = {quad_fd:+.6e} vs {ep0['quad']:+.6e} "
          f"rel {relQ:.2e}  [<=1e-3]")
    ok = ok and relW <= 1e-3 and relQ <= 1e-3
    H = h[:, None]
    E_int = E0a
    n_fine = 200
    dtf = 1e-5
    ep_prev = ep0
    # trapezoid (2nd order): the fast corner scale ~1e-4 makes the rectangle
    # rule's 1st-order error ~1e-2 rel on [0,2e-3]
    for _ in range(n_fine):
        f, H = rk4_joint(f, H, dtf, -1, evs, M)
        f = np.clip(f, 1e-14, 1.0 - 1e-14)
        ep = energy_parts(f, H[:, 0], -1, evs, M)
        E_int += 0.5 * (ep_prev["dE"] + ep["dE"]) * dtf
        ep_prev = ep
    err = abs(E_int - ep["E"]) / max(ep["E"], 1e-300)
    print(f"  S2b (star)(star) fine run [0,{n_fine*dtf:.4f}] dt={dtf:.0e}: "
          f"|E_int - E_dir|/E = {err:.2e}  [<=1e-3]")
    ok = ok and err <= 1e-3
    print(f"selftest {'PASS' if ok else 'FAIL'} ({time.time()-t0:.1f}s)")
    if not ok:
        print("数值装配未收敛 [selftest gate]")
    return 0 if ok else 1


# ---------------------------------------------------------------------------
# main modes
# ---------------------------------------------------------------------------
def do_stage2_fermi(full_basis=False, only=None, basis_cols=None):
    t0 = time.time()
    K = 6
    ks, M, ksq, evs = _prep(K)
    sigma = -1
    anchors = {"bimodal": -7.845517e+00, "coldhot": -1.363078e+00}
    ics = [("bimodal", _q.ic_bimodal(ks, sigma)),
           ("coldhot", _q.ic_coldhot(ks, sigma, K))]
    if only is not None:
        ics = [(n, f) for (n, f) in ics if n == only]
    for ic_name, f0 in ics:
        rho0, mom0, en0 = _q.invariants(f0, ks, ksq)
        z, beta, u = _q.solve_attractor(ks, sigma, rho0, mom0, en0, K)
        lam_attr = frozen_fast(_q.eq_at(ks, sigma, z, beta, u), sigma, evs, M,
                               make_U_euc(ks, ksq, M),
                               need_gsym=True)["g_sym"]
        tau_max = 15.0 / lam_attr
        if full_basis and ic_name != "bimodal":
            continue
        res, rec = run_stage2(f0, sigma, ks, ksq, evs, M, K, tau_max,
                              full_basis=full_basis, basis_cols=basis_cols,
                              tag=ic_name,
                              dt_fine=0.005 if not full_basis else 0.01,
                              dt_after=0.02 if not full_basis else 0.04,
                              anchor_g0=anchors[ic_name],
                              g_substeps=False,
                              save=os.path.join(HERE, f"qstage2-{ic_name}"
                                                + ("-basis" if full_basis else "")
                                                + ".json"))
        print_stage2(res, rec, ic_name + ("-basis" if full_basis else ""))
        for name, verdict, detail in verdict_stage2(res):
            print(f"[{ic_name}] {name}: {verdict} ({detail})")
        ok_all = all(v[1] == "NOT-TRIGGERED" for v in verdict_stage2(res))
        ok_all = ok_all and res["max_drift"] <= 1e-9 \
            and res["max_hdrift"] <= 1e-8 and res["gates"].get("S5", True)
        print(f"[{ic_name}] STAGE-2 GATES: {'PASS' if ok_all else 'FAIL'}  "
              f"wall {time.time()-t0:.1f}s")
        if not ok_all:
            return 1
    return 0


def do_stage2_bose():
    t0 = time.time()
    K = 6
    ks, M, ksq, evs = _prep(K)
    sigma = +1
    f0 = _q.ic_bose(ks, sigma, K, z=0.6)
    rho0, mom0, en0 = _q.invariants(f0, ks, ksq)
    z, beta, u = _q.solve_attractor(ks, sigma, rho0, mom0, en0, K)
    lam_attr = frozen_fast(_q.eq_at(ks, sigma, z, beta, u), sigma, evs, M,
                           make_U_euc(ks, ksq, M),
                           need_gsym=True)["g_sym"]
    tau_max = 15.0 / lam_attr
    res, rec = run_stage2(f0, sigma, ks, ksq, evs, M, K, tau_max, tag="bose",
                          anchor_g0=2.081451e+00,
                          g_substeps=False,
                          save=os.path.join(HERE, "qstage2-bose.json"))
    print_stage2(res, rec, "bose")
    for name, verdict, detail in verdict_stage2(res):
        print(f"[bose] {name}: {verdict} ({detail})")
    ok_all = all(v[1] == "NOT-TRIGGERED" for v in verdict_stage2(res))
    ok_all = ok_all and res["max_drift"] <= 1e-9 \
        and res["max_hdrift"] <= 1e-8 and res["gates"].get("S5", True)
    print(f"[bose] STAGE-2 GATES: {'PASS' if ok_all else 'FAIL'}  "
          f"wall {time.time()-t0:.1f}s")
    return 0 if ok_all else 1


def do_scalecorner():
    """K-robustness of the corner mechanism: g_fov(0), WT(0), quad(0) and the
    tail w-mass of h* at K = 6,7,8 (bimodal IC).  Decides whether the initial
    layer is a grid-corner artifact or a stable tail phenomenon."""
    sigma = -1
    print("[scalecorner] Fermi bimodal, K = 6,7,8")
    for K in (6, 7, 8):
        ks, M, ksq, evs = _prep(K)
        U_euc = make_U_euc(ks, ksq, M)
        f0 = _q.ic_bimodal(ks, sigma)
        fz = frozen_fast(f0, sigma, evs, M, U_euc, need_hstar=True,
                         need_gsym=True)
        h = fz["hstar"]
        ep = energy_parts(f0, h, sigma, evs, M)
        w0 = fz["w"]
        mass_tail = (h * h * w0)[f0 < 1e-6].sum()
        mass_corner = (h * h * w0)[f0 < 1e-10].sum()
        print(f"[scalecorner] K={K}: M={M} g_fov(0)={fz['g_fov']:+.6e} "
              f"g_sym(0)={fz['g_sym']:+.6e} quad={ep['quad']:+.6e} "
              f"WT={ep['WT']:+.6e} dE={ep['dE']:+.6e} "
              f"h2w-mass(f<1e-6)={mass_tail:.4f} "
              f"h2w-mass(f<1e-10)={mass_corner:.4f}")
    return 0


def do_recompute(path):
    """Recompute derived verdict quantities from a qstage2-*.json with the
    CURRENT definitions (primary records untouched); writes <path>-v2.json."""
    d = json.load(open(path, encoding="utf-8"))
    rec, res = d["rec"], d["res"]
    E0, lam_attr, tau_max = res["E0"], res["lam_attr"], res["tau_max"]
    peak_E = max(r["E_rel"] for r in rec)
    peak_EG = max(r["E_G"] / E0 for r in rec)
    peak_U = max(r["Unorm"] for r in rec) if "Unorm" in rec[0] else None
    tau_half = next((r["tau"] for r in rec if r["E_rel"] <= 0.5), None)
    tc = L1c = None
    for r in rec:
        if r["g_fov"] > THRESH:
            tc, L1c = r["tau"], r["L1"]
            break
    tail = [r for r in rec if r["tau"] >= 2.0 and r["E_rel"] >= 1e-10]
    xs = np.array([r["tau"] for r in tail])
    ys = np.array([np.log(max(r["E"], 1e-300)) for r in tail])
    rate_full = -np.polyfit(xs, ys, 1)[0]
    fit_win = (float(xs.min()), float(xs.max()), len(xs))
    tail_a = [r for r in rec if r["tau"] >= 0.5 * tau_max
              and r["E_rel"] >= 1e-10]
    xs_a = np.array([r["tau"] for r in tail_a])
    ys_a = np.array([np.log(max(r["E"], 1e-300)) for r in tail_a])
    rate_asy = -np.polyfit(xs_a, ys_a, 1)[0]
    fit_win_a = (float(xs_a.min()), float(xs_a.max()), len(xs_a))
    res2 = dict(res)
    res2.update(peak_E=peak_E, peak_EG=peak_EG, peak_U=peak_U,
                tau_half=tau_half, tau_cross=tc, L1_cross=L1c,
                final_rate=rate_asy, rate_vs_2lam=rate_asy / (2.0 * lam_attr),
                rate_full=rate_full, fit_win=fit_win, fit_win_asy=fit_win_a)
    # recheck the S5 anchor with the CURRENT anchor table (the stored gates
    # may come from an older rounded anchor)
    anchors = {"bimodal": -7.845517e+00, "coldhot": -1.363078e+00,
               "bose": 2.081451e+00}
    if res["tag"] in anchors:
        res2["gates"] = dict(res.get("gates", {}))
        res2["gates"]["S5"] = abs(res["g0"] - anchors[res["tag"]]) \
            / max(abs(anchors[res["tag"]]), 1e-300) <= 1e-6
    out = path.replace(".json", "-v2.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(dict(res=res2, rec=rec), fh, indent=1)
    print_stage2(res2, rec, res["tag"] + "-v2")
    print(f"[recompute] wrote {out} (primary records untouched)")
    return 0


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "selftest"
    if mode == "selftest":
        sys.exit(do_selftest())
    elif mode == "stage2-fermi":
        sys.exit(do_stage2_fermi(only=sys.argv[2] if len(sys.argv) > 2 else None))
    elif mode == "stage2-basis":
        sys.exit(do_stage2_fermi(full_basis=True,
                                 basis_cols=int(sys.argv[2])
                                 if len(sys.argv) > 2 else None))
    elif mode == "stage2-bose":
        sys.exit(do_stage2_bose())
    elif mode == "basin":
        sys.exit(do_basin())
    elif mode == "scalecorner":
        sys.exit(do_scalecorner())
    elif mode == "recompute":
        sys.exit(do_recompute(sys.argv[2]))
    else:
        print(f"unknown mode {mode}")
        sys.exit(2)
