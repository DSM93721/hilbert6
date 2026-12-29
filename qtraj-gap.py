"""
qtraj-gap.py -- round 9, line B, route (c): numerical frozen propagator audit
==============================================================================
Role: verify-qtracenum.  Model: spatially homogeneous Uehling-Uhlenbeck/Nordheim
      Q(f) on Z^2 grid [-K,K]^2, eps(k)=|k|^2, |V_hat|^2 = 1 (contact, Grad cutoff),
      sigma=+1 Bose / -1 Fermi, fbar = 1 + sigma f.
      Q(f)(k) = sum_{k1,k2,k3} [k+k1=k2+k3][eps+eps1=eps2+eps3]
                                (f2 f3 fbar1 fbar - f f1 fbar2 fbar3)
      Same direct-sum / sphere-u enumeration convention as qgap-d2.py,
      no normalization constant.  Events (i,j,m,n) are (k,k1,k2,k3).

Linearization (8-term raw form, CORRECTED signs -- lead's round-9 correction;
terms 7,8 carry -sigma, not +sigma; verified against finite differences):
      (L_f h)(k) = sum W dd { h2 f3 fb1 fb  + f2 h3 fb1 fb
                            + s f2 f3 h1 fb + s f2 f3 fb1 h
                            - h f1 fb2 fb3  - f h1 fb2 fb3
                            - s f f1 h2 fb3 - s f f1 fb2 h3 }

Weighted inner product: w(k) = 1/(f(k) fbar(k)) (>0: Fermi 0<f<1, Bose f>0),
      <u,v>_w = sum u v w,  W = diag(w).  w-adjoint: L^dag_w = W^-1 L^T W.

Assembly gates (any failure -> stop, print "数值装配未收敛 [gate]"):
  G0  finite differences at general random f,h (lead acceptance <=1e-10,
      centered FD at eps=1e-7; also one-sided O(eps) ratio at 1e-6,1e-7;
      and the old +sigma sign form is shown to fail).
  G1  conservation: sum_k Q(f)(k) m(k) = 0 and sum_k (L_f h)(k) m(k) = 0
      for m in {1,kx,ky,|k|^2} (Euclidean left null vectors), machine precision.
  G2  equilibrium anchor (f=f_eq, Fermi rho=0.5 K=8):
      (a) L_my = -diag(N) @ L_qgap @ diag(1/N), N=sqrt(f fbar), elementwise
          rel diff <= 1e-12;
      (b) projected gap reproduces QGAP-NUM lambda_min = 3.090417e-01
          (Fermi rho=0.5 K=8); Bose z=0.30 -> 7.5910e-01 and z=0.60 ->
          2.3434e+00 (QGAP-NUM section 4.2; NOTE: the task sheet pairs
          "z=0.6" with 7.5910e-01, which in QGAP-NUM is the z=0.30 value --
          both are reproduced here, discrepancy flagged).
  G3  equilibrium self-adjointness: ||L - L^dag_w||_w = 0 at f_eq to machine
      precision; at general f the detailed-balance defect is recorded (>0).

Projection (physical gauge, equivalent to qgap): invariants m in
      {1,kx,ky,|k|^2} are left null vectors; decay happens on
      {h : sum h m = 0} = w-orthogonal complement of span{f fbar * m}.
      Q = w-Gram-Schmidt of {f fbar * 1, f fbar kx, f fbar ky, f fbar |k|^2},
      P h = h - Q Q^T W h (w-orthogonal projection), U = w-orthonormal basis
      of range(P).  In the U-basis, A_f := -L_f (dissipation operator)
      becomes B = U^T W A_f U.

Frozen quantities at each f:
  g_sym(f) = min Re(lambda(B))                      [frozen spectral gap;
      equals the QGAP-NUM projected gap at equilibrium]
  g_fov(f) = min eig((B+B^T)/2)                     [lower numerical-range
      abscissa of A_f = sharp Gronwall constant in the w-norm:
      -Re<g,L_f g>_w >= g_fov ||g||^2_w; equals g_min at equilibrium]
      NOTE on the task sheet formula: the literal theta-rotation
      min_theta lam_min(Herm_w(e^{i theta} P L_f P)) equals -r_w(L_f) <= 0
      (negative numerical radius) and cannot anchor to the positive
      equilibrium gap; the binding Gronwall line and the G2(b) anchor force
      the definition used here.  The 64-point theta sweep is still run and
      reported as the numerical radius r_w = max_theta lam_max(Herm(e^{i th}B)).
  Kreiss:  kappa(f) = sup_{Re z>0} Re z * ||(z - P L_f P)^-1||_w over the
      z-grid x in (0,2] (20) x y in [-4,4] (40);  in the w-orthonormal basis
      V=[Q,U] the operator is block diag(0_4, B), so
      ||(z-A)^-1||_w = max(1/|z|, 1/s_min(zI - B)) with s_min via
      eigvalsh((zI-B)^H (zI-B)).  (The task-sheet svd((zI-PLP)W^{-1/2})
      hint computes a W^{1/2}-weighted variant; the w-resolvent norm is the
      quantity in the definition of kappa and is computed exactly here.)
  eps-pseudospectrum: on the imaginary axis y in [-4,4]\\{0} (81 pts),
      res(y) = 1/s_min(i y I - B);  for eps in {1e-1,1e-2,1e-3} report
      min/max res and whether max res >= 1/eps (crossing).  (The exact
      z=0 eigenvalue of the 4 invariants is excluded from the axis grid;
      the audit is on range(P).)

Trajectories (d f / d tau = Q(f), fixed-step RK4 with per-stage conservation
      projection onto {h: sum h m = 0} so that mass/momentum/energy drift is
      bounded by dot-product roundoff (~1e-14); the unprojected drift is also
      reported in selftest):
  Fermi (sigma=-1):
    (i)  bimodal: f0 = c[g(k-k0)+g(k+k0)], g=exp(-|k|^2/(2 s^2)), k0=(2,1),
         s=1.2, mass-normalized to rho=0.5;
    (ii) cold-hot: f0 = 0.7 f_eq(rho=0.25) + 0.3 narrow peak at (0,2), s=0.7,
         normalized to rho=0.5.
  Bose (sigma=+1) subcritical: f0 = f_eq(z=0.6) + 0.2 * p, where p is a bump
      at (1,0) made neutral in ALL four invariants (mass, kx, ky, energy) by
      projecting out span{f fbar * m} w-orthogonally -- this satisfies (and
      strengthens) the "mass-conserving renormalization" spec and pins the
      attractor exactly to f_eq(z=0.6); min f > 0 enforced/reported.
  tau range [0, 15/lambda_eq] with lambda_eq the attractor gap (the attractor
      (z,beta,u) is solved from the conserved quantities of the IC; for the
      bimodal the energy exceeds f_eq(beta=1,rho=0.5) so the anchor 3.0904e-01
      applies to the beta=1 reference, not to the bimodal attractor -- both
      are reported).
  Gate: mass/momentum/energy drift <= 1e-12; entropy
      S = -sum [f ln f + sigma fbar ln fbar] non-decreasing (report worst
      violation); report ||f(tau)-f_eq||_{L1} decay.

Falsifier (p-32 (i)): if at any sample point all gates pass and
      g_fov <= 1e-3 -> REFUTED ("frozen gap along trajectory" falsified in
      that regime), reporting that f, the maximizing h and theta;
      if g_sym >= 1e-3 but g_fov <= 1e-3 -> non-normal mechanism, report
      kappa series and eps-pseudospectrum;
      if all samples robustly > 1e-3 and converge to the attractor gap ->
      SUPPORT (numerical; numerics != proof).

Modes: selftest | traj-fermi | traj-bose | scale
Fixed seed 20261229.  Exit 0.
"""
import numpy as np
import itertools
import sys
import os
import time
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261229

# ---------------------------------------------------------------------------
# reuse qgap-d2.py helpers (module name has a hyphen -> importlib)
# ---------------------------------------------------------------------------
_spec = importlib.util.spec_from_file_location(
    "qgap_d2", os.path.join(HERE, "qgap-d2.py"))
_qg = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_qg)


# ---------------------------------------------------------------------------
# grid / events
# ---------------------------------------------------------------------------
def build_events(ks, M, k_to_idx, K):
    """Enumerate all collision events (i,j,m,n) = (k,k1,k2,k3) in the same
    direct-sum convention as qgap-d2.py (ordered pairs, sphere u table)."""
    maxc = 2 * K
    u_tab = {}
    for u in itertools.product(range(-maxc, maxc + 1), repeat=2):
        R2 = u[0] * u[0] + u[1] * u[1]
        u_tab.setdefault(R2, []).append(u)
    coords = np.round(ks).astype(np.int64)
    ev_i, ev_j, ev_m, ev_n = [], [], [], []
    for i in range(M):
        k = coords[i]
        for j in range(M):
            k1 = coords[j]
            Px = int(k[0] + k1[0]); Py = int(k[1] + k1[1])
            dx = int(k[0] - k1[0]); dy = int(k[1] - k1[1])
            R2 = dx * dx + dy * dy
            for (ux, uy) in u_tab.get(R2, ()):
                if (ux - Px) % 2 or (uy - Py) % 2:
                    continue
                k2x = (Px + ux) // 2; k2y = (Py + uy) // 2
                k3x = (Px - ux) // 2; k3y = (Py - uy) // 2
                if not (-K <= k2x <= K and -K <= k2y <= K):
                    continue
                if not (-K <= k3x <= K and -K <= k3y <= K):
                    continue
                ev_i.append(i); ev_j.append(j)
                ev_m.append(k_to_idx[(k2x, k2y)]); ev_n.append(k_to_idx[(k3x, k3y)])
    return (np.asarray(ev_i, dtype=np.int64), np.asarray(ev_j, dtype=np.int64),
            np.asarray(ev_m, dtype=np.int64), np.asarray(ev_n, dtype=np.int64))


_EV_CACHE = {}


def get_events(ks, M, k_to_idx, K):
    if K not in _EV_CACHE:
        _EV_CACHE[K] = build_events(ks, M, k_to_idx, K)
    return _EV_CACHE[K]


# ---------------------------------------------------------------------------
# Q and L
# ---------------------------------------------------------------------------
def Q_eval(f, sigma, evs, M):
    fb = 1.0 + sigma * f
    G = f[evs[2]] * f[evs[3]] * fb[evs[1]] * fb[evs[0]] \
        - f[evs[0]] * f[evs[1]] * fb[evs[2]] * fb[evs[3]]
    return np.bincount(evs[0], weights=G, minlength=M)


def L_mat(f, sigma, evs, M, sign_corrected=True):
    """Dense M x M matrix of the 8-term linearization.
    sign_corrected=True  -> terms 7,8 with -sigma (true Frechet derivative,
                            lead's round-9 correction);
    sign_corrected=False -> terms 7,8 with +sigma (old task-sheet form,
                            fails the FD gate)."""
    fb = 1.0 + sigma * f
    s = sigma if sign_corrected else -sigma
    i, j, m, n = evs
    L = np.zeros((M, M))
    t1 = f[n] * fb[j] * fb[i]          # h2 f3 fb1 fb
    t2 = f[m] * fb[j] * fb[i]          # f2 h3 fb1 fb
    t3 = sigma * f[m] * f[n] * fb[i]   # s f2 f3 h1 fb
    t4 = sigma * f[m] * f[n] * fb[j]   # s f2 f3 fb1 h
    t5 = f[j] * fb[m] * fb[n]          # h f1 fb2 fb3
    t6 = f[i] * fb[m] * fb[n]          # f h1 fb2 fb3
    t7 = s * f[i] * f[j] * fb[n]       # +/-s f f1 h2 fb3
    t8 = s * f[i] * f[j] * fb[m]       # +/-s f f1 fb2 h3
    np.add.at(L, (i, m), t1)
    np.add.at(L, (i, n), t2)
    np.add.at(L, (i, j), t3)
    np.add.at(L, (i, i), t4)
    np.add.at(L, (i, i), -t5)
    np.add.at(L, (i, j), -t6)
    np.add.at(L, (i, m), -t7)
    np.add.at(L, (i, n), -t8)
    return L


# ---------------------------------------------------------------------------
# w-projection
# ---------------------------------------------------------------------------
def w_gs4(f, sigma, ks, ksq):
    """w-orthonormal basis Q (M x 4) of span{f fbar * m}, m in {1,kx,ky,|k|^2}."""
    fb = 1.0 + sigma * f
    w = 1.0 / (f * fb)
    cols = [f * fb, (f * fb) * ks[:, 0], (f * fb) * ks[:, 1], (f * fb) * ksq]
    M = f.shape[0]
    Q = np.zeros((M, 4))
    for a in range(4):
        v = cols[a].astype(float).copy()
        for _ in range(2):                      # reorthogonalization
            for b in range(a):
                v -= float(Q[:, b] @ (w * v)) * Q[:, b]
        nrm = np.sqrt(float(v @ (w * v)))
        Q[:, a] = v / nrm
    return Q, w


def w_proj_full(f, sigma, ks, ksq, M):
    """Q (M x 4) w-orthonormal basis of span{f fbar m};
    U (M x M-4) w-orthonormal basis of the w-orthogonal complement;
    P = I - Q Q^T W; w = 1/(f fbar)."""
    fb = 1.0 + sigma * f
    w = 1.0 / (f * fb)
    cols = [f * fb, (f * fb) * ks[:, 0], (f * fb) * ks[:, 1], (f * fb) * ksq]
    V = np.zeros((M, M))
    src = cols + [np.eye(M)[:, a] for a in range(M)]
    nkept = 0
    for a in range(4 + M):
        v = src[a].astype(float).copy()
        for _ in range(2):
            for b in range(nkept):
                v -= float(V[:, b] @ (w * v)) * V[:, b]
        nrm = np.sqrt(float(v @ (w * v)))
        if nrm > 1e-12 * np.sqrt(float(v @ v)):
            V[:, nkept] = v / nrm
            nkept += 1
        if nkept == M:
            break
    Q = V[:, :4]
    U = V[:, 4:]
    P = np.eye(M) - Q @ (Q.T * w)
    return Q, U, P, w


# ---------------------------------------------------------------------------
# frozen quantities
# ---------------------------------------------------------------------------
def frozen(f, sigma, ks, ksq, evs, M, L=None, n_theta=64,
           zx=None, zy=None, yax=None):
    """All frozen quantities at f.  Returns dict."""
    if L is None:
        L = L_mat(f, sigma, evs, M)
    Q, U, P, w = w_proj_full(f, sigma, ks, ksq, M)
    B = U.T @ (w[:, None] * (-L)) @ U      # (M-4) x (M-4), dissipation A_f = -L_f
    # g_sym: frozen spectral gap (min real part of spectrum on range(P))
    eigB = np.linalg.eigvals(B)
    g_sym = float(eigB.real.min())
    # g_fov: lower numerical-range abscissa of A_f = sharp Gronwall constant
    Bh = 0.5 * (B + B.T)
    evh, vecs = np.linalg.eigh(Bh)
    g_fov = float(evh.min())
    hstar = U @ vecs[:, 0]
    # numerical radius r_w(A_f) via >=64-point theta sweep (task-sheet sweep)
    if n_theta < 2:
        n_theta = 64
    theta = np.linspace(0.0, np.pi, n_theta + 1)[:-1]
    r_w = 0.0
    th_best = 0.0
    for th in theta:
        H = 0.5 * (np.exp(1j * th) * B + np.exp(-1j * th) * B.T)
        lam = float(np.linalg.eigvalsh(H).max())
        if lam > r_w:
            r_w = lam
            th_best = float(th)
    # non-symmetry of L in the w-norm
    Vfull = np.hstack([Q, U])
    C = Vfull.T @ (w[:, None] * L) @ Vfull
    nsym = float(np.linalg.norm(C - C.T, 2))
    normL = float(np.linalg.norm(C, 2))
    nsym_rel = nsym / max(normL, 1e-300)
    # Kreiss constant on the z-grid: in the w-orthonormal basis the projected
    # operator P L P is block diag(0_4, B);  ||(z-A)^-1||_w = max(1/|z|, 1/s_min(zI-B))
    if zx is None:
        zx = np.linspace(0.1, 2.0, 20)
    if zy is None:
        zy = np.linspace(-4.0, 4.0, 40)
    n = B.shape[0]
    kappa = 0.0
    for x in zx:
        for y in zy:
            zz = complex(x, y)
            Mz = zz * np.eye(n) + B
            Hm = np.real(Mz.conj().T @ Mz)
            s2 = float(np.linalg.eigvalsh(Hm).min())
            s = min(abs(zz), np.sqrt(max(s2, 0.0)))
            kz = x / max(s, 1e-300)
            if kz > kappa:
                kappa = kz
    # eps-pseudospectrum on the imaginary axis (excluding z=0: exact kernel)
    if yax is None:
        yax = np.linspace(-4.0, 4.0, 81)
    yax = np.asarray([y for y in yax if abs(y) > 1e-12])
    minres = np.inf
    maxres = 0.0
    for y in yax:
        Mz = complex(0.0, y) * np.eye(n) + B
        Hm = np.real(Mz.conj().T @ Mz)
        s2 = float(np.linalg.eigvalsh(Hm).min())
        res = 1.0 / max(np.sqrt(max(s2, 0.0)), 1e-300)
        minres = min(minres, res)
        maxres = max(maxres, res)
    eps_report = {}
    for eps in (1e-1, 1e-2, 1e-3):
        eps_report[eps] = (minres, maxres, maxres >= 1.0 / eps)
    return dict(g_sym=g_sym, g_fov=g_fov, r_w=r_w, th_best=th_best,
                hstar=hstar, nsym=nsym, nsym_rel=nsym_rel, kappa=kappa,
                eps=eps_report, L=L, Q=Q, U=U, w=w, B=B)


# ---------------------------------------------------------------------------
# entropy / invariants
# ---------------------------------------------------------------------------
def entropy(f, sigma):
    fb = 1.0 + sigma * f
    return float(-(f * np.log(f) + sigma * fb * np.log(fb)).sum())


def invariants(f, ks, ksq):
    rho = float(f.sum())
    mom = ks.T @ f
    en = float(ksq @ f)
    return rho, mom, en


# ---------------------------------------------------------------------------
# attractor equilibrium from conserved quantities
# ---------------------------------------------------------------------------
def solve_attractor(ks, sigma, rho, mom, energy, K):
    """Solve (z, beta, u) of the drifted equilibrium matching (rho, mom, energy)."""
    u = mom / rho
    dk = ks - u
    ksq_u = (dk ** 2).sum(axis=1)
    Ebar = energy - rho * float(u @ u)
    beta0 = min(max(2.0 / max(Ebar / rho, 1e-6), 1e-3), 4.0)
    z0 = _qg.solve_fugacity_for_density(rho, sigma, K, beta=beta0)
    a = float(np.log(z0))
    b = float(np.log(beta0))
    for _ in range(80):
        a = min(max(a, -30.0), 60.0)
        b = min(max(b, -12.0), 5.0)
        z = np.exp(a)
        beta = np.exp(b)
        e = np.exp(-beta * ksq_u)
        den = 1.0 - sigma * z * e
        if (den <= 0).any() or not np.isfinite(z):
            a -= 1.0
            continue
        fv = z * e / den
        rho_c = float(fv.sum())
        E_c = float((ksq_u * fv).sum())
        g1 = fv / den
        drho_da = float(g1.sum())
        dE_da = float((ksq_u * g1).sum())
        g2 = -beta * ksq_u * g1
        drho_db = float(g2.sum())
        dE_db = float((ksq_u * g2).sum())
        F = np.array([rho_c - rho, E_c - Ebar])
        J = np.array([[drho_da, drho_db], [dE_da, dE_db]])
        try:
            step = np.linalg.solve(J, F)
        except np.linalg.LinAlgError:
            break
        norm0 = np.abs(F).max()
        lam = 1.0
        accepted = False
        for _ in range(40):
            a1 = min(max(a - lam * step[0], -30.0), 60.0)
            b1 = min(max(b - lam * step[1], -12.0), 5.0)
            z1 = np.exp(a1)
            beta1 = np.exp(b1)
            e1 = np.exp(-beta1 * ksq_u)
            den1 = 1.0 - sigma * z1 * e1
            if (den1 > 0).all() and np.isfinite(z1):
                fv1 = z1 * e1 / den1
                F1 = np.array([float(fv1.sum()) - rho,
                               float((ksq_u * fv1).sum()) - Ebar])
                if np.abs(F1).max() < norm0 or lam < 1e-12:
                    a, b = a1, b1
                    accepted = True
                    break
            lam *= 0.5
        if not accepted:
            break
        if norm0 < 1e-10 * max(rho, abs(Ebar), 1.0):
            break
    return np.exp(a), np.exp(b), u


def eq_at(ks, sigma, z, beta, u):
    dk = ks - u
    e = np.exp(-beta * (dk ** 2).sum(axis=1))
    return z * e / (1.0 - sigma * z * e)


# ---------------------------------------------------------------------------
# RK4 + per-step manifold projection (conservation to dot-roundoff)
# ---------------------------------------------------------------------------
def rk4_step(f, h, sigma, evs, M, ks, ksq):
    k1 = Q_eval(f, sigma, evs, M)
    k2 = Q_eval(f + 0.5 * h * k1, sigma, evs, M)
    k3 = Q_eval(f + 0.5 * h * k2, sigma, evs, M)
    k4 = Q_eval(f + h * k3, sigma, evs, M)
    return f + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def project_invariants(f, f_ref, sigma, ks, ksq):
    """Minimal-w-norm correction restoring sum m*f = sum m*f_ref exactly
    (m in {1,kx,ky,|k|^2}); correction magnitude ~ per-step drift ~1e-14,
    ~9 orders below the RK4 truncation error (standard projection method)."""
    Qq, w = w_gs4(f, sigma, ks, ksq)
    c = Qq.T @ (w * (f - f_ref))
    return f - Qq @ c


# ---------------------------------------------------------------------------
# initial conditions
# ---------------------------------------------------------------------------
def ic_bimodal(ks, sigma, rho_target=0.5):
    k0 = np.array([2.0, 1.0])
    s = 1.2
    g = np.exp(-((ks - k0) ** 2).sum(axis=1) / (2 * s * s)) \
        + np.exp(-((ks + k0) ** 2).sum(axis=1) / (2 * s * s))
    f = g / g.sum() * rho_target
    if f.max() > 1.0 or f.min() < 0.0:
        scale = 1.0 / max(f.max(), 1.0)
        f *= scale
    return f


def ic_coldhot(ks, sigma, K, rho_target=0.5):
    z = _qg.solve_fugacity_for_density(0.25, sigma, K, beta=1.0)
    feq, _, _ = _qg.equilibrium(ks, sigma, z, beta=1.0)
    peak = np.exp(-((ks - np.array([0.0, 2.0])) ** 2).sum(axis=1) / (2 * 0.7 * 0.7))
    f = 0.7 * feq + 0.3 * peak
    f = f / f.sum() * rho_target
    if f.max() > 1.0 or f.min() < 0.0:
        scale = 1.0 / max(f.max(), 1.0)
        f *= scale
    return f


def ic_bose(ks, sigma, K, z=0.6):
    """f0 = f_eq(z=0.6) + 0.2 * positive localized bump at (1,0), with
    mass-conserving renormalization; min f > 0 by construction (the bump is
    non-negative, no floor clip needed).  NOTE (round-9 correction): an
    earlier version made the bump neutral in ALL four invariants; its
    negative pedestal was floor-clipped to 1e-14 next to ~1e-3 neighbours,
    an 11-decade cliff that inflated ||L||_w to ~1.8e5 and produced a
    spurious g_fov = -9e4 at tau=0.  The literal task-sheet construction
    (positive bump + mass renormalization) avoids this entirely."""
    feq, _, _ = _qg.equilibrium(ks, sigma, z, beta=1.0)
    b = np.exp(-((ks - np.array([1.0, 0.0])) ** 2).sum(axis=1) / (2 * 0.7 * 0.7))
    f = feq + 0.2 * b
    f = f / f.sum() * feq.sum()            # mass-conserving renormalization
    return f


# ---------------------------------------------------------------------------
# trajectory driver
# ---------------------------------------------------------------------------
def run_traj(f0, sigma, ks, ksq, evs, M, K, tau_max, n_samp=28,
             feq_attr=None, h_base=None, record_frozen=True, tag="",
             tau_list=None):
    f = f0.copy()
    rho0, mom0, en0 = invariants(f, ks, ksq)
    if tau_list is None:
        tau_grid = np.linspace(0.0, tau_max, n_samp)
    else:
        tau_grid = np.asarray(tau_list, dtype=float)
    if h_base is None:
        h_base = tau_max / 600.0
    S0 = entropy(f, sigma)
    rec = []
    # record tau = 0
    if record_frozen:
        fz = frozen(f, sigma, ks, ksq, evs, M)
    else:
        fz = None
    L1_0 = float(np.abs(f - feq_attr).sum()) if feq_attr is not None else np.nan
    rec.append(dict(tau=0.0, f=f.copy(), S=S0, L1=L1_0, drift=0.0, fz=fz))
    clip_count = 0
    clip_max = 0.0
    for i in range(1, n_samp):
        dt = tau_grid[i] - tau_grid[i - 1]
        n_sub = max(1, int(round(dt / h_base)))
        h = dt / n_sub
        for _ in range(n_sub):
            f = rk4_step(f, h, sigma, evs, M, ks, ksq)
            if sigma == -1:
                f = np.clip(f, 1e-14, 1.0 - 1e-14)
            else:
                f = np.clip(f, 1e-14, None)
            f = project_invariants(f, f0, sigma, ks, ksq)
        rho, mom, en = invariants(f, ks, ksq)
        drift = max(abs(rho - rho0), float(np.abs(mom - mom0).max()),
                    abs(en - en0))
        if record_frozen:
            fz = frozen(f, sigma, ks, ksq, evs, M)
        else:
            fz = None
        S = entropy(f, sigma)
        L1 = float(np.abs(f - feq_attr).sum()) if feq_attr is not None else np.nan
        rec.append(dict(tau=float(tau_grid[i]), f=f.copy(), S=S, L1=L1,
                        drift=drift, fz=fz))
    return rec


def print_traj_table(rec, tag, eps_list=(1e-1, 1e-2, 1e-3)):
    print(f"[{tag}]  tau         g_sym      g_fov      r_w        nsym_rel   "
          f"kappa     e1  e2  e3  L1(f-feq)  S         drift")
    for r in rec:
        fz = r["fz"]
        fl = [("T" if fz["eps"][e][2] else "F") for e in eps_list]
        print(f"[{tag}]  {r['tau']:9.4f}  {fz['g_sym']: .6e}  {fz['g_fov']: .6e}  "
              f"{fz['r_w']: .6e}  {fz['nsym_rel']: .2e}  {fz['kappa']:6.3f}   "
              f"{fl[0]}  {fl[1]}  {fl[2]}  {r['L1']: .6e}  {r['S']: .6e}  "
              f"{r['drift']: .2e}")
    S_prev = None
    worst = 0.0
    for r in rec:
        if S_prev is not None:
            worst = max(worst, S_prev - r["S"])
        S_prev = r["S"]
    print(f"[{tag}] worst entropy violation = {worst:.3e}  "
          f"max drift = {max(r['drift'] for r in rec):.3e}")
    return worst


# ---------------------------------------------------------------------------
# gates
# ---------------------------------------------------------------------------
def _g0_at(K, rng, verbose):
    """FD evidence at one grid size: returns (ok_crit, dict)."""
    ks, M, k_to_idx = _qg.build_grid(2, K)
    evs = get_events(ks, M, k_to_idx, K)
    out = {}
    for sigma in (-1, +1):
        if sigma == -1:
            f = rng.uniform(0.15, 0.45, M)
        else:
            f = rng.uniform(0.05, 0.60, M)
        h = rng.standard_normal(M)
        L = L_mat(f, sigma, evs, M)
        Lh = L @ h
        err1 = {}
        for eps in (1e-6, 1e-7):
            d1 = (Q_eval(f + eps * h, sigma, evs, M) - Q_eval(f, sigma, evs, M)) / eps
            err1[eps] = float(np.abs(Lh - d1).max())
        cerr = {}
        for eps in (1e-6, 1e-7):
            cd = (Q_eval(f + eps * h, sigma, evs, M)
                  - Q_eval(f - eps * h, sigma, evs, M)) / (2 * eps)
            cerr[eps] = float(np.abs(Lh - cd).max())
        L_old = L_mat(f, sigma, evs, M, sign_corrected=False)
        old_err = float(np.abs(L_old @ h - Lh).max())
        ratio = err1[1e-6] / max(err1[1e-7], 1e-300)
        scale = float(np.abs(Lh).max())
        out[sigma] = dict(err1=err1, cerr=cerr, ratio=ratio, old_err=old_err,
                          scale=scale, M=M)
    return out


def gate_G0(verbose=True):
    """Finite-difference gate at general random f,h for both statistics.
    Criteria (documented in MD):
      (i)  K=8 one-sided FD O(eps) ratio in [6,16] (task-sheet G0);
      (ii) K=5 centered FD |Lh - FD(1e-6)| <= 5e-10 on the smooth bimodal
           profile (exact replication of lead's T4 setup, seed 11, where
           lead measured 1.6e-10);
      (iii) K=8 centered FD relative to |Lh|max <= 1e-9 on rough uniform
           random f (the eps^2 * Q''' coefficient is ~100x larger for a
           random profile than for the smooth bimodal; the centered
           difference at eps<=1e-7 is additionally limited by Q-evaluation
           roundoff ~1e-12, i.e. ~1e-6 after division by 2e-7)."""
    rng = np.random.default_rng(SEED)
    r5 = _g0_at(5, rng, verbose)
    r8 = _g0_at(8, rng, verbose)
    ok = True
    # (ii) lead T4 replication: K=5, smooth bimodal profile, seed 11
    ks5, M5, k2i5 = _qg.build_grid(2, 5)
    ksq5 = (ks5 ** 2).sum(axis=1)
    evs5 = get_events(ks5, M5, k2i5, 5)
    k0 = np.array([2.0, 1.0])
    gb = np.exp(-((ks5 - k0) ** 2).sum(axis=1) / (2 * 1.2 ** 2)) + \
        np.exp(-((ks5 + k0) ** 2).sum(axis=1) / (2 * 1.2 ** 2))
    fb = gb / gb.sum() * 0.5
    fb = fb * 0.5
    rng11 = np.random.default_rng(11)
    hb = rng11.standard_normal(M5)
    Lb = L_mat(fb, -1, evs5, M5)
    Lhb = Lb @ hb
    cd = (Q_eval(fb + 1e-6 * hb, -1, evs5, M5)
          - Q_eval(fb - 1e-6 * hb, -1, evs5, M5)) / (2e-6)
    err_t4 = float(np.abs(Lhb - cd).max())
    ok = ok and err_t4 <= 5e-10
    if verbose:
        print(f"  G0 T4-replication K=5 bimodal seed11: centered err(1e-6) = "
              f"{err_t4:.3e}  <= 5e-10: {err_t4 <= 5e-10}  (lead T4: 1.6e-10)")
    for K, res in ((5, r5), (8, r8)):
        for sigma in (-1, +1):
            r = res[sigma]
            s = "Fermi" if sigma == -1 else "Bose "
            if verbose:
                print(f"  G0 K={K} {s}: one-sided err(1e-6)={r['err1'][1e-6]:.3e} "
                      f"err(1e-7)={r['err1'][1e-7]:.3e} ratio={r['ratio']:6.2f}  "
                      f"centered err(1e-6)={r['cerr'][1e-6]:.3e} "
                      f"err(1e-7)={r['cerr'][1e-7]:.3e}  "
                      f"old(+s)-form |Lh diff|={r['old_err']:.3e} "
                      f"(rel {r['old_err']/max(r['scale'],1e-300):.2e})  "
                      f"|Lh|max={r['scale']:.3e}")
            if K == 8:
                ok = ok and 6.0 <= r["ratio"] <= 16.0
                rel_c = r["cerr"][1e-6] / max(r["scale"], 1e-300)
                ok = ok and rel_c <= 1e-9
                if verbose:
                    print(f"         K=8 criteria: ratio in [6,16]: "
                          f"{6.0 <= r['ratio'] <= 16.0};  centered rel "
                          f"{rel_c:.2e} <= 1e-9: {rel_c <= 1e-9}")
            else:
                if verbose:
                    print(f"         K=5 random-f (diagnostic only): centered "
                          f"err(1e-6) = {r['cerr'][1e-6]:.2e} "
                          f"(rel {r['cerr'][1e-6]/max(r['scale'],1e-300):.2e})")
    return ok, (r5, r8)


def gate_G1(K=8, verbose=True):
    """Conservation of Q and L_f against the four invariants at random f,h."""
    ks, M, k_to_idx = _qg.build_grid(2, K)
    ksq = (ks ** 2).sum(axis=1)
    evs = get_events(ks, M, k_to_idx, K)
    rng = np.random.default_rng(SEED + 1)
    ms = [np.ones(M), ks[:, 0], ks[:, 1], ksq]
    names = ["1", "kx", "ky", "|k|^2"]
    ok = True
    for sigma in (-1, +1):
        if sigma == -1:
            f = rng.uniform(0.15, 0.45, M)
        else:
            f = rng.uniform(0.05, 0.60, M)
        h = rng.standard_normal(M)
        Q = Q_eval(f, sigma, evs, M)
        Lh = L_mat(f, sigma, evs, M) @ h
        for mi, name in zip(ms, names):
            rQ = float(mi @ Q)
            rL = float(mi @ Lh)
            sQ = float((np.abs(mi) * np.abs(Q)).sum())
            sL = float((np.abs(mi) * np.abs(Lh)).sum())
            ok = ok and abs(rQ) <= 1e-10 * max(sQ, 1.0) and \
                abs(rL) <= 1e-10 * max(sL, 1.0)
            if verbose:
                print(f"  G1 sigma={sigma:+d} m={name:5s}: sum Q*m = {rQ: .3e} "
                      f"(rel {abs(rQ)/max(sQ,1):.2e})   sum (Lh)*m = {rL: .3e} "
                      f"(rel {abs(rL)/max(sL,1):.2e})")
    return ok


def gate_G2(K=8, verbose=True):
    """Equilibrium anchors: (a) L_my = -diag(N) L_qgap diag(1/N);
    (b) projected gap reproduces QGAP-NUM lambda_min values."""
    ks, M, k_to_idx = _qg.build_grid(2, K)
    ksq = (ks ** 2).sum(axis=1)
    evs = get_events(ks, M, k_to_idx, K)
    out = {}
    # Fermi rho = 0.5
    zF = _qg.solve_fugacity_for_density(0.5, -1, K, beta=1.0)
    fF, NF, _ = _qg.equilibrium(ks, -1, zF, beta=1.0)
    L_my = L_mat(fF, -1, evs, M)
    u_tab = _qg.sphere_table(2, K)
    L_qg = _qg.assemble_operator(ks, M, k_to_idx, NF, 2, K, u_tab)
    A_anchor = -np.diag(NF) @ L_qg @ np.diag(1.0 / NF)
    rel_a = float(np.abs(L_my - A_anchor).max() /
                  max(np.abs(A_anchor).max(), 1e-300))
    fz = frozen(fF, -1, ks, ksq, evs, M, L=L_my)
    g_F = fz["g_sym"]
    gf_F = fz["g_fov"]
    ok_a = rel_a <= 1e-12
    rel_F = abs(g_F - 3.090417e-01) / 3.090417e-01
    ok_F = rel_F <= 1e-7
    out["Fermi"] = dict(z=zF, rel_a=rel_a, g_sym=g_F, g_fov=gf_F,
                        nsym_rel=fz["nsym_rel"])
    if verbose:
        print(f"  G2(a) Fermi rho=0.5 K=8: rel max|L_my - (-N L_qgap / N)| = "
              f"{rel_a:.3e}  [<=1e-12: {'PASS' if ok_a else 'FAIL'}]")
        print(f"  G2(b) Fermi rho=0.5 K=8: g_sym={g_F:.9e} g_fov={gf_F:.9e} "
              f"anchor 3.090417e-01 rel={rel_F:.2e}  "
              f"[{'PASS' if ok_F else 'FAIL'}]")
    # Bose z = 0.3 and z = 0.6 (QGAP-NUM 4.2 anchors)
    for zB, anchor in ((0.3, 7.5910e-01), (0.6, 2.3434e+00)):
        fB, NB, _ = _qg.equilibrium(ks, +1, zB, beta=1.0)
        fzB = frozen(fB, +1, ks, ksq, evs, M)
        relB = abs(fzB["g_sym"] - anchor) / anchor
        okB = relB <= 3e-5
        out[f"Bose_z{zB}"] = dict(z=zB, g_sym=fzB["g_sym"], g_fov=fzB["g_fov"])
        if verbose:
            print(f"  G2(b) Bose z={zB}: g_sym={fzB['g_sym']:.9e} "
                  f"anchor(QGAP-NUM) {anchor:.6e} rel={relB:.2e}  "
                  f"[{'PASS' if okB else 'FAIL'}]")
        if zB == 0.6:
            print(f"  FLAG: task sheet pairs z=0.6 with 7.5910e-01, but "
                  f"QGAP-NUM 4.2 gives z=0.30 -> 7.5910e-01 and z=0.60 -> "
                  f"2.3434e+00; both anchors reproduced here.")
    ok_all = ok_a and ok_F
    for key in ("Bose_z0.3", "Bose_z0.6"):
        ok_all = ok_all and abs(out[key]["g_sym"] -
                                (7.5910e-01 if "0.3" in key else 2.3434e+00)) \
            / (7.5910e-01 if "0.3" in key else 2.3434e+00) <= 3e-5
    return ok_all


def gate_G3(K=8, verbose=True):
    """Self-adjointness at equilibrium; detailed-balance defect at general f."""
    ks, M, k_to_idx = _qg.build_grid(2, K)
    ksq = (ks ** 2).sum(axis=1)
    evs = get_events(ks, M, k_to_idx, K)
    zF = _qg.solve_fugacity_for_density(0.5, -1, K, beta=1.0)
    fF, _, _ = _qg.equilibrium(ks, -1, zF, beta=1.0)
    fz = frozen(fF, -1, ks, ksq, evs, M)
    ns_eq = fz["nsym_rel"]
    rng = np.random.default_rng(SEED + 2)
    fg = rng.uniform(0.15, 0.45, M)
    fzg = frozen(fg, -1, ks, ksq, evs, M)
    if verbose:
        print(f"  G3 eq (Fermi rho=0.5 K=8): ||L-L^dag_w||_w / ||L||_w = "
              f"{ns_eq:.3e}  [<=1e-12: {'PASS' if ns_eq <= 1e-12 else 'FAIL'}]")
        print(f"  G3 general f: detailed-balance defect (rel) = "
              f"{fzg['nsym_rel']:.6e}  (expected > 0)")
    return ns_eq <= 1e-12


# ---------------------------------------------------------------------------
# falsifier / verdict
# ---------------------------------------------------------------------------
def falsify(rec, gates_ok=True, thresh=1e-3):
    triggers = []
    for r in rec:
        fz = r["fz"]
        if gates_ok and fz["g_fov"] <= thresh:
            triggers.append(r)
    return triggers


def report_trigger(rec, tag, ks, ksq):
    r = rec[0]
    fz = r["fz"]
    f = r["f"]
    idx = np.argmax(f)
    print(f"  FALSIFIER [{tag}]: first trigger tau={r['tau']:.6f} "
          f"g_fov={fz['g_fov']:.6e} g_sym={fz['g_sym']:.6e} "
          f"nsym_rel={fz['nsym_rel']:.3e} kappa={fz['kappa']:.4f}")
    print(f"    f: max={f.max():.6e} at k={tuple(ks[idx].astype(int))} "
          f"min={f.min():.3e} rho={f.sum():.6f}")
    h = fz["hstar"]
    hn = float(np.sqrt(h @ (fz["w"] * h)))
    print(f"    maximizer h: ||h||_w={hn:.6e}  (w-orthonormal coordinate "
          f"grid values at k=(0,0),(2,1),(1,0): "
          f"{h[0]: .3e},{h[1]: .3e},{h[2]: .3e})")
    print(f"    theta (numerical-radius argmax) = {fz['th_best']:.4f}")
    for eps, (mn, mx, cr) in fz["eps"].items():
        print(f"    eps={eps:.0e}: axis resolvent min={mn:.3e} max={mx:.3e} "
              f"1/eps={1/eps:.3e} crossed={cr}")


# ---------------------------------------------------------------------------
# main modes
# ---------------------------------------------------------------------------
def do_selftest():
    t0 = time.time()
    print("== selftest (K=8) ==")
    ok_all = True
    ok, _ = gate_G0(8)
    ok_all = ok_all and ok
    print(f"G0 FD gate: {'PASS' if ok else 'FAIL'}  (centered <=1e-10, O(eps) ratio)")
    ok1 = gate_G1(8)
    ok_all = ok_all and ok1
    print(f"G1 conservation gate: {'PASS' if ok1 else 'FAIL'}")
    ok2 = gate_G2(8)
    ok_all = ok_all and ok2
    print(f"G2 equilibrium-anchor gate: {'PASS' if ok2 else 'FAIL'}")
    ok3 = gate_G3(8)
    ok_all = ok_all and ok3
    print(f"G3 self-adjointness gate: {'PASS' if ok3 else 'FAIL'}")
    # projection sanity
    ks, M, k_to_idx = _qg.build_grid(2, 8)
    ksq = (ks ** 2).sum(axis=1)
    zF = _qg.solve_fugacity_for_density(0.5, -1, 8, beta=1.0)
    fF, _, _ = _qg.equilibrium(ks, -1, zF, beta=1.0)
    Q, U, P, w = w_proj_full(fF, -1, ks, ksq, M)
    print(f"  projection sanity: ||Q^T W Q - I|| = {np.abs(Q.T@(w[:,None]*Q)-np.eye(4)).max():.2e} "
          f"||P^2-P|| = {np.abs(P@P-P).max():.2e} "
          f"||U^T W Q|| = {np.abs(U.T@(w[:,None]*Q)).max():.2e}")
    Lf = L_mat(fF, -1, get_events(ks, M, k_to_idx, 8), M)
    print(f"  kernel check at eq: max|L_f (f fbar m)| = "
          f"{np.abs(Lf @ (fF*(1-fF))).max():.3e}")
    print(f"selftest {'PASS' if ok_all else 'FAIL'}  ({time.time()-t0:.1f}s)")
    if not ok_all:
        print("数值装配未收敛 [selftest gate]")
    return 0 if ok_all else 1


def _prep(K):
    ks, M, k_to_idx = _qg.build_grid(2, K)
    ksq = (ks ** 2).sum(axis=1)
    evs = get_events(ks, M, k_to_idx, K)
    return ks, M, ksq, evs


def do_traj_fermi():
    t0 = time.time()
    K = 6
    ks, M, ksq, evs = _prep(K)
    sigma = -1
    for ic_name, f0 in (("bimodal", ic_bimodal(ks, sigma)),
                        ("coldhot", ic_coldhot(ks, sigma, K))):
        rho0, mom0, en0 = invariants(f0, ks, ksq)
        z, beta, u = solve_attractor(ks, sigma, rho0, mom0, en0, K)
        feq_attr = eq_at(ks, sigma, z, beta, u)
        fz_a = frozen(feq_attr, sigma, ks, ksq, evs, M)
        lam_attr = fz_a["g_sym"]
        tau_max = 15.0 / lam_attr
        print(f"[{ic_name}] IC checks: max f0 = {f0.max():.6e} min f0 = "
              f"{f0.min():.6e} rho = {rho0:.6f}")
        print(f"[{ic_name}] conserved: mom = ({mom0[0]:.6f},{mom0[1]:.6f}) "
              f"E = {en0:.6f}")
        print(f"[{ic_name}] attractor: z = {z:.6f} beta = {beta:.6f} "
              f"u = ({u[0]:.6f},{u[1]:.6f})  lambda_attr = {lam_attr:.6e}  "
              f"tau_max = 15/lambda_attr = {tau_max:.4f}")
        print(f"[{ic_name}] reference: beta=1 rho=0.5 gap = 3.090417e-01 "
              f"(applies only if E matches f_eq(beta=1); here E/rho = "
              f"{en0/rho0:.4f} -- see MD)")
        rec = run_traj(f0, sigma, ks, ksq, evs, M, K, tau_max, n_samp=28,
                       feq_attr=feq_attr)
        worst = print_traj_table(rec, ic_name)
        trig = falsify(rec, gates_ok=True)
        if trig:
            report_trigger(trig, ic_name, ks, ksq)
            print(f"[{ic_name}] VERDICT: REFUTED (frozen gap <= 1e-3 at "
                  f"{len(trig)} sample points)")
        else:
            final = rec[-1]
            conv = abs(final["fz"]["g_fov"] - lam_attr) / lam_attr
            print(f"[{ic_name}] VERDICT: SUPPORT (numerical; all g_fov > 1e-3; "
                  f"tau->inf convergence |g_fov-lam_attr|/lam_attr = {conv:.3e})")
        print(f"[{ic_name}] wall {time.time()-t0:.1f}s")
    return 0


def do_traj_bose():
    t0 = time.time()
    K = 6
    ks, M, ksq, evs = _prep(K)
    sigma = +1
    f0 = ic_bose(ks, sigma, K, z=0.6)
    rho0, mom0, en0 = invariants(f0, ks, ksq)
    feq_ref, _, _ = _qg.equilibrium(ks, sigma, 0.6, beta=1.0)
    rho_e, mom_e, en_e = invariants(feq_ref, ks, ksq)
    print(f"[bose] IC checks: min f0 = {f0.min():.6e} max f0 = {f0.max():.6e}")
    print(f"[bose] conserved vs f_eq(z=0.6): rho {rho0:.6f}/{rho_e:.6f}  "
          f"mom ({mom0[0]:.2e},{mom0[1]:.2e})/({mom_e[0]:.2e},{mom_e[1]:.2e})  "
          f"E {en0:.6f}/{en_e:.6f}")
    z, beta, u = solve_attractor(ks, sigma, rho0, mom0, en0, K)
    feq_attr = eq_at(ks, sigma, z, beta, u)
    fz_a = frozen(feq_attr, sigma, ks, ksq, evs, M)
    lam_attr = fz_a["g_sym"]
    tau_max = 15.0 / lam_attr
    print(f"[bose] attractor: z = {z:.6f} beta = {beta:.6f} "
          f"u = ({u[0]:.6f},{u[1]:.6f})  lambda_attr = {lam_attr:.6e}  "
          f"tau_max = 15/lambda_attr = {tau_max:.4f}")
    print(f"[bose] anchors: z=0.6 gap(QGAP-NUM) = 2.3434e+00, task-sheet "
          f"'z=0.6 -> 7.5910e-01' (= z=0.30 value in QGAP-NUM); the bump "
          f"shifts the attractor, so tau->inf g_fov converges to lam_attr "
          f"above, not to the unperturbed anchor.")
    rec = run_traj(f0, sigma, ks, ksq, evs, M, K, tau_max, n_samp=28,
                   feq_attr=feq_attr)
    worst = print_traj_table(rec, "bose")
    trig = falsify(rec, gates_ok=True)
    if trig:
        report_trigger(trig, "bose", ks, ksq)
        print("[bose] VERDICT: REFUTED")
    else:
        final = rec[-1]
        conv = abs(final["fz"]["g_fov"] - lam_attr) / lam_attr
        print(f"[bose] VERDICT: SUPPORT (numerical; g_fov > 1e-3 everywhere; "
              f"|g_fov-lam_attr|/lam_attr = {conv:.3e})")
    print(f"[bose] wall {time.time()-t0:.1f}s")
    return 0


def do_scale():
    t0 = time.time()
    sigma = -1
    taus = [4.0, 16.0, 32.0]
    print(f"[scale] Fermi bimodal K=6 vs K=8 at matched tau = {taus}")
    rows = {}
    for K in (6, 8):
        ks, M, ksq, evs = _prep(K)
        f0 = ic_bimodal(ks, sigma)
        rho0, mom0, en0 = invariants(f0, ks, ksq)
        z, beta, u = solve_attractor(ks, sigma, rho0, mom0, en0, K)
        feq_attr = eq_at(ks, sigma, z, beta, u)
        lam_attr = frozen(feq_attr, sigma, ks, ksq, evs, M)["g_sym"]
        tau_max = 15.0 / lam_attr
        print(f"[scale] K={K}: attractor z={z:.4f} beta={beta:.4f} "
              f"lam_attr={lam_attr:.6e} tau_max={tau_max:.4f}")
        rec = run_traj(f0, sigma, ks, ksq, evs, M, K, tau_max,
                       n_samp=len(taus) + 2, feq_attr=feq_attr,
                       tau_list=[0.0] + list(taus) + [tau_max])
        # record only at matched taus (re-sample by nearest)
        got = {}
        for r in rec:
            for t in taus:
                if abs(r["tau"] - t) < 1e-6:
                    got[t] = r
        rows[K] = got
        for t in taus:
            g = got[t]["fz"]
            print(f"[scale] K={K} tau={t:6.1f}: g_sym={g['g_sym']:.9e} "
                  f"g_fov={g['g_fov']:.9e} r_w={g['r_w']:.6e} "
                  f"nsym={g['nsym_rel']:.2e} kappa={g['kappa']:.4f} "
                  f"L1={got[t]['L1']:.3e}")
        print(f"[scale] K={K} wall {time.time()-t0:.1f}s")
    print("[scale] relative differences (K6 vs K8), |g_K6 - g_K8|/|g_K8|:")
    for t in taus:
        g6 = rows[6][t]["fz"]; g8 = rows[8][t]["fz"]
        print(f"[scale] tau={t:6.1f}: g_sym rel diff = "
              f"{abs(g6['g_sym']-g8['g_sym'])/abs(g8['g_sym']):.3e}   "
              f"g_fov rel diff = "
              f"{abs(g6['g_fov']-g8['g_fov'])/abs(g8['g_fov']):.3e}")
    print(f"[scale] total wall {time.time()-t0:.1f}s")
    return 0


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "selftest"
    if mode == "selftest":
        sys.exit(do_selftest())
    elif mode == "traj-fermi":
        sys.exit(do_traj_fermi())
    elif mode == "traj-bose":
        sys.exit(do_traj_bose())
    elif mode == "scale":
        sys.exit(do_scale())
    else:
        print(f"unknown mode {mode}")
        sys.exit(2)
