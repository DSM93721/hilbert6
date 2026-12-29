# verify-rdil: numerical verification of (CC) constants for BRIDGE Theorem B
# Gap 2: C_k vs lambda0^(1) (hard sphere, d=2,3); Gap 1: exact free-flow dilution constants
# Conventions: M(v) = (alpha/pi)^{d/2} e^{-alpha|v|^2}; collision B=|v-v*|, uniform angular law
#   (d sigma = d omega * |S^{d-1}|, d omega = probability measure; D-form = 1/4 * int B M M* |Delta h|^2)
# alpha=1/2 -> unit Maxwellian (T=1, mass 1); alpha=1 -> Mouhot normalization (M=e^{-|v|^2})
import numpy as np
import math
from numpy.polynomial.hermite import hermgauss, hermval
from numpy.polynomial.legendre import leggauss
rng = np.random.default_rng(20261229)

def geigh_min_pos(A, B):
    """Smallest positive generalized eigenvalue of (A, B), B s.p.d. (numpy-only)."""
    L = np.linalg.cholesky(B)
    Linv = np.linalg.inv(L)
    M = Linv @ A @ Linv.T
    w = np.linalg.eigvalsh(M)
    return min(float(x) for x in w if x > 1e-9)

def psi_vals(x, kmax):
    """ON basis of L^2(R,dx): psi_k(x) = (2^k k! sqrt(pi))^{-1/2} H_k(x) e^{-x^2/2}."""
    n = len(x)
    P = np.zeros((n, kmax + 1))
    P[:, 0] = np.pi ** -0.25 * np.exp(-0.5 * x * x)
    if kmax >= 1:
        P[:, 1] = np.sqrt(2.0) * x * P[:, 0]
    for k in range(2, kmax + 1):
        P[:, k] = x * np.sqrt(2.0 / k) * P[:, k - 1] - np.sqrt((k - 1.0) / k) * P[:, k - 2]
    return P

def multis(d, kmax):
    return [tuple(m) for m in np.ndindex(*([kmax + 1] * d)) if sum(m) <= kmax]

def basis_vals(pts, ms, d, alpha):
    """phi_i(v) = M(v)^{-1/2} prod_a psi_{i_a}(v_a) at arbitrary points (n,d)."""
    n = pts.shape[0]
    pref = (alpha / np.pi) ** (-d / 4.0) * np.exp(0.5 * alpha * np.sum(pts * pts, axis=1))
    P = [psi_vals(pts[:, a], max(m[a] for m in ms)) for a in range(d)]
    out = np.zeros((n, len(ms)))
    for j, m in enumerate(ms):
        col = np.ones(n)
        for a in range(d):
            col = col * P[a][:, m[a]]
        out[:, j] = pref * col
    return out

def psi_prod_vals(pts, ms, d):
    """prod_a psi_{m_a}(v_a) without the M^{-1/2} factor (for bounded-variance MC)."""
    n = pts.shape[0]
    P = [psi_vals(pts[:, a], max(m[a] for m in ms)) for a in range(d)]
    out = np.ones((n, len(ms)))
    for j, m in enumerate(ms):
        col = np.ones(n)
        for a in range(d):
            col = col * P[a][:, m[a]]
        out[:, j] = col
    return out

def nu_at(rs, d, alpha, nu=48, nth=48):
    """nu(r)=int |v-v*| M(v*) dv* (M=(alpha/pi)^{d/2}e^{-alpha|v|^2}), r=|v|."""
    u, wu = np.polynomial.laguerre.laggauss(nu)  # weight e^{-u}
    rs = np.asarray(rs, dtype=float)
    if d == 3:
        c = 2.0 * np.pi * (alpha / np.pi) ** 1.5
        mu, wm = leggauss(nth)
        rho = np.sqrt(u / alpha)
        base = (rs[None, None, :] ** 2 + rho[None, :, None] ** 2
                - 2.0 * rs[None, None, :] * rho[None, :, None] * mu[:, None, None])
        integ = np.sqrt(np.maximum(base, 0.0))
        val = c / (2.0 * alpha ** 1.5) * (np.outer(wm, wu * np.sqrt(u)).reshape(-1) @ integ.reshape(-1, len(rs)))
    elif d == 2:
        c = (alpha / np.pi)
        rho = np.sqrt(u / alpha)
        phi = np.linspace(0, 2 * np.pi, nth + 1)[:-1]  # uniform trapezoid on [0,2pi)
        base = (rs[None, None, :] ** 2 + rho[None, :, None] ** 2
                - 2.0 * rs[None, None, :] * rho[None, :, None] * np.cos(phi[:, None, None]))
        integ = np.sqrt(np.maximum(base, 0.0))
        val = (1.0 / nth) * ((wu[None, :, None] * integ).sum(axis=1)).sum(axis=0)
    else:
        raise ValueError(d)
    return val

def run(d, alpha, kmax=6, ngh=12, mc_chunks=40, mc_chunk=50000):
    ms = multis(d, kmax)
    nb = len(ms)
    print(f"--- d={d} alpha={alpha} kmax={kmax} nbasis={nb} ---")
    xg, wg = hermgauss(ngh)
    # tensor grid v = x / sqrt(alpha)
    grid = [xg] * d
    pts = np.stack(np.meshgrid(*grid, indexing='ij'), axis=-1).reshape(-1, d)  # (ngh^d, d)
    wgrid = np.prod(np.stack(np.meshgrid(*([wg] * d), indexing='ij'), axis=-1), axis=-1).reshape(-1)
    vg = pts / np.sqrt(alpha)          # physical points
    Phi = basis_vals(vg, ms, d, alpha)  # (ngh^d, nb)
    # collision frequency on grid
    rs = np.linalg.norm(vg, axis=1)
    nu = nu_at(rs, d, alpha)
    # T1_ij = int nu(v) phi_i phi_j M dv ; M dv = pi^{-d/2} e^{-|x|^2} dx
    T1 = (Phi * (nu * wgrid)[:, None]).T @ Phi * np.pi ** (-d / 2.0)
    # T2_ij = int int |v-v*| phi_i(v) phi_j(v*) M M dv dv* ; |v-v*| = |x-x*|/sqrt(alpha)
    B = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1) / np.sqrt(alpha)  # (ngh^d)^2
    W = np.outer(wgrid, wgrid) * np.pi ** (-d)
    T2 = (Phi.T @ (W * B) @ Phi)
    # Gram with weight <v>^{1/2}: <v> = sqrt(1+|x|^2/alpha)
    ang = np.sqrt(1.0 + np.sum(pts * pts, axis=1) / alpha)
    Bw = (Phi * (ang * wgrid)[:, None]).T @ Phi * np.pi ** (-d / 2.0)
    # K_ij = int int int B M M* phi_i(v) phi_j(v') dv dv* dsigma, dsigma = probability
    K = np.zeros((nb, nb))
    sig = np.sqrt(1.0 / (2.0 * alpha))
    for ci in range(mc_chunks):
        g = rng.standard_normal((mc_chunk, d))
        g1 = rng.standard_normal((mc_chunk, d))
        v = g * sig
        v1 = g1 * sig
        rel = v - v1
        rr = np.linalg.norm(rel, axis=1, keepdims=True)
        if d == 2:
            th = rng.uniform(0, 2 * np.pi, mc_chunk)
            s = np.stack([np.cos(th), np.sin(th)], axis=1)
        else:
            z = rng.uniform(-1, 1, mc_chunk)
            ph = rng.uniform(0, 2 * np.pi, mc_chunk)
            s = np.stack([np.sqrt(1 - z * z) * np.cos(ph), np.sqrt(1 - z * z) * np.sin(ph), z], axis=1)
        vp = (v + v1) / 2.0 + rr / 2.0 * s
        w = rr[:, 0]
        # K_ij = int B M M* phi_i(v) phi_j(v') = int B M M* psi_i(v) psi_j(v')  (MM*=M'M*')
        Ph = psi_prod_vals(v, ms, d)
        Php = psi_prod_vals(vp, ms, d)
        K += (Ph * w[:, None]).T @ Php
    K /= (mc_chunks * mc_chunk)
    D = T1 + T2 - K - K.T
    D = 0.5 * (D + D.T)
    # invariants {1, v_a, |v|^2}: coefficients c_i = int phi_inv * phi_i M dv (GH exact)
    # 1D integrals: I_m[k] = int x^m e^{-alpha x^2/2} psi_k(x) dx
    def I1d(m, npts=32):
        y, wy = hermgauss(npts)
        sc = np.sqrt(2.0 / (1.0 + alpha))
        xv = sc * y
        Psi = psi_vals(xv, kmax)
        fac = (2.0 ** np.arange(kmax + 1) * np.array([float(math.factorial(k)) for k in range(kmax + 1)])
               * np.sqrt(np.pi)) ** -0.5
        H = hermval(y * np.sqrt(2.0 / (1.0 + alpha)), np.eye(kmax + 1))  # (npts, kmax+1): H_k(sc*y)
        integ = fac[None, :] * H.T
        return np.einsum('y,yk->k', wy, xv[:, None] ** m * integ) * sc
    I0 = I1d(0); I1 = I1d(1); I2 = I1d(2)
    invs = []
    c1 = np.ones(nb)
    for a in range(d):
        for j, m in enumerate(ms):
            prod = 1.0
            for b in range(d):
                prod *= I0[m[b]] if b != a else I1[m[b]]
            c1[j] = prod
    invs.append(c1 / np.sqrt(np.sum(c1 * c1)))
    for a in range(d):
        cv = np.zeros(nb)
        for j, m in enumerate(ms):
            prod = 1.0
            for b in range(d):
                prod *= I0[m[b]] if b != a else I1[m[b]]
            cv[j] = prod
        invs.append(cv)
    cE = np.zeros(nb)
    for a in range(d):
        for j, m in enumerate(ms):
            prod = 1.0
            for b in range(d):
                prod *= I2[m[b]] if b == a else I0[m[b]]
            cE[j] += prod
    invs.append(cE)
    S = np.array(invs).T  # (nb, d+2)
    S, _ = np.linalg.qr(S, mode='reduced')
    P = np.eye(nb) - S @ S.T
    # checks
    dres = np.max(np.abs(D @ S))
    print(f"  D*invariants residual = {dres:.2e}  (should be ~0)")
    c1v = np.min(nu / np.sqrt(1.0 + rs ** 2))   # inf nu(v)/<v>  (Mouhot chain C1)
    cK = np.linalg.norm(K, 2)                    # ||K||_op restricted to deg<=kmax
    print(f"  C1=inf nu/<v> = {c1v:.4f};  CK=||K||(deg<={kmax}) = {cK:.4f}")
    if abs(alpha - 1.0) < 1e-9:
        C2m = 0.0281 if d == 3 else 0.0331      # BM05 explicit gap (their units), hard spheres
        Sp = 4.0 * np.pi if d == 3 else 2.0 * np.pi
        lam1_lb_m = c1v / (1.0 + Sp * cK / C2m)
        print(f"  Mouhot-chain lower bound: lambda0^(1)(alpha=1,domega) >= {lam1_lb_m:.4e}; unit-T: >= {np.sqrt(2.0)*lam1_lb_m:.4e}")
    # unweighted gap lambda0
    w0 = np.linalg.eigvalsh(P @ D @ P)
    lam0 = min(w for w in w0 if w > 1e-10)
    # weighted gap lambda0^(1): D >= lam * int <v>^{1/2}|h|^2 M ; Gram Bw
    # NOTE: <v>^{1/2} = (1+|v|^2)^{1/4}; Mouhot Thm 1.1 weight <v>^{gamma/2}, gamma=1 -> <v>^{1/2} in the norm square = (1+|v|^2)^{1/2}
    # The BRIDGE lambda0^(1) is defined via ||<v>^{1/2} h||^2 = int (1+|v|^2)^{1/2}|h|^2 M. Use that:
    ang2 = np.sqrt(1.0 + np.sum(pts * pts, axis=1) / alpha)  # <v>^{1/2}
    Bw2 = (Phi * (ang2 * wgrid)[:, None]).T @ Phi * np.pi ** (-d / 2.0)
    try:
        lam1 = geigh_min_pos(P @ D @ P, P @ Bw2 @ P)
    except Exception as e:
        lam1 = float('nan')
        print("  weighted eig failed:", e)
    # C_Pi norm check (should be irrelevant since Pi h = 0 for h in X)
    # constants for C_k bounds
    r_grid = np.linspace(0, 8, 8001)
    Mv = (alpha / np.pi) ** (d / 2.0) * np.exp(-alpha * r_grid * r_grid)
    sbar = np.max((1 + r_grid) * (1 + r_grid ** 2) ** -0.25 * np.exp(-0.5 * r_grid * r_grid))  # unit-T sup
    # sbar should be computed at unit temperature (alpha=1/2)
    sbar_u = np.max((1 + r_grid) * (1 + r_grid ** 2) ** -0.25 * np.exp(-0.5 * r_grid * r_grid))
    M1_u = np.max((1 + r_grid) * np.exp(-0.5 * r_grid * r_grid))  # sup (1+|v|) M_unit
    print(f"  lambda0 (unweighted) = {lam0:.6e}")
    print(f"  lambda0^(1) (weight <v>^{1/2}=sqrt(1+|v|^2)) = {lam1:.6e}")
    print(f"  sbar=sup(1+r)<v>^{-1/2}M_unit = {sbar_u:.4f},  M1=sup(1+r)M_unit = {M1_u:.4f}")
    # exact free-flow dilution constants (Gap 1), unit M, g=e^{-beta|x|^2}
    beta = 0.5
    # rho(t,x)=eps*(1+2 beta t^2)^{-d/2} e^{-beta|x|^2/(1+2 beta t^2)}; sup_x = eps*(1+2bt^2)^{-d/2} <= eps*(2b)^{-d/2} t^{-d}
    Kdil = (2.0 * beta) ** (-d / 2.0)
    # c_nu(t) = sup_{x,v} nu(n)/(1+|v|) <= eps * M1_u * (pi/beta)^{d/2} t^{-d}
    Knu = M1_u * (np.pi / beta) ** (d / 2.0)
    # C_k^- (loss part) <= c_nu(t) * sbar_u * (2pi)^{-d/2} = eps * M1_u * sbar_u * (2pi)^{-d/2} * (pi/beta)^{d/2} t^{-d}
    Kck = M1_u * sbar_u * (2 * np.pi) ** (-d / 2.0) * (np.pi / beta) ** (d / 2.0)
    print(f"  free-flow: sup_x rho <= eps*{Kdil:.4f} t^-{d};  c_nu <= eps*{Knu:.4f} t^-{d}")
    print(f"  C_k^-(loss-only) <= eps^2*{Kck:.4f} t^-{d}")
    print(f"  (CC') c_nu(t) <= sqrt(2)*lambda0^(1): eps threshold = {np.sqrt(2)*lam1/Knu:.4f} (Knu-version)")
    print(f"  (CC sharp, loss-only): eps^2*Kck <= 2*lam1 -> eps* = {np.sqrt(2*lam1/Kck):.4f}")
    for eps in (0.01, 0.1, 0.3):
        ratio = Kck * eps * eps / lam1
        print(f"    eps={eps}: C_k^-/lambda0^(1) = {ratio:.5f}  (need < 2)")
    return lam0, lam1, Kdil, Knu, Kck

lam = {}
for d in (2, 3):
    lam[d] = run(d, alpha=0.5, kmax=6, ngh=12, mc_chunks=40, mc_chunk=50000)
# cross-check unweighted gap in Mouhot normalization (alpha=1) for comparison with Baranger-Mouhot 2005
lam0m = run(3, alpha=1.0, kmax=6, ngh=12, mc_chunks=30, mc_chunk=50000)
print("\nMouhot normalization (M=e^{-|v|^2}, alpha=1): lambda0 = %.6e ; in BM05 units (x|S^2|=4pi): %.6e" % (lam0m[0], 4*np.pi*lam0m[0]))
