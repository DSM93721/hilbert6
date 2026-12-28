# -*- coding: utf-8 -*-
"""
verify-p7-fresh.py — fresh independent re-verification of proposal p-7-0b2e6b
(cyber board hilbert6-memory-dissipation), role verify-p7-fresh.

Parts:
 A  exact reproduction of verify-adversarial2-transient2.py (N=72, np.gradient, dt=0.02), s=0..5e4
 B  same method, extended s = 5e4,5e5,1e6  (alias-risk audit of the original method)
 C  alias-free extended sequence (N=144, FFT spectral derivative, dt=0.02), s=0..1e6; N=256 s=1e7
 D  convergence audit at s=5000 and s=5e4: N=72/144/192, np.gradient vs FFT, dt=0.02/0.005
 E  gamma==0 (free transport) exact-identity check: numeric vs exact sqrt(1+|k|^2 t^2 L2/H1)
 F1 1D frozen resolvent-based Kreiss constant (Hermite basis), m=1,2
 F2 1D frozen transient sup_t ||T_gamma(t)||_{H^m} on non-hydro data (grid), m=1
 G  Pi projection closure checks (Gram, idempotency, null-space)
"""
import numpy as np, time, os

t0 = time.time()
LOG = []
def P(*a):
    line = " ".join(str(x) for x in a)
    print(line); LOG.append(line)
OUT = os.path.join("research-hilbert6", "verify-p7-fresh-out.txt")
os.makedirs("research-hilbert6", exist_ok=True)
def flush():
    with open(OUT, "w", encoding="utf-8") as f:
        f.write("\n".join(LOG) + "\n")

KK = np.array([0.7, 0.45])
KN = float(np.linalg.norm(KK))

def setup(N, L):
    x = np.linspace(-L, L, N, endpoint=False); dv = x[1] - x[0]
    VX, VY = np.meshgrid(x, x, indexing="ij")
    mu = np.exp(-(VX**2 + VY**2)) * dv**2
    return VX, VY, mu, dv

def make_Pi(VX, VY, mu):
    def ip(a, b): return np.sum(a * b * mu)
    basis = []
    for f in [np.ones_like(VX), VX, VY, VX**2 + VY**2]:
        g = f.copy()
        for h in basis:
            g -= ip(h, f) / ip(h, h) * h
        g /= np.sqrt(ip(g, g))
        basis.append(g)
    B = np.stack(basis)
    def Pi(g):
        c = np.einsum("ijk,jk->i", B, g * mu)
        return np.einsum("i,ijk->jk", c, B)
    return Pi, B

def h1norm2_grad(g, mu, dv):
    out = 0.0
    for a in (g.real, g.imag):
        out += np.sum((np.gradient(a, dv, axis=0)**2 + np.gradient(a, dv, axis=1)**2) * mu)
    return float(out)

def h1norm2_fft(g, mu, dv):
    gx = np.fft.ifft(1j * 2 * np.pi * np.fft.fftfreq(g.shape[0], d=dv)[:, None] * np.fft.fft(g, axis=0), axis=0)
    gy = np.fft.ifft(1j * 2 * np.pi * np.fft.fftfreq(g.shape[1], d=dv)[None, :] * np.fft.fft(g, axis=1), axis=1)
    return float(np.sum((np.abs(gx)**2 + np.abs(gy)**2) * mu))

def l2norm2(g, mu): return float(np.sum(np.abs(g)**2 * mu))

def G0_two_bump(VX, VY, Pi):
    G0 = np.exp(-((VX - 2.0)**2 + VY**2) / 2.0) - np.exp(-((VX + 2.0)**2 + VY**2) / 2.0)
    return G0 - Pi(G0)

def evolve(g, s0, T, dt, gam, VX, VY, Pi):
    g = g.copy(); t = s0; n = int(round(T / dt))
    ph = np.exp(-1j * (KK[0] * VX + KK[1] * VY) * dt)
    for _ in range(n):
        g1 = g - gam(t) * (g - Pi(g)) * (dt / 2)
        g2 = ph * g1
        g = g2 - gam(t + dt) * (g2 - Pi(g2)) * (dt / 2)
        t += dt
    return g

def gam05(t): return (1.0 + t) ** -0.5

def exact_free(tau, H0, L0):
    return np.sqrt(1.0 + KN**2 * tau**2 * L0 / H0)

def free_approx_orig(tau, H0, L0):
    return (np.sqrt(H0) + KN * tau * np.sqrt(L0)) / np.sqrt(H0)

def damp_factor(s, tau):
    # exact integrated damping over [s, s+tau] for gamma=(1+t)^-1/2 (if damping acted on all of g)
    return np.exp(-2.0 * (np.sqrt(1 + s + tau) - np.sqrt(1 + s)))

# ---------------- Part A: exact reproduction ----------------
P("== Part A: exact reproduction of verify-adversarial2-transient2.py ==")
N, L = 72, 8.0
VX, VY, mu, dv = setup(N, L)
Pi, B = make_Pi(VX, VY, mu)
G0 = G0_two_bump(VX, VY, Pi)
H0 = h1norm2_grad(G0, mu, dv); L0 = l2norm2(G0, mu)
P("A0 H1(0)=%.6g L2(0)=%.6g sqrt(L2/H1)=%.4f |k|=%.4f dv=%.4f" % (H0, L0, np.sqrt(L0/H0), KN, dv))
for s in (0.0, 50.0, 500.0, 5000.0, 50000.0):
    tau = (1.0 + s) ** 0.25
    g = evolve(G0, s, tau, 0.02, gam05, VX, VY, Pi)
    H1 = h1norm2_grad(g, mu, dv)
    fa = free_approx_orig(tau, H0, L0); ef = exact_free(tau, H0, L0); df = damp_factor(s, tau)
    P("A s=%-7g tau=%6.3f gam(s)=%.5f sqrt(H1/H1(0))=%.3f free-approx=%.3f exact-free=%.3f damp=%.4f"
      % (s, tau, 1.0/np.sqrt(1+s), np.sqrt(H1/H0), fa, ef, df))

# ---------------- Part B: original method, extended s ----------------
P("== Part B: original method (N=72, np.gradient) extended s ==")
for s in (5e4, 5e5, 1e6):
    tau = (1.0 + s) ** 0.25
    g = evolve(G0, s, tau, 0.02, gam05, VX, VY, Pi)
    H1 = h1norm2_grad(g, mu, dv)
    ef = exact_free(tau, H0, L0); df = damp_factor(s, tau)
    P("B s=%-8g tau=%6.3f |k|*tau=%.3f sqrt(H1/H1(0))=%.3f exact-free=%.3f damp=%.4f"
      % (s, tau, KN*tau, np.sqrt(H1/H0), ef, df))

# ---------------- Part C: alias-free extended sequence ----------------
P("== Part C: alias-free extended sequence (FFT spectral derivative) ==")
for Nc, scs in ((144, (0.0, 50.0, 500.0, 5e3, 5e4, 5e5, 1e6)), (256, (1e7,))):
    VXc, VYc, muc, dvc = setup(Nc, 8.0)
    Pic, Bc = make_Pi(VXc, VYc, muc)
    G0c = G0_two_bump(VXc, VYc, Pic)
    H0c = h1norm2_fft(G0c, muc, dvc); L0c = l2norm2(G0c, muc)
    P("C N=%d dv=%.4f kappa_max=pi/dv=%.2f H1(0)=%.6g L2(0)=%.6g sqrt(L2/H1)=%.4f"
      % (Nc, dvc, np.pi/dvc, H0c, L0c, np.sqrt(L0c/H0c)))
    for s in scs:
        tau = (1.0 + s) ** 0.25
        g = evolve(G0c, s, tau, 0.02, gam05, VXc, VYc, Pic)
        H1 = h1norm2_fft(g, muc, dvc)
        ef = exact_free(tau, H0c, L0c); df = damp_factor(s, tau)
        P("C s=%-8g tau=%6.3f |k|*tau=%.3f sqrt(H1/H1(0))=%.3f exact-free=%.3f damp=%.4f"
          % (s, tau, KN*tau, np.sqrt(H1/H0c), ef, df))

# ---------------- Part D: convergence audit ----------------
P("== Part D: convergence audit (s=5000 and s=5e4) ==")
for (s, tau) in ((5000.0, (1.0+5000)**0.25), (5e4, (1.0+5e4)**0.25)):
    for (Nd, der, dtd) in ((72, "grad", 0.02), (72, "fft", 0.02), (144, "grad", 0.02),
                           (144, "fft", 0.02), (144, "fft", 0.005), (192, "fft", 0.02)):
        VXd, VYd, mud, dvd = setup(Nd, 8.0)
        Pid, Bd = make_Pi(VXd, VYd, mud)
        G0d = G0_two_bump(VXd, VYd, Pid)
        H0d = h1norm2_grad(G0d, mud, dvd) if der == "grad" else h1norm2_fft(G0d, mud, dvd)
        L0d = l2norm2(G0d, mud)
        g = evolve(G0d, s, tau, dtd, gam05, VXd, VYd, Pid)
        H1 = h1norm2_grad(g, mud, dvd) if der == "grad" else h1norm2_fft(g, mud, dvd)
        ef = exact_free(tau, H0d, L0d)
        P("D s=%-7g N=%-4d der=%-4s dt=%-6g sqrt(H1/H1(0))=%.3f exact-free=%.3f ratio/free=%.3f"
          % (s, Nd, der, dtd, np.sqrt(H1/H0d), ef, np.sqrt(H1/H0d)/ef))

# ---------------- Part E: gamma==0 exact identity ----------------
P("== Part E: gamma==0 (free transport) numeric vs exact sqrt(1+|k|^2 t^2 L2/H1) ==")
def evolve_free(g, T, dt, VX, VY):
    g = g.copy(); n = int(round(T / dt))
    ph = np.exp(-1j * (KK[0] * VX + KK[1] * VY) * dt)
    for _ in range(n):
        g = ph * g
    return g
for (Ne, de, s) in ((72, "grad", 5000.0), (144, "fft", 5000.0), (144, "fft", 1e6), (256, "fft", 1e7)):
    tau = (1.0 + s) ** 0.25
    VXe, VYe, mue, dve = setup(Ne, 8.0)
    Pie, Be = make_Pi(VXe, VYe, mue)
    G0e = G0_two_bump(VXe, VYe, Pie)
    H0e = h1norm2_grad(G0e, mue, dve) if de == "grad" else h1norm2_fft(G0e, mue, dve)
    L0e = l2norm2(G0e, mue)
    g = evolve_free(G0e, tau, 0.02, VXe, VYe)
    H1 = h1norm2_grad(g, mue, dve) if de == "grad" else h1norm2_fft(g, mue, dve)
    ef = exact_free(tau, H0e, L0e)
    P("E N=%-4d der=%-4s s=%-8g |k|*tau=%.3f numeric=%.4f exact=%.4f relerr=%.3e"
      % (Ne, de, s, KN*tau, np.sqrt(H1/H0e), ef, abs(np.sqrt(H1/H0e)-ef)/ef))

# ---------------- Part F1: 1D frozen resolvent Kreiss (Hermite) ----------------
P("== Part F1: 1D frozen resolvent-based Kreiss, Hermite basis orthonormal in L^2(e^{-v^2}) ==")
M = 64
Vm = np.zeros((M, M)); Dm = np.zeros((M, M))
for n in range(M):
    if n + 1 < M: Vm[n, n + 1] = np.sqrt((n + 1) / 2)
    if n - 1 >= 0: Vm[n, n - 1] = np.sqrt(n / 2)
for n in range(1, M):
    Dm[n - 1, n] = np.sqrt(2 * n)
def gram_m(m):
    G = np.zeros((M, M)); X = np.eye(M)
    for j in range(m + 1):
        G += X.T @ X; X = Dm @ X
    return G
P1 = np.zeros((M, M)); P1[0, 0] = 1.0; P1[1, 1] = 1.0
def kappa1d(gamma, m):
    Lm = -1j * 0.7 * Vm - gamma * (np.eye(M) - P1)
    G = gram_m(m)
    w, Q = np.linalg.eigh(G)
    s12 = np.sqrt(np.maximum(w, 1e-300))
    G12 = (Q * s12) @ Q.T
    Gin12 = (Q * (1.0 / s12)) @ Q.T
    best = 0.0; bestz = 0.0
    for z in gamma * np.logspace(-2, 2, 17):
        A = G12 @ np.linalg.inv(z * np.eye(M) - Lm) @ Gin12
        sv = np.linalg.svd(A, compute_uv=False)[0]
        if z * sv > best:
            best = z * sv; bestz = z
    return best, bestz
for gamma in (1.0, 0.316227766, 0.1, 0.0316227766, 0.01, 0.00316227766, 0.001):
    parts = ["F1 gamma=%.3e" % gamma]
    for m in (1, 2):
        kap, bz = kappa1d(gamma, m)
        parts.append("m=%d: kappa=%.4f kappa*gamma^%d=%.4f bestz=%.3e" % (m, kap, m, kap * gamma**m, bz))
        parts.append("kappa*gamma^%.1f=%.4f" % (m - 0.5, kap * gamma**(m - 0.5)))
    P(*parts)

# ---------------- Part F2: 1D frozen transient sup_t ||T_gamma(t)|| (grid) ----------------
P("== Part F2: 1D frozen transient sup_t ||T_gamma(t)||_{H^1} on non-hydro data (Strang, FFT deriv) ==")
def f2(gamma, k=0.7, Ng=2048, Lg=8.0, dt=0.05):
    x = np.linspace(-Lg, Lg, Ng, endpoint=False); dv = x[1] - x[0]
    mu = np.exp(-x**2) * dv
    def ip(a, b): return float(np.sum(a * b * mu))
    b0 = np.ones_like(x); b0 = b0 / np.sqrt(ip(b0, b0))
    b1 = x.copy(); b1 = b1 - ip(b0, b1) * b0; b1 = b1 / np.sqrt(ip(b1, b1))
    def pi(g):
        return ip(b0, g) * b0 + ip(b1, g) * b1
    g0 = x**2 - 0.5
    g0 = g0 - pi(g0)                      # pure non-hydro
    g = g0.copy()
    H0 = float(np.sum(np.abs(g)**2 * mu))
    H10 = float(np.sum(np.abs(np.fft.ifft(1j*2*np.pi*np.fft.fftfreq(Ng,d=dv)*np.fft.fft(g)))**2 * mu))
    ph = np.exp(-1j * k * x * dt)
    tmax = 20.0 / gamma
    n = int(round(tmax / dt))
    best = 0.0; bestt = 0.0; t = 0.0
    for i in range(n):
        g1 = g - gamma * (g - pi(g)) * (dt / 2)
        g2 = ph * g1
        g = g2 - gamma * (g2 - pi(g2)) * (dt / 2)
        t += dt
        if i % 200 == 0:
            H1 = float(np.sum(np.abs(np.fft.ifft(1j*2*np.pi*np.fft.fftfreq(Ng,d=dv)*np.fft.fft(g)))**2 * mu))
            r = np.sqrt(H1 / H10)
            if r > best:
                best = r; bestt = t
    return best, bestt
for gamma in (1.0, 0.1, 0.01, 0.001):
    best, bestt = f2(gamma)
    P("F2 gamma=%.0e sup||T_gamma(t)||_{H^1}=%.4f at t=%.3f  sup*gamma=%.4f  (t*~1/gamma=%.0f)"
      % (gamma, best, bestt, best * gamma, 1.0/gamma))

# ---------------- Part G: Pi closure ----------------
P("== Part G: Pi projection closure on truncated basis ==")
rng = np.random.default_rng(42)
gtest = rng.standard_normal(VX.shape) + 1j * rng.standard_normal(VX.shape)
Pig = Pi(gtest); PiPig = Pi(Pig)
idem_err = np.sqrt(np.sum(np.abs(Pig - PiPig)**2 * mu) / np.sum(np.abs(gtest)**2 * mu))
P("G idempotency err ||Pi^2-Pi||/||g|| = %.3e" % idem_err)
Gram = np.array([[np.sum(B[i]*B[j]*mu) for j in range(4)] for i in range(4)])
P("G Gram matrix of hydro basis:")
for i in range(4):
    P("G   " + " ".join("%+.2e" % Gram[i, j] for j in range(4)))
perr = max(np.sqrt(np.sum(np.abs(Pi(B[i]) - B[i])**2 * mu)) for i in range(4))
P("G max ||Pi(basis_i)-basis_i|| = %.3e" % perr)
P("G hydro basis {1,vx,vy,|v|^2} = exact BGK null space for Maxwellian mu=e^{-|v|^2} (algebraic projection, closed by construction)")

P("== TOTAL elapsed %.1fs ==" % (time.time() - t0))
flush()
print("WROTE " + OUT)
