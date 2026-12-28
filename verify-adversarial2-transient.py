"""Adversarial numeric test: non-normal transient growth of the two-time linear
response propagator U(t,s) for the time-dependent linearized kinetic operator.

Model (BGK caricature of linearized Boltzmann around a DHM-type trajectory):
    d_t g = - i k.v g  -  gamma(t) ( g - Pi g )
on T^2 x R^2, Pi = L^2(mu)-orthogonal projection onto span{1, v_x, v_y, |v|^2},
mu = Gaussian velocity weight.  gamma(t) = collision frequency along trajectory.
gamma == 0  => free streaming, ||S^0(t)||_{H^1_v} ~ |k| t (exact phase-mixing
growth).  The falsifier: gamma(t) -> 0 slowly along the trajectory lets the
growth window diverge, so sup_{u,v} ||U(u,v)||_{H^1} = +infinity.
"""
import numpy as np, time

N, L = 72, 8.0
x = np.linspace(-L, L, N, endpoint=False)
dv = x[1] - x[0]
VX, VY = np.meshgrid(x, x, indexing="ij")
mu = np.exp(-(VX**2 + VY**2)) * dv**2          # Gaussian weight (unnormalized ok)
k = np.array([0.7, 0.45])

# Gram-Schmidt ON basis of span{1, vx, vy, |v|^2} in L^2(mu)
def ip(a, b): return np.sum(a * b * mu)
basis = []
for f in [np.ones_like(VX), VX, VY, VX**2 + VY**2]:
    g = f.copy()
    for h in basis:
        g -= ip(h, f) / ip(h, h) * h
    g /= np.sqrt(ip(g, g))
    basis.append(g)

def Pi(g):
    c = np.einsum("ijk,jk->i", basis, g * mu)
    return np.einsum("i,ijk->jk", c, basis)

# oscillatory-in-v test vector, nearly orthogonal to hydro span
G0 = np.exp(-(VX**2 + VY**2) / 2.0) * np.sin(2.0 * VX) * np.sin(2.0 * VY)

def h1norm2(g):
    gr, gi = g.real, g.imag
    out = 0.0
    for arr in (gr, gi):
        gx = np.gradient(arr, dv, axis=0); gy = np.gradient(arr, dv, axis=1)
        out += np.sum((gx**2 + gy**2) * mu)
    return out

def l2norm2(g): return np.sum(np.abs(g)**2 * mu)

def step(g, t, dt, gam):
    # Strang: half-collision (explicit Euler), exact streaming, half-collision
    g1 = g - gam(t) * (g - Pi(g)) * (dt / 2.0)
    g2 = np.exp(-1j * (k[0]*VX + k[1]*VY) * dt) * g1
    return g2 - gam(t + dt) * (g2 - Pi(g2)) * (dt / 2.0)

def run(s0, T, dt, gam, restart=G0, out_every=None):
    """Integrate U(s0, s0+T) applied to restart; return (times, h1, l2)."""
    g = restart.copy()
    times, h1s, l2s = [s0], [h1norm2(g)], [l2norm2(g)]
    t, n = s0, int(round(T / dt))
    every = out_every or max(1, n // 400)
    for i in range(n):
        g = step(g, t, dt, gam); t += dt
        if (i + 1) % every == 0:
            times.append(t); h1s.append(h1norm2(g)); l2s.append(l2norm2(g))
    return np.array(times), np.array(h1s), np.array(l2s)

t0 = time.time()
H0, L0 = h1norm2(G0), l2norm2(G0)
print(f"grid {N}x{N}  |k|={np.linalg.norm(k):.3f}  H1(0)={H0:.4g} L2(0)={L0:.4g}")

# A) collisionless: exact phase-mixing growth ~ |k|^2 t^2 in H1_v
ta, ha, _ = run(0.0, 6.0, 0.01, lambda t: 0.0)
print("A free:  t=1,2,4,6  H1/H1(0) =", [f"{ha[np.argmin(np.abs(ta-t))]/H0:.2f}" for t in (1,2,4,6)])

# B) frozen constant gamma: transient growth saturates at amplitude ~ 1/gamma
for gam in (1.0, 0.25):
    tb, hb, _ = run(0.0, 6.0, 0.01, lambda t, g=gam: g)
    peak = np.sqrt(hb.max() / H0)
    print(f"B frozen gamma={gam}: peak sqrt(H1/H1(0)) = {peak:.2f}  (1/gamma = {1/gam:.2f})")

# C) slow decay along trajectory, gamma(t)=(1+t)^-0.5: window test at s=0,50,500,5000
for s in (0.0, 50.0, 500.0, 5000.0):
    tau = (1.0 + s) ** 0.25                     # sub-adiabatic window
    tc, hc, _ = run(s, tau, 0.02, lambda t: (1.0 + t) ** -0.5)
    print(f"C s={s:<6} tau={tau:6.2f} gamma(s)={1/np.sqrt(1+s):.4f}  "
          f"sqrt(H1/H1(0))={np.sqrt(hc[-1]/H0):.2f}  "
          f"(free-streaming bound ~|k|tau = {np.linalg.norm(k)*tau:.2f})")
print(f"elapsed {time.time()-t0:.1f}s")
