"""Refined run: low-intrinsic-H1 test vector, longer trajectory windows."""
import numpy as np, time

N, L = 72, 8.0
x = np.linspace(-L, L, N, endpoint=False); dv = x[1]-x[0]
VX, VY = np.meshgrid(x, x, indexing="ij")
mu = np.exp(-(VX**2+VY**2))*dv**2
k = np.array([0.7, 0.45])

def ip(a,b): return np.sum(a*b*mu)
basis = []
for f in [np.ones_like(VX), VX, VY, VX**2+VY**2]:
    g = f.copy()
    for h in basis: g -= ip(h,f)/ip(h,h)*h
    g /= np.sqrt(ip(g,g))
    basis.append(g)
def Pi(g):
    c = np.einsum("ijk,jk->i", basis, g*mu)
    return np.einsum("i,ijk->jk", c, basis)

# two-bump, non-Maxwellian, low intrinsic H1 ratio
G0 = np.exp(-((VX-2.0)**2+VY**2)/2.0) - np.exp(-((VX+2.0)**2+VY**2)/2.0)
G0 = G0 - Pi(G0)                      # pure non-hydro part

def h1norm2(g):
    out=0.0
    for a in (g.real,g.imag):
        out += np.sum((np.gradient(a,dv,axis=0)**2+np.gradient(a,dv,axis=1)**2)*mu)
    return out
def l2norm2(g): return np.sum(np.abs(g)**2*mu)

def step(g,t,dt,gam):
    g1 = g - gam(t)*(g-Pi(g))*(dt/2)
    g2 = np.exp(-1j*(k[0]*VX+k[1]*VY)*dt)*g1
    return g2 - gam(t+dt)*(g2-Pi(g2))*(dt/2)

def run(s0,T,dt,gam):
    g=G0.copy(); t=s0; n=int(round(T/dt))
    for _ in range(n):
        g=step(g,t,dt,gam); t+=dt
    return g

t0=time.time(); H0=h1norm2(G0); L0=l2norm2(G0)
print(f"H1(0)={H0:.4g} L2(0)={L0:.4g} ratio={np.sqrt(H0/L0):.2f} |k|={np.linalg.norm(k):.3f}")

# free streaming analytic check: H1(t)^2 = H1(0)^2 + |k|^2 t^2 L2(0)^2 ... approx
for s in (0.0,50.0,500.0,5000.0,50000.0):
    tau=(1.0+s)**0.25
    g=run(s,tau,0.02,lambda t:(1.0+t)**-0.5)
    H1=h1norm2(g)
    free_approx=np.sqrt((np.sqrt(H0)+np.linalg.norm(k)*tau*np.sqrt(L0))**2)/np.sqrt(H0)
    print(f"s={s:<6} tau={tau:6.2f} gam(s)={1/np.sqrt(1+s):.5f} "
          f"sqrt(H1/H1(0))={np.sqrt(H1/H0):.3f}  free-approx={free_approx:.2f}")
print(f"elapsed {time.time()-t0:.1f}s")
