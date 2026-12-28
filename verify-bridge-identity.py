# verify-bridge: Monte-Carlo check of the key quadratic-form identity
# Claim: -<L_f^coll g, g>_{L2(dv/M)} = 1/4 int int int B MM1 * [th1' k' + th' k1' - th1 k - th k1] * (k'+k1'-k-k1)
#   where th = f/M (theta), k = g/M = th*h, B = |v-v1|, weak form
#   int L_f^coll(fh) psi = 1/2 int int int B ff1 (h+h1) (psi'+psi1'-psi-psi1)
# LHS computed by nested MC (direct gain-loss definition), RHS by triple MC.
import numpy as np
rng = np.random.default_rng(0)

def scat(v, v1, w):
    vm = (v + v1) / 2.0
    rel = v - v1
    r = np.linalg.norm(rel, axis=-1, keepdims=True)
    return vm + r * w / 2.0, vm - r * w / 2.0

def Mv(v):
    return np.exp(-np.einsum('...i,...i->...', v, v)) / np.pi

def theta(v, eps):
    x, y = v[..., 0], v[..., 1]
    return 1.0 + eps * (x * x - y * y) / (1.0 + x * x + y * y)

def hfn(v):
    x, y = v[..., 0], v[..., 1]
    return 0.4 + 1.0 * x * y + 0.5 * (x * x - y * y)

psig = 1.4142135623730951  # sqrt(2): makes MM1/(p p) = 16*exp(-(|v|^2+|v1|^2)/2) bounded
def pv(vv):
    return np.exp(-np.einsum('...i,...i->...', vv, vv) / (2 * psig ** 2)) / (2 * np.pi * psig ** 2)

def check(eps):
    N = 200000
    v = rng.normal(0, psig, size=(N, 2))
    v1 = rng.normal(0, psig, size=(N, 2))
    w = rng.normal(0, 1, size=(N, 2))
    w /= np.linalg.norm(w, axis=-1, keepdims=True)
    vp, v1p = scat(v, v1, w)
    B = np.linalg.norm(v - v1, axis=-1)
    th, th1 = theta(v, eps), theta(v1, eps)
    thp, th1p = theta(vp, eps), theta(v1p, eps)
    h, h1 = hfn(v), hfn(v1)
    hp, h1p = hfn(vp), hfn(v1p)
    Mm, M1 = Mv(v), Mv(v1)
    wgt = 2 * np.pi * Mm * M1 * B / (pv(v) * pv(v1))
    # weight sanity: max ratio should be O(16)
    print('   wgt stats: mean=%.2f max=%.1f' % (wgt.mean(), wgt.max()))
    k, k1 = th * h, th1 * h1
    kp, k1p = thp * hp, th1p * h1p
    # RHS k-form
    Kk = 0.25 * np.mean(wgt * (th1p * kp + thp * k1p - th1 * k - th * k1) * (kp + k1p - k - k1))
    # RHS via weak form with psi = h*th (should equal LHS directly)
    Kp = -0.5 * np.mean(wgt * th * th1 * (h + h1) * (thp * hp + th1p * h1p - th * h - th1 * h1))
    # linearized entropy production D_f(h) = 1/4 int B ff1 (hp+h1p-h-h1)^2 >= 0
    Df = 0.25 * np.mean(wgt * th * th1 * (hp + h1p - h - h1) ** 2)
    # LHS nested: -int (Q(f,fh)+Q(fh,f)) h*th dv,  Q via direct definition
    # Q(f,fh)+Q(fh,f) = int int B [f'f1'(h'+h1') - f f1 (h+h1)] dv1 dw   (no 1/2: operator L_f^coll g = int int B(f'g1'+g'f1'-fg1-gf1))
    n_out, n_in = 400, 20000
    vo = rng.normal(0, psig, size=(n_out, 2))
    vi = rng.normal(0, psig, size=(n_in, 2))
    pvi = pv(vi)
    f_o = theta(vo, eps) * Mv(vo)
    h_o = hfn(vo)
    Qacc = np.zeros(n_out)
    gain_mag = np.zeros(n_out)
    loss_mag = np.zeros(n_out)
    for o0 in range(0, n_out, 50):
        o1 = min(o0 + 50, n_out)
        voo = vo[o0:o1]
        nch = o1 - o0
        wo = rng.normal(0, 1, size=(n_in, 2))
        wo /= np.linalg.norm(wo, axis=-1, keepdims=True)
        V = voo[None, :, :] + 0.0 * vi[:, None, :]
        V1 = vi[:, None, :] + 0.0 * voo[None, :, :]
        W = wo[:, None, :] + 0.0 * voo[None, :, :]
        Vp, V1p = scat(V, V1, W)
        Bm = np.linalg.norm(V - V1, axis=-1)
        f1m = theta(V1, eps) * Mv(V1)
        fpm = theta(Vp, eps) * Mv(Vp)
        f1pm = theta(V1p, eps) * Mv(V1p)
        hpm = hfn(Vp)
        h1pm = hfn(V1p)
        h1m = hfn(V1)
        gain = Bm * fpm * f1pm * (hpm + h1pm)
        loss = Bm * f_o[None, o0:o1] * f1m * (h_o[None, o0:o1] + h1m)
        qmat = (gain - loss) / pvi[:, None]
        Qacc[o0:o1] = 2 * np.pi * np.mean(qmat, axis=0)
        gain_mag[o0:o1] = 2 * np.pi * np.mean(gain / pvi[:, None], axis=0)
        loss_mag[o0:o1] = 2 * np.pi * np.mean(loss / pvi[:, None], axis=0)
    J = -np.mean(Qacc * h_o * theta(vo, eps) / pv(vo))
    print('   cancellation: mean|gain|=%.3f mean|loss|=%.3f mean|Q|=%.4f' % (gain_mag.mean(), loss_mag.mean(), np.abs(Qacc).mean()))
    return J, Kp, Kk, Df

for eps in (0.0, 0.25):
    J, Kp, Kk, Df = check(eps)
    print('eps=%.2f  J(LHS nested)=%.5f  -Kp(weakform)=%.5f  Kk(k-form)=%.5f  Df=%.5f' % (eps, J, Kp, Kk, Df))
    print('   rel(J,Kk)=%.3f   rel(J,Kp)=%.3f' % ((J - Kk) / max(abs(J), 1e-9), (J - Kp) / max(abs(J), 1e-9)))
print('PASS if all |rel| < 0.08 (MC noise) and Df >= 0 clearly.')
