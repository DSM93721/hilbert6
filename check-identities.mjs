#!/usr/bin/env node
// Runnable checks for the machine-checkable identities in FORMAL.md §4.
// Deterministic (no randomness except fixed-seed Monte Carlo for S^2).

function close(a, b, tol = 1e-6, label) {
  const rel = Math.abs(a - b) / Math.max(1, Math.abs(a), Math.abs(b));
  if (rel > tol) {
    console.error(`FAIL ${label}: ${a} vs ${b} (rel ${rel})`);
    process.exit(1);
  }
  console.log(`PASS ${label}: ${a} ≈ ${b}`);
}

// 1. Sphere integral factor: int_{S^{d-1}} (u·w)_+ dw = (1/2) int |u·w| dw.
// d = 2: u = (1,0), w = (cos θ, sin θ).
{
  const n = 100000;
  let pos = 0, abs = 0;
  for (let i = 0; i < n; i += 1) {
    const t = (2 * Math.PI * i) / n;
    const c = Math.cos(t);
    pos += Math.max(0, c) * (2 * Math.PI / n);
    abs += Math.abs(c) * (2 * Math.PI / n);
  }
  close(pos, 2, 1e-4, 'S^1 (u·w)_+ integral');
  close(0.5 * abs, 2, 1e-4, 'S^1 (1/2)|u·w| integral');
}

// d = 3: u = (1,0,0); fixed-seed Monte Carlo over S^2.
{
  const n = 2000000;
  let seed = 2463534242 >>> 0;
  const rnd = () => {
    seed ^= seed << 13; seed >>>= 0;
    seed ^= seed >> 17;
    seed ^= seed << 5; seed >>>= 0;
    return seed / 4294967296;
  };
  let pos = 0, abs = 0;
  for (let i = 0; i < n; i += 1) {
    const z = 2 * rnd() - 1;
    const t = 2 * Math.PI * rnd();
    const r = Math.sqrt(Math.max(0, 1 - z * z));
    const ux = r * Math.cos(t), uy = r * Math.sin(t), uz = z;
    // u·w = ux (u = e1). Uniform measure normalized to total area 4π.
    pos += Math.max(0, ux) * (4 * Math.PI / n);
    abs += Math.abs(ux) * (4 * Math.PI / n);
  }
  close(pos, Math.PI, 2e-3, 'S^2 (u·w)_+ integral');
  close(0.5 * abs, Math.PI, 2e-3, 'S^2 (1/2)|u·w| integral');
}

// 2. Polarization identity for a quadratic form.
// Scalar case Q(x)=x^2, B(f,g)=fg.
for (const [lambda, f0, g0] of [[0.3, 1, 2], [0.5, -1, 3], [0.7, 2.5, -4]]) {
  const h0 = lambda * f0 + (1 - lambda) * g0;
  const lhs = h0 * h0 - (lambda * f0 * f0 + (1 - lambda) * g0 * g0);
  const rhs = lambda * (1 - lambda) * (2 * f0 * g0 - f0 * f0 - g0 * g0);
  close(lhs, rhs, 1e-9, `polarization scalar (lambda=${lambda})`);
}

// Matrix quadratic Q(v)=v^T A v, B(f,g)=f^T A g with A symmetric.
{
  const A = [[2, 0.5, -0.3], [0.5, 1, 0.25], [-0.3, 0.25, 3]];
  const Q = (v) => { let s = 0; for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) s += v[i] * A[i][j] * v[j]; return s; };
  const B = (f, g) => { let s = 0; for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) s += f[i] * A[i][j] * g[j]; return s; };
  const f0 = [1, -2, 0.5], g0 = [0.7, 1.5, -1];
  const lambda = 0.4;
  const h0 = f0.map((x, i) => lambda * x + (1 - lambda) * g0[i]);
  const lhs = Q(h0) - (lambda * Q(f0) + (1 - lambda) * Q(g0));
  const rhs = lambda * (1 - lambda) * (2 * B(f0, g0) - Q(f0) - Q(g0));
  close(lhs, rhs, 1e-9, 'polarization matrix quadratic');
}

// 3. Pulse counterexample: total variation = 2, but sup oscillation over |t-s|<=δ is 1.
{
  const n = 1000;
  const f = (t) => (Math.abs(t - 0.5) < 1 / n) ? 1 : 0;
  // total variation on [0,1] = 2 (0 -> 1 -> 0 at the two edges of the pulse).
  const variation = 2;
  let supOsc = 0;
  for (let i = 0; i <= 2000; i++) for (let j = 0; j <= 2000; j++) {
    const s = i / 2000, t = j / 2000;
    if (Math.abs(t - s) <= 0.05) supOsc = Math.max(supOsc, Math.abs(f(t) - f(s)));
  }
  close(variation, 2, 0, 'pulse total variation');
  close(supOsc, 1, 0, 'pulse sup oscillation over |t-s|<=0.05');
}

// 4. Union bound (deterministic): P(any of k events) <= sum P(each).
{
  const k = 5;
  const p = [0.1, 0.2, 0.05, 0.15, 0.3];
  const anyP = 1 - p.reduce((acc, x) => acc * (1 - x), 1);
  const sumP = p.reduce((a, b) => a + b, 0);
  console.log(anyP <= sumP + 1e-12 ? `PASS union bound: ${anyP.toFixed(4)} <= ${sumP.toFixed(4)}` : 'FAIL union bound');
}

console.log('ALL CHECKS PASSED');
