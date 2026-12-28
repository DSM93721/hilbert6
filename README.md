# Hilbert 6: a conditional axiomatization of the rarefied hard-sphere reduction

This repository is a research note (H6-μ) on Hilbert’s sixth problem, restricted to the chain

> Newtonian hard-sphere dynamics → Boltzmann–Grad limit → Boltzmann equation → fluid equations

## What is proven

- Probability enters deterministic mechanics as an initial ensemble; its pushforward along the flow is exact (Kolmogorov + Liouville).
- Mechanics alone does not select the probability measure (explicit multiple-invariant-measure counterexample).
- Fixed-time convergence of the normalized empirical measure to the Boltzmann solution follows from DHM’s Theorem 1 (s=1,2), with a variance identity and Chebyshev; the fixed-time mixture of two preparations is non-Dirac.
- Finite-dimensional distributions are already obtained from fixed-time convergence + a union bound; multi-time correlations are not needed for FDD.
- Short-time path-level tightness (and the full fluctuation theory) is covered by Bodineau–Gallagher–Saint-Raymond–Simonella.
- Long-time LLN is covered by Deng–Hani–Ma.

## What remains open

The single remaining estimate is the long-time extension of the collision-measure second-order factorial-moment bound (REC):

```
sup_{u != v in [0, t_fin]} | m2(u,v) - m1(u) m1(v) | <= C rho^2 epsilon^theta
```

See OPEN-TARGET.md for the collision-tree form and the first lemma to attempt. The virial estimate gives only bounded total variation, which is not enough for J1 tightness (pulse counterexample in TIGHTNESS-NOTE.md).

## Files

- NOTE.md — main note, axioms, scope, references
- PROOF.md — fixed-time concentration and mixture obstruction
- PATH.md — path-level sufficient conditions and a random-spike counterexample
- PATH-TIGHTNESS.md — tightness reduces to collision-count fluctuation
- COLLISION-MEASURE.md — collision counting measure, (CM)/(REC)
- OPEN-TARGET.md — the precise open estimate in collision-tree language
- TIGHTNESS-NOTE.md — bounded total variation does not imply J1 tightness
- LAB.md — research loop and reusable lessons
- VERIFY*.md — independent review packets and results

Primary sources: Hilbert (1900); Kolmogorov (1933); Lanford (1975); Deng–Hani–Ma (arXiv:2408.07818, arXiv:2503.01800); Bodineau–Gallagher–Saint-Raymond–Simonella (arXiv:2004.00311, arXiv:2008.10403); Denlinger (arXiv:1605.00607).

