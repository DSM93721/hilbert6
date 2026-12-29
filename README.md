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
- Near-equilibrium memory kernel: Cov ≤ Cρ[1 + e^{-λ0τ} + (1+τ)^{-d/2}] (kinetic spectral gap, hydrodynamic tail, conserved-mode constant term).
- Along any global hard-sphere Boltzmann orbit the frozen dissipative gap satisfies λ(f(t)) → λ(M) = λ0 > 0: the slow-closure family γ ~ λ0(1+t)^{-α}, α∈(0,1), is NOT realizable by a single DHM orbit (operator-norm convergence lemma); the only genuine closure mechanism on R^d is dilution, rate α = d ≥ 2 (integrable).
- The BGK-type time-dependent counterexample family is verified by an independent fresh review: phase-mixing transient growth survives with sup_{u,v} ‖U(u,v)‖_{H^m} = ∞ (alias-free numerics track the exact free-streaming value at 92–104%).
- Sub-lemma (A) is numerically supported: inside the envelope class F(m,M,a,b,Q) all tested profiles have frozen gap ≥ λ(M) = 0.730; every λ→0 direction violates the upper or lower envelope, so the class conditions are necessary.
- Round 4: the Rosenbrock mechanism (gap-positive non-normal transient growth) is NOT realizable along true DHM hard-sphere orbits — in the numerical-range norm the frozen generator is always skew-transport + self-adjoint dissipative + the orbit self-coupling ½Q(f,f)/f (proof-level, see ROSEN-REALIZABILITY.md).
- Round 4: the non-autonomous bridge is conditionally closed — for DHM data (single-exponential upper envelope a=b=2β, no lower bound) with the class-preservation hypothesis (CP), U(t,s) is uniformly bounded on the conserved-mode complement and equal to Id on the conserved modes, so ‖U(t,s)‖ ≤ 1+C in the near-equilibrium regime (see BRIDGE.md, Theorem A/B).
- Round 4: pointwise frozen gap proven analytically: λ(f) = min{μ₂(f), ν_min(f)} > 0 for every f in F (Carleman representation + Weyl essential spectrum, see APROOF.md); the uniform-in-class lower bound is absorbed into classical spectral gap × θ-bounds.
- Round 5: the kinetic translation is closed — the linearized memory kernel γ_lin(t,s) = ⟨ℓ,U(t,s)Σℓ⟩ satisfies |γ_lin| ≤ Cρ[1+e^{-λ0τ}+(1+τ)^{-d/2}] in the near-equilibrium regime (TRANSLATE-REC.md); (REC′) now reduces to the single microscopic bridge G-T1 (ρ=0 two-tag molecule sum = γ_lin, proposition BP stated precisely).
- Round 5: the class-preservation hypothesis (CP) is FALSE for general DHM data — explicit in-class counterexample (cold Gaussian body + far-shell comb, CP-VERDICT.md); the restricted regime is necessary. The R^d near-vacuum branch closes under corrected assumptions (D′)+(CC′) (RDIL-VERDICT.md).
- Round 5: Lean 4.37.1 formalization started — P1–P3 of FORMAL.md compiled in the core library (0 errors, no sorry; formal-lean/Main.lean, LEAN-STATUS.md).
- Round 6: the microscopic bridge G-T1 is fully prepared and its equilibrium instance is proven — contact atoms are standard DHM atoms (Jacobi verified), ρ≥1 loops are o(ρ) off-diagonal, and in equilibrium γ_ε → γ_lin = ρ⟨ℓ_M, e^{τL_M}Σ_Mℓ_M⟩ (Green–Kubo, matching 2012.03813). DHM citation corrections: molecules = Def 6.9–6.12, counting = Prop 6.3 (6.7), molecule bounds = Prop 6.17 (6.32). The single remaining open object is the non-equilibrium version of L3 (ρ=0 two-tag tree sum → γ_lin).

## What remains open

The unique remaining estimate (REC′) is the collision-measure second-order factorial-moment bound, normalized by ρ:

```
sup_{u != v in [0, t_fin]} | m2(u,v) - m1(u) m1(v) | / ρ <= C
```

In the memory–dissipation form, the conjecture now reads

```
Cov(C(t),C(s)) <= C ρ [ 1 + e^{-λ0(t-s)} + (1+t-s)^{-d/2} ]
```

for near-equilibrium data and for the envelope class F. After round 4 the components stand as follows: (iii) closed (Rosenbrock mechanism unrealizable, p-13); (ii) conditionally closed (Theorem A/B under (CP), automatically satisfied near equilibrium; gap = (CP) for general DHM data); (i)/(A) pointwise gap proven and absorbed (p-14/p-15). The remaining open objects: (a) the ρ=0 tree memory term — translating the U(t,s) uniform bound into the collision-rate covariance bound (the last step of (REC′)); (b) (CP) for general DHM data (quantitative weighted convergence θ(t)→0); (c) R^d dilution rates and the constant condition (CC). Unconditional general non-equilibrium uniform bounds fail via: initial-family non-uniformity, R^d dilution (α = d ≥ 2), and gap-positive non-normal growth (unrealizable along true orbits).

See OPEN-TARGET.md for the collision-tree form and THRESHOLD-CRITERION.md for the decision tree. The virial estimate gives only bounded total variation, which is not enough for J1 tightness (pulse counterexample in TIGHTNESS-NOTE.md).

## Files

- NOTE.md — main note, axioms, scope, references
- PROOF.md / PATH.md / PATH-TIGHTNESS.md — fixed-time, path-level, and tightness reductions
- COLLISION-MEASURE.md / OPEN-TARGET.md / TWO-TIME-MOLECULES.md — the precise open estimate in collision-tree language
- MEMORY-DISSIPATION.md / SELF-CHECK.md / CONSENSUS.md — the memory–dissipation conjecture, self-check corrections, multi-agent consensus
- SLOW-CLOSURE-REALIZABILITY.md — slow-closure family not realizable by DHM orbits
- VERIFY-P7-FRESH.md — fresh independent review of the counterexample family (with corrections)
- PSEUDO-F-GAP.md — numerical gap test of sub-lemma (A), with reproducible scripts
- THRESHOLD-CRITERION.md — the threshold decision tree
- ROSEN-REALIZABILITY.md / BRIDGE.md / APROOF.md — round-4 closure of the three components
- PSEUDO-F-GAP-RESIDUAL.md — fixed-class extremal scan and the aniso alias ruling
- STAGE2-STATUS.md / QUANTUM-BOLTZMANN.md / FORMAL.md / TIGHTNESS-NOTE.md — the larger H6 map and formalized chain
- LAB.md — research loop and reusable lessons
- VERIFY*.md — independent review packets and results
- *.py / *.mjs / *.txt — reproducible numerics

Primary sources: Hilbert (1900); Kolmogorov (1933); Lanford (1975); Deng–Hani–Ma (arXiv:2408.07818, arXiv:2503.01800); Bodineau–Gallagher–Saint-Raymond–Simonella (arXiv:2004.00311, arXiv:2008.10403, equilibrium long-time covariance arXiv:2012.03813); Mouhot (arXiv:math/0607538); Denlinger (arXiv:1605.00607); Wennberg (1997); Bobylev explicit solutions; Mouhot–Villani (Acta 2011).

