# Hilbert 6: a conditional axiomatization of the rarefied hard-sphere reduction

This repository is a research note (H6-μ) on Hilbert’s sixth problem, restricted to the chain

> Newtonian hard-sphere dynamics → Boltzmann–Grad limit → Boltzmann equation → fluid equations

中文简介：本仓库是希尔伯特第六问题（H6-μ）的研究笔记：把“概率进入确定性力学→动力学极限→流体方程”的稀薄硬球链条写成带显式公理、极限次序与缺口标注的条件化定理链。经过七轮多智能体协商：近平衡记忆核 Cov(C(t),C(s)) ≤ Cρ[1+e^{−λ₀τ}+(1+τ)^{−d/2}] 的动理学层与微观层（ρ=0 双标记树 molecule 和 = γ_lin 的 DHM 级恒等）均已条件化闭合，平衡态格独立完整；无条件一般非平衡版已被证伪；剩余缺口（交换链 molecule 级记账、G-S1/G-S2 等）已精确列出。每轮结论均经 fresh 独立验证者重读原源复核，并按“已证/条件已证/未证”三分落盘。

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
- Round 7: the non-equilibrium L3 is executed and CONDITIONALLY CLOSED — the loss term is sourced to O-atoms/overlaps (DHM lines 788/996), the main chain equals the Duhamel iteration of U(t,s) with the exchange chain giving the full operator L_n = Q(n,·)+Q(·,n) (coefficient 1+1, fresh-verified), the ε-net power of every T0 tree is ε^{(d−1)(ℨ−𝔛)} = ε^{−(d−1)} (Euler ℨ=𝔛−1, matching both anchors m₁ and γ_lin), subtree-size sums converge geometrically for τ < C^{−9}, and the total error is o(ρ): Σ_{T0} IN^{s,t} = γ_lin(t,s) + o(ρ) uniformly off-diagonal (L3-SYNTHESIS.md). A foundation audit caught a factor-level error (C1): the marker flux weights Φ_uΦ_v double-count the flux already inside Δ (6.22) and are deleted. All key conclusions were independently re-verified (L3-FRESH-VERIFY.md).
- Round 8: the two top-priority L3 conditions are CLOSED — the exchange-chain molecule-level mechanism (Δ (6.22)/(6.23) symmetric under line exchange ⇒ each atom inseparably gives both slots ⇒ the full L_n emerges automatically, coefficient 1+1; gain-slot labeling corrected, L3-GAP1-EXCHANGE.md) and the (6.32) two-role reading (binds only E_H cumulant molecules; collision flux is out of scope by ℨ=𝔛−1 vs (6.5); the ε^{1/(12d)} mechanism = the §8.3 algebraic cancellation (8.83)(8.84), L3-GAP2-632CHECK.md). L3 falsifiers (F2)(F3)(F5) are excluded. New front opened: quantum Boltzmann (weak coupling) self-consistent kinetic-time propagation of chaos — still OPEN (Buttà–Pulvirenti 2026 survey), near-equilibrium cell closed (MNST 2605.13499), equilibrium spectral gap numerically SUPPORTED (Yang–Zhou JFA 2024 anchor; Fermi λ∈[0.031,1.17], Bose gap does not vanish near critical — the soft-mode intuition is falsified for uniform operators with constant kernels; QGAP-NUM.md, qgap-d2/d3.py).

## What remains open

After round 8 the classical chain is complete up to low-difficulty finishing; the quantum front is the next unsolved problem. Remaining classical gaps (L3-SYNTHESIS.md §3, round-8 status):

```
(1) independent recheck of the gain-slot relabeling (F4); (2) G-S1 interior-point extension of f₁→n;
(3) G-S2 future-subtree-sum accounting; (4) T0.O initial-correlation branches (H′≠∅);
(5) |ℰ_*| vs fixed-ends counting; (6) T^d migration (2503.01800 Remark 1.5(5), §12).
```

The conditional theorem of round 7 states: for d = 2,3 on T^d, DHM-class BE solutions with (CP) (automatic near equilibrium), BG scaling with fixed ρ̂, layering ε ≪ τ < C^{−9},

```
Σ_{M ∈ T0} IN^{s,t}(M) = γ_lin(t,s) + o(ρ)   uniformly on [0,t_fin]² \ {u=v}.
```

Combined with the kinetic layer (p-20), the near-equilibrium microscopic (REC′) sup |m₂−m₁m₁|/ρ ≤ C[1+e^{−λ0τ}+(1+τ)^{−d/2}]+o(1) is conditionally closed; its two top-priority conditions were closed in round 8. The equilibrium cell is independently complete (2012.03813); the unconditional general non-equilibrium version fails (p-7/p-9/p-19). The quantum front: self-consistent weak-coupling quantum Boltzmann at kinetic time is the next unsolved problem — surveyed in QUANTUM-BOLTZMANN-R8.md, equilibrium gap oracle in QGAP-NUM.md. Every round’s conclusions were checked by a fresh verifier against primary sources, and labeled proved / conditionally proved / open (inv-4 discipline).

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

