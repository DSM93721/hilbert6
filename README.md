# Hilbert 6: a conditional axiomatization of the rarefied hard-sphere reduction

This repository is a research note (H6-μ) on Hilbert’s sixth problem, restricted to the chain

> Newtonian hard-sphere dynamics → Boltzmann–Grad limit → Boltzmann equation → fluid equations

中文简介：本仓库是希尔伯特第六问题（H6-μ）的研究笔记：把“概率进入确定性力学→动力学极限→流体方程”的稀薄硬球链条写成带显式公理、极限次序与缺口标注的条件化定理链。经过十轮多智能体协商：近平衡记忆核 Cov(C(t),C(s)) ≤ Cρ[1+e^{−λ₀τ}+(1+τ)^{−d/2}] 的动理学层与微观层（ρ=0 双标记树 molecule 和 = γ_lin 的 DHM 级恒等）均已条件化闭合，条件清单（含 G-S2 记账引理）全部闭合；无条件一般非平衡版已被证伪。量子线（弱耦合自洽非线性传播混沌，人类未解决）：均衡谱隙 Hilbert 层已由文献证出（JXZ 2022/JZ 2025/JWZ 2026）；冻结际路线已废弃（远尾现象、随 K 加深）；stage-2 非自治传播子数值判定：E(τ) 全程不增长、终衰速率=2λ_attr、正盆地非空且各向异性。每轮结论均经 fresh 独立验证者重读原源复核，并按“已证/条件已证/未证”三分落盘。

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
- Round 9: line A fully closed — F4 CLOSED (independent recheck), G-S1 CLOSED and the condition set now REQUIRES τ(ε)→0 (fixed τ fails by an O(τ) interior replacement), G-S2 structurally closed (exceptional set o(ρ)), T0.O, |ℰ_*| counting (with the P0 C3 qualitative reversal) and the T^d migration CLOSED (citation correction: Remark 1.5(5) belongs to 2408, realized by 2503 §5 Parts 1–7). Line B frozen-propagator audit: the four assembly gates pass (8-term linearization signs corrected via the FD gate), and falsifier (i) TRIGGERS — the frozen numerical-range gap is NEGATIVE at the far-from-equilibrium Fermi bimodal/cold-hot initial states (g_fov(τ=0) = −7.85/−1.36, lead-independently rechecked −7.845517; g_sym ≥ 0.37 positive ⇒ non-normal mechanism; Bose subcritical SUPPORT throughout) ⇒ the uniform frozen-gap premise is REFUTED in that regime; interior points are positive and converge to the attractor gap (1.2e-7). Structural finding: the quantum f̄-factor breaks the classical Grad self-adjointness miracle (QUANTUM-TRAJ-GAP.md, QUANTUM-TRAJ-THEORY.md).
- Round 10: stage-2 non-autonomous propagator, directly integrated along the real trajectories (qgap-fast.py, selftest exit 0): the natural-norm energy E(τ) = ½‖h‖²_{w(τ)} of the FOV-maximizing direction NEVER grows — peak E/E0 = 1.0000 at τ=0, then monotone collapse (τ_half = 0.008/0.002) — and the final decay rate equals 2λ_attr (bimodal asymptotic-window ratio 1.0002; Bose 1.0000); p-35 falsifiers (i)(ii) NOT triggered (board p-36, test pass). Mechanism settled by the exact energy identity (★★): at τ=0 Dir = −2215, R = +2231, WT = −2232 (E units) — the frozen-gap signal R−Dir = +15.69 is swamped by the weight-motion term, so the initial layer COLLAPSES instead of growing; the frozen-Gronwall benchmark peaks at only 1.080/1.012 (nearly vacuous). The negative frozen gap is a far-tail phenomenon deepening with K (g_fov(0) = −7.8455/−12.3039/−17.9040 for K=6/7/8 while g_sym stays +0.655) — the frozen route is superseded and the natural-norm (★★) route is the only viable non-autonomous tool. Positive g_fov basin non-empty and highly anisotropic: the real trajectory exits the negative region at τ_c = 0.1057/0.032 (L1 = 0.3255/0.1701), while the interpolation line to the true attractor crosses only at α* = 0.0259/0.0534 (0.999834 to the β=1 reference, reproducing round 9). Parallel: the G-S2 bookkeeping lemma is written and fresh-verified (L3-GS2-BOOKKEEPING.md ⇒ line A fully closed); the Fermi equilibrium spectral gap is PROVEN at the Hilbert layer — Jiang–Xiong–Zhou JDE 308(2022) Prop 2.1 / Jiang–Zhou KRM 18(2025) Prop 2.5 / Jiang–Wang–Zhou JDE 467(2026) Lemma 2.1, fresh source-verified (QUANTUM-FERMI-GAP-LIT.md, QUANTUM-FERMI-GAP-FRESH.md; Borsoni–Lods "still missing" refers only to the L¹_k full analysis, not needed for the quantum p-9 lemma). Full-basis ‖U(τ,0)‖: collected in the round-11 wrap-up.

## What remains open

After round 10 the classical chain is closed up to the round-11 wrap-up (full-basis ‖U‖ collection, K→∞ asymptotics of the frozen abscissa, optional soft-potential audit). The line-A condition list (round 8):

```
(1) gain-slot relabeling recheck (F4); (2) G-S1 interior-point extension;
(3) G-S2 future-subtree accounting; (4) T0.O initial-correlation branches;
(5) |ℰ_*| vs fixed-ends counting; (6) T^d migration.
```

is fully CLOSED (rounds 9–10: L3-GAP1-F4CHECK.md, L3-SUBTREE-CLOSURE.md, L3-TAILS.md, L3-GS2-BOOKKEEPING.md). The round-7 conditional theorem holds under the finalized condition set: for d = 2,3 on T^d, DHM-class BE solutions, BG scaling with fixed ρ̂, layering ε ≪ τ < C^{−9} and τ(ε)→0,

```
Σ_{M ∈ T0} IN^{s,t}(M) = γ_lin(t,s) + o(ρ)   uniformly on [0,t_fin]² \ {u=v}.
```

Combined with the kinetic layer (p-20), the near-equilibrium microscopic (REC′) sup |m₂−m₁m₁|/ρ ≤ C[1+e^{−λ0τ}+(1+τ)^{−d/2}]+o(1) is conditionally closed; its condition list was closed in rounds 9–10. The equilibrium cell is independently complete (2012.03813); the unconditional general non-equilibrium version fails (p-7/p-9/p-19). The quantum front: self-consistent weak-coupling quantum Boltzmann at kinetic time is the next unsolved problem — surveyed in QUANTUM-BOLTZMANN-R8.md, equilibrium gap oracle in QGAP-NUM.md (Fermi Hilbert-layer gap proven in the literature, QUANTUM-FERMI-GAP-LIT.md), frozen-gap audit REFUTED (QUANTUM-TRAJ-GAP.md) and superseded by the stage-2 non-autonomous bridge (QUANTUM-STAGE2.md). Every round’s conclusions were checked by a fresh verifier against primary sources, and labeled proved / conditionally proved / open (inv-4 discipline).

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

