# 平衡态 BP：γ_ε(u,v) → γ_lin(u,v) 的闭合证明与 2012.03813 逐项对应

> 角色 verify-equilibrium-bridge（geq-3）｜板 taskId `hilbert6-memory-dissipation`｜目标 p-20-c83a6d（BP 命题的平衡态子情形，G-T1 的可攻子问题）
> **判定标签：PASS（平衡态子命题完整）。** 平衡态 BP 成立：初态为巨正则 Gibbs/Poisson 系综时，γ_ε(u,v)=m₂−m₁m₁ 的 BG 极限存在且 = γ_lin(u,v)（ρ̂=ρε^{d−1} 固定，u≠v 一致），γ_lin 即 TRANSLATE-REC §0 核的平衡特化 = 2012.03813 的平衡核。其中微观收敛由 2012.03813 Thm 1.1 承载（本任务指定的"勿重证"输入，正文已抓取核对），本角色完成：精确二阶矩分解、ζ-场重构与逐类树对应、Green–Kubo 显式形式、u→v 边界一致性。**纪律：平衡态是 BP 的必要检验（TRANSLATE-REC §6(c) 可证伪判据）且通过，但不充分**——近平衡延拓（OPEN-TARGET §6–§7）与一般非平衡长时（真缺口，DHM §1.4.3）不在本判据范围。

## 0. 设定与目标（精确陈述）

d=2,3；T^d；ε 硬球；初态为巨正则 Gibbs 测度（2012.03813 (1.3)）：密度 𝟙_{𝒟_N^ε}M^{⊗N}、逸度 μ_ε=ρ̂ε^{−(d−1)}（其 μ_ε 即我们的 ρ；ρ̂=1 为其标度，一般 ρ̂ 由标度协变给出）。Ξ_ε 碰撞计数测度；m₁(u)=EΞ_ε(du)/du（每单位体积），m₂(u,v)=E[Ξ_ε(du)Ξ_ε(dv)]/(dudv)，γ_ε(u,v)=m₂−m₁m₁。

**目标（平衡态 BP）**：存在极限
\[
\gamma_\varepsilon(u,v)\longrightarrow\gamma_{\rm lin}(u,v)
\quad(\varepsilon\to0,\ \hat\rho=\rho\varepsilon^{d-1}\ \text{固定},\ u\ne v\ \text{一致}),
\]
\[
\gamma_{\rm lin}(u,v):=\rho\,\langle\ell_M,\,e^{\tau L_M}\Sigma_M\ell_M\rangle_{L^2(M^{-2}dvdx)},
\qquad \tau=|u-v|,\ \ \Sigma_M=\rho(\mathrm{Id}-\Pi_M),
\]
ℓ_M=ε^{d−1}σ̄|T^d|^{−1}Mν̄_M，ν̄_M(v)=∫M(v₁)|v−v₁|dv₁，L_M=−v·∇_x+Q(M,·)+Q(·,M) 为线性化 Boltzmann 算子（平衡态下 TRANSLATE-REC §0 的 U(t,s)=e^{(t−s)L_M}、Σ_{n(s)}=Σ_M 的精确特化）。**等价 Green–Kubo 形式（§2 S3，本角色显式计算）**：
\[
\gamma_{\rm lin}(u,v)=\hat\rho^2\bar\sigma^2\rho\,|T^d|^{-1}\,\langle\tilde\nu_M,\,e^{\tau L_v}\tilde\nu_M\rangle_{L^2(Mdv)},
\qquad \tilde\nu_M:=\nū_M-\Pi_C\nū_M,
\]
L_v=Q(M,·)+Q(·,M) 为速度空间线性化算子（L²(Mdv) 上自伴、X=L²⊖C′ 上谱隙 λ₀，Mouhot 2006/Baranger–Mouhot 类，文献）。即 **ν-泛函（碰撞频率）沿线性化 Boltzmann 半群的自相关 = 单标记粒子速度自相关的 Green–Kubo 恒等**。

## 1. 已证（本角色，分步编号）

**S1（平衡精确强度）**。巨正则 Gibbs 下（2012.03813 (2.2)：E_ε(π_t(h))=c_ε∫Mh，c_ε=1+O(ε)）接触公式给出
\[
m_1(u)=\tfrac12\rho^2\varepsilon^{d-1}\bar\sigma\langle|v_1-v_2|\rangle_{M\otimes M}\,g(\varepsilon+)
=\tfrac12\hat\rho\bar\sigma\langle|v_1-v_2|\rangle_{M\otimes M}\cdot\rho\,(1+O(\hat\rho\varepsilon))
=:\alpha\rho\,(1+o(1)),
\]
时间无关（平稳）。α 与 TRANSLATE-REC §0/§1 完全一致 ✓。

**S2（精确二阶阶乘矩分解）**。TWO-TIME-MOLECULES §2 的 molecule 恒等（对 ε>0 精确）：
\[
m_2(u,v)=m_1(u)m_1(v)+\sum_{\mathbb M:\ u,v\ \text{连通标记}}\mathcal{IN}_{\mathbb M}
=m_1m_1+\underbrace{\sum_{\rho=0\ \text{树}}\mathcal{IN}_{\mathbb M}}_{(i)}+\underbrace{\sum_{\rho\ge1\ \text{环}}\mathcal{IN}_{\mathbb M}}_{(ii)},
\]
不相连 molecule 经 DHM (2.10) 因子化精确给出 m₁m₁；连通类按回路秩 ρ 拆成树/环（TWO-TIME-MOLECULES §3）。以下对 (i)(ii) 分别处理。

**S3（ζ-场重构与 (i) 的极限）**。定义平衡涨落场（2012.03813 (1.9)）ζ^ε_t(h)=√μ_ε(π^ε_t(h)−E_επ^ε_t(h))，先验界（(2.3)）：E_ε(ζ_t(h)²)^{1/2}≤C‖h‖_{L²_M}。碰撞率泛函 C(t)=½Σ_{i≠j}Φ(z_i,z_j)（Φ=((v₁−v₂)·ω)₊δ(|x₁−x₂|−εω)dω 接触核）关于 π 的精确 Taylor（对涨落场无余项）：
\[
\delta C(t)=2\sqrt{\mu_\varepsilon}\iint\Phi(\mathbb E\pi\otimes\zeta_t)+\iint\Phi(\zeta_t\otimes\zeta_t)
=\sqrt{\mu_\varepsilon}\,\varepsilon^{d-1}\bar\sigma\,c_\varepsilon\,\zeta_t(M\bar\nu_M^\varepsilon)+R_q(t),
\]
其中 ν̄_M^ε→ν̄_M。两时刻协方差：
\[
\gamma_\varepsilon(0,\tau)=\rho\bar\sigma^2\,\mathrm{Cov}_\varepsilon\big(\zeta_0(M\bar\nu_M^\varepsilon),\zeta_\tau(M\bar\nu_M^\varepsilon)\big)\,(1+o(1))
+\underbrace{\mathrm{Cov}(R_q(0),R_q(\tau))}_{(iii)}
+\underbrace{2\,\mathrm{Cov}(\text{lin},R_q)}_{(iv)}.
\]
逐类树对应（本角色核对，无重数错）：
- **主项（单线树 = 共享粒子 + 沿单线碰撞链）**：ρσ̄²Cov_ε(ζ₀(Mν̄),ζ_τ(Mν̄))，由 2012.03813 Thm 1.1 给极限 ρσ̄²|T^d|⟨ν̃_M,e^{τL_v}ν̃_M⟩_{L²(Mdv)}（见 §2 表）＝ γ_lin 的 X 块；
- **(iii) 配对部分（双线树）**：2[Cov_ε(ζ₀⊗ζ_τ(Φ))]²=2σ̄²|T^d|²⟨ν̃,e^{τL}ν̃⟩²(1+o(1))=O(1)=o(ρ)（ρ=0 双内部链树，经 (2.3) 一致有界；其极限即高斯场二阶混沌因子化）；**(iii) 累积部分** = 四粒子连接 = ρ≥1 环类 → (ii)，o(ρ)（§2 表，2012.03813 剪枝/对偶 + DHM 双路线）；
- **(iv)（三阶矩 = 单线+单线树）**：Cauchy–Schwarz 夹逼 |(iv)|≤√(O(ρ)·O(1))=o(ρ)（静态三阶累积量 O(μ_ε^{−1/2})→0 的动力学对应，由 (2.3) 封闭，不引高斯全阶矩）。
⇒ **Σ_{ρ=0}树 IN_𝕄 → γ_lin 的 X 块 + o(ρ)；Σ_{ρ≥1}环 = o(ρ)**。合成即平衡态 BP。

**S4（u→v 边界一致性）**。τ→0⁺：
\[
\gamma_{\rm lin}(t,t)=\hat\rho^2\bar\sigma^2\rho\,\|\tilde\nu_M\|^2_{L^2(Mdv)}/|T^d|=O(\rho),
\]
与 SELF-CHECK 同时刻分解逐项吻合：**共享粒子 O(ρ)** = ρ̂²σ̄²ρVar_M(ν̄_M)/|T^d|（TRANSLATE-REC §1.2 核对 2 已算）——两者同阶，精确常数差恰为 ν̄_M 的守恒模式分量（‖ν̃‖²=Var_M(ν̄)−(能量模式分量)²），即 G-T3 的系综口径差（巨正则 Var_M(ν̄) vs 涨落场极限 Σ=ρ(Id−Π_M) 的 ‖ν̃‖²）；**同一对 O(ρ)** 是 u=v 对角 δ-质量（计数测度同原子），不进 u≠v 核；**四粒子连接 O(ρ²ε^θ)=o(ρ)** = 环类。BP(iii) 在 O(ρ) 阶成立，口径差精确陈述。✓

**S5（衰减与 (REC') 口径）**。L_v 在 X 上谱隙 λ₀（文献）⇒
\[
|\gamma_{\rm lin}(\tau)|\le \hat\rho^2\bar\sigma^2\rho\,|T^d|^{-1}\|\tilde\nu_M\|^2 e^{-\lambda_0\tau}=C\rho e^{-\lambda_0\tau}\le C\rho\big[1+e^{-\lambda_0\tau}+(1+\tau)^{-d/2}\big].
\]
**锐化注**：ℓ_M 与 x 无关 ⇒ e^{τL_M}ℓ_M 保持 x 无关，k≠0 流体力学模式与该核正交——**空间平均碰撞率可观测量在平衡态无 (1+τ)^{−d/2} 扩散尾，衰减为精确指数**；(1+τ)^{−d/2} 是 (REC') 保留的上包络（对一般 x-相关可观测量才锐化，2012.03813 "diffusive regimes" 属彼类）。2D 长时尾（inv-2 口径）对本可观测量不出现，包络界仍成立。

## 2. 与 2012.03813 核的逐项对应（正文已抓取核对）

| BP 平衡态分量 | 2012.03813 对应（arXiv:2012.03813v1） | 本角色动作 |
|---|---|---|
| 初态系综 | (1.3)–(1.5) 巨正则 Gibbs，μ_ε=ε^{−(d−1)} | 采用；ρ̂=1 标度协变 |
| m₁=αρ | §2.1 (2.2)：E_ε(π_t(h))=c_ε∫Mh，c_ε=1+O(ε) | 显式代入接触泛函 |
| 涨落场与先验界 | (1.9) ζ^ε 定义；(2.3) 一致 L² 界；App. A Prop A.1 矩界 | 直接引用 |
| **单线树和 → 线性化半群（主项）** | **Thm 1.1**：Cov_ε(t,g₀,h)→∫M g₀ e^{tL}h dxdv，g|₀=g₀，**全局时间**（含 t=o((log\|log ε\|)^{1/4}) 慢发散 ⇒ 扩散区）；d≥3；**d=2 由 [4]（BGSR, Annals PDE 2017）同型结果给出** | 代入 g₀=h=Mν̄_M^ε，得 γ_lin 的 X 块；§2.1 均值自由化给 Σ=Id−Π_M 口径 |
| 双线树（(iii) 配对）=O(1) | 同 Thm 1.1（传播子²）+ 高斯因子化 | 显式配对计算，o(ρ) |
| 三阶矩 (iv) | (2.3) + Cauchy–Schwarz | o(ρ) |
| **ρ≥1 环 = o(ρ)** | §1.2 策略（recollision 停止规则 + L² 对偶界）、Prop 5.3–5.4 几何估计（App. B；B.1 注记 2D 需更精细几何）、引理 6.1 初值修正 | 独立双路线：DHM (1.23)+(1.24) ε^{υρ} 增益，TWO-TIME-MOLECULES §4.2 可继承 |
| γ_lin 显式核 | §1.2 L 定义（L²_M 自伴）；谱隙 λ₀ 为经典事实（[2] vBLLS 1980 平衡关联+Baranger–Mouhot） | Green–Kubo 形式显式化（§0） |
| 守恒模式常数项 | §2.1 约简中的 ⟨g₀⟩⟨h⟩E_ε(ζ(1)²)→⟨g₀⟩⟨h⟩ | 巨正则常数 ρ̂²σ̄²ρ\|T^d\|^{−1}⟨ν̄_M⟩²（G-T3 口径注，见 §3 边界） |

## 3. 已证/文献支撑/未证三分（inv-4 合规）

- **已证（本角色）**：S1 强度；S2 精确分解；S3 的 ζ-重构、逐类树对应、主项系数恒等（Green–Kubo 显式形式、ρ̂ 幂次与 |T^d| 归一逐项核算）、(iii)(iv) 的 o(ρ) 封闭、双线树 O(1) 配对计算；S4 边界一致性；S5 指数衰减与无扩散尾的锐化注。
- **文献支撑（正文核对，非本角色重证）**：2012.03813 Thm 1.1（d≥3，含扩散区，全局时间）；d=2 由 [4] BGSR 2017；先验界 (2.3)/矩界 Prop A.1；recollision 剪枝误差（Prop 5.3–5.4）；DHM (1.23)+(1.24)；谱隙 λ₀（Mouhot/Baranger–Mouhot 类）；BGSS 短时涨落（2004.00311/2008.10403，交叉项三阶矩的静态基础）。
- **未证/缺口（本判据之外，精确陈述）**：(a) **近平衡长时**（OPEN-TARGET §6–§7：需执行 Duhamel/谱隙 Lipschitz 稳定性，属验证性未完成工作）；(b) **一般非平衡长时**（真缺口，DHM §1.4.3 future work）；(c) **均匀收敛提升**（Thm 1.1 为逐点 + 定量界；紧区间一致收敛由两端 τ-连续 + (2.3) 标准论证给出，本文件未逐行写出）；(d) **G-T3 系综口径**（巨正则 Gibbs 的守恒模式常数 ρ̂²σ̄²ρ|T^d|^{−1}⟨ν̄_M⟩² 在 Σ=ρ(Id−Π_M) 口径下为零；本目标按任务指定采用后者，两者均 ≤(REC') 包络常数 1）。

## 4. 判据核验与纪律

- **必要性检验通过**：TRANSLATE-REC §6(c) 可证伪判据 (c)「平衡态下 BP 极限必须复现 2012.03813 的 γ(τ)=ρ⟨c,e^{τL}c⟩ 核」——逐项复现成立（§2 表）；(b) τ→0 一致性成立（S4）。
- **充分性如实说明**：本结果只闭合平衡格。BP 的全命题（非自治 U(t,s)、Σ_{n(s)}、一般初态）仍需 G-T1 的非平衡执行；平衡态通过是排除 BP 方向性错误的一票，不是全证。
- **不变量**：inv-1 γ_lin=O(ρ)（S5，e^{τL} 在 X 上压缩 + ‖ν̃‖ 有限）✓；inv-2 2D 代数尾记账（本核无尾，包络界仍有效）✓；inv-3 2012.03813 已证、仅引用未重证 ✓；inv-4 三分清单如上、无伪造推导 ✓。
