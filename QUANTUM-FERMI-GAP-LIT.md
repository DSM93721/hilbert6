# QUANTUM-FERMI-GAP-LIT：费米均衡谱隙 λ(M)>0 的文献级补证核查（第十轮，角色 verify-fermigap-lit）

> 任务：确定费米均衡谱隙（λ(M)>0）的文献级精确状态，给文献级证明计划，标明哪些步骤已由哪篇文献覆盖、哪些仍需新写。
> 纪律：区分"来源所说"与"我们推断"；数值 SUPPORT≠证明；不推翻已定案事实（本稿对第九轮输入矩阵 (e) 的"费米缺失"作**证据级修正**，依据见 §1/§4）。

---

## §0 判定（首行结论）

**费米均衡谱隙 λ(M)>0 的文献级状态 = 分层判定：Hilbert 层（量子 p-9 所需的输入）ALREADY-PROVEN——Jiang–Xiong–Zhou JDE 308 (2022) Prop 2.1（硬球）+ Jiang–Zhou KRM 18 (2025) Prop 2.5（硬势，Weyl 路线自含证明）+ Jiang–Wang–Zhou JDE 467 (2026) Lemma 2.1 汇编；L¹_k close-to-equilibrium 全分析层 GAP-CONFIRMED——Borsoni–Lods 2402.06807 Remark 5 的原文缺口仍在（其 (i) 子步骤已被 2022/2025 文献闭合、其 (ii) 因子化/放大步骤至今无文献）。第九轮"费米 (e) 缺失（文献明说）"判定需修正为"费米已证（Hilbert 层）；缺失的仅是 Borsoni–Lods 口径的 L¹_k 全分析，而量子 p-9 不需要后者"。**

---

## §1 判定详情（Q1–Q4）

### Q1 Yang–Zhou 2212.03531 的统计适用范围 = **只玻色**

证据（arXiv 全文逐字，[ar5iv HTML](https://ar5iv.labs.arxiv.org/html/2212.03531)）：
- 摘要："The quantum **Boltzmann-Bose** equation describes a large system of Bose-Einstein particles…"
- 正文 (1.2)：研究的算子为 `Q(g,h)=∫B(g'∗h'(1+ℏ³g∗)(1+ℏ³h)−g∗h(1+ℏ³g'∗)(1+ℏ³h'))`——统计因子为 **1+ℏ³f（玻色增强）**；全文无 1−ℏ³f（费米）版本。
- 平衡态 (1.28)：`ℳ_ρ = ρμ/(1−ρμ)`（**Bose–Einstein**，fugacity 0≤ρ<1）；coercivity 主定理 Thm 1.1 (1.46) 的 (1−ρ)^{13·2^{N_{γ,s}}−3} 退化因子是 BEC 现象（玻色专属）。
- "fermion" 一词全文仅出现在 Introduction 首段背景句（"bosons **or fermions**"）与参考文献 [10]（"On the weak-coupling limit for bosons and fermions"）；**无任何定理覆盖费米**。

⇒ **Q1 答案：Yang–Zhou 不覆盖费米（σ=−1）。"费米版已由 Yang–Zhou 证出"是假命题。但费米版并非"缺失"——它由另一组文献（JXZ/JZ，见 Q4）在 Hilbert 层证出。**

### Q2 Borsoni–Lods 2402.06807 "still missing" 的精确语境

原文逐字（[ar5iv HTML](https://ar5iv.labs.arxiv.org/html/2402.06807)，**Remark 5**，位于 Thm 4 之后、§1.6 Organization 之前）：
- "We point out right away that the rate of convergence to equilibrium established in Theorem 4 is clearly not the optimal rate… such a rate of convergence can be upgraded into an exponential relaxation governed by **the spectral gap of the linearized collision operator**."
- 升级策略分 (a)(b) 两步，其中 (a) = "Show a quantitative exponential rate of convergence to ℳ_ε for **close-to-equilibrium** initial state. This means that one can construct λ>0 and an explicit δ>0 such that ‖f^in−ℳ_ε^{f^in}‖_{L¹_k}≤δ ⟹ ‖f^ε(t)−ℳ_ε^{f^in}‖_{L¹_k}≤C exp(−λt)…"
- 关键句（缺口核心证据）："**A full analysis of the close-to-equilibrium solutions to (BFD Eq.) (i.e. full proof of the above point (a)) is still missing** and is based upon a careful spectral analysis of the linearized operator associated to 𝒬_B^ε around ℳ_ε^{f^in}. We are confident that it can be implemented, **deriving first a spectral gap estimate in a Hilbert setting** and extending then this spectral analysis to the L_k^1 by **factorization and enlargement techniques** following the line of [12, 18]. Notice that such an approach has been successfully applied in the study of the Landau-Fermi-Dirac equation in [2]."

（[12]=Gualdani–Mischler–Mouhot, Mém. SMF 153 (2017)；[18]=Mouhot, CMP 261 (2006)；[2]=Alonso–Bagland–Lods, JDE 270 (2021)。）

**语境判定**：BL 缺的是 (a) 的**完整证明**=「Hilbert 谱隙 + 因子化/放大推广到 L¹_k + 非线性 close-to-equilibrium 定理」三步合成。其中第一步（Hilbert 谱隙）在 BL 投稿时点已由 JXZ JDE 308 (2022) 发表（BL 未引用）；第二步对 BFD **至今无文献**；第三步（齐次 BFD 的 close-to-equilibrium 指数收敛定理）也至今无文献。BL 的"still missing"作为"BFD 谱分析完全空白"的解读**已过时**（2022 年起不再成立）；作为"close-to-equilibrium 全分析（含 L¹_k 推广）缺失"的解读**仍然成立**。

### Q3 Alonso–Bagland–Lods 1904.02394（Landau-FD 模板）移植评估

ABL 谱隙机制的块级结构（[ar5iv HTML](https://ar5iv.labs.arxiv.org/html/1904.02394)，§5/App A/B）：
1. **对称空间**：LFD 线性化算子 L_ε 在 L²(𝔪)、𝔪=ℳ_ε(1−εℳ_ε)=M/(1+εM)² 上对称；Dirichlet 形 𝒟_{ε,γ+2}(h)=½∫𝔪𝔪_*|v−v_*|^{γ+2}|Π(∇h−∇h_*)|²（Thm 5.1 前）。
2. **Poincaré 常数**：Lemma 5.3：∫|∇h|²𝔪 ≥ C_P(ε)∫h²𝔪，C_P(ε)=2b_ε(1+εa_ε)^{−4}（引自其 [22, Cor 3.4]，=JDE 版 [25]）。
3. **Maxwell 情形显式隙**：Prop 5.4：𝒟_{ε,2}(h) ≥ λ₂(ε)‖h‖²_{L²(𝔪)}，λ₂(ε) ≳ 4.686×10⁻⁴ϱ（ε<ε†≈0.6011E^{3/2}ϱ⁻¹）；证明 = [16,14] 熵-熵产生方法的 Maxwell 版（Cramer 法则代数）。
4. **γ=0→γ 比较**：λ_γ(ε)=κ²_ε C_{γ,ε} λ₂(ε)（§5）。
5. **空间放大**：L²(𝔪)→L²(⟨v⟩^k) 经 [20]（GMM 因子化/放大）＋App B（A_ε/B_ε 分解，**Landau 矩阵 𝝈[𝔪] 专属**）。
6. **主结果**：Thm 1.4（L²_k 半群指数衰减）、Thm 1.5（L¹₂ 指数趋衡，ε∈(0,ε‡)）。

**ABL 自己的一句话（移植的钥匙）**：解释为何不走"Boltzmann 擦边极限"路线取谱隙时明说——"This latter method seems non trivial and expensive in our context since, **to the best of our knowledge, no explicit spectral gap estimates are available for the corresponding Boltzmann equation for Fermi-Dirac particles**."（2019/2021 时点；现已过时于"存在性"层面，JXZ/JZ 给的是**非显式** λ>0，见 Q4；"显式常数"层面至今仍缺。）

**移植障碍清单（量子 Boltzmann 费米支线）**：
| # | 障碍 | 哪条文献可解 | 仍需新写的量 |
|---|---|---|---|
| O1 | ABL 的 Dirichlet 形是**微分型**（Landau 椭圆柱），量子 Boltzmann 是**积分型**（−¼Σ W δδ M S(A)²）；Poincaré+Cramer 代数不可直接搬 | 改走经典 Boltzmann 路线：Grad 分解 ν−K + K 紧 + Weyl（**JXZ Prop 2.1 / JZ Prop 2.5 已做**） | 无（此块已被文献覆盖） |
| O2 | ABL 显式常数需 ε∈(0,ε†) 小量子参数；费米 Boltzmann 侧无显式常数版 | 存在性已由 JXZ/JZ（Weyl，非显式）覆盖；显式版无文献 | 可选新写：Yang–Zhou 式费米显式 coercivity（**非本项目必需**，p-9 只需 λ>0） |
| O3 | L²→L¹_k 放大：ABL App B 的 A_ε/B_ε 分解用 Landau 矩阵，Boltzmann 版需重走 Mouhot 2006/GMM 2017 | 方法存在（[12,18]），BFD 版无发表 | 需新写：BFD 的因子化/放大（**BL 缺口 (ii) 本身；量子 p-9 不需要**） |
| O4 | 均衡参数：JXZ/JZ 在归一化 μ=(1+e^{|v|²/2−1})⁻¹ 处证；ABL 在一般 (a_ε,b_ε) 处证 | JXZ 明说"By the appropriate choice of Galilean frame, the Fermi-Dirac distribution can be taken with (f,u,θ)=(1,0,1)" | 需新写（推断级）：一般 (a,b,δ) 转移的显式常数表（核按 θ^{γ/2} 缩放，λ>0 对参数稳健） |
| O5 | 本项目模型：动量格点 + |V̂|²≡1 有界核（弱耦合），文献为 ℝ³ 连续 + 硬球/逆幂律硬势截断核 | 有界核 ⇒ ν 上下有界、K 紧性只更简单（Pitt 判据适用），Weyl 路线逐字适配 | 需新写（推断级）：格点/常数核的逐字适配（与 QUANTUM-STABILITY-LIT §4.4 既有"模型核错配"注记同一事项，方向更有利） |

**结论**：模板可移植性 = **已实现但非经 ABL 的微分路线，而是经经典 Boltzmann 的 Grad/Weyl 路线（JXZ/JZ 已完成）**。ABL 仍可借用的是：FD 平衡参数化与 uniform-in-ε 界（App A/Lemma A.1–A.5）、FD 熵与 CKP 不等式（其 Prop 19 的 BFD 版在 BL 2402.06807 App B）、L¹ 升级的路线图（App B，但需按 [12,18] 重做）。

### Q4 2024–2026 补充检索：费米量子 Boltzmann 均衡谱隙**已发表**（2022/2025，此前九轮未记录）

| 文献 | 关键命题（逐字核对） | 适用范围 |
|---|---|---|
| **N. Jiang, L. Xiong, K. Zhou**, "The incompressible Navier-Stokes-Fourier limit from Boltzmann-Fermi-Dirac equation", J. Differential Equations **308** (2022) 77–129；arXiv:[2102.02656](https://arxiv.org/abs/2102.02656)（[ar5iv](https://ar5iv.labs.arxiv.org/html/2102.02656)） | §2.1 "The most crucial point… L is locally coercive: ⟨Lg,g⟩ ≥ λ\|{I−P}g\|²_ν"；**Prop 2.1**：(i) C₁(1+\|v\|)≤ν(v)≤C₂(1+\|v\|)；(ii) K 在 L²(μ(1−μ)dv) 上**紧**（Pitt 判据 [45]）；(iii) L **对称非负**、Null(L)=span{1,v,\|v\|²}（(2.2)）；(iv) ⟨Lg,g⟩ ≥ λ\|{I−P}g\|²_ν（(2.3)）。证明"parallel to the results in perturbed Boltzmann equation [24] (Glassey)" | **费米**（BFD，1−F 因子）；**硬球** γ=1；平衡 μ=(1+e^{\|v\|²/2−1})⁻¹（"By the appropriate choice of Galilean frame… (f,u,θ)=(1,0,1)"）；权重 L²(μ(1−μ)dv)；守恒核 {1,v,\|v\|²} |
| **N. Jiang, K. Zhou**, "Global well-posedness of Boltzmann-Fermi-Dirac equation for hard potential", Kinetic and Related Models **18**(2) (2025) 148–185；DOI [10.3934/krm.2024014](https://www.aimsciences.org/article/doi/10.3934/krm.2024014) | **Prop 2.5**："For any fixed γ∈[0,1), there exists λ=λ(p)>0 such that ⟨Lg,g⟩ ≥ λ\|P⊥g\|²_{L²_γ} for all g∈L²_v. Proof. By **Weyl's theorem**, the essential spectrum of K is the same as that of L and hence 0 is an isolated point eigenvalue…"（自含证明，非引用） | **费米**；**硬势** γ∈[0,1)（逆幂律 1<p<3，角截断）；同一归一化 μ；守恒核 {1,v,\|v\|²} |
| **N. Jiang, C. Wang, K. Zhou**, "The incompressible Navier-Stokes-Fourier limits from Boltzmann-Fermi-Dirac equation for low regularity data", J. Differential Equations **467** (2026) 114262；arXiv:[2509.21030](https://arxiv.org/abs/2509.21030)（[ar5iv](https://ar5iv.labs.arxiv.org/html/2509.21030)） | **Lemma 2.1 ([32,37])** 汇编：ν 上下界、K 紧、L 对称非正、Ker L=Span{1,v,\|v\|²}√μ_q、**−⟨ℒg,g⟩ ≥ λ‖P₀⊥g‖²_{L²_γ}**（γ∈(0,1]）；其 §1.3 声明"To our best knowledge, there are no results concerning the corresponding spectral analysis for quantum case"（指 ℒ−iv·ξ **组合算子**谱分析的空白，非裸 ℒ 隙的空白） | **费米**；硬球+硬势 γ∈(0,1]；μ=1/(1+e^{\|v\|²/2−1})；μ_q=μ(1−μ)；守恒核同上 |

**覆盖核对（对照本项目需求）**：
- 统计：费米（σ=−1，Pauli 因子 1−F）✓——正是路线 (c) 费米支线。
- 守恒量口径：{1,v,|v|²}（速度图景）＝动量图景 {1,k,ε}（d+2 维）✓——与 QGAP-NUM 修正后的口径一致。
- 规范：JXZ/JZ 的 L 在 L²(μ(1−μ)dv) 中对称非负，其二次型 = 平衡收集形 −¼Σ W δδ M S(A)² 的 (g=h/(μ(1−μ))) 改写；w_M=1/(M(1−M)) 即本项目数值域口径的平衡权重 ✓（QUANTUM-TRAJ-THEORY §1 已建此对应）。
- 核类：文献为硬球/硬势截断核（ℝ³ 连续）；本项目为格点 + |V̂|²≡1 有界核。**逐字覆盖：无**；但有界核使 ν 上下有界、K 紧性（Pitt 判据）只更简单，Grad/Weyl 路线逐字适配（我们推断，方向有利）。
- 平衡参数：文献在归一化 μ 处给隙；一般非退化 FD 平衡 ℳ=M/(1+εM)（含本项目的 (z,β) 参数）经 Galilei+伸缩转移，λ>0 对参数稳健（**我们推断**；JXZ 明说归一化不失一般性，常数显式化需新写）。
- **不覆盖**：(i) L¹_k 因子化/放大（BL 缺口 (ii)，无文献）；(ii) 显式常数 Fermi coercivity（无文献；Yang–Zhou 费米版未写）；(iii) 沿**非平衡**轨线的冻结隙/数值域隙（(f)，无人抢占——JWZ 2026 也只是平衡谱+输运算子组合）。

---

## §2 证明计划（分层；块级标注）

### Tier A（量子 p-9 输入 λ(M)>0，**文献已闭合**，只需注记级补写）

从 −¼Σ W δδ M S(A)² 出发的块计划：

| 块 | 内容 | 状态 |
|---|---|---|
| A1 | 自伴性/非负性：−L_M 在 w_M=1/(M(1−M)) 规范下对称非负 | **已由文献覆盖**：JXZ Prop 2.1 (iii)（硬球）；JZ Prop 2.5（硬势）；本项目动量图景的 (1.43) 动量版已数值复核（QUANTUM-TRAJ-THEORY §1） |
| A2 | 核 = {1,k,ε}（d+2 维） | **已由文献覆盖**：JXZ (2.2) Null(L)=span{1,v,\|v\|²}；QGAP-NUM 数值 n_zeros=d+2 一致 |
| A3 | Grad 分解 L_M = −ν + K，ν 上下有界、K 紧 | **已由文献覆盖**：JXZ Prop 2.1 (i)(ii)（Pitt 判据）；JZ Prop 2.2–2.4（硬势 K 分解与紧性） |
| A4 | Weyl ⇒ 0 是 L_M 的孤立特征值 ⇒ λ(M)>0 | **已由文献覆盖**：JZ Prop 2.5 证明逐字（Weyl 定理 + 核 5 维）；JXZ (2.3) 同 |
| A5 | 归一化 μ → 一般非退化 FD 平衡的参数转移 | **需新写（推断级）**：核按 θ^{γ/2} 缩放、λ(f,θ)>0 对参数稳健；JXZ 仅声明归一化不失一般性，常数表未写 |
| A6 | 格点 + \|V̂\|²≡1 有界核的逐字适配 | **需新写（推断级）**：有界核下 ν≍1、K 为有限秩/HS，A3–A4 只更简单；与 QUANTUM-STABILITY-LIT §4.4 同一注记 |
| A7 | 数值域口径翻译：⟨h,−L_M h⟩_{w_M} ≥ λ(M)‖(I−P)h‖²_{w_M}（p-9 直接输入） | **可推**（A1–A4 + |·|_ν ≥ c\|·\|_{w_M}，ν≥c₀>0；三行） |

### Tier B（BL 口径 L¹_k close-to-equilibrium 全分析；**开放**；量子 p-9 不需要）

| 块 | 内容 | 状态 |
|---|---|---|
| B1 | Hilbert 谱隙 | **已覆盖**（= Tier A，JXZ/JZ） |
| B2 | 因子化/放大推广到 L¹_k（Mouhot 2006/GMM 2017 路线） | **需新写，无文献**（BFD 版未发表；ABL App B 是 Landau 版不可直接搬） |
| B3 | 非线性 close-to-equilibrium 定理合成（L¹_k 指数收敛） | **需新写，无文献**（= BL 的 (a)；这正是 BL 2402.06807 "still missing" 的余下部分） |

### Tier C（可选：显式常数 Fermi coercivity，Yang–Zhou 费米版）

**需新写，无文献**。要点：Yang–Zhou Thm 1.1 的费米改写应为 ℳ_ρ=ρμ/(1+ρμ)、𝒩=√(ℳ(1−ℳ))，且**无 BEC 退化**——(1−ρ) 因子被 (1+ρμ)^{-1}∈(0,1] 取代，下界更简单；上层与经典算子比较的 U_δ 截断机制可逐段搬。**非本项目必需**（p-9 只需 λ>0；数值侧 λ/ρ≈0.59–0.63 的显式常数可另走）。

### Landau-FD 模板块级对应表

| ABL 块 | 量子 Boltzmann 费米对应 | 状态 |
|---|---|---|
| L²(𝔪) 对称（Thm 5.1 前） | w_M 规范对称（A1） | 文献已覆盖（JXZ/JZ） |
| Poincaré C_P(ε)（Lemma 5.3） | 由 Weyl 孤立性取代（无微分结构，不需要 Poincaré） | 不适用（结构差异） |
| Maxwell 显式隙（Prop 5.4） | 无对应显式版 | 可选 Tier C |
| γ=0→γ 比较 | 硬球→硬势已由 JZ 直接做（Weyl） | 文献已覆盖 |
| App B 放大（Landau 矩阵专属） | B2（Mouhot/GMM 路线重做） | 需新写（Tier B） |
| Thm 1.5 L¹₂ 指数趋衡 | B3 | 需新写（Tier B） |
| App A FD 界/Lemma A.1–A.5 | 均衡参数界（BL 2402.06807 App C 已有 BFD 版） | 已覆盖 |

---

## §3 URL 级证据表

| 文献 | URL | 定理/命题/节 | 适用范围 | 对 λ(M)>0 费米版的覆盖 |
|---|---|---|---|---|
| Yang–Zhou 2212.03531 = JFA 286(2024) 110197 | [arXiv](https://arxiv.org/abs/2212.03531) / [ar5iv](https://ar5iv.labs.arxiv.org/html/2212.03531) | Thm 1.1 (1.46)；算子 (1.2)；平衡 (1.28) | **仅玻色**；逆幂律无角截断 γ∈(−3,0], s∈(0,1)；BEC 前 0≤ρ<1 | **不覆盖费米**（Q1） |
| Borsoni–Lods 2402.06807 = JFA 287(9) (2024) | [arXiv](https://arxiv.org/abs/2402.06807) / [ar5iv](https://ar5iv.labs.arxiv.org/html/2402.06807) | Thm 4 (1.22)/(1.23)；**Remark 5**（"still missing"原句） | 费米；硬势截断核 γ∈(0,1]；ε∈(0,ε^in] 均匀 | 缺口声明（Q2）；其 (i) 子步骤已被 JXZ/JZ 覆盖 |
| Alonso–Bagland–Lods 1904.02394 = JDE 270 (2021) 596–663 | [arXiv](https://arxiv.org/abs/1904.02394) / [ar5iv](https://ar5iv.labs.arxiv.org/html/1904.02394) | Thm 1.4/1.5；Thm 5.1；Lemma 5.3；Prop 5.4；App B | Landau-**FD**（费米 Landau）；硬势 γ∈(0,1]；ε∈(0,ε†) | 模板（Q3）；非量子 Boltzmann 的直接覆盖 |
| **Jiang–Xiong–Zhou JDE 308 (2022) 77–129** | [arXiv:2102.02656](https://arxiv.org/abs/2102.02656) / [ar5iv](https://ar5iv.labs.arxiv.org/html/2102.02656) | **Prop 2.1**（§2.1，coercivity (2.3)） | **费米**；硬球；μ=(1+e^{\|v\|²/2−1})⁻¹；L²(μ(1−μ)dv) | **λ>0 已证（Hilbert 层）** |
| **Jiang–Zhou KRM 18 (2025) 148–185** | [DOI 10.3934/krm.2024014](https://www.aimsciences.org/article/doi/10.3934/krm.2024014)（HTML 版） | **Prop 2.5**（Weyl 自含证明） | **费米**；硬势 γ∈[0,1)；逆幂律 1<p<3 | **λ>0 已证（Hilbert 层，硬势）** |
| **Jiang–Wang–Zhou JDE 467 (2026) 114262** | [arXiv:2509.21030](https://arxiv.org/abs/2509.21030) / [ar5iv](https://ar5iv.labs.arxiv.org/html/2509.21030) | **Lemma 2.1 ([32,37])**（§2.1） | **费米**；硬球+硬势 γ∈(0,1] | 汇编确认（Q4 的核心发现） |
| ABL 的 [22]（=JDE 版 [25]） | ——（ABL 参考文献） | LFD 非定量线性化谱隙（ε=1，紧凑性/Weyl） | Landau-FD | 引用身份本轮未定（ar5iv 页截断未及文献节；非实质缺口，ABL Thm 1.4 定量版为 ABL 自证） |

---

## §4 来源所说 vs 我们推断（关键分离）

- "Yang–Zhou 只研究玻色算子、费米不在其覆盖内"=**来源逐字**（摘要+ (1.2)+(1.28)+全文无费米定理）。
- "JXZ Prop 2.1 / JZ Prop 2.5 给出费米均衡谱隙 λ>0"=**来源逐字**（命题+证明原文已核对）。
- "BL 'still missing' 指的是 close-to-equilibrium 全分析（L¹_k 口径），非裸 Hilbert 谱隙"=**我们推断**（基于 Remark 5 的 (a) 措辞 + JXZ 2022 已存在的事实；BL 未引用 JXZ，故其"基于 careful spectral analysis"的措辞在 Hilbert 层已过时）。
- "归一化 μ 的隙可转移到一般非退化 FD 平衡、λ 对参数稳健"=**我们推断**（JXZ 声明归一化不失一般性；Weyl 路线的输入 ν 界/K 紧性/核维数对参数稳健；常数显式化未写）。
- "格点 + |V̂|²≡1 有界核的逐字适配更简单"=**我们推断**（与 QUANTUM-STABILITY-LIT §4.4 模型核错配注记同向）。
- "显式常数 Fermi coercivity（Yang–Zhou 费米版）无文献"=**检索结论**（2024–2026 未发现；ABL 2019 句支持）。
- "L¹_k 因子化/放大（BFD 版）无文献、齐次 BFD close-to-equilibrium 定理无文献"=**检索结论**（截至 2026-12 检索未见；BL 2402.06807 是代数速率，不闭合此缺口）。

**对既有文件的修正建议（勿推翻，仅更新）**：
1. `QUANTUM-STABILITY-LIT.md` §2 矩阵 (e) 费米列：由"缺失（文献明说）"改为"**已证（Hilbert 层）：JXZ JDE 308(2022) Prop 2.1 / JZ KRM 18(2025) Prop 2.5**；BL 'still missing' 的口径 = close-to-equilibrium L¹_k 全分析（其 (ii) 步仍缺），量子 p-9 不需要"。§1 #12 的"缺口明说"注同步改口径。
2. `QUANTUM-TRAJ-THEORY.md` §3 块 (5) "λ(M)>0 费米文献级补证=低风险遗留项"：改为"**已由 JXZ/JZ/JWZ 覆盖（Hilbert 层）**；遗留仅 A5/A6 注记级适配"。
3. `HANDOFF-HILBERT6.md` §3 第 10 条 (iv) 的"费米全绿缺均衡隙文献级证"：改为"费米均衡隙文献级已证（JXZ/JZ），缺的只是 BL 口径 L¹_k 升级（非 p-9 必需）"。

**边界**：数值 SUPPORT（QGAP-NUM）≠证明；本稿的"已证"仅指 Hilbert 层 λ(M)>0（文献命题级核对，非全文形式化复读）；一般参数转移常数与格点适配为推断级；JXZ/JZ 的 λ 为非显式常数（Weyl），不含显式下界公式。

*检索方式：built-in web_search（多组查询）+ web_fetch（arXiv abs/HTML、ar5iv 全文、aimsciences HTML、出版记录）；引文逐字取自 ar5iv/arXiv HTML 原文。2026-12-29，角色 verify-fermigap-lit（第十轮，线 B 并行项 c-stage3）。*
