# 量子 p-9 输入矩阵：均匀量子玻尔兹曼方程趋衡与稳定性文献核实（第九轮线 B 路线 (c) 输入）

> 角色 verify-qstab-lit。任务：核实经典 p-9 算子范数收敛引理（LAB.md 循环 #26：L¹ 趋衡 + 质量/能量守恒 ⇒ ‖L_{f(t)}−L_M‖→0（算子范数）⇒ 冻结隙 λ(f(t))→λ(M)=λ₀>0 ⇒ 轨线隙最终 ≥λ₀/2）在量子版（Uehling–Uhlenbeck/Nordheim，σ=±1）所需的全部文献事实。每条结论标 URL+作者+年份，区分"来源所说"与"我们推断"。**不把文献结果写成我们的证明。**

---

## §0 判定

**量子 p-9 模板【部分可行】**。逐项结论：

- **费米支线：输入全绿（第十轮更新）**。原判"唯一缺项=平衡态线性化谱隙文献级结果"已被第十轮文献核查闭合：费米 Hilbert 层谱隙 λ(M)>0 已由 Jiang–Xiong–Zhou JDE 308(2022) Prop 2.1（硬球）/Jiang–Zhou KRM 18(2025) Prop 2.5（硬势，Weyl 自含）/Jiang–Wang–Zhou JDE 467(2026) Lemma 2.1 证出（守恒核 {1,v,|v|²}、L²(μ(1−μ)) 规范 = 本项目 w_M 口径；Borsoni–Lods 2024 的 "still missing" 指 L¹_k close-to-equilibrium 全分析（因子化/放大步仍缺），量子 p-9 不需要——详见 QUANTUM-FERMI-GAP-LIT.md）。良态性、L¹₂ 强趋衡、矩界、沿轨线 L∞ 界（泡利 0≤f≤ε⁻¹ 免费）全部已证。
- **玻色次临界支线：趋衡与加权 L¹ 收敛已证（Lu 2005，各向同性 + 截断硬势/硬球），但"沿轨线 L∞ 界"缺失**——超临界情形 L∞ 有限时间 blow-up 已证（Escobedo–Velázquez 2014），次临界全局 L∞ 界无文献。p-9 引理的"核界"步骤对玻色没有现成输入，需新引理或换路线。这是玻色支线最锋利的缺口。
- **(f)（非平衡附近线性化稳定性/数值域隙）确认文献缺失**——与预期一致，这正是路线 (c) 的开放步，未被任何已发表结果抢占。
- **(g) 2024–2026 传播混沌前沿只推进到"低能态附近"**（Cárdenas–Chen JSP 2026：Fermi 球微扰），一般均匀初值仍无条件化（Chen–Holmer 2312.08239）/近平衡（MNST 2605.13499）之外的结果。

---

## §1 勘界表

| # | 文献 | 结果（regime） | 对量子 p-9 的贡献 | URL |
|---|---|---|---|---|
| 1 | **X. Lu**, "A modified Boltzmann equation for Bose–Einstein particles…", J. Stat. Phys. 98(5-6), 1335–1394 (2000) | 各向同性 Bose 修正 BE：熵恒等式、温度条件、速度集中、biting-weak 收敛到平衡 | (a)(b) Bose 起源；速度集中 = 紧性输入 | [unibo 目录](https://serials.cib.unibo.it/cgi-ser/start/it/spogli/df-s.tcl?prog_art=7102670)；[Saint-Raymond 综述引](https://www.sciencedirect.com/science/article/pii/S1631070504000064) |
| 2 | **X. Lu**, "On isotropic distributional solutions to the Boltzmann equation for Bose–Einstein particles", J. Stat. Phys. 116(5-6), 1597–1649 (2004) | 各向同性正 Borel 测度解：弱拓扑稳定性、保质量/能量的全局存在、矩产生 | (a)(d) Bose 弱解全局存在 + 矩产生 | [DOI 10.1023/B:JOSS.0000041750.11320.9c](https://openurl.ebsco.com/c/t4a2lo/EPDB%3Agcd%3A14%3A21176750/detailv2?sid=ebsco%3Aplink%3Aresult-item&id=ebsco%3Adoi%3A10.1023%2FB%3AJOSS.0000041750.11320.9c&bquery=AU%20Lu%2C%20Xuguang&page=1&link_origin=none&searchDescription=Lu%2C%20Xuguang&crl=f) |
| 3 | **X. Lu**, "The Boltzmann equation for Bose–Einstein particles: Velocity concentration and convergence to equilibrium", J. Stat. Phys. 119(5-6), 1027–1067 (2005) | **截断硬势 + 硬球、各向同性**：解在**加权测度 (ϱ+\|v\|²)dv 的 L¹ 拓扑**下收敛到 BE 分布，ϱ=1 当 T≥T_c，ϱ=0 当 T<T_c；T<T_c 时 {|v|≤δ(t)} 区域收敛 ⇒ 凝聚 | (b)(c) Bose 次临界的核心锚：**∫(1+\|v\|²)|f−M|→0 已证**（T≥T_c 分支） | [Springer 摘要](https://rd.springer.com/article/10.1007/s10955-005-3767-9)；DOI 10.1007/s10955-005-3767-9 |
| 4 | **M. Escobedo, S. Mischler, J.J.L. Velázquez**, "Singular solutions for the Uehling–Uhlenbeck equation", Proc. Roy. Soc. Edinburgh Sect. A 138(1), 67–107 (2008) | 存在 k→0 时 ~k^{−7/6} 的解 | (a) Bose 弱解**非唯一**（与 Lu 型正规解并存）⇒ 良态性只能声明在限定类 | [Cambridge Core](https://homsy-staging.cambridgecore.org/core/journals/proceedings-of-the-royal-society-of-edinburgh-section-a-mathematics/article/abs/singular-solutions-for-the-uehlinguhlenbeck-equation/9FFCE3347BA335F81FE7D81F759D63F6) |
| 5 | **M. Briant, A. Einav**, "On the Cauchy Problem for the Homogeneous Boltzmann–Nordheim Equation for Bosons: Local Existence, Uniqueness and Creation of Moments", J. Stat. Phys. 163(5), 1108–1156 (2016) | d≥3，L∞(1+\|v\|^s) 初值（有限质量/能量）：**局部时间**存在唯一 + 任意阶矩瞬时产生 | (a)(d) Bose 局部 L∞ 传播 + 矩产生（全局 L∞ 界**没有**） | [DOI 10.1007/s10955-016-1517-9](https://www.repository.cam.ac.uk/items/b7d4831f-6695-4a3a-b67a-878e3d9e5e92)；[hal-01492026](https://hal.science/hal-01492026v1/preview/homogeneousBN_final.pdf) |
| 6 | **M. Escobedo, J.J.L. Velázquez**, "On the Blow Up and Condensation of Supercritical Solutions of the Nordheim Equation for Bosons", Comm. Math. Phys. 330, 331–365 (2014) | 各向同性 Nordheim：若 (ρ,E) 使平衡含 Dirac 质量，则有界初值解 **L∞ 有限时间 blow-up**；测度弱解**有限时间形成原点 Dirac 质量** | (a)(d) 超临界不可声明；给出超/次临界分界的平衡判据 | [Springer](https://rd.springer.com/article/10.1007/s00220-014-2034-9) |
| 7 | **M. Escobedo, S. Mischler, M.A. Valle**, "Homogeneous Boltzmann equation in quantum relativistic kinetic theory", EJDE Monograph 4 (2003) | Bose/Fermi/光子–电子、Compton/Kompaneets；**低能碰撞截面非物理截断下**均匀 Cauchy 问题良态、弱意义趋衡（带奇异性） | (a) Bose 良态性的截断版本；显示无截断全局良态性困难 | [EJDE 原文](http://www.emis.mi.sanu.ac.rs/EMIS/journals/EJDE/Monographs/04/escobedo-tex) |
| 8 | **J. Dolbeault**, "Kinetic models and quantum effects: A modified Boltzmann equation for Fermi-Dirac particles", Arch. Ration. Mech. Anal. 127(2), 101–131 (1994) | 费米修正 BE：Cauchy 问题、动能、熵、H 定理、经典极限 | (a) Fermi Cauchy 理论源头 | [Zenodo 开放 PDF](https://zenodo.org/records/886461)；Borsoni–Lods 引 [11] |
| 9 | **X. Lu**, "On spatially homogeneous solutions of a modified Boltzmann equation for Fermi-Dirac particles", J. Stat. Phys. 105(1-2), 353–388 (2001) | Fermi 修正 BE 空间均匀解存在性 | (a) Fermi | （Borsoni–Lods 引 [16]） |
| 10 | **X. Lu, B. Wennberg**, "On stability and strong convergence for the spatially homogeneous Boltzmann equation for Fermi-Dirac particles", Arch. Ration. Mech. Anal. 168(1), 1–34 (2003) | 截断核：任意有限时间区间 L¹ 强稳定性；硬势/Maxwell 势在**高温条件**下 L¹ 强收敛到平衡 | (a)(b)(c) Fermi 强收敛（高温） | [zbMATH Zbl 1044.76058](https://zbmath.org/?q=an:1044.76058) |
| 11 | **B. Liu, X. Lu**, "On the convergence to equilibrium for the spatially homogeneous Boltzmann equation for Fermi-Dirac particles", J. Stat. Phys. 190(8), Paper 139 (2023)；arXiv:2212.09287 | 一般初值：**强 + 时间平均强收敛**到 FD 平衡；核含较弱角截断的 Coulomb 势；用完全正核比较避免三次碰撞积分 | (b)(c) Fermi 核心锚：lim ‖f(t)−ℳ_ε‖_{L¹₂}=0（含能量权） | [ar5iv](https://ar5iv.labs.arxiv.org/html/2212.09287)；Borsoni–Lods Thm 1 全文引用 |
| 12 | **T. Borsoni, B. Lods**, "Quantitative relaxation towards equilibrium for solutions to the Boltzmann-Fermi-Dirac equation with cutoff hard potentials", arXiv:2402.06807 (2024) | **首个定量结果**：BFD 截断硬势的代数（非指数）趋衡速率；uniform-in-ε L∞ 界；明说 close-to-equilibrium 谱分析 "still missing" | (b)(d)(e)(f) Fermi 定量趋衡 + L∞ 界 + 缺口明说 | [ar5iv](https://ar5iv.labs.arxiv.org/html/2402.06807) |
| 13 | **J. Wang, L. Ren**, "Global existence and stability of solutions of spatially homogeneous Boltzmann equation for Fermi-Dirac particles", J. Funct. Anal. 284(1), 109737 (2023) | 硬球 Fermi-BE：经典解全局存在唯一 + L∞、L³₁ 估计 + 解稳定性（经中间经典 Boltzmann 方程比较） | (a)(d) Fermi 硬球全局良态 + 矩界 | [zbMATH Zbl 07616887](https://zbmath.org/?q=an%3A7616887) |
| 14 | **T. Yang, Y.-L. Zhou**, "An explicit coercivity estimate of the linearized quantum Boltzmann operator without angular cutoff", arXiv:2212.03531 = J. Funct. Anal. 286(1), art. 110197 (2024) | 线性化量子 Boltzmann–**Bose** 算子显式 coercivity（无角截断），**fugacity 显式依赖**（BEC 前）；扰动框架下非齐次 QB-Bose 全局良态 + BE 平衡稳定性 | (e) Bose 谱隙锚（不必重查，按 task 指示引用） | [arXiv:2212.03531](https://arxiv.org/abs/2212.03531)；[JFA 记录](https://www.nstl.gov.cn/search.html?t=JournalPaper,ProceedingsPaper,DegreePaper&q=RWluc3RlaW4tQm9sdHptYW5uIHN5c3RlbQ) |
| 15 | **R. Alonso, V. Bagland, B. Lods**, "Long time dynamics for the Landau-Fermi-Dirac equation with hard potentials", arXiv:1904.02394（JDE 2021） | Landau–FD：矩/Sobolev 一致界 + **指数松弛**到 FD 统计，对量子参数一致 | (e) 对照锚：Landau-FD 线性化谱隙已有，BFD 没有 | [arXiv:1904.02394](https://arxiv.org/abs/1904.02394) |
| 16 | **E. Cárdenas, T. Chen**, "Quantum Boltzmann dynamics and bosonized particle-hole interactions in fermion gases", arXiv:2306.03300 = J. Stat. Phys. 193(1), Paper 1 (2026) | **Fermi 球微扰初值**（低温、粒子–空穴玻色化）：小耦合下动量分布有效动力学 = 离散量子玻尔兹曼碰撞算子（严格） | (g) 2024–2026 新导出结果仍在"低能态附近" regime | [arXiv:2306.03300](https://arxiv.org/abs/2306.03300) |
| 17 | **L.-B. He, X. Lu, M. Pulvirenti**, "On semi-classical limit of spatially homogeneous quantum Boltzmann equation: weak convergence", Comm. Math. Phys. 386(1), 143–223 (2021) | 均匀 QBE 半经典极限弱收敛；使用 |V̂|² 型核 | 模型核映射注记（有界核 regime 可处理性支持） | [Borsoni–Lods 引 [13]](https://ar5iv.labs.arxiv.org/html/2402.06807) |

**来源所说 vs 我们推断**（关键处）：
- "Lu 2005 在加权 (ϱ+|v|²) 测度 L¹ 中收敛、ϱ=1 当 T≥T_c"是 **Springer 摘要逐字**；"这正是 p-9 的 Vitali 输入"是**我们推断**。
- "Borsoni–Lods 说 BFD close-to-equilibrium 分析 still missing"是**来源明说**（原文 "A full analysis of the close-to-equilibrium solutions … is still missing"）；"因此 Fermi 线性化谱隙文献级缺失"曾是**我们据此推断**——**第十轮核实后作废**：其 (i) 子步（Hilbert 谱隙）已被 JXZ JDE 308(2022) Prop 2.1 / JZ KRM 18(2025) Prop 2.5 覆盖（BL 未引用）；仍缺的只是 (ii) L¹_k 因子化/放大 + 非线性合成（QUANTUM-FERMI-GAP-LIT.md §1 Q2）。
- "R8 #10 的 JFA 2023 PII S0022123623003543 即 Wang–Ren JFA 284(1) 109737、非 coercivity 文献"是**我们推断**（PII 年份+卷号吻合；coercivity 锚应为 Yang–Zhou JFA 2024），请 lead 复核。

---

## §2 量子 p-9 输入矩阵

经典机制（LAB #26）分步映射。所需事实 = (a) 全局良态 → (b) L¹/强趋衡 → (c) 加权收敛（Vitali）→ (d) 沿轨线界（核界）→ (e) λ(M)=λ₀>0（冻结隙）→ 结论：λ(f(t))→λ₀。

| 需求 | 费米（σ=−1，0≤f≤1） | 玻色次临界（σ=+1） |
|---|---|---|
| (a) 全局良态性 | 【已证】Lu JSP 105(2001) 存在；Lu–Wennberg ARMA 168(2003) 唯一/稳定（截断核）；Wang–Ren JFA 284(2023) 硬球全局经典解；Borsoni–Lods App B Thm 6（截断硬势唯一保守解+熵恒等式） | 【部分】Lu JSP 98(2000)/116(2004) 各向同性测度解全局存在（保质量/能量）；Briant–Einav JSP 163(2016) 仅**局部**（L∞(1+|v|^s) 类）；无截断全局经典良态**缺失**；EMV 2008 奇异解 ⇒ 弱类非唯一 |
| (b) L¹/强趋衡 | 【已证】Lu–Wennberg 2003（硬/Maxwell 势，高温，L¹ 强）；Liu–Lu JSP 190(2023)：一般初值强+时间平均强收敛，lim‖f(t)−ℳ_ε‖_{L¹₂}=0（Borsoni–Lods Thm 1 引用） | 【已证（各向同性）】Lu JSP 119(2005)：截断硬势+硬球，L¹ 收敛到 BE 分布。非各向同性一般数据：**缺失** |
| (c) 能量/高阶矩收敛（Vitali 输入） | 【已证】L¹₂ 强收敛即加权 (1+|v|²) 收敛；矩一致产生（Wang–Ren L³₁；Borsoni–Lods Prop 18 uniform-in-ε） | 【已证】Lu 2005 加权 (ϱ+|v|²)dv、T≥T_c 时 ϱ=1 ⇒ **∫(1+|v|²)|f−M|→0**（正是 p-9 需要的形式）。T<T_c 分支 ϱ=0 ⇒ 凝聚，声明域外 |
| (d) 沿轨线 L∞/矩界（核界输入） | 【已证】0≤f≤ε⁻¹ 免费；Borsoni–Lods Thm 5：uniform-in-time 显式 L∞ 界；矩界 Prop 18 | 【缺失/部分】局部 L∞ 传播+矩产生（Briant–Einav）；矩传播 s>2（Lu，各向同性）；**全局 L∞ 界无文献**；超临界 L∞ 有限时间 blow-up（Escobedo–Velázquez 2014）。→ p-9"核界"步骤对玻色无现成输入，需新引理 |
| (e) 平衡态线性化谱隙 | 【已证（Hilbert 层），第十轮更新】Jiang–Xiong–Zhou JDE 308(2022) 77–129 Prop 2.1（硬球，coercivity ⟨Lg,g⟩≥λ‖{I−P}g‖²_ν）；Jiang–Zhou KRM 18(2)(2025) 148–185 Prop 2.5（硬势 γ∈[0,1)，Weyl 自含证明）；Jiang–Wang–Zhou JDE 467(2026) 114262 Lemma 2.1 汇编。核 {1,v,\|v\|²}、权重 L²(μ(1−μ))（= w_M 规范）。【仍缺（非 p-9 必需）】BL 口径 L¹_k 因子化/放大+非线性合成；显式常数 Fermi coercivity | 【已证】Yang–Zhou JFA 286(1) 2024：显式 coercivity，fugacity 依赖；**隙随 fugacity→1（T↓T_c）退化** ⇒ 均匀 λ₀>0 需距临界正距离 |
| (f) 非平衡附近线性化/非自治/数值域隙 | 【缺失（确认）】未检索到任何沿非平衡 f(τ) 线性化稳定性/数值域隙文献；Yang–Zhou 仅平衡扰动；Borsoni–Lods 为全局熵法。经典侧同样缺失（记忆–耗散猜想）。**= 我们的开放步，未被抢占** | 同左 |
| (g) 2024–2026 动理学时间传播混沌（均匀初值、超近平衡） | 【缺失/开放】新结果 Cárdenas–Chen JSP 193(2026)：仅 Fermi 球微扰（低能）；Chen–Holmer 2312.08239 条件化；MNST 2605.13499 近平衡两点关联；Buttà–Pulvirenti 2026 综述仍称一般未解决；Hu–Rosenhaus 2503.09932 为物理层（hep-th，非严格） | 同左（Chen–Hott 2023/2025 近 BEC 第三阶展开为 regime 限定的导出） |

**矩阵小结（对 p-9 引理的逐块供应）**：
- 费米：质量/能量守恒 + (c) 加权 L¹ 收敛 + (d) L∞ 界 ⇒ 算子范数收敛 ‖L_{f(t)}−L_M‖→0 的各输入**齐备**；λ(M)>0 已证（Hilbert 层，(e) 第十轮更新，JXZ/JZ/JWZ）。冻结隙结论对费米支线**可推**。
- 玻色次临界：守恒 + (c) 加权 L¹ 收敛（Lu 2005）齐备；(e) λ(M)>0 齐备（Yang–Zhou，距临界有下界）；**缺口 = (d)**：无沿轨线 L∞ 界，二次系数 f·f̄ 的算子范数连续性不能照搬。可行替代：①证明次临界各向同性轨线的全局 L∞ 界（无文献，新工作）；②重新设计核界引理，只用 L¹₂ 收敛 + 质量抵消 + 增益项结构（新工作）。两条都是真研究步，非照抄。

---

## §3 玻色次临界/超临界精确分界声明

设均匀各向同性玻色气，密度 ρ、能量 E（温度由 E 与 ρ 决定）。以 BE 平衡族 M_{T,μ}(k)=1/(e^{(ε(k)−μ)/T}−1)（μ<0）为判据：

- **次临界** ⇔ 存在 μ<0 使 M_{T,μ} 匹配 (ρ,E)（无 Dirac 分量）⇔ **T≥T_c(ρ)**（Lu 2005 的 ϱ=1 分支）。此 regime 内 Lu 2005 给加权 L¹ 收敛，Yang–Zhou 给正谱隙（随 μ↑0⁻ 退化）。
- **超临界** ⇔ 不存在上述平衡；匹配 (ρ,E) 的平衡族**含 δ(k) Dirac 质量**（Escobedo–Velázquez 2014 的表述："values of the energy and particle density … where the corresponding equilibria contain a Dirac mass"）。此 regime：L∞ 有限时间 blow-up + 测度解有限时间形成原点 Dirac 质量（Escobedo–Velázquez 2014）；Lu 2005 的 ϱ=0 分支（加权 |v|² 度量 + {|v|≤δ(t)} 区域凝聚）。
- **量子 p-9 声明域** = 次临界**且距临界有正距离**（两点原因：冻结隙 λ(M) 随 T↓T_c 退化 ⇒ 均匀 λ₀ 需 T−T_c≥δ；接近临界时 Briant–Einav 局部理论的时间区间与 blow-up 机制相邻）。声明域外不承诺。
- **费米对应分界**（对称记录）：0≤f≤ε⁻¹ 强制 r_E:=E/T_Fermi ≥ 2/5；r_E>2/5 ⇔ 唯一非退化 FD 平衡（声明域）；r_E=2/5 ⇔ 饱和态 F_ε（退化 Fermi 球，Borsoni–Lods (1.9)），Liu–Lu 收敛陈述针对非退化情形，退化情形不在声明域。

---

## §4 未决点

1. **玻色 (d) 缺口的两条修复路线**（§2 小结）：(i) 次临界各向同性轨线全局 L∞ 界的证明（无文献、新工作）；(ii) 免 L∞ 的核界引理（只依赖加权 L¹ 收敛+质量抵消+增益项结构）。后者与经典 p-9 引理的"质量抵消+Vitali+核界"三分结构对应，是路线 (c) 的量子版真难点。
2. **费米 (e) 补证**：~~BFD 线性化算子围绕 FD 平衡的谱隙/coercivity 文献级证明（Borsoni–Lods 明说缺失、路线明确；Landau-FD 版可作模板）~~ **第十轮已闭合（Hilbert 层）**：JXZ JDE 308(2022) Prop 2.1 / JZ KRM 18(2025) Prop 2.5 / JWZ JDE 467(2026) Lemma 2.1（见 QUANTUM-FERMI-GAP-LIT.md）。剩余（可选、非 p-9 必需）：BL 口径 L¹_k 因子化/放大 + 显式常数 Fermi coercivity。
3. **各向同性假设**：Lu 2005 的 Bose 加权 L¹ 收敛要求各向同性；一般均匀初值的 Bose 趋衡无 L¹ 级结果。量子 p-9 玻色支线目前只能声明各向同性（或另证非各向同性趋衡——大缺口）。
4. **模型核错配**：文献（Lu/Briant–Einav/Borsoni–Lods/Yang–Zhou）多为硬势/截断核或硬球；R8 §2 的弱耦合模型核为 |V̂(k−k₃)|²（短程有界）。有界核通常比硬势更容易（He–Lu–Pulvirenti 2021 用此类核做过半经典弱收敛），但 (b)(c) 对有界核的逐项平移**未逐条核对**，需在执行层验证。
5. **近临界窗口**：T−T_c≥δ 的均匀 λ₀ 下界是否与 δ 的显式关系可量化（Yang–Zhou 的 fugacity 依赖估计给出 (1−ρ)^{3+2a} 型系数，见 [arXiv:2212.03531 式 (2.66)](https://arxiv.org/abs/2212.03531)——**来源所见**，未复算）。

---

## §5 检索与证据纪律

- 方法：built-in `web_search` 多查询（国际文献优先）+ `web_fetch`（arXiv abs、ar5iv HTML、Springer 摘要页、zbMATH、Cambridge Core、Zenodo）。同一失败 URL 不重试超过 2 次：`ugr.es/~edp/Ireneo07/Escobedo.pdf` fetch 失败 1 次后改用搜索摘要 + 出版版 Proc. RSE A 138 (2008) 核对；`hal.science` 直连被 Anubis 拦截 1 次后改用其预览 PDF 首页的搜索片段（得 Briant–Einav 标题/作者/页码）。
- 摘要级核对的条目：#1、#2、#9、#13（未取全文）；全文/大段核对的条目：#3（Springer 摘要）、#12（ar5iv 全文）、#14（arXiv abs + 出版记录）、#16（arXiv abs）。Liu–Lu Thm 1 的精确表述经 Borsoni–Lods 全文引用核验（二手引用，一手为 JSP 190(8):139）。
- "来源所说"与"我们推断"已在 §1 末逐条分离；§2 的【可推】与【缺失】列均注明推理或缺什么。
