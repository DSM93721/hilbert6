# 量子玻尔兹曼（弱耦合）第八轮：文献勘界 + 精确开放命题 + 最便宜可证伪子攻击

> 角色 verify-qboltz，第八轮线 B。本稿只做三件事：判定开放/部分/已解决、写出精确开放命题、选一条最便宜可证伪子攻击并给执行计划。**所有文献结论标注 URL 并区分"来源所说"与"我们推断"；不把文献结果写成我们的证明。**

---

## §0 判定

**自洽非线性量子玻尔兹曼（弱耦合）在动理学时间 τ=λ²t 上的传播混沌，仍未无条件解决——仍开放。**

但边界已被 2023–2026 的三条新结果**高度收窄**，量子侧已推进到与经典链（本项目的 (REC') 工作）**同一阶段**：

1. **近平衡格已闭合**：Madsen–Nam–Spohn–Tran（2026）证明弱耦合费米气在**近平衡初值**下，动理学时间上的两时刻两点时间关联函数可被 Boltzmann–Nordheim 算子在平衡态的碰撞频率完全决定，settling Lukkarinen–Spohn 的预测。→ 这是**线性化/近平衡**结果，不是一般非线性传播混沌。
2. **一般格被归约到一条"最优正则性界"**：Chen–Holmer（2023）在**假设**一条物理且最优的正则性界下严格导出量子玻尔兹曼方程，并证明低于该阈值时极限方程 ill-posed。→ 传播混沌仍未无条件证，但已归约到单一正则性假设。
3. **源级确认仍开放**：Buttà–Pulvirenti（2026）综述明确写"从量子粒子系统在弱耦合极限导出玻尔兹曼方程**仍是具有挑战性的、一般未解决的问题**"，只给"部分结果与想法"。

因此：**部分解决（近平衡/线性化 + 条件化归约），自洽非线性一般情形仍开放。** 这恰是经典链里"近平衡 (REC') 已由 2012.03813 闭合、一般非平衡开放"的量子镜像。

---

## §1 勘界表

| # | 文献 | 结果（regime） | 对判定贡献 | URL |
|---|---|---|---|---|
| 1 | **Buttà–Pulvirenti 2026** "On the Boltzmann equation for quantum systems", Bull. Inst. Math. Acad. Sinica (N.S.) 21:3, 311–338, DOI 10.21915/bimas.2026302 | 综述：弱耦合导出"一般未解决"，给部分结果与想法 | 源级确认**开放** | [iris.uniroma1.it handle 11573/1775937](https://iris.uniroma1.it/handle/11573/1775937) |
| 2 | **Madsen–Nam–Spohn–Tran** arXiv:2605.13499 (v1 2026-05, v2 2026-11) "On the asymptotic behavior at the kinetic time of a weakly interacting Fermi gas" | **近平衡**两时刻两点时间关联，领头阶=平衡态 Boltzmann–Nordheim 碰撞频率；settles Lukkarinen–Spohn 预测 | **近平衡格闭合**（线性化） | [arXiv:2605.13499](https://arxiv.org/abs/2605.13499)；[ar5iv](https://ar5iv.labs.arxiv.org/html/2605.13499) |
| 3 | **Lukkarinen–Spohn** arXiv:0807.5072, J. Stat. Phys. 134 (2009) 1133–1172 "Not to normal order" | Nordheim–Boltzmann 导出笔记；把难点定位到"两点函数须被精确控制" | 非线性难题的定位源头 | [arXiv:0807.5072](https://arxiv.org/abs/0807.5072)；[ar5iv](https://ar5iv.labs.arxiv.org/html/0807.5072) |
| 4 | **Chen–Holmer** arXiv:2312.08239 (2023) "The Derivation of the Boltzmann Equation from Quantum Many-body Dynamics" | **假设**最优正则性界 ⇒ 导出量子玻尔兹曼；低于阈值 ill-posed；有限 N 下二体分子混沌从不成立 | **条件化归约**：传播混沌 ⇔ 单一正则性界 | [arXiv:2312.08239](https://arxiv.org/abs/2312.08239)；[HTML](https://arxiv.org/html/2312.08239v2) |
| 5 | **Benedetto–Castella–Esposito–Pulvirenti** math-ph/0301025 | 弱耦合 Duhamel 迭代；**仅短时**子级数收敛到玻尔兹曼（Fermi 黄金规则速率恢复） | 短时已证、长时未证的分界 | [arXiv:math-ph/0301025](http://export.arxiv.org/pdf/math-ph/0301025) |
| 6 | **Erdős–Salmhofer–Yau** "Quantum diffusion of the random Schrödinger evolution in the scaling limit"（math-ph/0512014, Acta Math. 2007 前后） | **单粒子在随机（Anderson–Poisson）势**中，动理学时间 λ^{-2} → **线性**玻尔兹曼/热方程 | 这是**线性**（无序单粒子）模型，已解；与自洽非线性是不同模型 | [ar5iv math-ph/0512014](https://ar5iv.labs.arxiv.org/html/math-ph/0512014) |
| 7 | **Deng–Hani**（Memoirs AMS 320/1631 "Derivation of the Wave Kinetic Equation: Full Range of Scaling Laws"；另 "Full derivation of the wave kinetic equation"） | 三次 NLS → **波动理学方程**的完整导出，"波的 Lanford 定理" | **波类比**已解；注意：是经典非线性 PDE（NLS 场），非多体量子 Schrödinger | [Memoirs AMS](https://pubs.ams.org/view?ProductCode=MEMO/320/1631)；[NSF par](https://par.nsf.gov/servlets/purl/10448981) |
| 8 | **Chen–Hott** 2023 (J. Stat. Phys.) "Quantum Boltzmann fluctuation dynamics near BEC"；2025 (J. Funct. Anal.) "renormalized HFB + quantum Boltzmann equations in an interacting Bose gas" | 近 BEC 的量子玻尔兹曼涨落动力学；Weyl+Bogoliubov 重整化 | **近凝聚 regime** 已推（第三阶展开） | [NSF par 10434814](https://par.nsf.gov/servlets/purl/10434814)；[sciencedirect 2025](https://www.sciencedirect.com/science/article/abs/pii/S0022123625002782) |
| 9 | **Grillakis–Machedon(-Margetis)** 1208.3763 / 1509.05911 "Pair excitations... II" | 玻色子零温近凝聚；二阶修正（pair excitation）在 Fock 空间范数下，**β<1 局部时间** | 凝聚/零温 regime 的部分结果（局部时间） | [ar5iv 1509.05911](https://ar5iv.labs.arxiv.org/html/1509.05911)；[ar5iv 1208.3763](https://ar5iv.labs.arxiv.org/html/1208.3763) |
| 10 | **Yang–Zhou**, *An explicit coercivity estimate of the linearized quantum Boltzmann operator without angular cutoff*, J. Funct. Anal. **286** (2024) 110197（arXiv:2212.03531） | L_ρ 在加权 L² 中**自伴**、coercivity 估计；BE 高/低/临界温三 regime | 子攻击 (a) 的谱隙文献锚 | [arXiv:2212.03531](https://arxiv.org/abs/2212.03531) |
| 11 | **Escobedo** "Finite time blow up in the Nordheim equation for bosons" | Nordheim 方程（玻色）本身可**有限时间 blow-up**（凝聚形成） | 玻色情形极限方程仅局部良态 → 传播混沌只能在良态区间上声明 | [College de France 讲义](https://www.college-de-france.fr/media/pierre-louis-lions/UPL8706908640976030781__Expos__Escobedo.pdf) |

**来源所说 vs 我们推断**：
- "近平衡两时刻关联已解"（#2）、"Chen–Holmer 条件化归约"（#4）、"Buttà–Pulvirenti 说一般未解决"（#1）都是**来源明说**。
- "量子侧已推进到与经典链同一阶段（近平衡闭、一般开）"是我们的**推断/映射**，不是任何单一来源的论断。
- "Erdős–Salmhofer–Yau 是线性（单粒子无序）模型、与自洽非线性不同"是我们的**模型辨别推断**，由摘要的模型设定直接支持。

---

## §2 精确开放命题

### 模型

- 空间：d 维环面 \(\mathbb T^d\)（或 \(\mathbb R^d\) 盒），体积归一。
- 粒子：N 个全同玻色子（σ=+1）或费米子（σ=−1）。
- 单体色散 \(\varepsilon(k)\)（如 \(\varepsilon(k)=|k|^2\) 或紧束缚），两体势 \(V(x)=\frac1{|\mathbb T^d|}\sum_k \hat V(k)e^{ik\cdot x}\)，\(\hat V(-k)=\overline{\hat V(k)}\)，且 \(\hat V\) 满足短程正则性（例如 \(\|\hat V\|_{L^\infty}\) 与适当衰减）。
- 哈密顿量 \(H=H_0+\lambda W\)，\(H_0=\sum_j\varepsilon(-i\nabla_{x_j})\)，\(W=\sum_{i<j}V(x_i-x_j)\)。

### 标度与初值

- 弱耦合：\(\lambda\to0\)，动理学时间 \(\tau=\lambda^2 t\)（\(t\sim\lambda^{-2}\)）。
- 初值**因子化且平移不变、对角**（混沌初值）：
  \[
  \gamma^{(n)}_0(k_1,\dots,k_n;k'_1,\dots,k'_n)=\prod_{j=1}^n f_0(k_j)\,\delta_{k_j,k'_j},
  \]
  \(f_0\) 是物理密度（玻色 \(f_0\ge0\)；费米 \(0\le f_0\le1\)）。

### 待证定理（开放）

> 设 \(f(\tau)\) 是空间均匀量子玻尔兹曼（Uehling–Uhlenbeck / Nordheim）方程
> \[
> \partial_\tau f(k)=Q(f)(k),
> \qquad
> Q(f)(k)=C_d\!\int dk_1dk_2dk_3\,|\hat V(k-k_3)|^2\,\delta(k+k_1-k_2-k_3)\,\delta\!\big(\varepsilon(k)+\varepsilon(k_1)-\varepsilon(k_2)-\varepsilon(k_3)\big)\big[f_2f_3\bar f_1\bar f-f f_1\bar f_2\bar f_3\big]
> \]
> （\(\bar f=1+\sigma f\)）的唯一解，且假设 \(f\) 在 \([0,T]\) 上存在且满足正则性界 \(\mathcal R\)。则对每个固定 \(n\ge1\) 和 \(\tau\in[0,T]\)，
> \[
> \big\|\gamma^{(n)}_{t}-\big[f(\tau)\big]^{\otimes n}\big\|_{op}\xrightarrow{\lambda\to0}0
> \qquad(t=\tau/\lambda^2),
> \]
> 其中 \([\cdot]^{\otimes n}\) 表示对角因子化 \(\prod f(\tau;k_j)\delta_{k_j,k'_j}\)，范数为迹范数（或核/对角度量）。这就是"传播混沌在动理学时间上保持"。

### 预期困难（我们归纳，非来源逐字）

1. **发散图**：BBGKY 迭代在 \(O(\lambda^2)\) 给碰撞算子，但 \(O(\lambda^3),O(\lambda^4),\dots\) 在动理学时间上累加，级数可能阶乘增长。需量子版的 cumulant/cutting（DHM molecule 机器）或一条 N 一致正则性界来重求和。Chen–Holmer 的正则性界正是这条界，但**只被 quasi-free/local-Maxwellian 满足，一般解未证**。
2. **能量 δ 的正则性**：\(\delta(\varepsilon(k)+\varepsilon(k_1)-\varepsilon(k_2)-\varepsilon(k_3))\) 要求色散非退化（碰撞流形无退化/共振），且密度 f 足够正则使 \(Q(f)\) 良定——这是 Chen–Holmer 界与"最优阈值以下 ill-posed"的来源。
3. **玻色凝聚/blow-up**：Nordheim 方程本身对玻色可有限时间 blow-up（凝聚形成，Escobedo），故结论只能在极限方程良态区间上声明；费米无此问题（泡利阻断）。
4. **有限 N 从不精确因子化**：Chen–Holmer 证二体分子混沌在有限 N 下"从不发生"，因子化只是 \(\lambda\to0\) 的渐近陈述。

---

## §3 子攻击路线评估与选定方案

### 三路线成本/反馈评估

| 路线 | 内容 | 成本 | 反馈速度 | 是否触及开放步 | 评估 |
|---|---|---|---|---|---|
| (a) 平衡态线性化算子谱隙 | 围绕 BE/FD 平衡的 L_ρ 是否自伴非正、守恒量正交补上隙是否存在（文献+数值伪谱） | 低（1–2 h 文献 + 一个谱脚本） | 快（数值直接给隙） | 否（只是必要暖身，对应经典 p-14/p-15） | **最便宜、最可证伪；选它先做** |
| (b) 经典↔量子 molecule 词典 | DHM Def 6.9–6.12 molecule/cumulant ↔ 量子 Feynman/层级展开 | 中（读 DHM 第 6–10 章 + 翻译） | 中 | 间接（使能工具） | 见 §4；作为 (c) 的使能词典 |
| (c) 映射到 (REC') | 传播混沌 ↔ LLN、两时刻两点关联 ↔ (REC')；缺的 = 围绕时变 f(τ) 线性化传播子的动理学时间稳定性 | 高（真实新估计） | 慢 | **是**（唯一真正缺的一步） | 战略目标；(a) 是它的第一层 |

**选定：路线 (a)**——它是成本最低、反馈最快、最可能杀死错误假设（"谱隙均匀存在"）的一步，且产出一个可复用的数值谱隙 oracle，直接喂给 (c) 的"沿轨线线性化"。

### (a) 执行计划（≤1 页）

**目标（可证伪命题 A0）**：设 \(M_{\rho}\) 为空间均匀量子玻尔兹曼的平衡态（费米：Fermi–Dirac；玻色：次临界 Bose–Einstein，\(\rho T^{-3/2}<1\)）。定义加权 \(L^2(M_\rho\bar M_\rho)\) 空间中的线性化算子
\[
L_\rho \, h := -\lim_{\epsilon\to0}\frac{Q(M_\rho+\epsilon h)-Q(M_\rho)}{\epsilon},
\]
则 \(L_\rho\) **自伴、非正**，核 = 碰撞不变量 \(\mathrm{span}\{1,\varepsilon(k)\}\)，且在核的正交补上有谱隙
\[
g(\rho,T):=\inf_{\substack{h\perp\{1,\varepsilon\}\\ \|h\|=1}} \langle h,(-L_\rho)h\rangle > 0 .
\]

**已证成分（文献锚，来源所说）**：自伴性由 detailed balance 直接给出（#10 的 (1.43) 明说 L_ρ 自伴）；非正性由 H-定理/对称形式；谱隙在无角截断、次临界 BE 与 FD 情形已有 coercivity 估计（#10，JFA 2023）。**这些是文献已证，不是我们要新证。**

**我们要做的（新工作 = 可证伪数值检验，非证明）**：
1. 在离散动量网格（如 d=1 或 d=3 径向，N=2^k 点）上装配 \(L_\rho\) 的求积矩阵，显式 QR 投影掉 \(\{1,\varepsilon\}\) 零空间（复用本项目 PSEUDO-F-GAP.md §7 的三条装配纪律：mass=1、nullres≤1e-13、尺度复跑）。
2. 数值计算最小非零特征值 \(\hat g(\rho,T)\) 与数值域实部，扫 (ρ,T)：
   - **FD**：任意 T>0，预期 \(\hat g>0\) 且 O(1)。
   - **BE 次临界**（\(T\gg T_c\)）：预期 \(\hat g>0\)。
   - **BE 近临界**（\(T\downarrow T_c\)）：预期 \(\hat g\downarrow0\)（软零能模）。
3. 输出 (ρ,T) ↦ \(\hat g\) 的谱隙图 + 伪谱审计（Kreiss 常数在守恒量正交补上）。

**证伪判据（falsifier）**：
- 若在 **FD** 或 **次临界 BE** 的某个 (ρ,T) 找到 \(\hat g\le 10^{-3}\)（且 nullres≤1e-13、尺度复跑一致、非混叠地板），则 **"谱隙均匀存在"的前提在该 regime 被证伪**，路线 (c) 的"沿轨线 λ(f)≥λ₀>0"必须**限定到隙正 regime**。
- 若在 **BE 近临界**发现 \(\hat g\) 不趋向 0，则"软模"直觉被证伪，需回查求积装配（凝聚 δ 项处理）。
- 若所有扫点 \(\hat g\) 均稳健 >0（且随 T 远离临界单调），则 A0 **数值 SUPPORTED**，转入 (c) 的"沿轨线时变谱隙"一步（真正的开放步）。

**预算/停止线**：90 分钟；若网格装配三关（mass/nullres/尺度复跑）未过，停止并如实写"数值装配未收敛"，不把局部 PASS 升格为隙存在证明。

---

## §4 经典↔量子词典表

| 经典（DHM molecule/cumulant 机器） | 量子（弱耦合 Feynman/BBGKY 层级） | 优势/劣势 |
|---|---|---|
| CH molecule = 硬球二体碰撞二叉树（Def 6.9–6.12；计数 Prop 6.3(6.7)；单 molecule 估计 Prop 6.17(6.32)） | Feynman 图 / (QH) 迭代树 = 二体 V̂ 顶点 | 量子顶点带动量转移+能量 δ；V̂(k) 光滑（正则性内建），**无接触几何困难** |
| C-原子（gain）vs O-原子（loss，来自 inclusion–exclusion 的 overlap） | gain/loss = Wick 收缩的正/反方向 | 量子 gain/loss 由 detailed balance 对称，**loss 不需 overlap 技巧** |
| **overlap** = 允许两团簇粒子"穿过彼此"（DHM §1.3.3/§2.1：inclusion–exclusion 引入，是 loss 项来源） | **无量子对应**——量子粒子本就叠加/穿过 | **量子侧优势**：DHM 自己指出 overlap 是粒子（硬球）特有困难，波/量子情形无此物（§1.2.2 波粒二象性） |
| recollision（回路秩 ρ）→ ε^{υρ} 增益 | 费米子/玻色子闭圈 → 1/N 或泡利符号抑制 | 量子：圈被 1/N（或费米符号）压制，**统计因子自动做切割** |
| cutting algorithm（good/normal/bad 分解） | 阶梯重求和 + 重整化（HFB/Bogoliubov，近凝聚） | 量子：近凝聚需重整化；经典：需 cutting。**互不通约** |
| 两时刻双标记 molecule（(REC')=ρ=0 树） | 两时刻两点关联（MNST 2026 已解近平衡） | 量子近平衡**已解**（=经典 2012.03813 的镜像） |
| DHM 长时 cumulant ansatz（非归纳、一次全展开） | **尚无量子对应** | **量子侧缺口**：长时 cumulant ansatz 是经典特有，量子侧缺此机器 |

**核心结论**：量子侧**净优势**在于"无 overlap、统计因子自动压圈、V̂ 光滑"；**净劣势**在于"无长时 cumulant/cutting 机器、玻色凝聚 blow-up、能量 δ 正则性门槛"。这决定了量子侧最可能的重难点不是经典的 ρ=0 树，而是 (i) 时变谱隙（route c）与 (ii) Chen–Holmer 正则性界这两条。

---

## §5 三分清单

### 已证（文献，给出处）
- 弱耦合层级 (QH) + 混沌 ⇒ Uehling–Uhlenbeck 碰撞算子 Q（Fermi 黄金规则；Benedetto–Castella–Esposito–Pulvirenti math-ph/0301025 短时严格、QUANTUM-BOLTZMANN.md 形式导出）。
- **线性/无序单粒子**动理学时间极限（Erdős–Salmhofer–Yau math-ph/0512014）。
- **近平衡**两时刻两点关联 → Boltzmann–Nordheim 平衡碰撞频率（MNST 2605.13499）。
- 线性化算子 L_ρ 自伴非正 + 次临界/无角截断 coercivity（JFA 2023 #10）。
- 近 BEC 量子玻尔兹曼涨落（Chen–Hott 2023/2025）。
- 波动理学方程完整导出（Deng–Hani，NLS 场，非多体量子）。

### 本项目可推（写清楚推导、非文献结果）
- (QH) 层级与 (CHAOS) 假设下 Q 的二阶微扰导出（QUANTUM-BOLTZMANN.md §1–3）。
- 与经典 (REC') 的同构映射：传播混沌↔LLN、两时刻两点关联↔(REC')（§3 route c 的翻译，**待写**）。

### 未证（精确陈述）
- **§2 的定理**：自洽非线性弱耦合，动理学时间 τ=λ²t 上 \(\gamma^{(n)}_t\to f(\tau)^{\otimes n}\)（n 固定，τ∈[0,T]），无条件成立。已知归约：Chen–Holmer 条件正则性界；MNST 近平衡；短时 BCESP。**一般非平衡长时仍开。**

---

## §6 未决点

1. **Chen–Holmer 正则性界是否可由一般因子化初值传播**：这是当前最锋利的开放子命题；证之则传播混沌闭合，否之则证明"传播混沌只在 quasi-free 类成立"。
2. **量子版长时 cumulant/cutting 机器**（§4 末行）：是否能把 DHM 的非归纳长时展开移植到 (QH)？若能，可绕过正则性界路径。
3. **沿轨线时变谱隙** λ(f(τ))：route (c) 的核心，量子版记忆–耗散猜想的成立门槛（对应经典 α* 问题）。
4. **玻色凝聚 cross-over**：Nordheim blow-up 使玻色情形的极限方程区间受限，传播混沌的声明域需与 blow-up 时间耦合。
5. **能量 δ 的色散非退化条件**：哪些 ε(k)（紧束缚、有极值、平带）使 Q(f) 良定？平带/共振情形是否为传播混沌的额外障碍。

---

*检索方式：内置 web_search（多查询）+ web_fetch（arXiv abs/ar5iv）。检索受限项：Buttà–Pulvirenti 2026 全文 PDF 在期刊侧仅"管理者可见"（iris 页面标注 solo gestori archivio），摘要已足以支撑判定，未获取全文。*
