# Rosenbrock 机制沿真实 DHM 轨线的可实现性判定（g-p-11 组件 (iii)，角色 verify-rosen）

**判定标签：不可实现（Rosenbrock 机制，证明级）。** 不存在 d≥2 DHM 类硬球玻尔兹曼轨线 f(t)，使冻结线性化族 L_{f(t)} 实现"慢旋转的非正规 Jordan 结构"（[[−1,−5],[0,−1]] 型、带正隙、U(t,s) 按 (1+|t−s|)^η 增长）。残余风险（轨线自耦合驱动的自伴乘子增长）不是 Rosenbrock 机制，其排除恰好等价于 p-6 未证子断 S2 / 组件 (ii) 的"∂_t L 被隙吸收"条件，另案处理。⇒ g-p-11 falsifier (b) 的 Rosenbrock 分支不触发。

## 0. 对象与口径

- λ(f) := inf{−Re⟨g, L_f g⟩ / ⟨g,g⟩ : g ⊥ ker L_M}（数值域实部口径，MEMORY-DISSIPATION.md §2；SLOW-CLOSURE-REALIZABILITY §0）。
- 判定对象：∃ DHM 轨线使冻结族沿轨线实现非正规 Jordan 结构 ⇒ 带正隙瞬态增长 (1+|t−s|)^η（η>0）。
- 固定规范 H_0 := L²(dx dv M^{-1})；profile 规范 H_f := L²(dx dv f^{-1})；等距同构 Φ_t := 乘子 (f(t)/M)^{1/2} : H_f → H_0。

## 1. S1：Rosenbrock 2×2 在项目口径下"隙"为负（算术，已核）

A = Rᵀ[[−1,−5],[0,−1]]R，对称部分 = Rᵀ[[−1,−2.5],[−2.5,−1]]R，特征值与 R 无关：

- 迹 −2、行列式 −5.25 ⇒ 特征值 **{1.5, −3.5}**（手算 + sop math:eval 核对：(-2+√(4+4·5.25))/2 = 1.5，(-2−√(4+4·5.25))/2 = −3.5）。
- ⇒ 数值域实部下界 = −3.5 < 0 ⇒ 项目口径隙 λ = **−1.5 < 0**（对任意旋转 R(t)，正交共轭不改变对称部分特征值）。
- 冻结半群 e^{tJ} = e^{−t}(I + tN)，N=[[0,−5],[0,0]]：‖e^{tJ}‖ = e^{−t}·√λ_max[[1+25t²,−5t],[−5t,1]]，sop 网格 t=0.2/0.3/0.4/0.5/1.0 → 1.325/1.482/1.618/1.729/**1.910**，峰值 ≈1.91 > 1 —— 段内放大正来自对称部分的正特征值 1.5。

**结论**：该反例证伪的是"冻结谱在左半平面 ⇒ 演化族一致有界"，与项目 Gronwall 判据（数值域实部）**无矛盾**：判据在 λ=−1.5 下给 ‖U(t,s)‖ ≤ e^{1.5(t−s)} 发散界，与实际无界吻合。p-6 用它论证"冻结谱稳定必要但不充分"——数学正确、用法正确；它不构成对项目数值域判据的反例。lead 洞察 #1 成立。

## 2. S2：冻结结构失配——Rosenbrock 两个必要条件结构性地缺失（已证）

**S2a（碰撞线性化恒自伴非正，Grad 弱形式）** 对称化碰撞线性化 L^{coll}_f g = Q(f,g)+Q(g,f) 满足（标准，PSEUDO-F-GAP §2 已核）：

⟨g₁, L^{coll}_f g₂⟩_{L²(f^{-1}dv)} = −¼∫∫∫ B f f_* (ĥ₁'+ĥ₁_*'−ĥ₁−ĥ₁_*)(ĥ₂'+ĥ₂_*'−ĥ₂−ĥ₂_*) dωdv_*dv，ĥ = g/f

⇒ −L^{coll}_f 在 L²(f^{-1}dv) 上自伴非负，D_f(g) = ¼∫∫∫B f f_* |Δĥ|² ≥ 0。对任意 profile f>0（fiberwise in x；无需高斯界）。

**S2b（固定规范生成元恒等式）** Φ_t 是等距同构（∫|Φ_t g|²M^{-1} = ∫|g|²f^{-1}，精确，无界假设）。固定规范下传播子 Ũ(t,s) := Φ_t U(t,s) Φ_s^{-1} 的生成元：

L̃(t) := Φ_t L(t) Φ_t^{-1} + (∂_t Φ_t)Φ_t^{-1} = **−v·∇_x + A(t) + ½Q(f,f)/f**，

其中 A(t) := Φ_t L^{coll}_{f(t)} Φ_t^{-1} 在 H_0 上**自伴非正（任意 t）**；−v·∇_x 斜自伴且**与 t 无关**；实乘子项由 −Φ_t v·∇_x Φ_t^{-1} = −v·∇_x + ½v·∇_x log(f/M) 与 (∂_t Φ_t)Φ_t^{-1} = ½∂_t log f 相加、再用轨线方程 ∂_t f + v·∇_x f = Q(f,f) 精确得到（T^d 上 M 与 x 无关）。

**S2c（机制对照）** Rosenbrock 增长需要两个条件：①段内非正规放大（e^{tJ} 峰值 1.91>1，来自对称部分不定：特征值 1.5>0）；②段间慢旋转（R(t) 把各段放大方向重新对准）。DHM 冻结族中：①不可能——自伴非正部分 A(t) 的冻结半群是 H_0 上的压缩半群（二次型 ≤0，Lumer–Phillips），无 Jordan 块、无段内放大；②不可能——斜部分 −v·∇_x 固定，A(t) 的自伴性在任何 t 都保持（谱实、可对角化）。压缩半群在公共范数下的复合仍是压缩：仅 −v·∇_x + A(t) 部分，d/dt‖u‖²_{H_0} = 2⟨u, A(t)u⟩ ≤ 0，**对任意时变自伴非正 A(t) 都无增长**。

**S2d（lead 候选 (b) 慢旋转的排除）** v-空间刚体旋转不是 BE 的对称轨道（∂_t[f₀∘R(t)] = (Ṙv)·∇_v f₀ ∘ R(t) ≠ Q(f₀,f₀)∘R(t) 一般）；即使作抽象族，酉旋转族 R(t)ᵀA₀R(t)（A₀ 自伴非正）的传播子 U(t,s) = R(t)ᵀ e^{(t−s)(A₀ + ṘRᵀ)} R(s)，ṘRᵀ 斜自伴不改变数值域实部 ⇒ 仍是压缩，**无增长**。Rosenbrock 的增长要求共轭与半群不交换（非正规 Jordan 冻结结构），而自伴冻结结构下共轭穿过半群时无插入放大。

**S2e（lead 候选 (a) κ 发散的规避）** S2b 的固定规范论证**不需要** κ(f(t)) = sup(f/M)^{1/2}/inf(f/M)^{1/2} < ∞（Φ_t 等距无界假设、A(t) 自伴非正无界假设）。κ 只出现在 H_f ↔ H_0 翻译时，生成元恒等式直接规避了翻译。lead 洞察 #4 的"κ 一致 ⇒ 无增长"是充分条件之一，非必要。

## 3. S3：增长仅剩轨线自耦合——其吸收恰为 S2/组件 (ii)（已证条件式）

**S3a（自然规范精确能量恒等式）** u(t) := U(t,s)g，E(t) := ‖u‖²_{H_{f(t)}}：

d/dt E = −2D_{f(t)}(u) − ∫ Q(f,f)(u/f)² dvdx  （精确：输运漂移项 −∫u²(v·∇_x f)/f² 与规范漂移 −∫u²(∂_t f)/f² 之和 = −∫u²Q(f,f)/f²，用 BE）。

**S3b（弱形式吸收界）** 记 θ(t) := ‖f'f_*'/(ff_*) − 1‖_∞（θ = 0 ⟺ f 局部 Maxwellian；θ(t)→0 ⟺ f(t)→M 于加权 L∞ 意义）。由 ∫Q(f,f)h² = ¼∫∫∫B ff_*(h'²+h_*'²−h²−h_*²)(f'f_*'/(ff_*)−1)（h = u/f）与 Cauchy–Schwarz + ν-权吸收（∫ν(f)u²/f ≤ 2D_f(u) + C‖u‖²_{H_f}）：

|∫Q(f,f)h²| ≤ C·θ(t)·[D_f(u) + C'‖u‖²_{H_f(1+|v|)}]。

**S3c（条件结论）** 若沿轨线 θ(t) ≪ λ(f)（t≥T；由 p-9：λ(f(t)) ≥ λ0/2 最终成立），则非流体扇区 d/dt E ≤ −(λ0/2)E ⇒ Ũ(t,s)、U(t,s) 一致有界且指数稳定；流体扇区（k≠0 输运驱动、无碰撞耗散）热型收缩（d/dt‖φ‖² = −2⟨∇φ,κ∇φ⟩ ≤ 0）且扩散系数 κ(f(t)) ≥ κ(M)/2 最终成立（κ 是 L¹₂ 连续泛函，p-9 型 Vitali 论证）⇒ 整体 ‖U(t,s)‖ ≤ C。**此即"∂_t L 被隙吸收"的定量形式 = p-6 的 S2 / 组件 (ii)。** 增长只可能来自 θ(t) 不衰减的极端轨线——自伴乘子机制，非 Rosenbrock 机制。

## 4. S4：DHM 定理 1 初值假设核对（文献已核）

- **2408.07818（R^d, d≥2）定理 1**：Lean 形式化 README 与 Bourbaki 综述（Bodineau–Gallagher–Saint-Raymond–Simonella）一致：推导成立"on every time interval on which a solution of the Boltzmann equation with a **Maxwellian bound** exists"——初值/轨线假设为高斯**上界**（常数可依赖 T），不假设高斯下界。
- **2503.01800（T^d, d=2,3）**：同框架（philsci-archive 评论 25009/1 确认 torus 版本结构）；同样以 BE 解存在为前提（p-9 已核摘要级）。
- **下界**：DHM 不提供；经典 BE 理论给 t>0 高斯下界（Gamba–Panzacchi–Villani 型"self-generating lower bounds"，常数依赖 t 与 data）。
- **⇒ 沿轨线 κ(f(t)) 的 t-一致有界性不是 DHM 定理**（下界常数可退化，"洞"可存在）。DHM 假设既不能用来证明 κ 一致，也不构成缺口——本判定 S2/S3 不依赖 κ < ∞。lead 洞察 #4 的"κ 一致 ⇒ 无增长"路线被 S2b 的固定规范论证取代（更弱假设、同结论）。

## 5. 判定与证据三分（inv-4 合规）

- **已证（本判定）**：S1（算术核对，sop）；S2a–S2e（Grad 弱形式 + 生成元恒等式 + 机制对照；对任意 DHM 类 profile 族，无需趋衡）；S3a（精确能量恒等式）、S3b–S3c（条件式：θ(t)≪λ(f) ⇒ 一致有界）。
- **文献支撑（非本判定新证）**：Grad 弱形式（标准，PSEUDO-F-GAP 已核）；DHM 2408.07818/2503.01800（README/综述/评论已核）；Mouhot 2006 显式隙（math/0607538，p-9 已核）；高斯下界经典结果（Gamba–Panzacchi–Villani 型）。
- **未证/开放（如实声明）**：①θ(t)→0（加权收敛）对一般 DHM 轨线未证——它等价于定量趋衡速率，与 Cercignani 失效相容但不自动成立；在"L¹ 收敛但加权不收敛"的极端轨线上，带正隙的**自伴乘子型**瞬态增长未被严格排除——该残余属组件 (ii)/S2，不是 Rosenbrock 非正规 Jordan 机制，不进入本判定；②流体扇区 (1+t−s)^{−d/2} 尾的沿轨线定量版（inv-2 口径）未在本判定处理。

## 6. 对 p-6 的裁决语义与 falsifier

- p-6-52c94e 的数学（冻结谱稳定必要不充分、数值域 Gronwall 判据、S1+S2 归约）**全部成立**，Rosenbrock 证据用法正确。本 test 裁决的是 g-p-11 falsifier (b) 的 Rosenbrock 分支：**不触发**（机制沿真实 DHM 轨线不可实现）。testResult = "fail" 语义同 p-9："可实现性命题被证伪"，不是 p-6 数学被证伪。
- falsifier（本判定可被推翻的方式）：(a) 找到 DHM 类 profile f 使 L^{coll}_f 在 L²(f^{-1}dv) 上非自伴或 −L^{coll}_f 不定（反驳 Grad 弱形式，需给出数值或解析反例）；(b) 构造一条 DHM 轨线使生成元恒等式 L̃(t) 中出现时变斜/非正规部分（需反驳 S2b 推导，涉及 Φ_t 与输运的交换子计算）；(c) 证明 θ(t) = ‖f'f_*'/(ff_*)−1‖_∞ 沿某条**加权收敛**轨线不趋于 0 且带正隙 U(t,s) 按 (1+|t−s|)^η 增长（会同时解决组件 (ii)，将是更强结论）。

## 7. 主要文献

- Deng–Hani–Ma, Long time derivation of the Boltzmann equation from hard sphere dynamics, arXiv:2408.07818；Lean 形式化：<https://github.com/sairmath/boltzmann-derivation>（Theorem 1 假设来源，已核）
- Bodineau–Gallagher–Saint-Raymond–Simonella, Bourbaki 综述 Exp. 1247：<https://www.bourbaki.fr/TEXTES/Exp1247-Gallagher.pdf>
- Deng–Hani–Ma, T^d 版：arXiv:2503.01800；独立评论：<https://philsci-archive.pitt.edu/25009/1/Hilbert6c.pdf>
- Mouhot, Quantitative lower bounds for the full Boltzmann equation I (periodic)：<https://ar5iv.labs.arxiv.org/html/math/0607541>
- Gamba–Panzacchi–Villani 型下界（self-generating lower bounds）：<https://par.nsf.gov/biblio/10232594/media/xml>
- 仓内已核：PSEUDO-F-GAP.md（D_f 弱形式）、SLOW-CLOSURE-REALIZABILITY.md（p-9 引理）、CONSENSUS.md（p-6/p-11 语境）。
