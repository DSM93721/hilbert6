# L3-MAINCHAIN：步骤 (b) 主链 → U(t,s) Duhamel 迭代的逐项恒等

> 角色 verify-l3-mainchain（第七轮）｜目标 g-p-11-45abd6 组件 (v) 的唯一开放目标 L3 非平衡版（BP(ii)，TRANSLATE-REC §5）之三步路线的**步骤 (b)**（最便宜、纯代数）。
> **判定标签：PASS（代数恒等成立，条件于步骤 (a)）**。固定路径长 L 的主链积分（伙伴子树→n(t_j) 代入后）逐项等于 U(t,s) Duhamel 迭代的第 L 项；核心难点「损失项 −ν(n)g 的来源」已判定为**机制 (i)：O-原子（overlap）/重叠重求和**，由 DHM 原文 inclusion-exclusion（Lemma 4.26，行 788、996）承载，行号级证据见 §2。平衡特化检验通过（含损失、含守恒投影 Π_C，条件化复现 BRIDGE-EQUILIBRIUM §0）。
> 原文核对来源：DHM [arXiv:2408.07818](https://arxiv.org/abs/2408.07818) ar5iv 全文（本地 [_dhm-ar5iv.html](_dhm-ar5iv.html)，10901 行）。行号 = 该 HTML 副本行号 + 原文编号。

## 0. 判定

- **步骤 (b) 本身**：PASS。精确恒等已给出（§1），损失机制判定为 (i)（§2，行号级证据），Duhamel 逐项对应 + 时间序 + 生存因子已论证（§3），两端配对与前因子已定位（§4），平衡特化检验通过（§5）。
- **条件**：恒等条件于步骤 (a)（子树和 → n(t_j)，另一角色的假设，本文当输入）。
- **本角色标记的「已定位子缺口」**（非阻塞，但需在执行收敛时闭合）：(1) 主链给出「单侧」算子 Q(n,·)=Q⁺(n,·)−ν(n)·；完整 L_n=Q(n,·)+Q(·,n) 需补「交换链」（同一碰撞原子把两粒子线角色互换），此即 §4 的 ½-对称化配对——标准（线性化 BE 的导出），但逐系数记账未在本文件逐行写出，标「已定位、文献支撑」。(2) 生存因子是离散分层下的分段 e^{−νΔ}、连续极限下的 time-ordered exp(−∫ν)，二者关系在 §3 判定（后者为极限）。
- **不在本步骤范围**：步骤 (a)（子树→n 的收敛）与步骤 (c)（τ^{𝔛/9} 路径长可和）由其他角色负责。

## 1. 精确恒等（定理陈述，记号自足）

**记号**（对齐 TRANSLATE-REC §0 / BRIDGE-EQUILIBRIUM §0）。

- 硬球 Boltzmann 碰撞算子（对任意 f,h）：
  \[
  Q(f,h)(v)=Q^{+}(f,h)(v)-Q^{-}(f,h)(v),\qquad
  Q^{-}(f,h)(v)=h(v)\,\nu(f)(v),\qquad
  \nu(f)(v)=\int_{\mathbb R^d\times\mathbb S^{d-1}}\!\!B(v,v_1)\,f(v_1)\,dv_1d\omega,
  \]
  \[
  Q^{+}(f,h)(v)=\int_{\mathbb R^d\times\mathbb S^{d-1}}\!\!B(v,v_1)\,f(v')\,h(v_1')\,dv_1d\omega,\quad
  B(v,v_1)=\bar\sigma\,|v-v_1|,\ \ (v',v_1')\text{ 为 }(v,v_1)\text{ 的弹性碰撞后速度}.
  \]
  本文取 B=σ̄|v−v₁|（σ̄ 吸收角积分；d=3 时 σ̄=∫(ê·ω)₊dω 型常数）。
- 线性化算子（围绕 n(t)）：$L_{n(t)}g=T g+Q(n(t),g)+Q(g,n(t))$，$T=-v\cdot\nabla_x$；$U(t,s)$ 为其演化族。
- 碰撞率泛函：$\ell_n(g)=\varepsilon^{d-1}\bar\sigma|T^d|^{-1}\int_{T^d}\int_{\mathbb R^d} g(t,x,v)\,\nu_n(t,x,v)\,dvdx$，$\nu_n=\int n(t,x,v_1)|v-v_1|dv_1$。
- Poisson 协方差 $\Sigma_{n(s)}$：$\langle\varphi,\Sigma_n\psi\rangle_H=\int n\varphi\bar\psi M^{-2}dvdx-(1/N)(\int n\bar\varphi M^{-1})(\int n\psi M^{-1})$。

**定理（主链逐项恒等，步骤 (b)）。** 固定路径长 $L\ge0$（= 主链上 L 个中间 C-原子；L=0 为无中间碰撞、两标记由单条粒子线直连）。设步骤 (a) 成立：每个中间原子的「伙伴线挂枝子树和」在 BG 极限等于 $n(t_j,x,v_1)$。则 T0.chain 的 $L$-段主链核（把子树替换为 $n(t_j)$ 后）为

\[
\boxed{\,
W^{(L)}_{t,s}\,\varphi \;=\;
\int_{s<t_1<\cdots<t_L<t}\,
e^{(t-t_L)T}\,\big[Q^{+}(\cdot,n(t_L))-\nu(n(t_L))\,\cdot\big]\,
e^{(t_L-t_{L-1})T}\cdots e^{(t_1-s)T}\,\varphi\;
dt_1\cdots dt_L
\,}
\]

其中每个中间原子的算子取**主链读数** $Q^{+}(\cdot,n(t_j))-\nu(n(t_j))\,\cdot$（增益 + 生存损失；**槽位修正（第八轮，L3-GAP1-EXCHANGE.md §1）**：标记粒子是 Q⁺ 第一槽的载体——它结束于输出速度 v，Q⁺(g,n)(v)=∫B g(v′)n(v₁′)dv₁dω 中 g 取标记粒子碰撞前速度 v′、n 取伙伴碰撞前速度 v₁′）。对 L 求和得

\[
\sum_{L\ge0} W^{(L)}_{t,s}=U^{[\rm main]}(t,s),\qquad
U^{[\rm main]}(t,s)=\text{由 }T+Q^{+}(\cdot,n)-\nu(n)\,\cdot\text{ 生成的演化族}.
\]

**完整 U(t,s) 的合成（§4 详述）**：$L_n=T+Q(n,\cdot)+Q(\cdot,n)$ 的**交换读数** $Q^{+}(n,\cdot)-\nu(\cdot)n$ 由「同一碰撞原子两粒子线角色互换的读法」给出，与主链读数 $Q^{+}(\cdot,n)-\nu(n)\cdot$ 合并为完整 $L_n$（系数 1+1，fresh 验证者已核，L3-FRESH-VERIFY.md §3；第八轮 molecule 级记账见 L3-GAP1-EXCHANGE.md）；碰撞率双标记下二者不可分，最终

\[
\sum_{\mathbb M\in T0}\mathcal I\mathcal N^{s,t}(\mathbb M)
\xrightarrow{\ \mathrm{BG}\ }
\varepsilon^{2(d-1)}\bar\sigma^2|T^d|^{-2}\,\langle\nu_{n(t)},\,U(t,s)\Sigma_{n(s)}\nu_{n(s)}\rangle_{L^2(dxdv)}
=\gamma_{\rm lin}(t,s),
\]

即 TRANSLATE-REC §5 的 BP(ii)。（$W^{(L)}$ 的等价「生存因子」形式见 §3 式 (⋆)。）

**自足性注**：上式右端 $W^{(L)}$ 是动理学对象（算子）；其与 molecule 积分 IN^{s,t} 的对应在 §3 逐项建立——输运段 = e^{TΔt}、C-原子 = 增益 Q⁺、O-原子重求和 = 损失 −ν。

## 2. 损失机制判定（DHM 行号级证据）

**判定：机制 (i)——O-原子/重叠（overlap）重求和产生损失项 −ν(n)g。** 排除 (ii)（「无额外碰撞」指示函数）与 (iii)（ρ≥1 环修正）作为独立来源；两者与 (i) 的关系见下。

**证据（原文逐字）**：

- **行 996（§2.1 概览）**：「The above cumulant expansion relies on an inclusion-exclusion principle (Lemma 4.26) which introduces a new type of interaction between the particles, namely that of **overlaps**, which happens when we allow two particles in different clusters to pass through each other without changing their trajectories … **Ultimately, those overlaps will be the source of the loss term in Boltzmann's equation.**」
- **行 788（§1.3.3 概览）**：「The effect of such inclusion-exclusion principles is that they introduce a new interaction structure into the cumulant expansion, namely that of **overlaps**, which eventually correspond to the **loss term** in Boltzmann collision kernel.」
- **行 1094–1095（§2.5）**：「…the use of the inclusion-exclusion principle introduces the notion of overlaps which does not seem to have an analog in the wave case, but plays a fundamental role in the particle setting.」（overlap 是粒子情形特有的、不可省的机制。）

**机理链条**：inclusion-exclusion（Lemma 4.26，T-簇容斥）→ 允许不同簇的两粒子「穿过彼此而不改轨迹」→ 产生 O-原子（overlap）。O-原子 = Def 6.12 (6.23)（行 5087–5104）的 Δ：位置接触约束与 C-原子相同（δ(|x₁−x₂+t(v₁−v₂)|−ε)·[(v₁−v₂)·ω]₋），但**速度不变**（δ(v_{e₁'}−v_{e₁})·δ(v_{e₂'}−v_{e₂})）——即「该碰而未碰」的伪碰撞。这正是 −ν g 的微观载体：损失 = 标记粒子「本应碰撞却穿过」的事件，容斥符号为负，重求和给指数衰减。

**机制 (iii) 的排除**：损失 −ν(n)g 是 ρ=0 树主项的一阶（对 g 线性）项，出现在每一条自由输运段上，与 recollision 环（ℜ≥1，ρ≥1）无关；§2.3 的基本 molecule 分解（行 1054–1057）明确 {2}、{3} 原子「no loss or gain」、{33} 原子才是增益。**标注（fresh 验证者，L3-FRESH-VERIFY.md §2）**：{2}/{3}/{33} 判定为原文逐字引用；「{4}（零固定端单原子 = 闭圈 = 重叠气泡）承载损失」是**推断而非原文引文**（原文 grep "loss" 仅 3 处：行 788/996/1054），其合理性基于 (i) 的 overlap=损失机制与 {4}=零固定端闭圈=纯 overlap 气泡的对应，标为推断。故损失**不**只来自 ρ≥1 环——若只从 (iii) 来，主项恒等不成立；判定 (iii) 不成立。(ii)（「无额外碰撞」生存因子）是 (i) 的**对偶表述**：exp(−∫νdr)=Σ_k(−1)^k(∫νdr)^k/k! 正是 O-原子链重求和的解析极限（§3 核验），二者是同一机制的正向/反向记账，非独立来源。

**结论**：DHM 框架内生效的是 (i)；损失由 inclusion-exclusion 引入的 O-原子承载，C-原子只给增益 Q⁺。这回答了任务「核心难点」。

## 3. Duhamel 逐项对应与时间序论证

**3.1 逐项对应**。molecule 积分 Def 6.12 (6.20)（行 5034–5043）逐构件 → 动理学算子：

| molecule 构件 | DHM 出处 | 动理学对应 |
|---|---|---|
| 自由输运段（串行边/粒子线，δ(x_{e'}−x_e+t(v_{e'}−v_e)) 约束） | (6.20) Δ 因子、§2.2 行 1035「piece of free transport」 | $e^{(t_{j+1}-t_j)T}$，T=−v·∇_x |
| C-原子（弹性散射，速度 δ 改变 + 通量 [(v₁−v₂)·ω]₋） | (6.22) 行 5066–5084；Prop 8.1 (8.5) 行 5952 | 增益 $Q^{+}(\cdot,n(t_j))$（标记粒子=Q⁺ 第一槽、伙伴线载 n(t_j)；槽位修正见 §4） |
| **O-原子（重叠，位置接触但速度不变）** | (6.23) 行 5087–5104；Prop 8.1 (8.6) 行 5968 | **损失 −ν(n(t_j))·（inclusion-exclusion，行 788/996）** |
| 层内时间序指示函数 𝟙_𝒟（t_𝔫∈((ℓ'−1)τ,ℓ'τ)、t_𝔫<t_{𝔫⁺}） | (6.21) 行 5057–5059 | Duhamel 时间有序单纯形 $\{s<t_1<\cdots<t_L<t\}$ |

**3.2 生存因子形式（等价）**。把损失从碰撞点吸收进输运段，定义生存半群
\[
S(t_1,t_0)=\mathrm{Texp}\Big(\int_{t_0}^{t_1}\big(T-\nu(n(r))\big)\,dr\Big),
\]
则 $U^{[1]}$ 有增益-only Dyson 展开
\[
U^{[1]}(t,s)=S(t,s)+\int_s^t S(t,t_1)\,Q^{+}(n(t_1),\cdot)\,U^{[1]}(t_1,s)\,dt_1 .\tag{⋆}
\]
这正是「裸树和（只迭代 Q⁺）」加**生存因子**的修正。裸树和 = (⋆) 去掉 S 中的损失、令 S=e^{TΔt}，其平衡特化发散为 e^{ν̄τ}（§5 反例）；补回 O-原子重求和（=S 的损失）即得正确传播子。

**3.3 时间序：时间有序 exp 还是分段 e^{−νΔ}？** 判定：**两者都是，层次不同**。DHM 分层结构（§2.1/§3，层长 τ；§2.4 Boltzmann 近似行 1070–1073：每层内 n 冻结为 n(ℓτ)）下，每层内 O-原子链重求和给分段因子 $e^{-\nu(n(\ell\tau))\Delta}$，跨层连乘 $e^{-\sum_\ell\nu(n(\ell\tau))\Delta}$；τ→0（BG 标度分层细化）时收敛为**时间有序 exp(−∫ν(n(r))dr)**。故：离散分层 = 分段 e^{−νΔ}；连续极限 = time-ordered exp。生存因子是**时间有序的**（ν 沿标记线位置 x(r) 随时间 r 取 n(r,x(r),v)），不是常数 νΔ。

**3.4 算术核验（sop math:eval）**：inclusion-exclusion 重求和 10 项部分和 = 0.496585 = e^{−0.7}（νΔ=0.7）；e^{0.7}=2.013753、e^{0.7}−1=1.013753≠0（§5 反例的数值确证）。→ 生存因子 exp(−νΔ) 与「无碰撞概率」一致。

## 4. 两端配对与 T0.O/Σ 对应

**Φ_s ↔ ν̄_{n(s)} + Σ 的负项**。时刻 s 标记原子：接触通量（含于 Δ (6.22) 的 [(v₁−v₂)·ω]₋ 与 coarea ε^{d−1}，口径修正 P0-AUDIT C1：**不另乘 Φ**），伙伴线载 n(s)。动理学侧 $\ell_{n(s)}(g(s))=\varepsilon^{d-1}\bar\sigma|T^d|^{-1}\langle g(s),\nu_{n(s)}\rangle$。配对：标记粒子自 g(s) 取样、伙伴自 n(s)——单粒子项 $\langle g,\nu_{n(s)}\rangle$。Σ_{n(s)} 的负项 $-(1/N)(\int n\bar\varphi M^{-1})(\int n\psi M^{-1})$：巨正则 Poisson 口径下守恒模式（质量/能量）的负连接——由 T0.O 初值相关挂枝承载（DHM 的 O-原子/初值 E_H′(0)≠∅，行 5049「|E_{H′}((0,x_e,v_e)_{e∈𝒬′})|」初值累积量因子）。

**Φ_t ↔ ν̄_{n(t)}**。同理，时刻 t 标记原子 ↔ $\langle g(t),\nu_{n(t)}\rangle$。

**前因子**。两端各 ε^{d-1}σ̄ → ε^{2(d-1)}σ̄²；两标记各 |T^d|^{-1} → |T^d|^{-2}。碰撞率 ½ 因子在 δC=ℓ_n(g)+q(g,g) 线性化时已被 ½·2=1 吸收（ℓ_n(g)=∫gν_n 无 ½），故 γ_lin 前因子为 ε^{2(d-1)}σ̄²|T^d|^{-2}，与 TRANSLATE-REC §0 一致 ✓。

**交换链 = 完整 L_n 的另一半（第八轮定稿，L3-GAP1-EXCHANGE.md）**。Δ (6.22)/(6.23) 对两线交换 (e₁↔e₂,e₁′↔e₂′) 完全对称 ⇒ 每个碰撞原子**不可分地同时**给两个槽位，不存在"只给单侧"的合法子求和。两种读法：**主链读数**（标记载 g、伙伴载 n）= 增益 Q⁺(·,n)（g 在 Q⁺ 第一槽）+ 生存损失 −ν(n)·；**交换读数**（标记载 n、伙伴载 g）= 增益 Q⁺(n,·) + 交换损失 −ν(·)n。二者之和
\[
\big[Q^{+}(\cdot,n)-\nu(n)\cdot\big]+\big[Q^{+}(n,\cdot)-\nu(\cdot)n\big]
=Q(\cdot,n)+Q(n,\cdot)=L_n-\text{输运}.
\]
**系数 1+1（非 ½）**——fresh 验证者已独立核验（L3-FRESH-VERIFY.md §3，3 态矩阵 sop 复算 ⟨ν̄,L_vν̄⟩=4=2+2）并经本角色独立复算确认；molecule 级逐系数记账见 L3-GAP1-EXCHANGE.md §1。**本文件旧版把主链读数写作「Q(n,·)」为槽位标反，已修正**（增益槽位：主链=Q⁺(·,n)、交换=Q⁺(n,·)；损失槽位原写正确）。**第九轮 F4 独立复核通过（L3-GAP1-F4CHECK.md）**：4 态显式增益/损失分离模型下主链读数=Q⁺(g,n)−ν(n)g、交换读数=Q⁺(n,g)−nν(g)、逐分量和=直接线性化，锚 ⟨ν̄,L_vν̄⟩=4=2+2 独立重算一致，Δ 对称性逐因子核验无破坏；"只给单侧"的三种证伪尝试（输出速度归属/时间序归属/标号半域 ½ 约定）全部失败。**口径注（F4CHECK §2.2）**：本节的"两读数分解"与 L3-FRESH-VERIFY §3 的伴随分解**逐项不同、逐和相同**——两读数各是 L_n 的一个非对称裂解（Q⁺ 槽位归属不同），同一物理和 Q(·,n)+Q(n,·) 不依赖裂解选择。

## 5. 平衡特化检验（尖锐可证伪）

取 n=M（x 无关 Maxwellian，∫Mdv=1）。ν̄_M=∫M(v₁)|v−v₁|dv₁>0（正被积）。

**(a) 裸树和不等于 U——反例成立**。平衡特化下 Q⁺(M,M)=ν̄_M·M（增益=碰撞频率×M；标准 Grad/Carleman 恒等，文献支撑）。若 molecule 只迭代增益（无损失），传播子为 e^{τQ⁺(M,·)}，则
\[
e^{\tau Q^{+}(M,\cdot)}M=e^{\bar\nu_M\tau}M\ne M\quad(\bar\nu_M>0,\ \tau>0),
\]
数值 e^{0.7}=2.013753、e^{0.7}−1=1.013753≠0（sop 核验）。正确传播子 e^{τL_v} 含损失、保 M：L_M M=Q(M,M)+Q(M,M)=0。**⇒ 损失项必需，且不在裸 C-原子中。**（任务核心难点之前提，确认。）**口径注（fresh 验证者，L3-FRESH-VERIFY.md §4）**：硬球核下 ν(M)(v)=σ̄∫M(v₁)|v−v₁|dv₁ 依赖 v，e^{ν̄τ}M 的字面常数化形式仅在 pseudo-Maxwellian（B=1）下逐字成立；此处取常数化口径作定性反例，≠M 与损失必需的结论不受影响。

**(b) O-原子损失补齐主链读数算子**。机制 (i) 给生存损失 −ν(M)·，主链读数算子 Q⁺(·,M)−ν̄(M)· 满足
\[
[Q^{+}(\cdot,M)-\bar\nu_M\,\cdot]M=Q^{+}(M,M)-\bar\nu_M M=\bar\nu_M M-\bar\nu_M M=0
\ \Rightarrow\ e^{\tau[Q^{+}(\cdot,M)-\bar\nu_M\cdot]}M=M.\ \checkmark
\]

**(c) 完整 Green–Kubo 复现（条件于 §4 交换链）**。完整 L_v=Q(M,·)+Q(·,M) 为 L²(Mdv) 上自伴算子，核 = 守恒模式 C′（span{M,Mv,M|v|²}）；Σ_M=ρ(Id−Π_M)（投影掉守恒模式）。主链（直接）+ 交换链合并后，
\[
\gamma_{\rm lin}(\tau)=\hat\rho^2\bar\sigma^2\rho\,|T^d|^{-1}\,\langle\tilde\nu_M,\,e^{\tau L_v}\tilde\nu_M\rangle_{L^2(Mdv)},\qquad
\tilde\nu_M:=\bar\nu_M-\Pi_C\bar\nu_M,
\]
与 BRIDGE-EQUILIBRIUM §0（行 21–24）**逐字复现**（含损失、含守恒投影 Π_C、含 ρ̂²σ̄²ρ|T^d|^{-1} 前因子）。平衡检验通过（条件化于交换链记账）。

## 6. 三分清单与可证伪判据

**已证（本角色，纯代数）**：
1. 主链核 W^{(L)} 的精确形式与 L-求和 = 单侧 U^{[1]}(t,s)（§1、§3.1）。
2. 损失机制判定 = (i) O-原子/overlap（DHM 行 788、996、1094 行号级证据；排除 (iii)、并入 (ii) 为对偶表述）。
3. 生存因子形式（分段 e^{−νΔ} vs time-ordered exp(−∫ν)，§3.3 判定）。
4. 时间序单纯形 ↔ 分层指示函数 𝟙_𝒟 (6.21) 的一致性（§3.1）。
5. 裸树和反例 e^{τQ⁺}M=e^{ν̄τ}M≠M（§5(a)，sop 数值核验）。

**文献支撑（继承，非本角色新证）**：Q⁺(M,M)=ν̄_M M 与 Q(M,M)=0（Grad/Carleman 恒等）；线性化 BE 的标准导出（Q(n,g)+Q(g,n) 两项）；L_v 自伴与谱隙 λ₀（Mouhot/Baranger–Mouhot，BRIDGE 引）；O-原子=损失（DHM 原文行 788/996，为 DHM 自述机制，非我新证）。

**条件已证（说明条件）**：平衡 Green–Kubo 复现（§5(c)）条件于 §4 交换链的 ½-对称化记账闭合。

**未证/开放（本步骤之外，移交）**：(i) 步骤 (a) 子树和→n(t_j) 的收敛（另一角色）；(ii) 步骤 (c) τ^{𝔛/9} 路径长可和（另一角色）；(iii) §4 交换链逐系数记账的独立复核（可作下一轮 fresh 验证）。

**可证伪判据（任一推翻本恒等）**：
- (F1) 找到 DHM 机制中 C-原子 Δ 因子本身携带 −ν 的独立证据（若 C-原子已含损失，(i) 判定被削弱——本文结论是 C 只给增益、损失全在 O）。
- (F2) 平衡特化下 §5(c) 与 BRIDGE-EQUILIBRIUM §0 的数值/解析核对不符（如 L_v 与 Q(M,·)+Q(·,M) 的系数错位）。
- (F3) 生存因子不是 time-ordered exp(−∫ν(n(r))dr) 而是常数 e^{−νΔ} 且 τ↛0 的极限不成立（即分层不能细化）。
- (F4) 交换链记账闭合后 γ_lin 前因子 ≠ ε^{2(d-1)}σ̄²|T^d|^{-2}（½/σ̄/|T^d| 任一错位）。

## 7. 未决点

1. **交换链逐系数记账**（§4 最后一段）：系数 1+1 已经 fresh 验证者独立核验（L3-FRESH-VERIFY.md §3，3 态矩阵 sop 复算）并已并入 §4 表述；molecule 级（同一碰撞原子两线角色互换读法如何逐项产生 Q(·,n)）的全文书写仍待补——建议下一轮把 fresh 验证者的矩阵验证并入并做 molecule 级逐项推导。
2. **O-原子重求和与生存因子的严格等价**：本文给了 10 项部分和数值核验 + 形式重求和；严格证明（O-原子链生成函数 = e^{−νΔ}）需在 §8「treating the integral」语境下把 {4}-O 气泡逐层积分精确算出——DHM 已把损失计入 (6.32) 增益口径，但「逐 O-气泡→e^{−νΔ}」的显式等式是文献支撑、非我新证。
3. **前因子 σ̄ 口径**：B=σ̄|v−v₁| 中 σ̄=∫(ê·ω)₊dω 与 Φ_u=ε^{d-1}((v₁−v₂)·ω)₊ 的 ε^{d-1} 归一在 d=2/3 的精确常数——继承 CONTACT-ATOM-VERDICT（p-23），本文不重算。
4. **L=0 项**（两标记由单条粒子线直连、无中间碰撞）：对应 U(t,s) 的自由输运项 e^{T(t−s)} 加生存因子；其与「同时刻共享粒子」极限（t→s，L5）的衔接由 MOLECULE-2TIME §4 L5 负责，不在本步骤。

---
*纪律（inv-4）：已证/条件已证/文献支撑/未证严格三分；不伪造推导；平衡特化已复现 Green–Kubo 核（条件化）；未修改既有文件，仅创建本文件。*
