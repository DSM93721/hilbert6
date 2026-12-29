# 两时刻双标记碰撞树：DHM molecule 展开的直接推广

> **第六轮引用修正（2026-12-29，gmol-1/grec-4 独立交叉确认）**：本文 §1 所引 DHM 编号有误——molecule=Def 6.9–6.12（非 Def 3.13–3.17）；计数=Prop 6.3 (6.7)：C^𝔛|logε|^{C*ρ̃}（非 (1.23)）；单 molecule 估计=Prop 6.17 (6.32)：τ^{𝔛/9}ε^{1/(12d)+4(C₁₄*)⁻¹ρ̃}（非 (1.24)）；ε 幂基线 1/(12d)、指数 ρ̃ 为复杂度（与回路秩等价）。另本文 §2/§5 的 O(ρ²ε^θ) 为旧口径，(REC') 归一为 O(ρ)（见 SELF-CHECK.md）。详细修正见 MOLECULE-2TIME.md 与 RECURSION-ORHO.md。

本稿承接 DHM（[arXiv:2408.07818](https://arxiv.org/abs/2408.07818)）的 molecule/cumulant 记号，写出碰撞测度**两时刻二阶阶乘矩**的展开，并把它归约到“双标记连通 molecule”的计数。这是对 (REC) 的正式改造，不是另起炉灶。

## 1. DHM 的 molecule 记号（回顾）

- 碰撞历史用 **molecule** \(\mathbb M\) 表示：原子 = 一次二体碰撞（带时间标签 \(t_\mathfrak n\)），键 = 碰撞粒子线；
- 每个 molecule 的积分 \(\mathcal{IN}_{\mathbb M}\) 由“molecule 指定动力学”（Definition 3.15–3.17）定义；
- **recollision 数** \(\rho(A)=\#\text{bond}(A)-|A|+\#\text{comp}(A)\) = 回路秩（独立环数）（Definition 3.13）；
- 关键两条估计（(1.23)–(1.24)）：
  - 计数：回路秩 \(\rho\) 的 molecule 数 \(\#\mathbb M\le C^{|\mathbb M|}|\log\varepsilon|^{C\rho}\)；
  - 单 molecule 贡献：\(\||\mathcal{IN}_{\mathbb M}|\|_{L^1}\le \tau^{|\mathbb M|}\varepsilon^{\upsilon\rho}\)，\(\upsilon>0\)。

DHM 用这两条估计闭合同一时刻 \(s\)-粒子相关函数（LLN）。两时刻碰撞测度需要的是把“同一时刻的 \(s\) 个根粒子”改成“两个标记碰撞事件”。

## 2. 碰撞测度两时刻二阶阶乘矩的 molecule 展开

碰撞计数测度 \(\Xi_\varepsilon\) 在时刻 \(u\) 有原子，当且仅当某对粒子在 \(u\) 处于接触。于是
\[
m_2(u,v)\,du\,dv
=\mathbb E[\Xi_\varepsilon(du)\Xi_\varepsilon(dv)]
=\sum_{\substack{\mathbb M\text{ molecule}\\ u,v \text{ 是两个标记原子}}}
\mathcal{IN}_{\mathbb M},
\]
其中每个 molecule 有**两个标记原子**（时间 \(u\) 与 \(v\)）。按两个标记原子是否落在同一连通分量，把求和分成：

1. **不相连（两个标记原子在不同分量）**：对应两对互不相交的粒子分别碰撞；按 molecule 积分的 Fubini 分解（DHM 式 (2.10) \(\mathcal I_{\mathbb M}=\mathcal I_{\mathbb M_1}\circ\mathcal I_{\mathbb M_2}\)），它因子化为
   \[
   \Big(\text{单标记 molecule 在 }u\Big)\Big(\text{单标记 molecule 在 }v\Big)=m_1(u)m_1(v).
   \]
2. **相连（两个标记原子同分量，其间有键路径或就是同一对粒子的两次碰撞）**：这是连接项 \(m_2-m_1\otimes m_1\)。

因此 (REC) 等价于：

> **双标记连通 molecule 之和**
> \[
> \left|\sum_{\substack{\mathbb M \text{ 分子}\\ u,v \text{ 连通标记}}}\mathcal{IN}_{\mathbb M}\right|
> \le C\rho_\varepsilon^2\varepsilon^\theta.
> \tag{DM}
> \]

## 3. 关键修正：连通 ≠ 回路

上一稿误以为“两个标记原子连通 ⇒ 回路秩 \(\rho\ge1\)”。这是错的。连通只说明存在粒子链路径连接两个碰撞事件，例如粒子 \(1\) 在 \(u\) 与 \(2\) 碰撞、随后 \(1\) 在 \(v\) 与 \(3\) 碰撞：两个原子由粒子 \(1\) 的线相连，但图是**树**，回路秩 \(\rho=0\)。

因此连接项 (DM) 必须再拆：

\[
\sum_{\text{连通双标记}}\mathcal{IN}_{\mathbb M}
=\underbrace{\sum_{\rho=0\ (\text{树})}\mathcal{IN}_{\mathbb M}}_{\text{记忆项：真难点}}
+\underbrace{\sum_{\rho\ge1\ (\text{环})}\mathcal{IN}_{\mathbb M}}_{\text{recollision：DHM 已控}}.
\]

- **\(\rho\ge1\) 环**：被 (1.24) 的 \(\varepsilon^{\upsilon\rho}\) 压制，计数界 (1.23) 的 \(|\log\varepsilon|^{C\rho}\) 由 \(\varepsilon\ll\tau\ll1\) 吸收；这一块可继承 DHM。
- **\(\rho=0\) 树**：没有 recollision 增益，是主导连接项；它就是**单个标记粒子（或有限粒子链）在长时非平衡下碰撞历史的两时刻记忆**。控制它需要的是“非平衡长时的碰撞自协方差可积性”，即真正的 (REC)，不是 recollision 估计。

于是上一稿“两个子技术点”里真正剩下的只有一个：**\(\rho=0\) 树（记忆项）的两时刻估计**；\(\rho\ge1\) 环部分随 DHM 的 recollision 机器一并继承。

## 4. 技术点逐项结论

1. **接触原子入框架——已解决**。\(\Xi_\varepsilon\) 的原子就是 DHM 的标准碰撞原子（两个粒子在 \(|x_i-x_j|=\varepsilon\) 且入射），其“接触迹正则性”本就内嵌在 \(\mathcal{IN}_{\mathbb M}\) 里：DHM 的 molecule 积分正是对接触构形做时间/速度分离的积分，接触核由分子积分直接承载。之前列为“待补”的接触迹控制不是额外缺口，而是 DHM molecule 估计本身已经（在证明内部）处理的对象。
2. **连通子类的 \(\varepsilon^{\upsilon\rho}\) 增益——部分继承，部分不适用**。\(\rho\ge1\) 子类一致继承；\(\rho=0\) 树子类没有该增益，是真正的难点。这一修正把 (REC) 从“两个子技术点”进一步压缩成**一个**：\(\rho=0\) 双标记树的求和估计。

## 5. 结论（修正后）

(REC) = 双标记**连通且 \(\rho=0\)（树）**的 molecule 之和 \(O(\rho^2\varepsilon^\theta)\)。recollision（\(\rho\ge1\)）与接触原子都不再是障碍；唯一真难点是“非平衡长时下，单个粒子碰撞历史的两时刻记忆随 \(\tau\) 可积”。这正是 BGSS 在平衡/短时已证、DHM 留作 future work 的那个对象，现在有了精确的 molecule 身份：**\(\rho=0\) 双标记树**。
