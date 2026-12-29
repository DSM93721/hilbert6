# H6-μ 推进五：碰撞计数测度与涨落引理的精确形式

> **自检修正（见 SELF-CHECK.md）**：本文件下文 (REC) 曾写作 \(O(\rho^2\varepsilon^\theta)\)，归一化错——连接项 \(m_2-m_1m_1=\operatorname{Cov}(\mathcal C,\mathcal C)\) 是 \(\mathcal O(\rho)\)，不是 \(\mathcal O(\rho^2\varepsilon^\theta)\)。正确目标是 (REC')：\(\sup_{u,v}|m_2-m_1m_1|/\rho\le C\)。紧性只需该短窗版本，见 SELF-CHECK.md §修正1。

PATH-TIGHTNESS.md 把路径级问题归约到碰撞数涨落引理。这里把该引理进一步拆成可写的对象：**碰撞计数测度的第二阶阶乘矩**，并证明其方差的领头项在代数上精确抵消，只剩一个二时刻、至多四粒子的连接项；控制该连接项的小性即下方的 (CM)/(REC)，它们仍是未证目标。

## 1. 碰撞计数测度

对硬球轨迹，定义随机整数测度 \(\Xi_\varepsilon\)，其原子位于碰撞时刻、每个原子质量 1。于是区间碰撞数
\[
M_{[s,t]}=\Xi_\varepsilon([s,t]).
\]

由碰撞/输运的余面积恒等式，第一矩有密度（这是**接触面**积分，不是全相空间积分；\(\omega\in\mathbb S^{d-1}\) 为接触方向，\(x_2=x+\varepsilon\omega\)）：
\[
m_1(u):=\frac{d}{du}\mathbb E\,\Xi_\varepsilon([0,u])
=\frac12\rho_\varepsilon^2\varepsilon^{d-1}
\int_{\mathbb T^d\times\mathbb R^{2d}\times\mathbb S^{d-1}}
f_2(u,x,v_1,x+\varepsilon\omega,v_2)\,
((v_1-v_2)\cdot\omega)_+\,d\omega\,dv_1dv_2\,dx.
\]
其中 \((\cdot)_+\) 是正部；用对称核 \(|(v_1-v_2)\cdot\omega|\) 时系数应为 \(1/4\)，二者等价。这是同一时刻 \(f_2\) 在接触迹上的加权泛函。注意 (1.18) 的 \(L^1\) 界不自动控制接触迹；接触迹的点态/加权控制正是 DHM 为写出玻尔兹曼碰撞项所必需的输入（属于其证明框架而非定理 1 的明文结论）。**（第六轮复核修正，gatom-2）**：该正则性由 DHM molecule 框架承载——Δ_𝔫 (2.6) 的接触 δ 约束与 dt_𝔫 局部参数化（Jacobi ∫δ(|Δx+tΔv|−ε)[(Δv)·ω]₋dt=1）给出，不再是待补项；详见 CONTACT-ATOM-VERDICT.md（C1–C5）。
\[
\mathbb E M_{[s,t]}=\int_s^t m_1(u)\,du\asymp\alpha\rho_\varepsilon(t-s).
\]

## 2. 方差的精确分解

\[
\operatorname{Var}M_{[s,t]}
=\mathbb E M_{[s,t]}
+\left[\mathbb E\,M_{[s,t]}(M_{[s,t]}-1)-(\mathbb E M_{[s,t]})^2\right].
\]
第一项是自配对（对角项），量级 \(\asymp\alpha\rho_\varepsilon(t-s)\)，归一化后
\[
\frac{\mathbb E M_{[s,t]}}{\rho_\varepsilon^2}
\asymp\frac{\alpha(t-s)}{\rho_\varepsilon}\longrightarrow0,
\]
自动满足目标界 \(C\delta^2\)。

方括号内是**连接二碰撞相关**。令 \(m_2(u,v)\) 为 \(\Xi_\varepsilon\) 的第二阶阶乘矩在 \([s,t]^2\) 上的 Lebesgue 密度（对角是零测集，写 \([s,t]^2\) 即可；**（第六轮复核修正，gatom-2 C4）**两个碰撞时刻联合律的绝对连续性由 DHM dt_𝔫 局部参数化直接提供——原子时间按 Lebesgue dt_𝔫 积分、窗口测度恒等式+逐点 a.e. 密度恒等式，不再是待补前提），则
\[
\mathbb E\,M(M-1)-(\mathbb E M)^2
=\iint_{[s,t]^2}\big[m_2(u,v)-m_1(u)m_1(v)\big]\,du\,dv.
\]
于是碰撞数涨落引理精确等价于：对每个 \(\delta>0\)，
\[
\sup_{s}\iint_{[s,s+\delta]^2}\big|m_2(u,v)-m_1(u)m_1(v)\big|\,du\,dv
\le C\rho_\varepsilon^2\delta^2.
\tag{CM}
\]

把 (CM) 再压成一个点态目标就得到：

**目标（recollision 估计）** 存在 \(\theta>0\) 与 \(C=C(T,\alpha,\beta,d)\)，使
\[
\sup_{u\ne v\in[0,T]}
\left|m_2(u,v)-m_1(u)m_1(v)\right|
\le C\rho_\varepsilon^2\varepsilon^\theta.
\tag{REC}
\]
若 (REC) 成立，则 (CM) 立即成立（对 \(\delta^2\) 窗口积分得 \(C\rho_\varepsilon^2\varepsilon^\theta\delta^2\)）。(REC) 正是断言：**两个不同碰撞事件在 Boltzmann–Grad 极限下渐近独立，recollision 修正为 \(O(\varepsilon^\theta)\)**；这一独立性目前仍未证。

## 3. 连接项的结构

每次碰撞是一对粒子，两次碰撞的粒子集合至多四个：

1. **四个不同粒子（两对互不相交）**：主导部分 \(m_1(u)m_1(v)\) 精确抵消，残差是四粒子、二时刻的连接相关；
2. **三个粒子（两次碰撞共用一个粒子）**：一个粒子的相继碰撞，属于 recollision 型；
3. **两个粒子（同一对撞两次）**：真正的 recollision。

DHM 的同一时刻累积量机器控制的是情形 1 的同一时刻版本；要闭合 (CM)，需要把它推广到长度 \(\delta\) 的时间窗内的两个碰撞时刻。这正是“同一时刻 \(\to\) 同一小区间内两次碰撞”的自然推广。

## 4. 为什么这比全阶多时刻混沌容易

- 只需**二阶**（两次碰撞），不需要所有阶；
- 只需碰撞**计数测度**，不需要完整经验测度路径的多时刻联合分布；
- 只需**短窗口** \(\delta\to0\)，且领头项 \(m_1\otimes m_1\) 在代数上精确抵消（这是恒等式），只有连接残差的小性——即未证的 (CM)/(REC)——需要估计；
- 连接残差的粒子数上界是 4，与 DHM 定理 1 的 \(s\le|\log\varepsilon|\) 范围相容；但其时间结构是两个碰撞时刻，超出定理 1 的同一时刻陈述，这正是需要推广的点。

因此 (CM) 是下一项可攻击的具体估计；它若能对短窗口一致成立，路径级紧性闭合，进而整个稀薄硬球气体的希尔伯特链条闭合（仍限于 DHM 的稀薄、周期环面、强解假设）。

## 5. 文献状态：(REC) 的短时版本已被覆盖

本文的 (REC) 不是一个完全空白的猜想，它落在已有的涨落理论框架内。Bodineau–Gallagher–Saint-Raymond–Simonella 在 Boltzmann–Grad 极限下建立了硬球气体的**动力学涨落理论**：

- [“Fluctuation theory in the Boltzmann–Grad limit”](https://arxiv.org/abs/2004.00311)（发表于 J. Stat. Phys., DOI 10.1007/s10955-020-02549-5）；
- [“Statistical dynamics of a hard sphere gas: fluctuating Boltzmann equation and large deviations”](https://arxiv.org/abs/2008.10403)。

他们证明：远离平衡、**短时间**下，经验测度相对玻尔兹曼解的涨落（尺度 \(\sqrt{\mu_\varepsilon}\)）收敛到由波动玻尔兹曼方程驱动的 Gauss 过程；大偏差关于 \(\mu_\varepsilon\) 指数小。其核心工具是**累积量生成函数的一致先验界**，它精确刻画了“小关联”的精细结构。

这一均匀累积量界直接蕴含碰撞测度二阶累积量的界，即本文的 (REC) 在短时区间成立（甚至给出更强的 Gauss 阶 \((REC)\sim\mu_\varepsilon\) 而非仅仅 \(\le C\mu_\varepsilon^2\varepsilon^\theta\)）。因此：

- **短时**：经验测度路径收敛（含紧性）由 Lanford 的 LLN 加上 BGSS 的涨落理论已严格完成，本文的归约是它的一条子链；
- **长时**：DHM 把 LLN 推广到玻尔兹曼强解的整个寿命区间，但涨落/紧性并未同步延长；此时 (REC) 仍是唯一缺少的新估计，即“把 BGSS 的短时累积量界推广到 DHM 的长时区间”的 recollision 估计。

所以希尔伯特链条的当前精确缺口是：**在 DHM 长时区间上，碰撞测度二阶累积量（及路径紧性）的短时界能否一致延长。** 这是下一项可验证的数学工作。

## 6. 依赖表更新

| 项 | 对象 | 现状 |
|---|---|---|
| 平均碰撞数 | 同一时刻 \(f_2\) 碰撞率 | 已控（DHM） |
| 对角项 \(EM\) | 碰撞测度自配对 | 已控（同上） |
| 连接项 (CM) | \(m_2(u,v)-m_1(u)m_1(v)\)，二时刻至多四粒子 | **短时已由 BGSS 累积量界覆盖；长时未证** |
| 紧性 | (CM) ⇒ Kolmogorov 模控制 ⇒ BL 度量升级 | 条件于 (CM) |
| 路径级混合/几乎必然 | 路径极限 + 可求和率 | 条件于紧性 |
