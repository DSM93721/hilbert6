# H6-μ 推进四：路径级瓶颈的精确定位——碰撞数涨落

前一步把路径级问题写成“等度连续或 FDD+紧性”。这里作一个重要修正并给出更精确的归约：**有限维分布已经由固定时刻结果直接得到，多时刻关联并非 FDD 的必要条件；唯一真正缺的是路径紧性，而路径紧性等价于一个关于碰撞数涨落的二阶矩估计。**

## 1. 修正：FDD 已经成立

PROOF §3 已证明：对每个固定 \(t\)，\(X_\varepsilon(t)\to n(t)dz\) 在 \(M_+(E)\) 弱拓扑下依概率收敛。取有限时刻 \(t_1<\cdots<t_k\)。由于目标是确定点，逐坐标依概率收敛经并界即为联合依概率收敛：对任意度量 \(d\) 与 \(\eta>0\)，
\[
\mathbb P\left(\sum_{j=1}^k d(X_\varepsilon(t_j),n(t_j)dz)>\eta\right)
\le \sum_{j=1}^k \mathbb P\left(d(X_\varepsilon(t_j),n(t_j)dz)>\eta/k\right)\to0.
\]
因此有限维分布收敛到确定路径已经成立，不需要任何多时刻关联。此前的“路线 B 需要多时刻联合矩”应撤回：多时刻关联只会出现在**紧性/涨落**估计里，而不在 FDD 里。

## 2. 增量二阶矩分解

固定有界 Lipschitz 测试 \(\phi\)，令 \(Y_\varepsilon(t)=\langle X_\varepsilon(t),\phi\rangle\)。对 \(s<t\)，
\[
Y_\varepsilon(t)-Y_\varepsilon(s)=\frac1{\rho_\varepsilon}\sum_i[\phi(z_i(t))-\phi(z_i(s))].
\]
把每个粒子轨迹拆成自由运动与碰撞：

- 自由运动：函数 \(\phi\) 沿自由流的变化由 \(v_i\cdot\nabla_x\phi\) 控制，积分后对归一化经验测度的贡献不超过 \(L_\phi(t-s)\sup_u\bar V_\varepsilon(u)\)；
- 碰撞：一次两粒子碰撞最多使两个 \(\phi\) 值各变化 \(2\|\phi\|_\infty\)。

设 \(M_{[s,t]}\) 为区间内的总碰撞数，\(\bar V_\varepsilon(u)=\rho_\varepsilon^{-1}\sum_i|v_i(u)|\)。由于弹性碰撞保持总能量 \(E\) 与粒子数 \(N\)，由 Cauchy–Schwarz 对每个 \(u\) 有
\[
\bar V_\varepsilon(u)\le\sqrt{\frac N{\rho_\varepsilon}}\sqrt{\frac{2E}{\rho_\varepsilon}},
\]
右边与 \(u\) 无关。令 \(\bar V_\varepsilon^*\) 为该上界，则
\[
|Y_\varepsilon(t)-Y_\varepsilon(s)|
\le L_\phi(t-s)\bar V_\varepsilon^*
+4\|\phi\|_\infty\,\rho_\varepsilon^{-1}M_{[s,t]}.
\]
于是
\[
\mathbb E|Y_\varepsilon(t)-Y_\varepsilon(s)|^2
\le 2L_\phi^2(t-s)^2\mathbb E[(\bar V_\varepsilon^*)^2]
+2(4\|\phi\|_\infty)^2\frac{\mathbb E[M_{[s,t]}^2]}{\rho_\varepsilon^2}.
\]
这里必须显式写出 \(N,E\) 矩的推导：因 \(2E=\sum_i|v_i|^2\)，用阶乘矩恒等式
\[
\mathbb E[(\bar V_\varepsilon^*)^2]
=\rho_\varepsilon^{-2}\mathbb E\left[\sum_i\sum_j|v_j|^2\right]
=\rho_\varepsilon^{-1}\int|v|^2f_1(t)\,dz
+\iint|v_2|^2f_2(t,z_1,z_2)\,dz_1dz_2.
\]
后一项由 (1.17) 的高斯权重 \(e^{2\beta|v|^2}\)（而非无加权的 \(L^1\) 界 (1.18)）一致有界，第一项 \(\rho_\varepsilon^{-1}\) 可忽略，故 \(\mathbb E[(\bar V_\varepsilon^*)^2]\le C\)，第一项 \(\le C_\phi(t-s)^2\)。

对于第二项，
\[
\mathbb E[M_{[s,t]}^2]=(\mathbb E M_{[s,t]})^2+\operatorname{Var}M_{[s,t]}.
\]
平均碰撞数由碰撞率沿时间积分给出：
\[
\mathbb E M_{[s,t]}
=\int_s^t m_1(u)\,du,
\qquad
m_1(u)=\frac12\rho_\varepsilon^2\varepsilon^{d-1}
\int_{\mathbb T^d\times\mathbb R^{2d}\times\mathbb S^{d-1}}
f_2(u,x,v_1,x+\varepsilon\omega,v_2)\,
((v_1-v_2)\cdot\omega)_+\,d\omega\,dv_1dv_2\,dx.
\]
这是 \(f_2\) 的接触迹加权泛函，其接触迹控制是 DHM 证明框架的输入；因 \(\rho_\varepsilon^2\varepsilon^{d-1}=\alpha\rho_\varepsilon\)，故 \(\mathbb E M_{[s,t]}\asymp \alpha\rho_\varepsilon(t-s)\)，于是 \((\mathbb E M_{[s,t]})^2/\rho_\varepsilon^2\le C(t-s)^2\)。因此所有困难都集中在
\[
\frac{\operatorname{Var}M_{[s,t]}}{\rho_\varepsilon^2}.
\]

## 3. 关键引理：碰撞数涨落

**目标引理（碰撞数涨落）** 对每个 \(\delta>0\)，
\[
\limsup_{\varepsilon\to0}\ \sup_{0\le s\le T-\delta}
\frac{\operatorname{Var}M_{[s,s+\delta]}}{\rho_\varepsilon^2}
\le C\delta^2,
\]
且该上界对 \(s\) 一致。等价地，区间碰撞数的标准差不大于其均值量级，且归一化后不产生比确定性漂移更差的涨落。

这条引理可进一步精确化，见 [COLLISION-MEASURE.md](COLLISION-MEASURE.md)：把碰撞数写成碰撞计数测度 \(\Xi_\varepsilon\) 的总质量 \(M=\Xi_\varepsilon([s,s+\delta])\)，则
\[
\operatorname{Var}M=\mathbb E M
+\left[\mathbb E\,M(M-1)-(\mathbb E M)^2\right],
\]
对角项 \(\mathbb E M\asymp\alpha\rho\delta\) 归一化后 \(\to0\)；方括号内是第二阶阶乘矩密度 \(m_2(u,v)\) 与 \(m_1(u)m_1(v)\) 之差在 \([s,s+\delta]^2\) 上的积分，即一条**二时刻、至多四粒子**的连接项。DHM 定理 1 只给同一时刻相关函数，因而不能直接覆盖这一连接项；但它正是把 DHM 的碰撞历史/累积量机器从“同一时刻”推广到“同一小区间内两次碰撞”的自然下一步。

## 4. 条件定理

若碰撞数涨落引理成立，则对每个固定有界 Lipschitz \(\phi\)，
\[
\mathbb E|Y_\varepsilon(t)-Y_\varepsilon(s)|^2
\le C_\phi|t-s|^2,
\]
且常数对 \(s,t,\varepsilon\) 一致（这里 \(C_\phi\) 与 \(\delta\) 无关，是引理声明的一部分）。由此用标准的 Kolmogorov 型最大估计（含网格间插值：任意长度 \(\le\delta\) 的区间落在至多三个相邻网格单元内，再对有限网格点切比雪夫并界）得到等度连续条件
\[
\lim_{\delta\downarrow0}\limsup_{\varepsilon\to0}
\mathbb P\left(\sup_{|t-s|\le\delta}|Y_\varepsilon(t)-Y_\varepsilon(s)|>\eta\right)=0.
\]
再用 PATH §2 的引理，固定测试族给出时间一致收敛。最后一步是把“逐测试函数”的模控制升级为有界 Lipschitz 度量
\(d_{\mathrm{BL}}(X(t),X(s))=\sup_{\|\phi\|_{\mathrm{BL}}\le1}|\langle X(t)-X(s),\phi\rangle|\)
的模控制：碰撞项常数只依赖 \(\|\phi\|_\infty\le1\)、自由运动项常数只依赖 \(\mathrm{Lip}\,\phi\le1\)，故逐测试估计对单位 BL 球一致；在速度截断后的紧集上取有限 \(\eta\)-网处理可数测试族，并用 DHM 的加权尾部界控制 \(|v|>R\) 尾项。这一截断/有限网步骤标准但需写清。加上质量与速度尾部的紧性，就得到完整经验测度路径在 \(D([0,T],M_+(E))\) 的 \(J_1\) 收敛。因此：

> **碰撞数涨落引理是硬球系统从“固定时刻 Boltzmann”到“整条 Boltzmann 路径”之间唯一缺少的新分析估计。** FDD 不是障碍，多时刻高阶关联不是障碍；障碍是一个具体的二阶矩界，外加一个标准的截断/有限网紧凑性步骤。

这一估计的短时版本已由 Bodineau–Gallagher–Saint-Raymond–Simonella 的涨落理论覆盖（[arXiv:2004.00311](https://arxiv.org/abs/2004.00311)、[arXiv:2008.10403](https://arxiv.org/abs/2008.10403)），其均匀累积量生成函数界直接控制碰撞测度二阶累积量。因此短时区间路径级紧性已严格成立；仍开放的是把它延长到 DHM 的长时 LLN 区间，见 [COLLISION-MEASURE.md](COLLISION-MEASURE.md) §5。

## 5. 为什么这条引理是正确且可操作的目标

1. 平均碰撞数只依赖同一时刻 \(f_2\)，已被 DHM 控制；
2. 方差的连接项是碰撞计数测度的第二阶矩，形式上仍落在 DHM 的“分子/碰撞历史”框架内，只是要在两个时间片上做；
3. 它不需要全阶累积量，只需要二阶；
4. 如果该引理对短区间一致成立，那么整个路径级纲领闭合，无需额外的多时刻逐阶混沌。

## 6. 依赖表更新

| 项 | 内容 | 现状 |
|---|---|---|
| FDD 收敛 | 固定时刻依概率收敛 + 并界 | **已证**（PROOF §3） |
| 平均漂移控制 | \(\bar V_\varepsilon\) 二阶矩、平均碰撞数 | **已证**（DHM \(s=1,2\)） |
| 紧性/等度连续 | 归结为碰撞数涨落引理 | **唯一缺口**（二时刻至多四粒子二阶矩） |
| 路径级混合非 Dirac | 路径极限存在后由混合线性性得到 | 条件于紧性 |
| 逐轨道几乎必然 | 还需可求和率/耦合 | 未证 |

下一项工作就是攻击碰撞数涨落引理：把区间碰撞数写成碰撞计数的矩泛函，用 DHM 的碰撞历史展开估计其第二阶矩，先处理一个固定测试函数，再处理紧性所需的截断与可数测试族。
