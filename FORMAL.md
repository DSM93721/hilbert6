# H6-μ 已闭合链条的形式化规格

本文档把“已证明”与“未证明”严格分开，给出一条可机核的依赖图。每条命题标注假设、结论、证明要点或文献；末尾把开放目标 (REC) 单独隔离。本轮不改动已发布仓库。

## 1. 记号

- \(E=\mathbb T^d\times\mathbb R^d\)，\(z=(x,v)\)；
- 巨典范硬球系统，粒子数 \(N\) 随机，\(\rho_\varepsilon:=\alpha\varepsilon^{-(d-1)}\)，\(\mathbb E N\sim\rho_\varepsilon\)；
- 归一化经验测度 \(X_\varepsilon(t):=\rho_\varepsilon^{-1}\sum_{i=1}^{N}\delta_{z_i(t)}\)；
- \(f_s(t,\boldsymbol z_s)\)：DHM 归一化 \(s\)-粒子相关函数（总质量 \(\to1\)）；
- \(n(t,z)\)：玻尔兹曼强解，加权界见 DHM 式 (1.17)。

## 2. 假设层（公理）

- **A1 微观流**：相空间 \(\Gamma=\bigsqcup_N\Gamma_N\)，几乎处处定义的保粒子数流 \(\Phi^t:\Gamma\to\Gamma\)，参考刘维尔测度在流下不变。
- **A2 制备测度**：一族波莱尔概率测度 \(\mathcal P_\varepsilon\subset\mathcal P(\Gamma)\)；一次实验选定 \(\mu_{0,\varepsilon}\)，\(\mu_{t,\varepsilon}:=(\Phi^t)_*\mu_{0,\varepsilon}\)。不另加随机项。
- **A3 观测**：经验测度与有界连续测试函数。
- **A4 尺度与极限次序**：\(\mathbb E N\sim\alpha\varepsilon^{-(d-1)}\)；迭代极限（固定 \(\alpha\) 令 \(\varepsilon\to0\)，再 \(\alpha\to\infty\)）及 DHM 允许的受约束联合极限。
- **A5 关联控制与正则性**：巨典范初态完全因子化；\(n\) 满足加权 \(L^\infty\) 界；强解存在。

## 3. 命题、假设、结论、依据

**P1 前推/Liouville**（A1+A2）
若 \(\mu_{0,N}\) 有密度 \(\rho_{0,N}\) 且 \(\Phi^t\) 保测，则 \(\rho_{t,N}(z)=\rho_{0,N}(\Phi^{-t}z)\)，刘维尔方程成立，测度空间上的演化是线性的。
依据：变元替换，初等。

**P2 测度非唯一性**（A1）
取两个不同的无重叠静态构形 \(z,z'\)（全零速度），\(\delta_z,\delta_{z'}\) 都是不变概率测度且给不同局域预测；其凸组合仍不变。故 A1 不决定 A2。
依据：构造性；测度凸组合。

**P3 固定时刻经验测度集中**（A1+A2+A4+A5 + DHM 定理 1 \(s=1,2\)）
对每个固定 \(t\in[0,t_{\mathrm{fin}}]\) 与有界连续 \(\phi\)，
\[
\mathbb E\langle X_\varepsilon(t),\phi\rangle=\int\phi f_1(t),\qquad
\operatorname{Var}\langle X_\varepsilon(t),\phi\rangle
\le\|\phi\|_\infty^2\left(\rho_\varepsilon^{-1}\|f_1(t)\|_1+\|f_2(t)-f_1(t)\otimes f_1(t)\|_1\right)\to0.
\]
故 \(X_\varepsilon(t)\to n(t)dz\) 在 \(M_+(E)\) 弱拓扑下依概率收敛。
依据：阶乘矩恒等式 + 切比雪夫；见 PROOF.md §3。

**P4 固定时刻混合非 Dirac**（P3 + 有限 \(\varepsilon\) 线性性）
两支共用 \(\alpha,\beta,d\)、极限 profile \(n_1(t)\ne n_2(t)\)，混合 \(\omega_\varepsilon=\lambda\mu_\varepsilon+(1-\lambda)\nu_\varepsilon\)，则
\[
\mathcal L_{\omega_\varepsilon}(X_\varepsilon(t))\to\lambda\delta_{n_1(t)dz}+(1-\lambda)\delta_{n_2(t)dz}.
\]
非 Dirac。依据：PROOF.md §4。

**P5 有限维分布**（P3 + 并界）
对有限时刻 \(t_1<\dots<t_k\)，逐坐标依概率收敛经并界给出联合依概率收敛到确定点；不需多时刻关联。
依据：\(\mathbb P(\sum_j d_j>\eta)\le\sum_j\mathbb P(d_j>\eta/k)\)。

**P6 短时路径级（含涨落）**（BGSS）
短时区间的经验测度涨落场收敛到波动玻尔兹曼方程驱动的 Gauss 过程，累积量生成函数有一致先验界；由此碰撞测度二阶累积量短时受控。
依据：[arXiv:2004.00311](https://arxiv.org/abs/2004.00311)、[arXiv:2008.10403](https://arxiv.org/abs/2008.10403)。

**P7 长时 LLN**（DHM）
在定理参数窗口内，玻尔兹曼强解整个寿命区间上 \(f_s\to\prod n\)（\(L^1\)，\(s\le|\log\varepsilon|\)）。
依据：[arXiv:2408.07818](https://arxiv.org/abs/2408.07818)、[arXiv:2503.01800](https://arxiv.org/abs/2503.01800)。

## 4. 已机核的恒等式

1. **极化恒等式**：对二次型 \(Q\) 与其对称极化双线性型 \(B\)，
\[
Q(h_0)-\big[\lambda Q(f_0)+(1-\lambda)Q(g_0)\big]
=\lambda(1-\lambda)\big[2B(f_0,g_0)-Q(f_0,f_0)-Q(g_0,g_0)\big],
\qquad h_0=\lambda f_0+(1-\lambda)g_0.
\]
玩具核验（\(Q(x)=x^2,\ \lambda=0.3,\ f_0=1,\ g_0=2\)）：\(\lambda Q(f_0)+(1-\lambda)Q(g_0)=3.1\)，\(Q(h_0)=2.89\)，\(\lambda(1-\lambda)(2f_0g_0-f_0^2-g_0^2)=-0.21=2.89-3.1\)。✓（`sop math:eval`）
2. **接触核因子**：\(\int_{\mathbb S^{d-1}}(u\cdot\omega)_+\,d\omega=\frac12\int_{\mathbb S^{d-1}}|u\cdot\omega|\,d\omega\)，故碰撞率用正部配 \(\frac12\)、用绝对值配 \(\frac14\) 等价。依据：单位球面奇偶性，初等。
3. **脉冲反例**：\(f_n=\mathbf 1_{[1/2-1/n,\,1/2+1/n)}\) 总变差恒为 2，但在 J1 拓扑下不紧。依据：直接计算变差，及 J1 时间变换定义。

以上 1–3（外加并界）均有可运行核验：`node check-identities.mjs`，本轮全部 PASS（球面积分 \(S^1,S^2\)、标量/矩阵极化、脉冲变差、并界）。

## 5. 依赖图（DAG）

```
A1 → P1
A1 → P2
A1,A2,A4,A5,DHM(Thm1) → P3
P3 → P4
P3 → P5
BGSS → P6
DHM(2408/2503) → P7
P3 + 碰撞数涨落(REC) → 长时路径紧性 → (开放)
```

## 6. 开放目标（隔离）

**不在已证集合内**：长时 (REC)
\[
\sup_{u\ne v\in[0,t_{\mathrm{fin}}]}|m_2(u,v)-m_1(u)m_1(v)|\le C\rho_\varepsilon^2\varepsilon^\theta.
\]
碰撞树形式与第一引理见 OPEN-TARGET.md。此目标与上表无依赖关系，是唯一未闭项。
