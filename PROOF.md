# H6-μ 推进二：固定时刻集中、混合障碍与路径级义务

本稿只使用 [arXiv:2503.01800v1](https://arxiv.org/html/2503.01800v1) 定理 1 已明文给出的 \(s\)-粒子相关函数估计，不把它升级为路径级定理。目标是把“二阶边缘因子化 → 固定时刻经验测度集中”和“固定时刻混合系综非单点”写成可核验的命题。

## 1. 输入定理

取 \(d\in\{2,3\}\)、\(\beta>0\)。设参数 \((\alpha,A,t_{\mathrm{fin}})\) 满足该文 (1.16)，\(n_0\ge0\)、\(\int n_0=1\)，玻尔兹曼方程在 \([0,t_{\mathrm{fin}}]\) 上存在解 \(n(t,z)\)，并满足 (1.17) 的加权 \(L^\infty\) 界。硬球初态取该文的巨典范系综 (1.9)。

**定理 1（DHM）** 对充分小的 \(\varepsilon\)，在 \(t\in[0,t_{\mathrm{fin}}]\) 和 \(s\le |\log\varepsilon|\) 上一致地，相关函数 \(f_s(t,\boldsymbol z_s)\) 满足
\[
\left\|f_s(t,\boldsymbol z_s)-\prod_{j=1}^s n(t,z_j)\mathbf 1_{\mathcal D_s}\right\|_{L^1(\mathbb T^{ds}\times\mathbb R^{ds})}\le \varepsilon^\theta,
\qquad \theta=\theta(d)>0.
\]
特别地，取 \(s=1,2\) 时，一阶与二阶相关函数都趋于乘积形式。

## 2. 归一化经验测度

记单粒子相空间 \(E=\mathbb T^d\times\mathbb R^d\)，并在有限正测度空间
\(M_+(E)\) 的弱拓扑下讨论随机经验测度。注意有限 \(\varepsilon\) 时它的总质量是随机的，故不属于 \(\mathcal P(E)\)。

令
\[
\rho_\varepsilon:=\alpha\varepsilon^{-(d-1)},\qquad
X_\varepsilon(t):=\rho_\varepsilon^{-1}\sum_{i=1}^N\delta_{z_i(t)},
\]
其中 \(X_\varepsilon\equiv0\) 当 \(N=0\)。约定 \(\langle X,\phi\rangle:=\int\phi\,dX\)。

按该文 (1.13) 的缩放，对任意有界可测 \(\phi\),
\[
\mathbb E\langle X_\varepsilon(t),\phi\rangle=\int\phi\,f_1(t)\,dz.
\]
对两个测试函数 \(\phi_1,\phi_2\)，不同粒子的阶乘矩给出
\[
\mathbb E[\langle X_\varepsilon(t),\phi_1\rangle\langle X_\varepsilon(t),\phi_2\rangle]
=\rho_\varepsilon^{-1}\int\phi_1\phi_2\,f_1(t)\,dz
+\iint \phi_1(z_1)\phi_2(z_2)f_2(t,z_1,z_2)\,dz_1dz_2.
\]

## 3. 命题：固定时刻经验测度集中

设 \(\phi\) 有界可测，且 \(t\in[0,t_{\mathrm{fin}}]\)。由定理 1 的 \(s=1,2\) 估计，
\[
\left|\mathbb E\langle X_\varepsilon(t),\phi\rangle-\int\phi\,n(t)\,dz\right|
\le \|\phi\|_\infty\varepsilon^\theta.
\]
又由上式及 \(\|f_1(t)\|_1\) 的一致有界性，
\[
\begin{aligned}
\operatorname{Var}\langle X_\varepsilon(t),\phi\rangle
&=\rho_\varepsilon^{-1}\int\phi^2 f_1(t)\,dz\\
&\quad+\iint\phi(z_1)\phi(z_2)
\big[f_2(t,z_1,z_2)-f_1(t,z_1)f_1(t,z_2)\big]\,dz_1dz_2.
\end{aligned}
\]
因此
\[
\operatorname{Var}\langle X_\varepsilon(t),\phi\rangle
\le \|\phi\|_\infty^2\left(
\rho_\varepsilon^{-1}\|f_1(t)\|_1+
\|f_2(t)-f_1(t)\otimes f_1(t)\|_1
\right)
\longrightarrow0,
\]
其中第二项一致趋零：若 \(\mathcal D_2\) 为两粒子不重叠区域，则
\[
\begin{aligned}
\|f_2(t)-f_1(t)\otimes f_1(t)\|_1
&\le \|f_2(t)-n(t)\otimes n(t)\mathbf 1_{\mathcal D_2}\|_1\\
&\quad+\|n(t)\otimes n(t)(\mathbf 1_{\mathcal D_2}-1)\|_1
+\|n(t)\otimes n(t)-f_1(t)\otimes f_1(t)\|_1\\
&\le C(\varepsilon^\theta+\varepsilon^d),
\end{aligned}
\]
最后一项由 \(\|f_1(t)-n(t)\|_1\le\varepsilon^\theta\) 与 \(\|f_1(t)\|_1\le1+\varepsilon^\theta\) 给出，中间项由 \(n(t)\in L^\infty\) 和排除区域体积 \(O(\varepsilon^d)\) 给出。由于定理 1 对 \(t\) 一致，上述估计对 \(t\in[0,t_{\mathrm{fin}}]\) 一致。切比雪夫不等式给出：对每个有界连续 \(\phi\) 和每个 \(\eta>0\),
\[
\sup_{t\in[0,t_{\mathrm{fin}}]}
\mathbb P\left(
\left|\langle X_\varepsilon(t),\phi\rangle-\int\phi\,n(t)\,dz\right|>\eta
\right)\longrightarrow0.
\]
在 \(M_+(E)\) 的弱拓扑下，目标点 \(n(t)dz\) 的基本邻域只由有限个有界连续测试函数决定；对固定 \(t\)，把这些测试函数与误差界并起来即得联合依概率收敛。因此
\[
X_\varepsilon(t)\longrightarrow n(t)\,dz
\quad\text{in the weak topology, in probability for each fixed }t,
\]
即固定时刻归一化经验测度的法则在 \(M_+(E)\) 上弱收敛于 Dirac 点
\(\delta_{\{n(t)dz\}}\)。这里只声称固定时刻；定理 1 的“对 \(t\) 一致”不等于路径空间上的联合收敛，也不要求额外的紧性论证。

**注**：2503 定理 2–3 的第 (2) 部分已经直接证了固定时刻、固定测试函数下某些经验流体量的依概率收敛。上述命题的增量只是把同一 \(s=2\) 因子化估计整理成完整的固定时刻经验测度陈述，并明确其证明边界。

## 4. 推论：固定时刻的混合障碍

取两个都满足定理 1 假设的巨典范初态族 \(\mu_\varepsilon,\nu_\varepsilon\)，并让两支共用同样的 \(d,\beta,\alpha>0\)，而 \(n_0,A\) 取在同一个共同上界内（于是共用同一个 \(\rho_\varepsilon\) 和同一个映射 \(X_\varepsilon\)）。对应的强玻尔兹曼解在某个固定 \(t\) 满足
\[
n_{\mu}(t)\ne n_{\nu}(t).
\]
取 \(0<\lambda<1\)，考虑混合初态
\[
\omega_\varepsilon:=\lambda\mu_\varepsilon+(1-\lambda)\nu_\varepsilon.
\]
混合初态不必属于完全因子化类；下面的论证只使用每一支各自满足定理 1，以及有限测度的前推对混合的线性性。

对每个满足定理 1 的分支，命题 3 给出
\[
\mathcal L_{\mu_\varepsilon}\!\left(X_\varepsilon^\mu(t)\right)\to
\delta_{\nu_\mu(t)},\qquad
\mathcal L_{\nu_\varepsilon}\!\left(X_\varepsilon^\nu(t)\right)\to
\delta_{\nu_\nu(t)},
\]
其中 \(\nu_\mu(t):=n_\mu(t)dz\)、\(\nu_\nu(t):=n_\nu(t)dz\)。有限 \(\varepsilon\) 下，由经验测度是初态的可测函数，
\[
\mathcal L_\omega(X_\varepsilon(t))
=\lambda\mathcal L_{\mu_\varepsilon}(X_\varepsilon^\mu(t))
+(1-\lambda)\mathcal L_{\nu_\varepsilon}(X_\varepsilon^\nu(t)).
\]
令 \(\varepsilon\to0\)，得全测度法则
\[
\mathcal L_\omega(X_\varepsilon(t))\to
\lambda\delta_{\nu_\mu(t)}+(1-\lambda)\delta_{\nu_\nu(t)}.
\]
若 \(\nu_\mu(t)\ne\nu_\nu(t)\)，存在有界连续测试函数 \(\phi\) 将它们分离；若上述完整法则收敛到某个 Dirac，连续映射 \(X\mapsto\langle X,\phi\rangle\) 会迫使标量法则也为 Dirac，与两支点极限矛盾。因此右边不是 Dirac 测度，混合系综在固定时刻的宏观经验测度法则不可能收敛到单点。若只希望得到确定性的平均边缘，它的期望仍是
\(\lambda n_\mu(t)+(1-\lambda)n_\nu(t)\)，但这不等于说存在一个以该平均初值为初态的单一玻尔兹曼解。

这里不存在“混合系综不满足定理 1 假设”的漏洞：我们从未把定理 1 直接用于混合初态；用的是两支分别收敛与有限 \(\varepsilon\) 法则的线性性。结论只覆盖固定时刻，不包含路径级联合分布。

## 5. 路径级结论：条件形式与证明义务

定义整个时间路径上的随机输出
\[
\mathcal Y_\varepsilon:=(X_\varepsilon(t))_{0\le t\le T},
\qquad
\mathscr L_\varepsilon^{\mathrm{path}}(\mu):=(\mathcal Y_\varepsilon)_*\mu,
\]
取值于某个路径空间（例如带弱拓扑的 \(D([0,T],M_+(E))\)）。设
\[
\mathscr L_\varepsilon^{\mathrm{path}}(\mu_\varepsilon)\to\delta_{\pi_\mu},\qquad
\mathscr L_\varepsilon^{\mathrm{path}}(\nu_\varepsilon)\to\delta_{\pi_\nu}.
\]
只要路径空间与弱拓扑使前推对混合线性，就有
\[
\mathscr L_\varepsilon^{\mathrm{path}}(\omega_\varepsilon)\to
\lambda\delta_{\pi_\mu}+(1-\lambda)\delta_{\pi_\nu},
\]
故若 \(\pi_\mu\ne\pi_\nu\)，混合路径法则不是 Dirac。这个条件命题只是有限 \(\varepsilon\) 线性性与弱极限的直接结果。如果两条确定性路径极限已经存在，那么某个固定时刻的 profile 不同确实足以确认 \(\pi_\mu\ne\pi_\nu\)；固定时刻结果不能提供的是“路径级极限存在”这一步，仍须另证紧性/时间一致性。

要对 DHM 的硬球系统证明该前提，至少还缺三类输入：

1. **多时刻、不同粒子之间的关联控制**：定理 1 给同一时刻 \(s\)-粒子相关函数，要得到路径法则需处理多个时刻的联合阶乘矩及其因子化。
2. **路径紧性与等连续性/碰撞控制**：经验测度在 \(D([0,T],M_+(E))\) 中的紧性不能由固定时刻弱收敛自动得到。
3. **依概率到路径空间极限的充分条件**：有限维依概率收敛加紧性给出路径法则极限；因目标是确定的，这也给出弱拓扑下的依概率收敛。若要逐轨道几乎必然陈述，还需可求和误差率或 Borel–Cantelli 型估计。

在这些输入补齐前，不能把第 4 节的固定时刻结论写成“整个时间路径的混合障碍已经解决”，也不能写成“每条典型轨道都满足某个单一确定性 PDE”。这是一个明确的后续定理目标。

## 6. H6-μ 依赖表

| 编号 | 结论 | 依赖 | 当前状态 |
|---|---|---|---|
| C1 | 确定性流下概率测度前推、刘维尔演化 | A1–A2，保测/可微性 | 已证（初等） |
| C2 | 概率测度不由力学唯一决定 | 同一流的不同不变测度；静态固定点例 | 已证（构造性） |
| C3 | 固定时刻归一化经验测度依概率集中 | DHM 定理 1（s=1,2）、阶乘矩公式、切比雪夫 | 本稿已整理 |
| C4 | 固定时刻混合系综的完整经验测度法则非 Dirac | C3、有限 \(\varepsilon\) 混合线性性、分支极限不同 | 本稿已证（条件于两支定理 1 假设） |
| C5 | 路径空间混合法则非 Dirac | C4 的路径版本 + 路径紧性/多时刻关联 | 仅有条件命题；对 DHM 未证 |
| C6 | 典型单轨道的几乎必然确定性 | C5 + 可求和集中界 | 未证 |
| C7 | NSF/Euler 流体极限 | DHM 定理 2–3 与既有流体极限 | 已有来源定理；范围见 NOTE §5 |

这张表把“已证”“条件已证”“仍需证明”分开，是 H6-μ 对论文结论的最低记账要求。
