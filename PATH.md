# H6-μ 推进三：路径级收敛的充分条件与不可跳过的紧性

本稿处理从固定时刻到整条路径的升级。结论是：

1. 对**有限个**有界连续测试函数，若经验测度的标量路径在每个时刻依概率收敛、且满足一个时间等度连续性条件，则这些标量路径在 \([0,T]\) 上一致依概率收敛。
2. 仅知道逐时刻甚至所有有限维分布收敛，**不能**推出路径一致收敛；随机移动尖峰给出反例。
3. 对完整经验测度路径，可以走两条充分路线：
   - 观察量时间等度连续；或
   - 多时刻有限维分布收敛 + Skorokhod \(J_1\) 紧性。
   对 DHM 硬球系统，路线 B 的 FDD 已由固定时刻收敛 + 并界得到；定理 1 未明文提供的是路线 A 的等度连续与路线 B 的 \(J_1\) 紧性。

## 1. 已证明的起点

[PROOF.md](PROOF.md) 已证明：在 2503 定理 1 的假设下，对每个固定 \(t\in[0,t_{\mathrm{fin}}]\)，归一化经验测度
\[
X_\varepsilon(t)=\rho_\varepsilon^{-1}\sum_{i=1}^N\delta_{z_i(t)}
\]
在 \(M_+(E)\) 的弱拓扑下依概率收敛到 \(n(t)dz\)。对固定有界连续 \(\phi\)，切比雪夫甚至给出
\[
\sup_{t\in[0,t_{\mathrm{fin}}]}
\mathbb P\left(
\left|\langle X_\varepsilon(t)-n(t),\phi\rangle\right|>\eta
\right)\longrightarrow0.
\]
注意最后这个式子只是“每个固定 \(\phi\) 的一致标量概率界”，不等于
\(\sup_t|\langle X_\varepsilon(t)-n(t),\phi\rangle|\to0\) 依概率，更不等于完整测度路径收敛。

不引入任何新估计，先把上述均匀二阶矩对时间积分，还可得一个严格但较弱的“时间平均”结果。由 PROOF §3 的证明，对固定有界连续 \(\phi\)，
\[
\sup_{t\in[0,T]}\mathbb E
\left|\langle X_\varepsilon(t)-n(t),\phi\rangle\right|^2
\le C_\phi\left(\varepsilon^\theta+\rho_\varepsilon^{-1}\right)
\longrightarrow0.
\]
在时间可测版本下，Fubini 给出
\[
\mathbb E\int_0^T
\left|\langle X_\varepsilon(t)-n(t),\phi\rangle\right|\,dt
\longrightarrow0,
\]
因而时间平均量也在依概率意义下趋于 0。它不能控制任何单点附近的高峰或路径一致误差；下文的引理和反例正好说明为什么需要额外的模连续性/紧性。

## 2. 引理：时间等度连续可以升级为一致收敛

设 \(f_\varepsilon,f:[0,T]\to\mathbb R\)，\(f\) 连续，并假定 \(t\mapsto f_\varepsilon(t)\) 取连续或右连左极版本，使所涉及的上确界可由有理时间判定、因而可测；若不作此版本约定，则下述概率均理解为外概率。假定：

1. 对每个固定 \(t\in[0,T]\)，\(f_\varepsilon(t)\to f(t)\) 依概率；
2. 对每个 \(\eta>0\)，
\[
\lim_{\delta\downarrow0}\limsup_{\varepsilon\to0}
\mathbb P\left(\sup_{|t-s|\le\delta}|f_\varepsilon(t)-f_\varepsilon(s)|>\eta\right)=0.
\]

则
\[
\sup_{t\in[0,T]}|f_\varepsilon(t)-f(t)|\longrightarrow0
\quad\text{依概率}.
\]

**证明** 取 \(\eta>0\)，令 \(\omega_f\) 为 \(f\) 的连续模。选 \(\delta>0\) 使 \(\omega_f(\delta)<\eta/3\)，再取网格 \(0=t_0<\cdots<t_m=T\)，使相邻间距不超过 \(\delta\)。对 \(t\in[t_j,t_{j+1}]\)，
\[
|f_\varepsilon(t)-f(t)|\le
\sup_{|u-v|\le\delta}|f_\varepsilon(u)-f_\varepsilon(v)|
+|f_\varepsilon(t_j)-f(t_j)|+\eta/3.
\]
由条件 2，第一项超过 \(\eta/3\) 的概率渐近小；由条件 1 和有限网格的并界，第二项在网格上最大超过 \(\eta/3\) 的概率渐近小。故一致误差超过 \(\eta\) 的概率趋零。∎

对有限个测试函数 \(\phi_1,\dots,\phi_m\)，若每个标量路径都满足引理条件，则用有限并界得到
\[
\max_{1\le j\le m}\sup_{t\in[0,T]}
\left|\langle X_\varepsilon(t)-n(t),\phi_j\rangle\right|\longrightarrow0
\quad\text{依概率}.
\]
这给出按有限测试函数定义的时间一致弱收敛。对无限可数测试族同时控制，仍需额外的尾部/紧性信息；不能由“每个固定测试函数分别收敛”直接升级。

## 3. 反例：逐时刻乃至所有有限维分布都不够

取任意两个不同的概率测度 \(\nu_0\ne\nu_1\)。令时间参数为长度 1 的圆周，\(U_\varepsilon\) 在圆周上均匀分布，并取支在 \((-\varepsilon,\varepsilon)\)、取值 \(0\le h_\varepsilon\le1\)、峰值 \(h_\varepsilon(0)=1\)、在支集外为 0 的连续周期“尖峰”函数（例如分段线性的帽函数）。定义
\[
Y_\varepsilon(t)
=\bigl(1-h_\varepsilon(t-U_\varepsilon)\bigr)\nu_0
+h_\varepsilon(t-U_\varepsilon)\nu_1.
\]
对任意固定的 \(t\)，事件 \(Y_\varepsilon(t)\ne\nu_0\) 包含于 \(\{|t-U_\varepsilon|<\varepsilon\}\)，概率至多 \(2\varepsilon\)，故 \(Y_\varepsilon(t)\to\nu_0\) 依概率。对任意有限个时刻 \(t_1,\dots,t_k\)，同理
\[
\mathbb P\bigl(\exists j:Y_\varepsilon(t_j)\ne\nu_0\bigr)\le 2k\varepsilon\to0,
\]
所以所有有限维分布（事实上每个有限时刻集合）都收敛到常值路径 \((\nu_0,\dots,\nu_0)\)。

然而在 \(t=U_\varepsilon\) 时 \(Y_\varepsilon(t)=\nu_1\)，故对任意度量的 \(\sup\) 范数都有
\[
\sup_t d(Y_\varepsilon(t),\nu_0)\ge d(\nu_1,\nu_0)>0
\quad\text{几乎必然}.
\]
因此路径不一致收敛。若路径法则在连续路径空间 \(C([0,1],\mathcal P(E))\) 的一致拓扑（或其 \(J_1\) 拓扑）中紧，则有限维极限唯一迫使其弱极限为常值 \(\nu_0\)，与上式矛盾；故该例也说明**有限维收敛不自动带紧性**。这里没有声称该反例是硬球系统的行为；它只证明从“逐时刻集中”到“路径一致”的逻辑缺口，必须由额外分析估计填补。

## 4. 对完整经验测度路径的两条充分路线

记 \(E=\mathbb T^d\times\mathbb R^d\)，路径空间取 \(D([0,T],M_+(E))\) 的 Skorokhod \(J_1\) 拓扑（若极限路径连续，\(J_1\) 收敛蕴含一致收敛：这是 \(J_1\) 时间变换定义直接给出的）。

### 路线 A：时间等度连续

对每个有界连续测试函数 \(\phi\)，证明
\[
\lim_{\delta\downarrow0}\limsup_{\varepsilon\to0}
\mathbb P\left(\sup_{|t-s|\le\delta}
|\langle X_\varepsilon(t)-X_\varepsilon(s),\phi\rangle|>\eta\right)=0.
\tag{E}
\]
在已有固定时刻收敛的基础上，引理 2 给出每个测试函数的标量路径一致收敛；有限测试族给出时间一致弱收敛。若要得到完整测度的路径法则收敛，还需要控制可数测试族的尾部或在小集合上的紧性，这仍是一个额外估计。

### 路线 B：多时刻有限维收敛 + \(J_1\) 紧性

证明：

1. **有限维分布**：对每个 \(k\)、\(0\le t_1<\cdots<t_k\le T\)，联合经验测度向量在 \(M_+(E)^k\) 中依概率收敛到 \((n(t_1)dz,\dots,n(t_k)dz)\)。这一条**已经成立**：由固定时刻依概率收敛与并界即可得到，不需要多时刻关联。
2. **紧性**：\(\{X_\varepsilon(\cdot)\}\) 在 \(D([0,T],M_+(E))\) 中 \(J_1\)-紧。

在通常的可测框架下（\(E\) 为 Polish 空间，路径空间取 \(J_1\) 拓扑；需验证坐标投影的可测性/连续性），若两者成立，Prokhorov 定理和有限维分布唯一性给出路径法则弱收敛到确定路径 \(t\mapsto n(t)dz\)；由于极限非随机，弱收敛等价于在 Skorokhod 度量下的依概率收敛。若要得到沿尺度序列的几乎必然版本，还需给出可求和误差率或指定一个跨 \(\varepsilon\) 的耦合。

### 对 DHM 系统为什么两条路线都未完成

- 2503v1 定理 1 的 \(s\)-粒子估计是**同一时刻**的；它足以完成路线 B 的第一条（FDD），因为固定时刻依概率收敛经并界已给出多时刻联合收敛到确定点。
- 定理的 \(L^1\) 一致误差控制的是边缘相关函数，不是完整路径的紧性；它没有给出经验测度在 \(J_1\) 中的碰撞跳变/模连续性估计，因而不能直接供路线 A 或 B 的第二条使用。
- 硬球速度在碰撞时刻按原文约定左连续；应用 \(J_1\) 前需在碰撞时刻取右连续修正（碰撞时刻几乎处处可数）或做时间反演。这个版本约定不改变几乎处处路径性质，但必须写在路径定理中。
- 因此唯一的实质缺口是紧性；它进一步归结为 PATH-TIGHTNESS.md 中的碰撞数涨落二阶矩估计。多时刻关联不是 FDD 的障碍，只会出现在碰撞计数方差的连接项里。

## 5. 要补估计的分解

对给定测试 \(\phi\)，可把经验测度增量分成自由运动与碰撞两部分。速度截断后，自由运动项由一致矩界控制；碰撞项的主要困难是碰撞数及其相关性。一次两粒子碰撞使归一化经验测度的总变差至多变化 \(4/\rho_\varepsilon\)，标量测试值至多变化 \(4\|\phi\|_\infty/\rho_\varepsilon\)；单次跳变小并不控制累计碰撞。要证明 (E)，需要：

1. 用能量/高阶矩把速度尾部截断，使尾项在概率上一致小；
2. 控制时间区间内碰撞次数及其对各经验测试函数的累计跳变，得到与 \(\varepsilon\) 无关的模连续界；
3. 有限个测试函数的并界之外，还要从有限测试族过渡到确定弱拓扑的可数测试族（并控制截断/尾部），或直接证明路径紧性；不能只对每个 \(\phi\) 分别做逐点极限。

这些正是 DHM 证明技术可以尝试服务、但原定理并未以路径模形式给出的部分。一个可检验的中间目标，是先证明固定有界 Lipschitz \(\phi\) 的 (E)，再推广到确定弱拓扑的测试族。

## 6. 路径级混合推论：条件形式

若两支各自在某个路径空间（其拓扑使极限确定且前推对混合线性）满足
\[
\mathcal Y_\varepsilon\mid_{\mu_\varepsilon}\to\delta_{\pi_\mu},\qquad
\mathcal Y_\varepsilon\mid_{\nu_\varepsilon}\to\delta_{\pi_\nu},
\]
则混合初态的路径法则趋于
\(\lambda\delta_{\pi_\mu}+(1-\lambda)\delta_{\pi_\nu}\)，只要 \(\pi_\mu\ne\pi_\nu\) 就不是 Dirac。这个推论已在 PROOF §5 写出；它本身不需要知道如何证明两支的路径极限，但它也**不能**告诉我们 DHM 系统是否满足该前提。下一步的实质工作仍是路线 A 或路线 B。

## 7. 路径级证明义务表

| 义务 | 内容 | 现状 |
|---|---|---|
| P1 | 固定测试函数的逐时刻集中 | 已由 PROOF §3 得到 |
| P2 | 固定测试函数的时间等度连续 (E) | 未证；需碰撞/速度尾部估计 |
| P3 | 多时刻、跨粒子的联合阶乘矩因子化 | 未证；DHM 定理 1 只给同一时刻 |
| P4 | \(D([0,T],M_+(E))\) 的 \(J_1\) 紧性 | 未证；需碰撞跳变/模控制 |
| P5 | 路径级混合非 Dirac | 条件于 P2–P4 或相应路径极限；尚无 DHM 无条件版本 |
| P6 | 沿尺度序列的几乎必然版本 | 未证；需可求和率/耦合 |
