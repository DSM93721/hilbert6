# H6-μ 终点：唯一剩余估计的碰撞树形式

> **自检修正（见 SELF-CHECK.md）**：本文件把 (REC) 写作 \(O(\rho^2\varepsilon^\theta)\)，归一化错。连接项 \(m_2-m_1m_1=\operatorname{Cov}(\mathcal C,\mathcal C)=\mathcal O(\rho)\)，正确目标是 (REC')：\(\sup_{u,v}|m_2-m_1m_1|/\rho\le C\)。近平衡谱隙只覆盖动力学模式，流体力学模式代数衰减 \(t^{-d/2}\)（2D 不可积长时尾）。见 SELF-CHECK.md。

## 0. 现状

整条稀薄硬球气体链条只剩一个估计：
\[
\sup_{u\ne v\in[0,t_{\mathrm{fin}}]}
\left|m_2(u,v)-m_1(u)m_1(v)\right|
\le C\rho_\varepsilon^2\varepsilon^\theta,\qquad \theta>0,
\tag{REC}
\]
在 DHM 的长时区间上一致成立。短时版本已被 BGSS 覆盖，长时版本未证。本文档把 (REC) 写成 Lanford/DHM 碰撞树展开里的**精确组合类**，使下一项工作有明确的着手点。

## 1. 碰撞测度第二阶阶乘矩 = 双标记碰撞树

碰撞计数测度 \(\Xi_\varepsilon\) 在时刻 \(u\) 有一个原子，当且仅当某个粒子对 \((i,j)\) 在 \(u\) 处于接触（预碰撞）构形。按 Lanford 的向后流展开，\(\mathbb E[\Xi(du)]\) 由单标记碰撞历史给出；\(\mathbb E[\Xi(du)\Xi(dv)]\)（\(u\ne v\)）由**两个标记碰撞事件**的碰撞历史给出。

每个碰撞历史是一棵带时间标记的二叉树（DHM 的 molecule/collision-tree）：节点是一次二体碰撞，边沿是碰撞粒子；初始速度按巨典范 \(n_0\) 的乘积分配。两个标记碰撞在树中可能：

- **不相连（四个不同粒子、两条独立树）**：对应 \(m_1(u)m_1(v)\) 的主导部分；
- **相连（共用一个粒子，或同一对粒子两次碰撞 = recollision）**：对应连接项 \(m_2-m_1\otimes m_1\)。

因此 (REC) 等价于：

> **目标（双标记连通碰撞树测度）** 两个标记碰撞事件相连（共享粒子或 recollision）的所有碰撞历史，在 \([0,t_{\mathrm{fin}}]\) 上一致地有总测度
> \[
> \le C\rho_\varepsilon^2\varepsilon^\theta.
> \]

这是把 BGSS 的“短时累积量界”延长到 DHM 长时区间的精确形式。

## 2. 为什么 DHM 已经完成了一半

DHM 定理 1 证明的是**同一时刻** \(s\)-粒子相关函数 \(f_s(t)\to \prod n(t)\)，其证明核心正是：在长时区间上，**相连（recollision/长链）碰撞历史的贡献被几何稀疏性抑制**，只有最短程依赖存活。换言之，DHM 已经证明了“单时刻相连树测度小”。

(REC) 需要的是“**双时刻**相连树测度小”，即把 DHM 对同一时刻 \(f_s\) 的累积量控制，改成对碰撞计数测度 \(\Xi_\varepsilon\) 的二阶阶乘矩在两个时间片上的控制。二者使用同一套 molecule/cutting 机器，差别只在标记对象是“同一时刻的一组粒子”还是“两个碰撞事件”。

## 3. 可直接着手的第一引理

对固定短窗口 \(\delta\)（这是路径紧性唯一需要的尺度），先证：
\[
\sup_{s}\iint_{[s,s+\delta]^2}
\left|m_2(u,v)-m_1(u)m_1(v)\right|\,du\,dv
\le C\rho_\varepsilon^2\delta^2.
\tag{CM}
\]
由于窗口 \(\delta\) 可任意小，而 DHM 的长时证明本身是把时间切成 \((log|log\varepsilon|)^{1/2}\) 层、逐层控制碰撞，一个自然的攻击路径是：**在 DHM 的单层（短窗口）内**，用其已有的同层 molecule 估计控制双标记连通树测度，再把层间连接项按 DHM 的长时累积量 ansatz 求和。若层内估计为 \(\rho^2\varepsilon^\theta\)、层间指数衰减，则 (CM) 对任意 \(\delta\) 成立。

这仍是一条未验证的分析路线，不是已证定理；但它把“证明 (REC)”变成了“把 DHM 单层 molecule 估计搬运到碰撞计数测度的双标记树”这一具体、可复现的任务。

## 4. 结论

研究到达了一个明确定义的前沿：(REC) 的长时版本 = 双标记连通碰撞树的测度 \(O(\rho^2\varepsilon^\theta)\)。这一步需要真正扩展 DHM 的碰撞历史/累积量证明，无法在当前文本形式内诚实完成。已证部分的依赖结构、固定时刻/短时路径级结果、以及这条前沿的精确表述，都已写入本目录各文件。

## 5. 缺口按初态进一步收紧（路线 1 进展）

两时刻碰撞相关 \(m_2-m_1\otimes m_1\) 的已知覆盖可按下表分格：

| 初态 | 短时 | 长时 |
|---|---|---|
| 平衡（Gibbs） | 已证（[2008.10403](https://arxiv.org/abs/2008.10403)） | **已证**：协方差由线性化玻尔兹曼方程全局时间控制，含扩散区（[2012.03813](https://arxiv.org/abs/2012.03813)） |
| 近平衡 | 已证 | **未证（但紧邻已证平衡态，是下一目标）** |
| 一般非平衡 | 已证（[2008.10403](https://arxiv.org/abs/2008.10403)） | **未证；这是 (REC) 最难的剩余格** |

因此 (REC) 的开放集不是整条长时区间，而是**非平衡长时**；其中 DHM 的流体步骤（近全局麦克斯韦，定理 2–3）落在“近平衡”格。一个更近的中间目标是：把 [2012.03813](https://arxiv.org/abs/2012.03813) 的平衡态长时协方差界**延拓到近平衡初值**，先闭合近平衡格，再处理一般非平衡格。这比从零攻击一般非平衡长时要窄得多。

## 6. 近平衡延拓的精确形式

设碰撞率泛函为
\[
\mathcal C_\varepsilon(t)
=\frac12\rho_\varepsilon^2\varepsilon^{d-1}
\int_{\text{contact}} f_2(t,x,v_1,x+\varepsilon\omega,v_2)\,
((v_1-v_2)\cdot\omega)_+\,d\omega\,dv_1dv_2\,dx,
\]
其平衡态自协方差
\[
\gamma_\varepsilon(\tau)
=\operatorname{Cov}\big(\mathcal C_\varepsilon(0),\mathcal C_\varepsilon(\tau)\big).
\]
区间碰撞数 \(M_{[0,T]}=\int_0^T\mathcal C_\varepsilon(t)\,dt\) 的方差满足
\[
\operatorname{Var}M_{[0,T]}
=T\int_{-T}^{T}\Big(1-\tfrac{|\tau|}{T}\Big)\gamma_\varepsilon(\tau)\,d\tau.
\]
于是平衡态 (REC) 等价于碰撞率自协方差的可积性
\[
\int_{-\infty}^{\infty}\gamma_\varepsilon(\tau)\,d\tau
=\mathcal O(\rho_\varepsilon)\qquad(\text{Poisson 阶}),
\]
这由 [2012.03813](https://arxiv.org/abs/2012.03813)（协方差被线性化玻尔兹曼方程全局时间控制）给出。

**近平衡延拓目标**：设初态为麦克斯韦 \(M\) 的小扰动 \(n_0=M+\delta g_0\)。要证存在 \(\delta_0>0\)，使对 \(|\delta|\le\delta_0\)，
\[
\sup_{0\le s,t\le t_{\mathrm{fin}}}
\big|m_2(s,t)-m_1(s)m_1(t)\big|
\le C\rho_\varepsilon^2\varepsilon^\theta
\]
一致成立，或等价地证明近平衡碰撞率自协方差 \(\gamma_\varepsilon^{(\delta)}(\tau)\) 对 \(\tau\) 可积且积分对小扰动一致有界。

**可动手的第一引理**：线性化玻尔兹曼半群的两时刻协方差核在平衡态对 \(\tau\) 可积（已知），且作为初值扰动的函数是 Lipschitz 的（待证）。若此 Lipschitz 稳定性成立，则 Duhamel 展开把近平衡 \(\gamma^{(\delta)}\) 控制在平衡 \(\gamma\) 加 \(\delta\)-阶修正，即可闭合近平衡格。这是下一步真正要证的稳定性估计。

## 7. 近平衡格归结为已知谱理论

近平衡延拓不必从零做。线性化玻尔兹曼算子 \(\mathcal L\)（关于麦克斯韦 \(M\)）有经典结构：

- **Grad 分解** \(\mathcal L=\mathcal K-\nu\)，\(\mathcal K\) 紧、\(\mathcal L\) 在 \(L^2(M^{-1})\) 自伴非正；
- **谱隙**：\(\mathcal L\) 的核是五个碰撞不变量 \((1,v,|v|^2)\)，其余部分有谱隙（Carleman 用 Weyl 定理/紧性；显式隙见 Baranger–Mouhot）；
- **近麦克斯韦全局存在**：Grad(1965) 短时；Ukai(1974) 在环面 \(\mathbb T^3\) 对硬势建立全局解（空间 \(L^\infty_v H^s_x\langle v\rangle^k M^{-1}\)）。

因此近平衡扰动 \(n_0=M+\delta g_0\) 的动力学由同一线性化算子加二次余项描述，Duhamel 展开把两时刻协方差写为
\[
\gamma^{(\delta)}(\tau)
=\gamma^{(0)}(\tau)
+\delta\,\big(\text{线性化半群 } e^{\tau\mathcal L}\text{ 的协方差核，由谱隙控制}\big)
+\mathcal O(\delta^2).
\]
只要谱隙/半群衰减给出 \(\gamma^{(0)}\) 的 \(\tau\)-可积性与 \(e^{\tau\mathcal L}\) 的 Lipschitz 稳定性（经典事实），近平衡 (REC) 即闭合。

**结论**：近平衡长时 (REC) **归结为已知结果**（[2012.03813](https://arxiv.org/abs/2012.03813) 的平衡长时协方差 + 线性化玻尔兹曼谱隙 + Ukai 近平衡全局存在），剩余是执行 Duhamel/谱隙估计这一验证性工作；真正仍缺新思想的开放格是**一般非平衡长时**。

## 8. 源级确证：一般非平衡长时是真实缺口

直接核对 DHM 长时论文正文（[arXiv:2408.07818](https://arxiv.org/abs/2408.07818)）：

- 全文有完整的**累积量展开**（§2.1 cumulant expansion）、时间分层（§1.3.1）、molecule 估计与 recollision 计数（47 处），但都是**同一时刻** \(s\)-粒子相关函数的控制；
- 无 `two-time`、`multi-time`、`collision counting/measure`、`second order moment`、`path space` 等两时刻/涨落对象的控制；
- §1.4.3 明确把 **“Fluctuations and large deviations”** 列为 **future horizons**（未来工作），未在本论文证明。

结论：DHM 只证明了长时 **LLN**（同一时刻传播混沌）；两时刻碰撞测度累积量 (REC) 正是他们留给未来的“涨落与大偏差”问题在碰撞测度上的一个二阶特例。它不与 DHM 冲突，但也不被 DHM 覆盖。一般非平衡长时 (REC) 是经过源级确认的、真正的开放点。

## 9. 两时刻双标记 molecule 改造

承接 DHM 的 molecule/cumulant 记号（原子=碰撞、键=粒子线、recollision 数=回路秩 \(\rho\)，计数 (1.23)、单 molecule 估计 (1.24)），把碰撞测度两时刻二阶阶乘矩写成双标记 molecule 展开，见 [TWO-TIME-MOLECULES.md](TWO-TIME-MOLECULES.md)：

- 不相连双标记 → 因子化为 \(m_1\otimes m_1\)；
- 相连双标记 → 连接项 (DM)，即 (REC)；
- (DM) 大概率由 (1.23)+(1.24) 继承，剩余两个技术点：接触原子入 molecule 积分框架、连通子类的 \(\varepsilon^{\upsilon\rho}\) 增益。

这一步把 (REC) 从“涨落理论待推广”压到“DHM molecule 估计的两个子技术点”。经 §3 修正后进一步收紧为**一个**：连接项 = 双标记连通 molecule，其中 \(\rho\ge1\) 环随 DHM 继承，\(\rho=0\) 树（记忆项）才是唯一真难点——它就是非平衡长时下单个粒子碰撞历史的两时刻记忆。
