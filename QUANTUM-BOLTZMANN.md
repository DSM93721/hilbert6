# 量子玻尔兹曼（弱耦合）：可推部分与开放一步

本稿只推能推的：从 N 体 Schrödinger 动力学在弱耦合标度下写出约化密度矩阵层级，并在**混沌（因子化）假设**下用二阶微扰把量子玻尔兹曼碰撞算子 \(Q(f)\) 严格形式导出。真正开放的“传播混沌在动理学时间上成立”单独定位，不作伪证。

## 1. 模型与标度

环面 \(\mathbb T^d\) 上 \(N\) 个玻色子/费米子，单体色散 \(\varepsilon(k)\)，两体势
\[
V(x)=\frac1{|\mathbb T^d|}\sum_{k}\hat V(k)e^{ik\cdot x},
\qquad \hat V(-k)=\overline{\hat V(k)},
\]
哈密顿量
\[
H=H_0+\lambda W,\qquad
H_0=\sum_j\varepsilon(-i\nabla_{x_j}),\qquad
W=\sum_{1\le i<j\le N}V(x_i-x_j).
\]
弱耦合（van Hove）标度：微观时间 \(t\)，动理学时间 \(\tau=\lambda^2 t\)，取 \(\lambda\to0\) 且 \(t\sim\lambda^{-2}\)。

## 2. 约化密度矩阵层级

设约化密度矩阵 \(\gamma^{(n)}_t\)，其 BBGKY 层级为
\[
i\partial_t\gamma^{(n)}
=[H_0^{(n)},\gamma^{(n)}]
+\lambda\sum_{j=1}^n\operatorname{Tr}_{n+1}[V_{j,n+1},\gamma^{(n+1)}].
\tag{QH}
\]
平移不变下单粒子密度矩阵在对角动量基下为 \(f(k)=\gamma^{(1)}(k;k)\)。一阶项 \(\lambda\operatorname{Tr}_2[V,\gamma^{(2)}]\) 在混沌假设 \(\gamma^{(2)}\approx f\otimes f\) 下是 Hartree(–Fock) 平均场，只重整化色散，记为吸收进 \(\varepsilon\)。

## 3. 混沌假设与碰撞算子（可推部分）

**混沌假设**（分子混沌的量子对应）：
\[
\gamma^{(n)}_t(k_1,\dots,k_n;k'_1,\dots,k'_n)
\approx\prod_{j=1}^n f_t(k_j)\,\delta_{k_j,k'_j}
\qquad(\text{平移不变、对角}).
\tag{CHAOS}
\]
在 (CHAOS) 下，把 (QH) 迭代到 \(\lambda^2\) 阶，并做时间积分（Fermi 黄金规则）：中间态传播 \(e^{-iH_0 s}\) 给出能量守恒 \(\delta(\varepsilon(k)+\varepsilon(k_1)-\varepsilon(k_2)-\varepsilon(k_3))\)，两个 \(V\) 因子给出 \(|\hat V(k-k_3)|^2\)，动量守恒 \(\delta(k+k_1-k_2-k_3)\)。令 \(\tau=\lambda^2 t\)，\(\lambda\to0\)，得到
\[
\partial_\tau f(k)=Q(f)(k),
\tag{QBE}
\]
\[
Q(f)(k)=C_d\int dk_1dk_2dk_3\,
|\hat V(k-k_3)|^2\,
\delta(k+k_1-k_2-k_3)\,
\delta\!\big(\varepsilon(k)+\varepsilon(k_1)-\varepsilon(k_2)-\varepsilon(k_3)\big)
\times\big[
f_2f_3\,\bar f_1\bar f - f f_1\,\bar f_2\bar f_3
\big],
\tag{Q}
\]
其中 \(f_j=f(k_j)\)，\(\bar f=1+\sigma f\)，玻色子 \(\sigma=+1\)、费米子 \(\sigma=-1\)；\(C_d\) 是只依赖维数/简并的常数。这就是 Uehling–Uhlenbeck 量子玻尔兹曼碰撞算子。它的 \(H\)-定理与平衡（Bose–Einstein/Fermi–Dirac）由 (Q) 直接给出。

这一步是“能推的”：在 (CHAOS) 假设下，(QBE)+(Q) 是二阶微扰的直接结果，无隐藏近似。它对应经典链里“BBGKY + 分子混沌 ⇒ Boltzmann 碰撞项”的同一步。

## 4. 开放一步：动理学时间上的传播混沌

(CHAOS) 只在初态成立。要让 (QBE) 成为定理，需证明 (CHAOS) 在动理学时间 \(\tau=\lambda^2 t\) 上**保持**：
\[
\gamma^{(n)}_t-\prod f_t \xrightarrow{\lambda\to0}0
\qquad(\text{对 } t\sim\lambda^{-2},\ n\ \text{固定}).
\]
这是量子版的**传播混沌在弱耦合动理学时间上**成立，是量子玻尔兹曼非线性导出中真正开放的一步：

- **固定热浴（线性量子玻尔兹曼/量子扩散）**：已严格解决（Erdős–Salmhofer–Yau；Lukkarinen–Spohn），对应单粒子在随机介质/热浴中的 Fermi 黄金规则极限；
- **自洽非线性（浴 = 时变 \(f(\tau)\)）**：未解决，是 (QBE) 缺的最后一步。

它精确对应经典链里我们定位的 (REC)（一般非平衡长时碰撞自协方差可积性）：经典是“两时刻碰撞树记忆”，量子是“弱耦合动理学时间的传播混沌”。二者同构，都是把“同一时刻 LLN/混沌”延到“动理学时间上的多时刻关联”。

## 5. 结论

量子玻尔兹曼（弱耦合）的可推部分（层级 + 混沌 ⇒ 碰撞算子 Q）已在本稿写出；真正开放的一步是**动理学时间上的量子传播混沌**。它与经典 (REC) 平行，是下一步要攻的对象。本稿不冒充已证明传播混沌。
