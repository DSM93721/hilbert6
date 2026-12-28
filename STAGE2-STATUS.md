# 希尔伯特第六问题：已解决 / 未解决版图（阶段 2 文献核对）

本稿把上一阶段（稀薄硬球气体的 Boltzmann 链条）放进希尔伯特第六问题的整体版图，按子方向逐条标注“已解决 / 部分解决 / 未解决”，并给可核对的文献。

## 0. 总判断

希尔伯特第六问题的**全部物理学公理化**仍未完成。已被严格解决的是两个具体子问题：概率的测度公理化，以及**稀薄硬球气体**的牛顿→玻尔兹曼→（特定）流体的链条。其余（稠密流体、量子、相对论、一般非平衡长时涨落、热力学第二定律的完全还原）仍是开放或仅部分解决。

## 1. 概率与力学基础

| 子问题 | 状态 | 关键文献 |
|---|---|---|
| 概率公理化（测度论） | **已解决** | Kolmogorov, *Grundbegriffe* (1933) |
| 概率测度的物理选择（为何取某初态系综） | **未解决**（属桥接假设） | 本目录 NOTE.md §2；遍历性/典型性不唯一 |
| 经典力学公理化 | 已解决（哈密顿/辛几何） | 教科书级 |

## 2. 经典稀薄气体：牛顿 → 玻尔兹曼 → 流体

| 子问题 | 状态 | 关键文献 |
|---|---|---|
| 短时 Boltzmann（Boltzmann–Grad 极限） | **已解决** | Lanford (1975) |
| 长时 LLN（同一时刻传播混沌） | **已解决（稀薄硬球）** | Deng–Hani–Ma, arXiv:2408.07818 / 2503.01800 |
| 短时涨落 | **已解决** | Bodineau–Gallagher–Saint-Raymond–Simonella, arXiv:2008.10403 / 2004.00311 |
| 平衡态长时涨落 | **已解决** | Bodineau et al., arXiv:2012.03813 |
| 近平衡长时涨落 | **归结已知谱理论**（Ukai 近平衡全局 + 谱隙） | 本目录 OPEN-TARGET.md §7 |
| 一般非平衡长时涨落（两时刻碰撞自协方差可积性） | **未解决**（= (REC)，ρ=0 双标记树记忆项） | 本目录 TWO-TIME-MOLECULES.md |
| 玻尔兹曼 → 可压缩 Euler / 不可压缩 NSF | **已解决（受限 regime：近平衡、强解区间、周期环面）** | Deng–Hani–Ma, arXiv:2503.01800 |
| 完整可压缩 Navier–Stokes、湍流、激波后的解 | **未解决** | — |

## 3. 稠密与一般相互作用

| 子问题 | 状态 | 关键文献 |
|---|---|---|
| 稠密硬球（有限体积分数，Enskog 方程）从牛顿力学严格导出 | **未解决**（Enskog 仍为唯象） | 经典 Enskog；无严格微观导出 |
| 长程/软势的 Boltzmann 导出 | **部分解决**（Lanford 型，短时，正则势） | Lanford / Gallagher–Saint-Raymond–Texier |

## 4. 量子与相对论

| 子问题 | 状态 | 关键文献 |
|---|---|---|
| Schrödinger 多体 → 量子 Boltzmann | **可推部分已写**（层级+混沌 ⇒ 碰撞算子 Q，见 [QUANTUM-BOLTZMANN.md](QUANTUM-BOLTZMANN.md)）；开放一步 = 动理学时间传播混沌 | Buttà–Pulvirenti (2026)；Erdős–Salmhofer–Yau；Lukkarinen–Spohn（线性已解） |
| 量子力学公理化 | **部分解决**（von Neumann 1932；代数 QFT/C*-代数框架） | von Neumann；Haag–Kastler |
| 相对论动理学（N 点电荷 → Einstein–Vlasov） | **未解决/部分**（Vlasov 非相对论有结果；相对论显式列为 open problem） | Kiessling, *Hilbert's 6th problem: the relativistic version*；Andreev (2024) |
| 广义相对论/量子引力的公理化 | **未解决** | — |

## 5. 热力学与不可逆性

| 子问题 | 状态 | 关键文献 |
|---|---|---|
| Boltzmann H 定理（稀薄硬球极限内） | **已解决（条件化）** | DHM 长时结果 |
| 第二定律从可逆微观动力学的**完全**还原 | **未解决**（典型性/初态选择仍是假设） | 本目录 NOTE.md §4.2 |

## 6. 关键文献

- Hilbert (1900), 问题 6 原文。
- Kolmogorov (1933), *Grundbegriffe der Wahrscheinlichkeitsrechnung*.
- Lanford (1975), *Time evolution of large classical systems*.
- Deng, Hani, Ma (2024/2025), arXiv:2408.07818 / 2503.01800.
- Bodineau, Gallagher, Saint-Raymond, Simonella (2020), arXiv:2004.00311 / 2008.10403；Bodineau et al. (2020), arXiv:2012.03813.
- Denlinger (2016), arXiv:1605.00607.
- Buttà–Pulvirenti (2026), *On the Boltzmann equation for quantum systems*.
- Kiessling, *Hilbert's 6th problem: the relativistic version*.

## 7. 结论与下一阶段

上一阶段已把“稀薄硬球”窄义链压到一条开放估计 (REC)（一般非平衡长时碰撞自协方差可积性）。本阶段的版图确认：(REC) 是这条链上**唯一仍缺新思想**的点；其余子方向（量子 Boltzmann、稠密 Enskog、相对论动理学、完全热力学还原）是**各自独立**的开放问题，需要分别的工具，不共享 (REC) 的 molecule 机器。
