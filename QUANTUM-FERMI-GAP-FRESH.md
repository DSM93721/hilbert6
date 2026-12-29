# QUANTUM-FERMI-GAP-FRESH.md — 第十轮独立 fresh 复核（角色 verify-fresh-r10，2026-12-29）

## §A 费米均衡谱隙文献主张（JXZ JDE 308 (2022) / arXiv:2102.02656）

**判定：成立（JXZ 部分逐字确认）。JZ KRM 2025 仅元数据级确认（DOI 页未供正文），判 INCONCLUSIVE（元数据 ✓ / Prop 2.5 正文未核）。**

(a) 费米（统计因子 1−δF）✓。§1.1 式 (1.1) 后逐字（[ar5iv](https://ar5iv.labs.arxiv.org/html/2102.02656)）：
"C(F) = ∬ b(v₁−v,ω)[ F′F₁′(1−δF)(1−δF₁) − FF₁(1−δF′)(1−δF₁′) ]dωdv₁"，"δ=ℏ³ (ℏ is the Planck constant)"，0≤F≤1；"Throughout the paper, we take δ=1"。

(b) Prop 2.1（§2.1，四款逐字）：
- (2.1) "C₁(1+|v|)⩽ν(v)⩽C₂(1+|v|)"；
- "The operator K: L²(μ(1−μ)dv)⟶L²(μ(1−μ)dv) is compact"；
- "The linearized collision operator L is symmetric, nonnegative, and its null space is Null(L)=span{1, v, |v|²}"（(2.2)）；
- "There exists a constant λ>0 such that ⟨Lg,g⟩⩾λ|{I−P}g|²_ν"（(2.3)）。
§2.1 首句（coercivity 声明）逐字："The most crucial point in energy estimate is that L is locally coercive, namely, there holds ⟨Lg,g⟩⩾λ|{I−P}g|²_ν, ∀g∈D(L), for some constant λ>0"。
权重（Notation 节）逐字："We write g∈L²(μ(1−μ)dv)≡L²_v if ∫ℝ³|g|²μ(1−μ)dv<+∞"；D(L)={g∈L²(μ(1−μ)dv) | νg∈L²(μ(1−μ)dv)}。
硬球（§1.1 式 (1.2)）："b(v₁−v,ω)=|(v₁−v)·ω|"；守恒核（式 (1.3)）：∫C(F)(1,v,|v|²)dv=0，与 (2.2) 一致。
证明状态：Prop 2.1 前逐字 "we list some results without proof since they are parallel to the results in perturbed Boltzmann equation [24]"（[24]=Glassey 1996）；命题后 "The compactness of K is a consequence of compactness criterion in [45], and (2.3) is the corollary of the three properties above. For more details, see [24, 27, 49]"。
⇒ 交付 QUANTUM-FERMI-GAP-LIT.md L64 的 Prop 2.1 描述（ν 界/K 紧/对称非负/核 {1,v,|v|²}/coercivity (2.3)/Glassey 注）**全部逐字一致** ✓。

(c) 归一化 μ 与 Galilei 框架（§1.1，(1.3) 后 (3) 与式 (1.4) 段）逐字："By the appropriate choice of Galilean frame, the Fermi-Dirac distribution F can be taken with (f,u,θ)=(1,0,1), we denote it by μ(v)=1/(1+e^{|v|²/2−1})" ⇒ 交付 O4 所述成立 ✓（归一化不失一般性 = 原文该句）。

适用范围（我独立读到）：ℝ³ 连续速度、硬球 γ=1、Grad 角截断、平衡 μ=(1+e^{|v|²/2−1})⁻¹、权重 L²(μ(1−μ)dv)、λ>0 **非显式**（Weyl 型，无显式常数公式）。复核对象 = arXiv v1（JDE 308 版式未逐页比对）。
JZ KRM 2025：[DOI 页](https://www.aimsciences.org/article/doi/10.3934/krm.2024014) HTTP 200，元数据逐字 "Kinetic and Related Models, 2025, 18(2): 148-185. doi: 10.3934/krm.2024014"，摘要确认 BFD 硬势逆幂律（1<p<3）；**Prop 2.5 正文不在该页**（仅摘要+引文）。

## §B stage-2 数值独立复核（qstage2-bimodal.json，88 条记录；fresh-verify-r10.py）

工具状态：`qgap-fast.py selftest` **FAIL**（exit 1：L475 TypeError——frozen_fast 未传 need_gsym 时 g_sym=None）；`qgap-fast.py scalecorner` **FAIL**（exit 1：L617 同根因）。JSON 的 res 缺当前代码的 fit_win 键 ⇒ 文件在产出 JSON 后被改动过（回归）。**未改任何项目文件**；以下数值由我独立调用 frozen_fast(need_gsym=True) 与纯 numpy 重算。

| 项 | lead 主张 | 独立重算 | 判定 |
|---|---|---|---|
| selftest exit 0 + S1 锚 | exit 0；bimodal −7.845517316e+00；eq +3.090417108e-01 | **exit 1（TypeError）**；旁路重算：−7.845517316e+00 ✓ / +3.090417108e-01 ✓ | CLI 门不符（脚本缺陷）；锚值符合 |
| peak E/E0（E 不增长） | 1.0000 | 1.0；88 记录全序非增（tol 1e-12）=True | 符合 |
| τ_half | 0.008 | 0.008（该点 E_rel=4.927e-01） | 符合 |
| τ_c（首个 g_fov>1e-3） | 0.1057 | 0.1057142857 | 符合 |
| L1(τ_c) | 0.3255 | 0.3254643636 | 符合 |
| 终衰速率 vs 2λ_attr=1.316623 | 1.316684 | 指定窗口 [2,22.8]&E_rel>1e-10：**1.338864**（n=17）；存储值 1.3166836 **精确复现**于 τ∈[12.0079,22.7856]（末15条，差 2.2e-16） | **口径不符；数值可复现** |
| 渐近速率→2λ_attr | — | 窗口右移收敛：[8,22.8]=1.317760 → [12,22.8]=1.316895 ≈ 2λ_attr（ratio 1.000046） | 支持（我的独立拟合） |
| g_fov(0) | −7.845517 | −7.845517316（rec[0] 与 frozen_fast 一致） | 符合 |
| WT(0)/E0 | ≈−2232 | −2231.995161 | 符合 |
| Dir(0)/E0 | ≈−2215 | −2215.386985 | 符合 |
| R(0)/E0 | ≈+2231 | +2231.078020 | 符合 |
| scalecorner g_fov(0) K=6/7/8 | −7.8455/−12.304/−17.904 | −7.845517/−12.30389/−17.90399 | 符合（CLI 本身 exit 1） |
| scalecorner g_sym(0) | ~+0.655 稳定 | +0.6550572/+0.6550810/+0.6552340 | 符合 |

**§B 判定：数值主张全部独立可复现；两处如实报告——(1) selftest/scalecorner CLI 门在当前文件上 TypeError 崩溃（exit 1，S1 锚与 K 数列经旁路验证仍对）；(2) 1.316684 不是指定窗口 [2,22.8] 的斜率（该窗口=1.338864），而是末 15 条记录窗口的斜率；渐近速率→2λ_attr 的结论不受影响。数值≠证明。**
