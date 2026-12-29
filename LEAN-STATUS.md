# Lean 4 形式化起步状态（verify-lean / lead 接手收尾）

**判定标签：PASS。** Lean 4.37.1 工具链已安装（workspace `.tools/lean4/lean-4.37.1-windows/`，含 lean/lake/leanc/leanchecker 全套），FORMAL.md 的 P1–P3 已在**核心库（import Init，无 Mathlib、无 sorry/admit）**下形式化并编译通过（`lean Main.lean` → 0 error、exit 0）。

## 工具链

- 版本：v4.37.1（`research-hilbert6/formal-lean/lean-toolchain`）。
- 位置：`C:\Users\benin\Documents\deepseek-harness\default-workspace\.tools\lean4\lean-4.37.1-windows\bin\`（lean.exe、lake.exe、leanc.exe、leanchecker.exe 等 26 个文件；llean-8 下载的官方 Windows release）。
- 使用：`$env:PATH = "<上述 bin>;" + $env:PATH` 后 `lean Main.lean` 或 `lake build`（lakefile.toml 已就位，`lake build` 因 olean 缓存路径未初始化可能需 `lake env lean Main.lean`）。
- 用户授权：研究用安装（用户明确授权；未动系统 PATH、未装 Mathlib）。

## 已形式化定理（Main.lean，核心库 Int 层）

| 定理 | 对应 FORMAL.md | 内容 | 状态 |
|---|---|---|---|
| `p1_push_affine` | P1 仿射引理 | 有限空间上测度前推与凸组合可交换（pushforward 线性） | ✅ 编译通过 |
| `p1_convex_mass` | P1 附 | 凸组合总质量线性 | ✅ |
| `p1_convex_probability` | P1 附 | 概率测度凸组合（系数和 1）仍为概率测度 | ✅ |
| `p2_variance_identity` | P2a | Var X = E[X²] − (E X)²（总质量 1 假设） | ✅ |
| `p2_chebyshev` | P2b | 离散切比雪夫乘法形式 c²·P(|X−EX|≥c) ≤ Var X | ✅ |
| `p3_union_bound` | P3 | P(A∨B) ≤ P(A)+P(B)（非负权重） | ✅ |
| 辅助引理 ×15 | — | sumFin 加法/乘法/非负/拆分、平方展开、平方非负、离差平方 | ✅ |

**核心库限定**（v4.37.1 实测，llean-8 注明）：import Init 不含 Finset/Real/Field，故有限状态取 `Fin n`、质量函数取 `Fin n → Int`（整数符号测度）、求和自建 `sumFin`。ℚ/ℝ 概率版本需 Mathlib（下一步路线 2b）。

## lead 接手修复记录（llean-8 预算耗尽时 6 处未闭合/缺陷）

1. `sumFin_ite_split`：calc 收尾缺闭合 + `nth_rewrite` 非核心库策略 → 重写为归纳 + `simp [hp]` + `omega`（omega 为核心库策略）。
2. `sq_expand` 收尾 rfl → `(Int.add_assoc _ _ _).symm`。
3. `dev_sq_ge`：`rw [Int.neg_neg]` 后目标 c≤c 未闭合 → `(Int.neg_neg c).symm ▸ Int.le_refl c`。
4. `p1_push_affine`/`p1_convex_mass`/`p2_variance_identity`：`rw` 对 semireducible `sumFin` 定义在 implicit 透明级别匹配失败 → 改为 `unfold` + `have` + `congrArg` 显式应用。
5. `p2_chebyshev`：`event` 未展开、`Int.mul_nonneg` 结合序错 → `simpa [d, A, event]` + calc 乘法结合。
6. `p3_union_bound`：ite 的 Decidable 实例不匹配（`instDecidableOr` vs `propDecidable`）→ 重写为 `rw [← sumFin_add]` + 逐点四分支证明。

**教训**：核心库（无 Mathlib）下 `rw` 对自定义 semireducible def 的匹配不可靠，优先 `unfold`+`exact`/`congrArg`；`if` 的 Decidable 实例在不同上下文是不同项，跨 `have` 传递含 `if` 的等式时要在同一上下文内证。

## 下一步

- P4/P5（PATH.md 的等度连续引理网格证明、并界应用）转 Lean（仍可核心库：有限网格上的 max 分解）。
- 引入 Mathlib（下载量大，需时间与网络）后可做 ℚ/ℝ 概率、积分的 P2 完整版。
- 回归：`lean Main.lean` 应保持 0 error；警告（unused simp args）可选清理。
