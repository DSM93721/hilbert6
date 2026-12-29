import Init

/-
# H6-μ 已闭合链条的形式化起步（verify-lean / Lean 4 核心库）

对应 FORMAL.md 的命题：
- P1（仿射引理 / 前推线性）：p1_push_affine，质量函数的凸组合与映射前推可交换；
  附带 p1_convex_mass（凸组合质量线性）与 p1_convex_probability（概率测度凸组合仍是概率测度）。
- P2（方差恒等式 + 切比雪夫）：p2_variance_identity（Var X = E[X²] − (E X)²）、
  p2_chebyshev（离散切比雪夫，乘法形式 c²·P(|X−EX|≥c) ≤ Var X）。
- P3（并界）：p3_union_bound（P(A∨B) ≤ P(A)+P(B)，非负权重版）。

## 核心库限定说明（v4.37.1 实测）

- 核心库（import Init）不含 Finset/Fintype/Real/Field 等（代数层级已随 mathlib 移出核心库），
  故本文件：
  1. 有限状态空间取 Fin n，求和自建 sumFin（按 n 递归）；
  2. 质量函数取 Fin n → Int（整数权重：一般符号测度；非负条件在需要处显式给出）。
- 所有代数引理均用核心库 Int.* 的实例引理证明，无 sorry/admit。
- 概率设定为 ℚ/ℝ 的版本需要 Mathlib（下一步路线 2b），本步只做核心库可表达的最小闭合。
-/
noncomputable section
open Classical

namespace H6

/-- 有限状态空间 `Fin n` 上的质量函数（有限符号测度的密度）。-/
def Mass (n : Nat) := Fin n → Int

/-- `Fin n` 上的有限和：按 n 递归，末元素为 `Fin.last n`。核心库无 Finset，故自建。-/
def sumFin {n : Nat} (f : Fin n → Int) : Int :=
  match n with
  | 0 => 0
  | m + 1 => sumFin (fun i : Fin m => f i.castSucc) + f (Fin.last m)

/-- 总质量。-/
def mass {n : Nat} (μ : Mass n) : Int := sumFin μ

/-- 两个质量函数的凸组合（系数 a、b）。-/
def convex {n : Nat} (a b : Int) (μ ν : Mass n) : Mass n := fun x => a * μ x + b * ν x

/-- 映射 `f : Fin n → Fin m` 诱导的前推（pushforward）：纤维上的质量求和。-/
def push {n m : Nat} (μ : Mass n) (f : Fin n → Fin m) : Mass m :=
  fun y => sumFin (fun x => if f x = y then μ x else 0)

/-- 随机变量 `X : Fin n → Int` 关于权重 `p` 的期望。-/
def E {n : Nat} (p : Mass n) (X : Fin n → Int) : Int := sumFin (fun x => p x * X x)

/-- 方差（离差平方的加权和）。-/
def V {n : Nat} (p : Mass n) (X : Fin n → Int) : Int :=
  sumFin (fun x => p x * (X x - E p X) * (X x - E p X))

/-- 事件 `|X - m| ≥ c`（不用 abs，用两分支析取等价刻画，规避核心库无 abs API）。-/
def event {n : Nat} (m c : Int) (X : Fin n → Int) : Fin n → Prop :=
  fun x => c ≤ X x - m ∨ X x - m ≤ -c

/-- 事件 A 的概率（非负权重下的有限和）。-/
def prob {n : Nat} (A : Fin n → Prop) (p : Mass n) : Int :=
  sumFin (fun x => if A x then p x else 0)

-- ================= 有限和的基本引理（自建，核心库证明） =================

theorem sumFin_congr {n : Nat} (f g : Fin n → Int) (h : ∀ i, f i = g i) : sumFin f = sumFin g := by
  induction n with
  | zero => rfl
  | succ m ih =>
      simp [sumFin]
      rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc) (fun i => h i.castSucc)]
      rw [h (Fin.last m)]

theorem sumFin_add {n : Nat} (f g : Fin n → Int) : sumFin (fun i => f i + g i) = sumFin f + sumFin g := by
  induction n with
  | zero => rfl
  | succ m ih =>
      simp [sumFin]
      rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc)]
      have shuffle : (sumFin (fun i => f i.castSucc) + sumFin (fun i => g i.castSucc)) + (f (Fin.last m) + g (Fin.last m))
          = (sumFin (fun i => f i.castSucc) + f (Fin.last m)) + (sumFin (fun i => g i.castSucc) + g (Fin.last m)) := by
        calc
          _ = sumFin (fun i => f i.castSucc) + (sumFin (fun i => g i.castSucc) + (f (Fin.last m) + g (Fin.last m))) := Int.add_assoc _ _ _
          _ = sumFin (fun i => f i.castSucc) + (f (Fin.last m) + (sumFin (fun i => g i.castSucc) + g (Fin.last m))) := by
              rw [Int.add_left_comm (sumFin (fun i => g i.castSucc)) (f (Fin.last m)) (g (Fin.last m))]
          _ = (sumFin (fun i => f i.castSucc) + f (Fin.last m)) + (sumFin (fun i => g i.castSucc) + g (Fin.last m)) := (Int.add_assoc _ _ _).symm
      rw [shuffle]

theorem sumFin_mul_left {n : Nat} (c : Int) (f : Fin n → Int) : sumFin (fun i => c * f i) = c * sumFin f := by
  induction n with
  | zero => simp [sumFin, Int.mul_zero]
  | succ m ih =>
      simp [sumFin]
      rw [ih (fun i => f i.castSucc)]
      rw [Int.mul_add]

theorem sumFin_mul_right {n : Nat} (f : Fin n → Int) (c : Int) : sumFin (fun i => f i * c) = sumFin f * c := by
  induction n with
  | zero => simp [sumFin, Int.zero_mul]
  | succ m ih =>
      simp [sumFin]
      rw [ih (fun i => f i.castSucc)]
      rw [Int.add_mul]

theorem sumFin_neg {n : Nat} (f : Fin n → Int) : sumFin (fun i => -(f i)) = - sumFin f := by
  induction n with
  | zero => simp [sumFin, Int.neg_zero]
  | succ m ih =>
      simp [sumFin]
      rw [ih (fun i => f i.castSucc)]
      exact (Int.neg_add (a := sumFin (fun i => f i.castSucc)) (b := f (Fin.last m))).symm

theorem sumFin_sub {n : Nat} (f g : Fin n → Int) : sumFin (fun i => f i - g i) = sumFin f - sumFin g := by
  induction n with
  | zero => simp [sumFin, Int.sub_self]
  | succ m ih =>
      simp [sumFin]
      rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc)]
      calc
        (sumFin (fun i => f i.castSucc) - sumFin (fun i => g i.castSucc)) + (f (Fin.last m) - g (Fin.last m))
          = (sumFin (fun i => f i.castSucc) + f (Fin.last m)) + (-sumFin (fun i => g i.castSucc) + -g (Fin.last m)) := by
              calc
                (sumFin (fun i => f i.castSucc) - sumFin (fun i => g i.castSucc)) + (f (Fin.last m) - g (Fin.last m))
                  = (sumFin (fun i => f i.castSucc) + -sumFin (fun i => g i.castSucc)) + (f (Fin.last m) + -g (Fin.last m)) := rfl
                _ = (sumFin (fun i => f i.castSucc) + f (Fin.last m)) + (-sumFin (fun i => g i.castSucc) + -g (Fin.last m)) := by
                    calc
                      (sumFin (fun i => f i.castSucc) + -sumFin (fun i => g i.castSucc)) + (f (Fin.last m) + -g (Fin.last m))
                        = sumFin (fun i => f i.castSucc) + (-sumFin (fun i => g i.castSucc) + (f (Fin.last m) + -g (Fin.last m))) := Int.add_assoc _ _ _
                      _ = sumFin (fun i => f i.castSucc) + (f (Fin.last m) + (-sumFin (fun i => g i.castSucc) + -g (Fin.last m))) := by
                          rw [Int.add_left_comm (-sumFin (fun i => g i.castSucc)) (f (Fin.last m)) (-g (Fin.last m))]
                      _ = (sumFin (fun i => f i.castSucc) + f (Fin.last m)) + (-sumFin (fun i => g i.castSucc) + -g (Fin.last m)) := (Int.add_assoc _ _ _).symm
          _ = (sumFin (fun i => f i.castSucc) + f (Fin.last m)) + -(sumFin (fun i => g i.castSucc) + g (Fin.last m)) := by
              rw [show -sumFin (fun i => g i.castSucc) + -g (Fin.last m) = -(sumFin (fun i => g i.castSucc) + g (Fin.last m)) from
                (Int.neg_add (a := sumFin (fun i => g i.castSucc)) (b := g (Fin.last m))).symm]
          _ = (sumFin (fun i => f i.castSucc) + f (Fin.last m)) - (sumFin (fun i => g i.castSucc) + g (Fin.last m)) := rfl

theorem sumFin_add_sub {n : Nat} (f g h k : Fin n → Int) :
    sumFin (fun i => f i + g i - (h i + k i)) = sumFin f + sumFin g - (sumFin h + sumFin k) := by
  calc
    sumFin (fun i => f i + g i - (h i + k i))
      = sumFin (fun i => (f i + g i) + -(h i + k i)) := sumFin_congr _ _ (fun i => rfl)
    _ = sumFin (fun i => f i + g i) + sumFin (fun i => -(h i + k i)) := sumFin_add _ _
    _ = (sumFin f + sumFin g) + -(sumFin (fun i => h i + k i)) := by rw [sumFin_add, sumFin_neg]
    _ = (sumFin f + sumFin g) + -(sumFin h + sumFin k) := by rw [sumFin_add]
    _ = sumFin f + sumFin g - (sumFin h + sumFin k) := rfl

theorem sumFin_le {n : Nat} (f g : Fin n → Int) (h : ∀ i, f i ≤ g i) : sumFin f ≤ sumFin g := by
  induction n with
  | zero => exact Int.le_refl 0
  | succ m ih =>
      simp [sumFin]
      exact Int.add_le_add (ih (fun i => f i.castSucc) (fun i => g i.castSucc) (fun i => h i.castSucc)) (h (Fin.last m))

theorem sumFin_nonneg {n : Nat} (f : Fin n → Int) (h : ∀ i, 0 ≤ f i) : 0 ≤ sumFin f := by
  induction n with
  | zero => exact Int.le_refl 0
  | succ m ih =>
      simp [sumFin]
      have hmain : 0 + 0 ≤ sumFin (fun i => f i.castSucc) + f (Fin.last m) :=
        Int.add_le_add (ih (fun i => f i.castSucc) (fun i => h i.castSucc)) (h (Fin.last m))
      rw [Int.zero_add] at hmain
      exact hmain

/-- 按谓词拆分：sumFin f = 在 p 上的部分 + 在补集上的部分（补集用 `if p then 0 else f` 表示，无 ¬）。-/
theorem sumFin_ite_split {n : Nat} (p : Fin n → Prop) (f : Fin n → Int) :
    sumFin f = sumFin (fun i => if p i then f i else 0) + sumFin (fun i => if p i then 0 else f i) := by
  induction n with
  | zero => exact (Int.add_zero 0).symm
  | succ m ih =>
      simp [sumFin]
      rw [ih (fun i => p i.castSucc) (fun i => f i.castSucc)]
      by_cases hp : p (Fin.last m)
      · simp [hp]
        omega
      · simp [hp]
        omega

/-- 常数倍可穿过 `ite` 与 `sumFin`。-/
theorem sumFin_mul_ite {n : Nat} (p : Fin n → Prop) (c : Int) (f : Fin n → Int) :
    sumFin (fun i => if p i then c * f i else 0) = c * sumFin (fun i => if p i then f i else 0) := by
  induction n with
  | zero => simp [sumFin, Int.mul_zero]
  | succ m ih =>
      simp [sumFin]
      rw [ih (fun i => p i.castSucc) (fun i => f i.castSucc)]
      by_cases hp : p (Fin.last m)
      · simp only [hp, ite_true, ite_false]
        rw [Int.mul_add]
      · simp only [hp, ite_true, ite_false]
        rw [Int.add_zero, Int.add_zero]

-- ================= 纯代数辅助引理（核心库 Int 证明） =================

/-- 平方展开（避免常数 2，写成 `a*b + a*b` 形式，核心库无 norm_num/代数层级）。-/
theorem sq_expand (a b : Int) : (a - b) * (a - b) = a * a + b * b - (a * b + a * b) := by
  calc
    (a - b) * (a - b) = (a + -b) * (a + -b) := rfl
    _ = a * (a + -b) + -b * (a + -b) := Int.add_mul a (-b) (a + -b)
    _ = (a * a + a * -b) + (-b * a + -b * -b) := by rw [Int.mul_add, Int.mul_add]
    _ = (a * a + -(a * b)) + (-(b * a) + b * b) := by rw [Int.mul_neg, Int.neg_mul, Int.neg_mul_neg]
    _ = (a * a + -(a * b)) + (-(a * b) + b * b) := by rw [Int.mul_comm b a]
    _ = a * a + (b * b + -(a * b + a * b)) := by
        calc
          (a * a + -(a * b)) + (-(a * b) + b * b)
            = a * a + (-(a * b) + (-(a * b) + b * b)) := Int.add_assoc _ _ _
          _ = a * a + ((-(a * b) + -(a * b)) + b * b) := by rw [Int.add_assoc]
          _ = a * a + (b * b + (-(a * b) + -(a * b))) := by rw [Int.add_comm (-(a * b) + -(a * b)) (b * b)]
          _ = a * a + (b * b + -(a * b + a * b)) := by rw [show -(a * b) + -(a * b) = -(a * b + a * b) from (Int.neg_add (a := a * b) (b := a * b)).symm]
    _ = a * a + b * b - (a * b + a * b) := (Int.add_assoc (a * a) (b * b) (-(a * b + a * b))).symm

/-- 权重 p 乘进展开式。-/
theorem mul_expand (p a b : Int) :
    p * (a * a + b * b - (a * b + a * b)) = p * (a * a) + p * (b * b) - (p * (a * b) + p * (a * b)) := by
  calc
    p * (a * a + b * b - (a * b + a * b)) = p * (a * a + b * b) - p * (a * b + a * b) := Int.mul_sub p (a * a + b * b) (a * b + a * b)
    _ = (p * (a * a) + p * (b * b)) - p * (a * b + a * b) := by rw [Int.mul_add]
    _ = p * (a * a) + p * (b * b) - (p * (a * b) + p * (a * b)) := by rw [Int.mul_add]

/-- 消去 `+c-(c+c)`。-/
theorem cancel_double (a c : Int) : a + c - (c + c) = a - c := by
  calc
    a + c - (c + c) = a + c + -(c + c) := rfl
    _ = a + (c + -(c + c)) := Int.add_assoc a c (-(c + c))
    _ = a + (c + (-c + -c)) := by rw [show -(c + c) = -c + -c from Int.neg_add (a := c) (b := c)]
    _ = a + ((c + -c) + -c) := by rw [Int.add_assoc]
    _ = a + (0 + -c) := by rw [show c + -c = 0 by rw [show c + -c = c - c from rfl, Int.sub_self]]
    _ = a + -c := by rw [Int.zero_add]
    _ = a - c := rfl

/-- 平方非负（核心库无 sq_nonneg，自行用两分支证明）。-/
theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  cases Int.le_total 0 a with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
      have hneg : 0 ≤ -a := Int.neg_nonneg_of_nonpos h
      calc
        0 ≤ (-a) * (-a) := Int.mul_nonneg hneg hneg
        _ = a * a := Int.neg_mul_neg a a

/-- 若 `c ≤ d` 或 `d ≤ -c`（即 `|d| ≥ c`）且 `0 ≤ c`，则 `c*c ≤ d*d`。-/
theorem dev_sq_ge (c d : Int) (h : c ≤ d ∨ d ≤ -c) (hc : 0 ≤ c) : c * c ≤ d * d := by
  cases h with
  | inl hcd =>
      have hd : 0 ≤ d := Int.le_trans hc hcd
      calc
        c * c ≤ c * d := Int.mul_le_mul_of_nonneg_left hcd hc
        _ ≤ d * d := Int.mul_le_mul_of_nonneg_right hcd hd
  | inr hd =>
      have hcd' : c ≤ -d := by
        calc
          c ≤ -(-c) := (Int.neg_neg c).symm ▸ Int.le_refl c
          _ ≤ -d := Int.neg_le_neg hd
      have hd0' : 0 ≤ -d := Int.le_trans hc hcd'
      have h1 : c * c ≤ (-d) * (-d) := by
        calc
          c * c ≤ c * (-d) := Int.mul_le_mul_of_nonneg_left hcd' hc
          _ ≤ (-d) * (-d) := Int.mul_le_mul_of_nonneg_right hcd' hd0'
      rw [Int.neg_mul_neg d d] at h1
      exact h1

-- ================= P1：前推对凸组合仿射（FORMAL.md §3 P1 的有限版本） =================

/-- P1（仿射引理）：前推与凸组合可交换，即 pushforward 是线性的。-/
theorem p1_push_affine {n m : Nat} (a b : Int) (μ ν : Mass n) (f : Fin n → Fin m) :
    push (convex a b μ ν) f = convex a b (push μ f) (push ν f) := by
  funext y
  simp [push, convex]
  calc
    sumFin (fun x => if f x = y then a * μ x + b * ν x else 0)
      = sumFin (fun x => (if f x = y then a * μ x else 0) + (if f x = y then b * ν x else 0)) := by
          apply sumFin_congr
          intro x
          by_cases h : f x = y
          · simp only [h, ite_true, ite_false]
          · simp only [h, ite_true, ite_false, Int.add_zero]
    _ = sumFin (fun x => if f x = y then a * μ x else 0) + sumFin (fun x => if f x = y then b * ν x else 0) := sumFin_add _ _
    _ = a * sumFin (fun x => if f x = y then μ x else 0) + b * sumFin (fun x => if f x = y then ν x else 0) := by
        have h_a : sumFin (fun x => if f x = y then a * μ x else 0) = a * sumFin (fun x => if f x = y then μ x else 0) := by
          calc
            sumFin (fun x => if f x = y then a * μ x else 0)
              = sumFin (fun x => a * (if f x = y then μ x else 0)) := by
                  apply sumFin_congr
                  intro x
                  by_cases h : f x = y <;> simp [h]
            _ = a * sumFin (fun x => if f x = y then μ x else 0) := sumFin_mul_left a (fun x => if f x = y then μ x else 0)
        have h_b : sumFin (fun x => if f x = y then b * ν x else 0) = b * sumFin (fun x => if f x = y then ν x else 0) := by
          calc
            sumFin (fun x => if f x = y then b * ν x else 0)
              = sumFin (fun x => b * (if f x = y then ν x else 0)) := by
                  apply sumFin_congr
                  intro x
                  by_cases h : f x = y <;> simp [h]
            _ = b * sumFin (fun x => if f x = y then ν x else 0) := sumFin_mul_left b (fun x => if f x = y then ν x else 0)
        calc
          sumFin (fun x => if f x = y then a * μ x else 0) + sumFin (fun x => if f x = y then b * ν x else 0)
            = a * sumFin (fun x => if f x = y then μ x else 0) + sumFin (fun x => if f x = y then b * ν x else 0) :=
                congrArg (fun t => t + sumFin (fun x => if f x = y then b * ν x else 0)) h_a
          _ = a * sumFin (fun x => if f x = y then μ x else 0) + b * sumFin (fun x => if f x = y then ν x else 0) :=
                congrArg (fun t => a * sumFin (fun x => if f x = y then μ x else 0) + t) h_b

/-- P1 附：凸组合的总质量是线性的。-/
theorem p1_convex_mass {n : Nat} (a b : Int) (μ ν : Mass n) :
    mass (convex a b μ ν) = a * mass μ + b * mass ν := by
  unfold mass convex
  rw [sumFin_add]
  calc
    sumFin (fun x => a * μ x) + sumFin (fun x => b * ν x)
      = a * sumFin μ + sumFin (fun x => b * ν x) := congrArg (fun t => t + sumFin (fun x => b * ν x)) (sumFin_mul_left a μ)
    _ = a * sumFin μ + b * sumFin ν := congrArg (fun t => a * sumFin μ + t) (sumFin_mul_left b ν)

/-- P1 附：两个概率质量函数的凸组合（系数和为 1）仍是概率质量函数。-/
theorem p1_convex_probability {n : Nat} (a b : Int) (μ ν : Mass n)
    (hμ : mass μ = 1) (hν : mass ν = 1) (hab : a + b = 1) :
    mass (convex a b μ ν) = 1 := by
  rw [p1_convex_mass, hμ, hν]
  rw [Int.mul_one, Int.mul_one]
  exact hab

-- ================= P2：方差恒等式 + 切比雪夫（FORMAL.md §3 P3 的核心代数） =================

/-- P2a（方差恒等式）：Var X = E[X²] − (E X)²，假设总质量为 1。-/
theorem p2_variance_identity {n : Nat} (p : Mass n) (X : Fin n → Int) (hM : mass p = 1) :
    V p X = E p (fun x => X x * X x) - E p X * E p X := by
  let m := E p X
  have hEm : sumFin (fun x => p x * X x) = m := rfl
  have hEm2 : sumFin (fun x => p x * (X x * m)) = m * m := by
    calc
      sumFin (fun x => p x * (X x * m)) = sumFin (fun x => (p x * X x) * m) := by
          apply sumFin_congr
          intro x
          exact (Int.mul_assoc (p x) (X x) m).symm
      _ = sumFin (fun x => p x * X x) * m := sumFin_mul_right (fun x => p x * X x) m
      _ = m * m := by rw [hEm]
  calc
    V p X = sumFin (fun x => p x * (X x - m) * (X x - m)) := rfl
    _ = sumFin (fun x => p x * ((X x - m) * (X x - m))) := by
        apply sumFin_congr
        intro x
        rw [Int.mul_assoc]
    _ = sumFin (fun x => p x * (X x * X x + m * m - (X x * m + X x * m))) := by
        apply sumFin_congr
        intro x
        rw [sq_expand (X x) m]
    _ = sumFin (fun x => p x * (X x * X x) + p x * (m * m) - (p x * (X x * m) + p x * (X x * m))) := by
        apply sumFin_congr
        intro x
        rw [mul_expand (p x) (X x) m]
    _ = sumFin (fun x => p x * (X x * X x)) + sumFin (fun x => p x * (m * m)) - (sumFin (fun x => p x * (X x * m)) + sumFin (fun x => p x * (X x * m))) := by
        rw [sumFin_add_sub]
    _ = E p (fun x => X x * X x) + mass p * (m * m) - (m * m + m * m) := by
        have hm1 : sumFin (fun x => p x * (m * m)) = mass p * (m * m) := by
          rw [mass]
          exact sumFin_mul_right (fun x => p x) (m * m)
        unfold E
        rw [hm1, hEm2]
    _ = E p (fun x => X x * X x) + 1 * (m * m) - (m * m + m * m) := by rw [hM]
    _ = E p (fun x => X x * X x) + (m * m) - (m * m + m * m) := by rw [Int.one_mul]
    _ = E p (fun x => X x * X x) - m * m := by rw [cancel_double (E p (fun x => X x * X x)) (m * m)]
    _ = E p (fun x => X x * X x) - E p X * E p X := rfl

/-- P2b（离散切比雪夫，乘法形式）：非负权重、`0 ≤ c` 时
    `c² · P(|X − E X| ≥ c) ≤ Var X`（除以 c² 的标准形式在核心库缺除法引理，等价形式见 STATUS）。-/
theorem p2_chebyshev {n : Nat} (p : Mass n) (X : Fin n → Int) (c : Int)
    (hpn : ∀ x, 0 ≤ p x) (hc : 0 ≤ c) :
    c * c * prob (event (E p X) c X) p ≤ V p X := by
  let m := E p X
  let d : Fin n → Int := fun x => X x - m
  let A : Fin n → Prop := event m c X
  have hA_main : ∀ x, A x → c * c ≤ d x * d x := by
    intro x hx
    exact dev_sq_ge c (d x) (by simpa [d, A, event] using hx) hc
  have hterm : ∀ x, (if A x then p x * (c * c) else 0) ≤ (if A x then p x * d x * d x else 0) := by
    intro x
    by_cases hx : A x
    · simp only [hx, ite_true, ite_false]
      exact Int.le_trans (Int.mul_le_mul_of_nonneg_left (hA_main x hx) (hpn x))
        (by rw [Int.mul_assoc]; exact Int.le_refl _)
    · simp only [hx, ite_true, ite_false]
      exact Int.le_refl 0
  have hsum_le : sumFin (fun x => if A x then p x * (c * c) else 0) ≤ sumFin (fun x => if A x then p x * d x * d x else 0) :=
    sumFin_le _ _ hterm
  have htail : 0 ≤ sumFin (fun x => if A x then 0 else p x * d x * d x) := by
    apply sumFin_nonneg
    intro x
    by_cases hx : A x
    · simp only [hx, ite_true, ite_false]
      exact Int.le_refl 0
    · simp only [hx, ite_true, ite_false]
      calc
        0 ≤ p x * (d x * d x) := Int.mul_nonneg (hpn x) (int_sq_nonneg (d x))
        _ = p x * d x * d x := (Int.mul_assoc (p x) (d x) (d x)).symm
  have hsplit : V p X = sumFin (fun x => if A x then p x * d x * d x else 0) + sumFin (fun x => if A x then 0 else p x * d x * d x) := by
    exact sumFin_ite_split A (fun x => p x * d x * d x)
  have hc2pull : sumFin (fun x => if A x then p x * (c * c) else 0) = prob A p * (c * c) := by
    calc
      sumFin (fun x => if A x then p x * (c * c) else 0)
        = sumFin (fun x => (if A x then p x else 0) * (c * c)) := by
            apply sumFin_congr
            intro x
            by_cases hx : A x
            · simp only [hx, ite_true, ite_false]
            · simp only [hx, ite_true, ite_false, Int.zero_mul]
        _ = sumFin (fun x => if A x then p x else 0) * (c * c) := sumFin_mul_right _ _
        _ = prob A p * (c * c) := rfl
  have hc2 : prob A p * (c * c) ≤ sumFin (fun x => if A x then p x * d x * d x else 0) := by
    calc
      prob A p * (c * c) = sumFin (fun x => if A x then p x * (c * c) else 0) := hc2pull.symm
      _ ≤ sumFin (fun x => if A x then p x * d x * d x else 0) := hsum_le
  calc
    c * c * prob A p = prob A p * (c * c) := Int.mul_comm (c * c) (prob A p)
    _ ≤ sumFin (fun x => if A x then p x * d x * d x else 0) := hc2
    _ = sumFin (fun x => if A x then p x * d x * d x else 0) + 0 := (Int.add_zero _).symm
    _ ≤ sumFin (fun x => if A x then p x * d x * d x else 0) + sumFin (fun x => if A x then 0 else p x * d x * d x) := Int.add_le_add (Int.le_refl _) htail
    _ = V p X := hsplit.symm

-- ================= P3：并界（FORMAL.md §3 P5 用到的有限并界） =================

/-- P3（并界）：非负权重下 P(A∨B) ≤ P(A) + P(B)。-/
theorem p3_union_bound {n : Nat} (p : Mass n) (A B : Fin n → Prop) (hpn : ∀ x, 0 ≤ p x) :
    prob (fun x => A x ∨ B x) p ≤ prob A p + prob B p := by
  have hterm : ∀ x, (if A x ∨ B x then p x else 0) ≤ (if A x then p x else 0) + (if B x then p x else 0) := by
    intro x
    by_cases hA : A x
    · have hAB : A x ∨ B x := Or.inl hA
      simp only [hAB, hA, ite_true, ite_false]
      by_cases hB : B x
      · simp only [hB, ite_true, ite_false]
        calc
          p x = p x + 0 := (Int.add_zero (p x)).symm
          _ ≤ p x + p x := Int.add_le_add (Int.le_refl (p x)) (hpn x)
      · simp only [hB, ite_true, ite_false]
        rw [Int.add_zero]
        exact Int.le_refl (p x)
    · have hna : ¬ A x := hA
      simp only [hna, ite_true, ite_false, false_or]
      by_cases hB : B x
      · simp only [hB, ite_true, ite_false]
        rw [Int.zero_add]
        exact Int.le_refl (p x)
      · simp only [hB, ite_true, ite_false]
        rw [Int.add_zero]
        exact Int.le_refl 0
  unfold prob
  rw [← sumFin_add]
  apply sumFin_le
  intro x
  by_cases hA : A x
  · by_cases hB : B x
    · have hAB : A x ∨ B x := Or.inl hA
      simp only [hAB, hA, hB, ite_true, ite_false]
      calc
        p x = p x + 0 := (Int.add_zero (p x)).symm
        _ ≤ p x + p x := Int.add_le_add (Int.le_refl (p x)) (hpn x)
    · have hAB : A x ∨ B x := Or.inl hA
      simp only [hAB, hA, hB, ite_true, ite_false, Int.add_zero]
      exact Int.le_refl (p x)
  · by_cases hB : B x
    · have hAB : A x ∨ B x := Or.inr hB
      simp only [hAB, hA, hB, ite_true, ite_false, Int.zero_add]
      exact Int.le_refl (p x)
    · have hnot : ¬ (A x ∨ B x) := by
        intro hOr
        cases hOr with
        | inl ha => exact hA ha
        | inr hb => exact hB hb
      simp only [hnot, hA, hB, ite_true, ite_false, Int.add_zero]
      exact Int.le_refl 0

-- ================= 可计算 sanity check（#eval，核心库可运行） =================

-- Fin 2 上两点均匀权重，凸组合 1·μ + 1·ν 的总质量：期望 1*2 + 1*4 = 6
#eval mass (convex 1 1 (fun _ : Fin 2 => 1) (fun _ : Fin 2 => 2))

-- Fin 2 上均匀权重、X(i) = 1 + i.val：E = 3，V = 4 + 1 = 5
#eval E (fun _ : Fin 2 => 1) (fun i : Fin 2 => (1 : Int) + i.val)
#eval V (fun _ : Fin 2 => 1) (fun i : Fin 2 => (1 : Int) + i.val)

end H6
