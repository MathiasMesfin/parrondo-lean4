module

public import Parrondo.Defs

@[expose] public section

/-!
# 6-State Regime-Switching Parrondo's Paradox & Finite-Horizon Bounds
`Fin 6`: `0=(0,0), 1=(1,0), 2=(2,0), 3=(0,1), 4=(1,1), 5=(2,1)`.
`ε₀=1/200, ε₁=1/50, q₀₁=1/10, q₁₀=1/5, γ=1/2`; worst-case `(0,1)` break-even `N*=58`.
-/

namespace Parrondo.Regime

abbrev Vec6 := Fin 6 → ℚ
abbrev Mat6 := Fin 6 → Fin 6 → ℚ

def sumVec6 (v : Vec6) : ℚ := v 0 + v 1 + v 2 + v 3 + v 4 + v 5
def dot6 (u v : Vec6) : ℚ := u 0 * v 0 + u 1 * v 1 + u 2 * v 2 + u 3 * v 3 + u 4 * v 4 + u 5 * v 5
def vecMul6 (v : Vec6) (P : Mat6) : Vec6 := fun j =>
  v 0 * P 0 j + v 1 * P 1 j + v 2 * P 2 j + v 3 * P 3 j + v 4 * P 4 j + v 5 * P 5 j

def IsProbVec6 (π : Vec6) : Prop := (∀ i : Fin 6, 0 ≤ π i) ∧ sumVec6 π = 1
def IsStationary6 (P : Mat6) (π : Vec6) : Prop :=
  IsProbVec6 π ∧ (∀ j : Fin 6, vecMul6 π P j = π j)

/-- Lift two 3×3 regime transition matrices via `P_{(i,s),(j,s')} = P^{(s)}_{ij} * Q_{ss'}`. -/
def lift6 (P0 P1 : Mat3) (q01 q10 : ℚ) : Mat6 := fun a b =>
  match a, b with
  | 0, 0 => P0 0 0 * (1 - q01) | 0, 1 => P0 0 1 * (1 - q01) | 0, 2 => P0 0 2 * (1 - q01) | 0, 3 => P0 0 0 * q01 | 0, 4 => P0 0 1 * q01 | 0, 5 => P0 0 2 * q01
  | 1, 0 => P0 1 0 * (1 - q01) | 1, 1 => P0 1 1 * (1 - q01) | 1, 2 => P0 1 2 * (1 - q01) | 1, 3 => P0 1 0 * q01 | 1, 4 => P0 1 1 * q01 | 1, 5 => P0 1 2 * q01
  | 2, 0 => P0 2 0 * (1 - q01) | 2, 1 => P0 2 1 * (1 - q01) | 2, 2 => P0 2 2 * (1 - q01) | 2, 3 => P0 2 0 * q01 | 2, 4 => P0 2 1 * q01 | 2, 5 => P0 2 2 * q01
  | 3, 0 => P1 0 0 * q10 | 3, 1 => P1 0 1 * q10 | 3, 2 => P1 0 2 * q10 | 3, 3 => P1 0 0 * (1 - q10) | 3, 4 => P1 0 1 * (1 - q10) | 3, 5 => P1 0 2 * (1 - q10)
  | 4, 0 => P1 1 0 * q10 | 4, 1 => P1 1 1 * q10 | 4, 2 => P1 1 2 * q10 | 4, 3 => P1 1 0 * (1 - q10) | 4, 4 => P1 1 1 * (1 - q10) | 4, 5 => P1 1 2 * (1 - q10)
  | 5, 0 => P1 2 0 * q10 | 5, 1 => P1 2 1 * q10 | 5, 2 => P1 2 2 * q10 | 5, 3 => P1 2 0 * (1 - q10) | 5, 4 => P1 2 1 * (1 - q10) | 5, 5 => P1 2 2 * (1 - q10)

def eps0 : ℚ := 1 / 200
def eps1 : ℚ := 1 / 50
def q01 : ℚ := 1 / 10
def q10 : ℚ := 1 / 5
def gamma : ℚ := 1 / 2
def pA (e : ℚ) : Vec3 := fun _ => 1 / 2 - e
def pB (e : ℚ) : Vec3 | 0 => 1 / 10 - e | 1 => 3 / 4 - e | 2 => 3 / 4 - e
def pC (e : ℚ) : Vec3 := mixVec gamma (pA e) (pB e)
def PA6 : Mat6 := lift6 (mod3Matrix (pA eps0)) (mod3Matrix (pA eps1)) q01 q10
def PB6 : Mat6 := lift6 (mod3Matrix (pB eps0)) (mod3Matrix (pB eps1)) q01 q10
def PC6 : Mat6 := lift6 (mod3Matrix (pC eps0)) (mod3Matrix (pC eps1)) q01 q10
def reward6 (p0 p1 : Vec3) : Vec6
  | 0 => 2 * p0 0 - 1 | 1 => 2 * p0 1 - 1 | 2 => 2 * p0 2 - 1 | 3 => 2 * p1 0 - 1 | 4 => 2 * p1 1 - 1 | 5 => 2 * p1 2 - 1
def rA6 : Vec6 := reward6 (pA eps0) (pA eps1)
def rB6 : Vec6 := reward6 (pB eps0) (pB eps1)
def rC6 : Vec6 := reward6 (pC eps0) (pC eps1)

def piA6 : Vec6 | 0 => 2 / 9 | 1 => 2 / 9 | 2 => 2 / 9 | 3 => 1 / 9 | 4 => 1 / 9 | 5 => 1 / 9
def piB6 : Vec6
  | 0 => 113564141906 / 444326098917 | 1 => 45741608686 / 444326098917 | 2 => 136911648686 / 444326098917
  | 3 => 56435057923 / 444326098917  | 4 => 23012711108 / 444326098917 | 5 => 68660930608 / 444326098917
def piC6 : Vec6
  | 0 => 18392943236 / 79978357332 | 1 => 13552052701 / 79978357332 | 2 => 21373908951 / 79978357332
  | 3 => 9166160428 / 79978357332  | 4 => 6790198008 / 79978357332  | 5 => 10703094008 / 79978357332

theorem piA6_stationary : IsStationary6 PA6 piA6 := by
  refine ⟨⟨fun i => by match i with | 0|1|2|3|4|5 => norm_num [piA6], by norm_num [sumVec6, piA6]⟩, fun j => ?_⟩
  match j with | 0|1|2|3|4|5 => norm_num [vecMul6, PA6, lift6, mod3Matrix, pA, eps0, eps1, q01, q10, piA6]

theorem piB6_stationary : IsStationary6 PB6 piB6 := by
  refine ⟨⟨fun i => by match i with | 0|1|2|3|4|5 => norm_num [piB6], by norm_num [sumVec6, piB6]⟩, fun j => ?_⟩
  match j with | 0|1|2|3|4|5 => norm_num [vecMul6, PB6, lift6, mod3Matrix, pB, eps0, eps1, q01, q10, piB6]

theorem piC6_stationary : IsStationary6 PC6 piC6 := by
  refine ⟨⟨fun i => by match i with | 0|1|2|3|4|5 => norm_num [piC6], by norm_num [sumVec6, piC6]⟩, fun j => ?_⟩
  match j with | 0|1|2|3|4|5 => norm_num [vecMul6, PC6, lift6, mod3Matrix, pC, mixVec, gamma, pA, pB, eps0, eps1, q01, q10, piC6]

theorem piA6_unique (π : Vec6) (h : IsStationary6 PA6 π) : ∀ i : Fin 6, π i = piA6 i := by
  have hs := h.1.2
  have h0 := h.2 0; have h1 := h.2 1; have h2 := h.2 2; have h3 := h.2 3; have h4 := h.2 4
  norm_num [sumVec6, vecMul6, PA6, lift6, mod3Matrix, pA, eps0, eps1, q01, q10] at hs h0 h1 h2 h3 h4
  intro i; match i with | 0|1|2|3|4|5 => norm_num [piA6]; linarith

theorem piB6_unique (π : Vec6) (h : IsStationary6 PB6 π) : ∀ i : Fin 6, π i = piB6 i := by
  have hs := h.1.2
  have h0 := h.2 0; have h1 := h.2 1; have h2 := h.2 2; have h3 := h.2 3; have h4 := h.2 4
  norm_num [sumVec6, vecMul6, PB6, lift6, mod3Matrix, pB, eps0, eps1, q01, q10] at hs h0 h1 h2 h3 h4
  intro i; match i with | 0|1|2|3|4|5 => norm_num [piB6]; linarith

theorem piC6_unique (π : Vec6) (h : IsStationary6 PC6 π) : ∀ i : Fin 6, π i = piC6 i := by
  have hs := h.1.2
  have h0 := h.2 0; have h1 := h.2 1; have h2 := h.2 2; have h3 := h.2 3; have h4 := h.2 4
  norm_num [sumVec6, vecMul6, PC6, lift6, mod3Matrix, pC, mixVec, gamma, pA, pB, eps0, eps1, q01, q10] at hs h0 h1 h2 h3 h4
  intro i; match i with | 0|1|2|3|4|5 => norm_num [piC6]; linarith

lemma drift_A6_eq : dot6 piA6 rA6 = -1 / 50 := by norm_num [dot6, piA6, rA6, reward6, pA, eps0, eps1]
lemma drift_B6_eq : dot6 piB6 rB6 = -128707204959 / 7405434981950 := by norm_num [dot6, piB6, rB6, reward6, pB, eps0, eps1]
lemma drift_C6_eq : dot6 piC6 rC6 = 4013373373 / 666486311100 := by
  norm_num [dot6, piC6, rC6, reward6, pC, mixVec, gamma, pA, pB, eps0, eps1]

/-- **Regime-Switching Asymptotic Paradox**: Both games lose under the 6-state regime process,
    yet mixture `C(1/2)` achieves strictly positive stationary drift. -/
theorem regime_asymptotic_paradox :
    dot6 piA6 rA6 < 0 ∧ dot6 piB6 rB6 < 0 ∧ dot6 piC6 rC6 > 0 := by
  rw [drift_A6_eq, drift_B6_eq, drift_C6_eq]; norm_num

/-- Recursive `n`-step distribution and cumulative expected drift over `ℚ`. -/
def stepQ (P : Mat6) (r : Vec6) : ℕ → Vec6 × ℚ
  | 0 => (fun i => if i = 3 then 1 else 0, 0)
  | n + 1 => let (v, c) := stepQ P r n; (vecMul6 v P, c + dot6 v r)

/-- Exact integer mirror scaled by `D_P = 2000` (transitions) and `D_r = 100` (rewards). -/
abbrev Tup6 := ℤ × ℤ × ℤ × ℤ × ℤ × ℤ
def step1 (st : Tup6 × ℤ) : Tup6 × ℤ :=
  let ((a, b, c, d, e, f), s) := st
  let r := -41 * a + 24 * b + 24 * c - 44 * d + 21 * e + 21 * f
  ((684 * b + 1116 * c + 158 * e + 242 * f,
    531 * a + 684 * c + 112 * d + 158 * f,
    1269 * a + 1116 * b + 288 * d + 242 * e,
    76 * b + 124 * c + 632 * e + 968 * f,
    59 * a + 76 * c + 448 * d + 632 * f,
    141 * a + 124 * b + 1152 * d + 968 * e), 2000 * (s + r))

def stepInt : ℕ → Tup6 × ℤ
  | 0 => ((0, 0, 0, 1, 0, 0), 0)
  | n + 1 => step1 (stepInt n)

def tupGet (t : Tup6) : Fin 6 → ℤ
  | 0 => t.1 | 1 => t.2.1 | 2 => t.2.2.1 | 3 => t.2.2.2.1 | 4 => t.2.2.2.2.1 | 5 => t.2.2.2.2.2

lemma stepQ_eq_stepInt (n : ℕ) :
    (∀ j : Fin 6, (stepQ PC6 rC6 n).1 j = (tupGet (stepInt n).1 j : ℚ) / (2000 : ℚ) ^ n) ∧
    (stepQ PC6 rC6 n).2 = ((stepInt n).2 : ℚ) / (100 * (2000 : ℚ) ^ n) := by
  induction n with
  | zero =>
    refine ⟨fun j => by match j with | 0|1|2|3|4|5 => norm_num [stepQ, stepInt, tupGet],
            by norm_num [stepQ, stepInt]⟩
  | succ n ih =>
    obtain ⟨hv, hc⟩ := ih
    constructor
    · intro j
      simp only [stepQ, stepInt, step1, vecMul6, hv 0, hv 1, hv 2, hv 3, hv 4, hv 5]
      match j with
      | 0|1|2|3|4|5 =>
        simp only [tupGet, PC6, lift6, mod3Matrix, pC, mixVec, gamma, pA, pB, eps0, eps1, q01, q10, pow_succ]
        push_cast; ring
    · simp only [stepQ, stepInt, step1, dot6, hc, hv 0, hv 1, hv 2, hv 3, hv 4, hv 5]
      simp only [rC6, reward6, pC, mixVec, gamma, pA, pB, eps0, eps1, tupGet, pow_succ]
      push_cast; ring

set_option maxRecDepth 20000 in
/-- **Finite-Horizon Survival Bound (Exact Break-Even `N* = 58`)**:
    Starting from worst-case state `3 = (X₀=0, S₀=1)`, cumulative expected capital
    is strictly negative at `N = 57` and strictly positive at `N = 58`. -/
theorem finite_horizon_survival :
    (stepQ PC6 rC6 57).2 < 0 ∧ (stepQ PC6 rC6 58).2 > 0 := by
  rw [(stepQ_eq_stepInt 57).2, (stepQ_eq_stepInt 58).2]
  have h57 : (stepInt 57).2 < 0 := by decide
  have h58 : (stepInt 58).2 > 0 := by decide
  exact ⟨by rw [div_eq_mul_inv]; exact mul_neg_of_neg_of_pos (by exact_mod_cast h57) (by norm_num),
         by rw [div_eq_mul_inv]; exact mul_pos (by exact_mod_cast h58) (by norm_num)⟩

end Parrondo.Regime
end
