module

public import Mathlib.Data.Rat.Defs
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith

@[expose] public section

/-!
# Core Definitions for 3-State Capital-Dependent Parrondo Games (over `ℚ`)

All probabilities, transition matrices, stationary vectors, and drifts are
represented purely over the rationals `ℚ` with zero real/analytic imports.
-/

namespace Parrondo

/-- A 3-state vector over `ℚ` (indexed by capital modulo 3). -/
abbrev Vec3 := Fin 3 → ℚ

/-- A 3×3 transition matrix over `ℚ`. -/
abbrev Mat3 := Fin 3 → Fin 3 → ℚ

/-- Sum of entries of a 3-state rational vector. -/
def sumVec (v : Vec3) : ℚ := v 0 + v 1 + v 2

/-- Left vector-matrix multiplication `π * P`. -/
def vecMul (π : Vec3) (P : Mat3) : Vec3 :=
  fun j => π 0 * P 0 j + π 1 * P 1 j + π 2 * P 2 j

/-- Convex mixture of two win-probability vectors with weight `γ` on `p₁`. -/
def mixVec (γ : ℚ) (p₁ p₂ : Vec3) : Vec3 :=
  fun i => γ * p₁ i + (1 - γ) * p₂ i

/-- Convex mixture of two 3×3 transition matrices with weight `γ` on `P₁`. -/
def mixMat (γ : ℚ) (P₁ P₂ : Mat3) : Mat3 :=
  fun i j => γ * P₁ i j + (1 - γ) * P₂ i j

/-- Transition matrix on `ℤ/3ℤ` with win probability `p i` (`+1`) and loss `1 - p i` (`-1`). -/
def mod3Matrix (p : Vec3) : Mat3
  | 0, 0 => 0
  | 0, 1 => p 0
  | 0, 2 => 1 - p 0
  | 1, 0 => 1 - p 1
  | 1, 1 => 0
  | 1, 2 => p 1
  | 2, 0 => p 2
  | 2, 1 => 1 - p 2
  | 2, 2 => 0

/-- A 3×3 matrix is row-stochastic if all entries are nonnegative and every row sums to 1. -/
def IsStochastic (P : Mat3) : Prop :=
  (∀ i j : Fin 3, 0 ≤ P i j) ∧ (∀ i : Fin 3, P i 0 + P i 1 + P i 2 = 1)

/-- A 3-state probability vector is nonnegative and sums to 1. -/
def IsProbVec (π : Vec3) : Prop :=
  (∀ i : Fin 3, 0 ≤ π i) ∧ sumVec π = 1

/-- `π` is a stationary distribution of `P` if `π` is a probability vector and `π P = π`. -/
def IsStationary (P : Mat3) (π : Vec3) : Prop :=
  IsProbVec π ∧ (∀ j : Fin 3, vecMul π P j = π j)

/-- Expected one-step capital drift under stationary vector `π` and win probabilities `p`. -/
def drift (π p : Vec3) : ℚ :=
  π 0 * (2 * p 0 - 1) + π 1 * (2 * p 1 - 1) + π 2 * (2 * p 2 - 1)

/-- Any `mod3Matrix` built from probabilities in `[0, 1]` is row-stochastic. -/
lemma isStochastic_mod3Matrix (p : Vec3) (h0 : ∀ i : Fin 3, 0 ≤ p i) (h1 : ∀ i : Fin 3, p i ≤ 1) :
    IsStochastic (mod3Matrix p) := by
  constructor
  · intro i j
    match i, j with
    | 0, 0 | 1, 1 | 2, 2 => simp only [mod3Matrix]; norm_num
    | 0, 1 => exact h0 0
    | 1, 2 => exact h0 1
    | 2, 0 => exact h0 2
    | 0, 2 => simp only [mod3Matrix]; linarith [h1 0]
    | 1, 0 => simp only [mod3Matrix]; linarith [h1 1]
    | 2, 1 => simp only [mod3Matrix]; linarith [h1 2]
  · intro i
    match i with
    | 0 | 1 | 2 => simp only [mod3Matrix]; ring

/-- Mixing win probabilities before building `mod3Matrix` equals mixing the transition matrices. -/
lemma mod3Matrix_mixVec (γ : ℚ) (p₁ p₂ : Vec3) :
    mod3Matrix (mixVec γ p₁ p₂) = mixMat γ (mod3Matrix p₁) (mod3Matrix p₂) := by
  funext i j
  match i, j with
  | 0, 0 | 1, 1 | 2, 2 => simp only [mod3Matrix, mixMat]; ring
  | 0, 1 | 1, 2 | 2, 0 => rfl
  | 0, 2 | 1, 0 | 2, 1 => simp only [mod3Matrix, mixVec, mixMat]; ring

end Parrondo
end
