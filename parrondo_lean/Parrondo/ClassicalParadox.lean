module

public import Parrondo.Defs

@[expose] public section

/-!
# Classical Capital-Dependent Parrondo's Paradox (`X_t mod 3`, over `ℚ`)
Exact rational certificates from `compute_classical.py` (SymPy):
- `ε = 1/200`, `γ = 1/2`
- `π_A = (1/3, 1/3, 1/3)`, `drift(A) = -1/100 < 0`
- `π_B = (32401/84463, 13031/84463, 39031/84463)`, `drift(B) = -73443/8446300 < 0`
- `π_C = (49/142, 433/1704, 683/1704)`, `drift(C) = 223/14200 > 0`
-/

namespace Parrondo.Classical

/-- Bias parameter `ε = 1/200`. -/
def eps : ℚ := 1 / 200

/-- Mixture weight `γ = 1/2` (probability of playing Game A). -/
def gamma : ℚ := 1 / 2

/-- Game A win probability vector: constant `p_A = 1/2 - ε = 99/200`. -/
def pA : Vec3 := fun _ => 1 / 2 - eps

/-- Game B win probability vector: `p_1 = 1/10 - ε` at `0`, `p_2 = 3/4 - ε` at `1, 2`. -/
def pB : Vec3
  | 0 => 1 / 10 - eps
  | 1 => 3 / 4 - eps
  | 2 => 3 / 4 - eps

/-- Mixture Game C win probability vector: `γ * pA + (1 - γ) * pB`. -/
def pC : Vec3 := mixVec gamma pA pB

/-- Transition matrices for Games A, B, and C. -/
def PA : Mat3 := mod3Matrix pA
def PB : Mat3 := mod3Matrix pB
def PC : Mat3 := mod3Matrix pC

/-- Exact rational stationary vector certificates from SymPy nullspace computation. -/
def piA : Vec3
  | 0 => 1 / 3 | 1 => 1 / 3 | 2 => 1 / 3

def piB : Vec3
  | 0 => 32401 / 84463 | 1 => 13031 / 84463 | 2 => 39031 / 84463

def piC : Vec3
  | 0 => 49 / 142 | 1 => 433 / 1704 | 2 => 683 / 1704

theorem PC_eq_mixMat : PC = mixMat gamma PA PB :=
  mod3Matrix_mixVec gamma pA pB

theorem PA_stochastic : IsStochastic PA := by
  apply isStochastic_mod3Matrix <;> intro i <;> (match i with | 0 | 1 | 2 => norm_num [pA, eps])

theorem PB_stochastic : IsStochastic PB := by
  apply isStochastic_mod3Matrix <;> intro i <;> (match i with | 0 | 1 | 2 => norm_num [pB, eps])

theorem PC_stochastic : IsStochastic PC := by
  apply isStochastic_mod3Matrix <;> intro i <;>
    (match i with | 0 | 1 | 2 => norm_num [pC, mixVec, gamma, pA, pB, eps])

theorem piA_stationary : IsStationary PA piA := by
  constructor
  · exact ⟨fun i => by match i with | 0 | 1 | 2 => norm_num [piA], by norm_num [sumVec, piA]⟩
  · intro j; match j with | 0 | 1 | 2 => norm_num [vecMul, PA, mod3Matrix, piA, pA, eps]

theorem piB_stationary : IsStationary PB piB := by
  constructor
  · exact ⟨fun i => by match i with | 0 | 1 | 2 => norm_num [piB], by norm_num [sumVec, piB]⟩
  · intro j; match j with | 0 | 1 | 2 => norm_num [vecMul, PB, mod3Matrix, piB, pB, eps]

theorem piC_stationary : IsStationary PC piC := by
  constructor
  · exact ⟨fun i => by match i with | 0 | 1 | 2 => norm_num [piC], by norm_num [sumVec, piC]⟩
  · intro j; match j with | 0 | 1 | 2 => norm_num [vecMul, PC, mod3Matrix, piC, pC, mixVec, gamma, pA, pB, eps]

theorem piA_unique (π : Vec3) (h : IsStationary PA π) : ∀ i : Fin 3, π i = piA i := by
  have hsum : π 0 + π 1 + π 2 = 1 := h.1.2
  have h0 : vecMul π PA 0 = π 0 := h.2 0
  have h1 : vecMul π PA 1 = π 1 := h.2 1
  norm_num [vecMul, PA, mod3Matrix, pA, eps] at h0 h1
  intro i; match i with | 0 | 1 | 2 => norm_num [piA]; linarith

theorem piB_unique (π : Vec3) (h : IsStationary PB π) : ∀ i : Fin 3, π i = piB i := by
  have hsum : π 0 + π 1 + π 2 = 1 := h.1.2
  have h0 : vecMul π PB 0 = π 0 := h.2 0
  have h1 : vecMul π PB 1 = π 1 := h.2 1
  norm_num [vecMul, PB, mod3Matrix, pB, eps] at h0 h1
  intro i; match i with | 0 | 1 | 2 => norm_num [piB]; linarith

theorem piC_unique (π : Vec3) (h : IsStationary PC π) : ∀ i : Fin 3, π i = piC i := by
  have hsum : π 0 + π 1 + π 2 = 1 := h.1.2
  have h0 : vecMul π PC 0 = π 0 := h.2 0
  have h1 : vecMul π PC 1 = π 1 := h.2 1
  norm_num [vecMul, PC, mod3Matrix, pC, mixVec, gamma, pA, pB, eps] at h0 h1
  intro i; match i with | 0 | 1 | 2 => norm_num [piC]; linarith

lemma drift_A_eq : drift piA pA = -1 / 100 := by
  norm_num [drift, piA, pA, eps]

lemma drift_B_eq : drift piB pB = -73443 / 8446300 := by
  norm_num [drift, piB, pB, eps]

lemma drift_C_eq : drift piC pC = 223 / 14200 := by
  norm_num [drift, piC, pC, mixVec, gamma, pA, pB, eps]

/-- **Classical Parrondo's Paradox**:
    Games A and B each have strictly negative stationary drift, yet their
    equal mixture `C(1/2)` has strictly positive stationary drift. -/
theorem classical_parrondo_paradox :
    drift piA pA < 0 ∧ drift piB pB < 0 ∧ drift piC pC > 0 := by
  rw [drift_A_eq, drift_B_eq, drift_C_eq]
  norm_num

end Parrondo.Classical
end
