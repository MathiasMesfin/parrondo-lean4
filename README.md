# Machine-Verified Parrondo's Paradox & Finite-Horizon Regime-Switching Bounds in Lean 4

A purely rational ($\mathbb{Q}$-only) formal verification in Lean 4.37.1 and SymPy 1.14.0 of:

1. **Classical Capital-Dependent Parrondo's Paradox** ($X_t \bmod 3$, $\epsilon = \tfrac{1}{200}$, $\gamma = \tfrac{1}{2}$).
2. **Two-Regime Markov-Modulated Extension** lifted to a 6-state chain $(X_t, S_t) \in \{0,1,2\}\times\{0,1\}$ with $(\epsilon_0, \epsilon_1, q_{01}, q_{10}) = (\tfrac{1}{200}, \tfrac{1}{50}, \tfrac{1}{10}, \tfrac{1}{5})$, including symbolic drift curve $\mu(\gamma)$, Sturm-isolated positive-drift interval $\gamma \in (\gamma^*_{\min}, \gamma^*_{\max}) \approx (0.17369, 0.67021)$, and exact finite-horizon break-even bound $N^* = 58$ from worst-case initial state $(X_0, S_0) = (0, 1)$.

## Repository Structure

```text
.
├── compute_classical.py           # Stage A SymPy exact rational certificates
├── compute_regime.py              # Stage B SymPy 6-state drift, Sturm roots & horizon table
├── make_figures.py                # Generates 300 DPI publication figures
├── regime_data.json               # Precomputed exact/float plotting data from Stage B
├── parrondo_lean/
│   ├── lean-toolchain             # leanprover/lean4:v4.37.1
│   ├── lakefile.toml              # Pinned mathlib v4.37.1
│   ├── Parrondo.lean              # Root library module (5 lines)
│   └── Parrondo/
│       ├── Defs.lean              # 3-state rational defs & mixture lemmas (95 lines)
│       ├── ClassicalParadox.lean  # Stage A theorems & uniqueness (118 lines)
│       └── RegimeBounds.lean      # Stage B 6-state paradox, uniqueness & N*=58 (160 lines)
└── paper/
    ├── main.tex                   # 4-page SSRN/arXiv preprint source
    ├── main.pdf                   # Compiled camera-ready 4-page PDF
    ├── fig1_phase_diagram.png     # Asymptotic drift & coupling residual plot
    └── fig2_finite_horizon.png    # Exact N-step trajectories & N*=58 crossing
```

## Reproducibility Pipeline (4 Commands)

```bash
# 1. Stage A exact rational certificates (SymPy)
python3 compute_classical.py

# 2. Stage B symbolic drift mu(gamma), Sturm intervals & exact horizon table
python3 compute_regime.py

# 3. Generate publication figures (paper/fig1_phase_diagram.png, paper/fig2_finite_horizon.png)
python3 make_figures.py

# 4. Kernel-verify all Lean 4 proofs (requires elan / Lean v4.37.1)
cd parrondo_lean && lake build
```

*(Optional)* Recompile the 4-page preprint with `cd paper && tectonic main.tex` (or `pdflatex`).

## Formal Verification Audit Summary

- **Lean / Mathlib:** `leanprover/lean4:v4.37.1` / `mathlib4 v4.37.1`
- **Arithmetic & Imports:** Strictly `ℚ` (`Mathlib.Data.Rat.Defs`, `NormNum`, `Ring`, `Linarith`). Zero `ℝ`, measure theory, limits, `sorry`, `admit`, custom `axiom`, or `native_decide`.
- **Build status:** `lake build` passes with 0 errors and 0 warnings across 378 lines.
- **Standard axioms only:** `[propext, Classical.choice, Quot.sound]`.

| Module | Lines | Key Verified Theorems |
| :--- | ---: | :--- |
| `Parrondo/Defs.lean` | 95 | `isStochastic_mod3Matrix`, `mod3Matrix_mixVec` |
| `Parrondo/ClassicalParadox.lean` | 118 | `classical_parrondo_paradox`, `piA_unique`, `piB_unique`, `piC_unique` |
| `Parrondo/RegimeBounds.lean` | 160 | `regime_asymptotic_paradox`, `piA6_unique`, `piB6_unique`, `piC6_unique`, `finite_horizon_survival` |

## Citation & Disclosure

- **Author:** Mathias Mesfin (Independent Researcher)
- **Repository:** https://github.com/MathiasMesfin/parrondo-lean4
- **Preprint:** [paper/main.pdf](paper/main.pdf)
- **Tooling note:** AI-assisted tooling was used for Lean 4 proof scripting and LaTeX typesetting; all mathematical theorems and finite-horizon bounds are independently machine-checked by the Lean 4.37.1 kernel.
