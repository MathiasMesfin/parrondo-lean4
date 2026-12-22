"""Exact rational SymPy computation for Classical Capital-Dependent Parrondo's Paradox (Stage A)."""

import sympy as sp

def transition_matrix(p0, p1, p2):
    """Row-stochastic 3x3 transition matrix on Z/3Z for (+1 win, -1 loss)."""
    return sp.Matrix([
        [sp.Integer(0), p0, 1 - p0],
        [1 - p1, sp.Integer(0), p1],
        [p2, 1 - p2, sp.Integer(0)],
    ])

def stationary_vector(P, symbolic=False):
    """Compute unique row vector pi such that pi * P = pi and sum(pi) = 1."""
    # (P^T - I) * pi^T = 0
    ns = (P.T - sp.eye(3)).nullspace()
    assert len(ns) == 1, f"Expected 1D nullspace, got {len(ns)}"
    v = ns[0]
    pi = v / sum(v)
    if symbolic:
        pi = pi.applyfunc(sp.simplify)
        assert (pi.T * P - pi.T).applyfunc(sp.simplify) == sp.zeros(1, 3), "Stationary check failed"
        assert sp.simplify(sum(pi) - 1) == 0, "Normalization check failed"
    else:
        assert pi.T * P == pi.T, "Stationary check failed"
        assert sum(pi) == 1, "Normalization check failed"
        assert all(x > 0 for x in pi), "Positivity check failed"
    return pi

def main():
    eps = sp.Rational(1, 200)
    gamma = sp.Rational(1, 2)

    pA = sp.Rational(1, 2) - eps
    p1 = sp.Rational(1, 10) - eps   # Game B win prob when X = 0 (mod 3)
    p2 = sp.Rational(3, 4) - eps    # Game B win prob when X != 0 (mod 3)

    pA_vec = [pA, pA, pA]
    pB_vec = [p1, p2, p2]
    pC_vec = [sp.simplify(gamma * a + (1 - gamma) * b) for a, b in zip(pA_vec, pB_vec)]

    P_A = transition_matrix(*pA_vec)
    P_B = transition_matrix(*pB_vec)
    P_C = transition_matrix(*pC_vec)

    assert P_C == gamma * P_A + (1 - gamma) * P_B, "Mixture matrix mismatch"

    pi_A = stationary_vector(P_A)
    pi_B = stationary_vector(P_B)
    pi_C = stationary_vector(P_C)

    def drift(pi, p_vec):
        return sp.simplify(sum(pi[i] * (2 * p_vec[i] - 1) for i in range(3)))

    dA = drift(pi_A, pA_vec)
    dB = drift(pi_B, pB_vec)
    dC = drift(pi_C, pC_vec)

    print("=== PARAMETERS ===")
    print(f"eps   = {eps}")
    print(f"gamma = {gamma}")
    print(f"pA    = {pA}")
    print(f"p1    = {p1} (B at X=0)")
    print(f"p2    = {p2} (B at X!=0)")
    print(f"pC    = {pC_vec}")

    print("\n=== TRANSITION MATRICES ===")
    for name, P in [("P_A", P_A), ("P_B", P_B), ("P_C", P_C)]:
        print(f"{name}:")
        for r in range(3):
            row = [str(P[r, c]) for c in range(3)]
            assert sum(P[r, c] for c in range(3)) == 1
            print(f"  [{', '.join(row)}]")

    print("\n=== STATIONARY VECTORS ===")
    for name, pi in [("pi_A", pi_A), ("pi_B", pi_B), ("pi_C", pi_C)]:
        print(f"{name} = {[str(x) for x in pi]}")
        print(f"  float = {[round(float(x), 8) for x in pi]}")

    print("\n=== EXACT DRIFTS ===")
    print(f"drift(A) = {dA}  (~ {float(dA):.8f})  < 0? {dA < 0}")
    print(f"drift(B) = {dB}  (~ {float(dB):.8f})  < 0? {dB < 0}")
    print(f"drift(C) = {dC}  (~ {float(dC):.8f})  > 0? {dC > 0}")

    # Sanity check: closed-form symbolic formulas as functions of eps
    e = sp.Symbol("eps")
    pB_sym = [sp.Rational(1, 10) - e, sp.Rational(3, 4) - e, sp.Rational(3, 4) - e]
    PB_sym = transition_matrix(*pB_sym)
    piB_sym = stationary_vector(PB_sym, symbolic=True)
    dB_sym = sp.factor(sum(piB_sym[i] * (2 * pB_sym[i] - 1) for i in range(3)))
    print(f"\nSymbolic drift(B, eps) = {dB_sym}")
    print(f"  at eps=0: {dB_sym.subs(e, 0)}")
    print(f"  at eps=1/200: {dB_sym.subs(e, eps)} (matches? {dB_sym.subs(e, eps) == dB})")

    pC_sym = [
        sp.Rational(1, 2) * (sp.Rational(1, 2) - e) + sp.Rational(1, 2) * (sp.Rational(1, 10) - e),
        sp.Rational(1, 2) * (sp.Rational(1, 2) - e) + sp.Rational(1, 2) * (sp.Rational(3, 4) - e),
        sp.Rational(1, 2) * (sp.Rational(1, 2) - e) + sp.Rational(1, 2) * (sp.Rational(3, 4) - e),
    ]
    PC_sym = transition_matrix(*pC_sym)
    piC_sym = stationary_vector(PC_sym, symbolic=True)
    dC_sym = sp.factor(sum(piC_sym[i] * (2 * pC_sym[i] - 1) for i in range(3)))
    print(f"Symbolic drift(C, eps) = {dC_sym}")
    print(f"  at eps=0: {dC_sym.subs(e, 0)}")
    print(f"  at eps=1/200: {dC_sym.subs(e, eps)} (matches? {dC_sym.subs(e, eps) == dC})")

    # Also verify uniqueness via 3x3 linear system determinant or direct row sum check
    print("\n=== UNIQUENESS / FAIR-LIMIT CHECK ===")
    print(f"det((P_B^T - I) with row 2 replaced by [1,1,1]) = {sp.Matrix([(P_B.T - sp.eye(3)).row(0), (P_B.T - sp.eye(3)).row(1), [1, 1, 1]]).det()}")
    print(f"det((P_C^T - I) with row 2 replaced by [1,1,1]) = {sp.Matrix([(P_C.T - sp.eye(3)).row(0), (P_C.T - sp.eye(3)).row(1), [1, 1, 1]]).det()}")

if __name__ == "__main__":
    main()
