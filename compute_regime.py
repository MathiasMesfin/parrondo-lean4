"""Exact rational SymPy computation for 6-state Regime-Switching Parrondo's Paradox (Stage B)."""

import json
import sympy as sp


def mod3_matrix(p):
    return sp.Matrix([
        [sp.Integer(0), p[0], 1 - p[0]],
        [1 - p[1], sp.Integer(0), p[1]],
        [p[2], 1 - p[2], sp.Integer(0)],
    ])


def lift_6x6(P0, P1, q01, q10):
    """6-state lifted transition matrix on {0,1,2} x {0,1}, indexed:
    0=(0,0), 1=(1,0), 2=(2,0), 3=(0,1), 4=(1,1), 5=(2,1).
    P_{(i,s),(j,s')} = P^{(s)}_{ij} * Q_{ss'}.
    """
    Q = sp.Matrix([
        [1 - q01, q01],
        [q10, 1 - q10],
    ])
    M = sp.zeros(6, 6)
    Ps = [P0, P1]
    for s in range(2):
        for sp_ in range(2):
            for i in range(3):
                for j in range(3):
                    M[3 * s + i, 3 * sp_ + j] = Ps[s][i, j] * Q[s, sp_]
    return M


def stationary_6(P, symbolic=False):
    ns = (P.T - sp.eye(6)).nullspace()
    assert len(ns) == 1, f"Expected 1D nullspace, got {len(ns)}"
    v = ns[0]
    pi = v / sum(v)
    if symbolic:
        pi = pi.applyfunc(sp.cancel)
        diff = (pi.T * P - pi.T).applyfunc(sp.cancel)
        assert diff == sp.zeros(1, 6), f"Stationary failed: {diff}"
        assert sp.cancel(sum(pi) - 1) == 0
    else:
        assert pi.T * P == pi.T, "Stationary check failed"
        assert sum(pi) == 1, "Normalization check failed"
        assert all(x > 0 for x in pi), "Positivity check failed"
    return pi


def main():
    eps0 = sp.Rational(1, 200)
    eps1 = sp.Rational(1, 50)
    q01 = sp.Rational(1, 10)
    q10 = sp.Rational(1, 5)
    gamma_val = sp.Rational(1, 2)

    # Game win prob vectors per regime
    def p_vecs(g, e):
        pA = [sp.Rational(1, 2) - e] * 3
        pB = [sp.Rational(1, 10) - e, sp.Rational(3, 4) - e, sp.Rational(3, 4) - e]
        pC = [g * a + (1 - g) * b for a, b in zip(pA, pB)]
        return pA, pB, pC

    pA0, pB0, pC0_half = p_vecs(gamma_val, eps0)
    pA1, pB1, pC1_half = p_vecs(gamma_val, eps1)

    # 6-state matrices for A, B, C(1/2)
    PA6 = lift_6x6(mod3_matrix(pA0), mod3_matrix(pA1), q01, q10)
    PB6 = lift_6x6(mod3_matrix(pB0), mod3_matrix(pB1), q01, q10)
    PC6 = lift_6x6(mod3_matrix(pC0_half), mod3_matrix(pC1_half), q01, q10)

    # Reward vector r_{(i,s)} = 2 * p^{(s)}_i - 1
    rA = [2 * x - 1 for x in pA0 + pA1]
    rB = [2 * x - 1 for x in pB0 + pB1]
    rC = [2 * x - 1 for x in pC0_half + pC1_half]

    for name, M in [("PA6", PA6), ("PB6", PB6), ("PC6", PC6)]:
        for i in range(6):
            assert sum(M[i, j] for j in range(6)) == 1, f"Row sum != 1 for {name}[{i}]"

    piA6 = stationary_6(PA6)
    piB6 = stationary_6(PB6)
    piC6 = stationary_6(PC6)

    dA6 = sp.simplify(sum(piA6[i] * rA[i] for i in range(6)))
    dB6 = sp.simplify(sum(piB6[i] * rB[i] for i in range(6)))
    dC6 = sp.simplify(sum(piC6[i] * rC[i] for i in range(6)))

    print("=== PARAMETERS ===")
    print(f"eps0={eps0}, eps1={eps1}, q01={q01}, q10={q10}, gamma={gamma_val}")
    print(f"Regime stationary dist: S=0 -> {q10/(q01+q10)}, S=1 -> {q01/(q01+q10)}")
    print(f"Effective average eps_bar = {(q10*eps0 + q01*eps1)/(q01+q10)} = {float((q10*eps0 + q01*eps1)/(q01+q10)):.6f}")

    print("\n=== 6-STATE WIN PROBS & REWARDS ===")
    print("pA6 =", [str(x) for x in pA0 + pA1])
    print("pB6 =", [str(x) for x in pB0 + pB1])
    print("pC6 =", [str(x) for x in pC0_half + pC1_half])
    print("rA  =", [str(x) for x in rA])
    print("rB  =", [str(x) for x in rB])
    print("rC  =", [str(x) for x in rC])

    print("\n=== 6-STATE STATIONARY VECTORS ===")
    for name, pi in [("piA6", piA6), ("piB6", piB6), ("piC6", piC6)]:
        print(f"{name} = {[str(x) for x in pi]}")
        print(f"  sum(S=0) = {sum(pi[0:3])}, sum(S=1) = {sum(pi[3:6])}")
        print(f"  float    = {[round(float(x), 8) for x in pi]}")

    print("\n=== 6-STATE EXACT DRIFTS (gamma=1/2) ===")
    print(f"drift(A6) = {dA6}  (~ {float(dA6):.8f})  < 0? {dA6 < 0}")
    print(f"drift(B6) = {dB6}  (~ {float(dB6):.8f})  < 0? {dB6 < 0}")
    print(f"drift(C6) = {dC6}  (~ {float(dC6):.8f})  > 0? {dC6 > 0}")

    # Check common denominators for compact Lean representation
    for name, pi in [("piA6", piA6), ("piB6", piB6), ("piC6", piC6)]:
        dens = [sp.denom(x) for x in pi]
        lcm = sp.ilcm(*dens)
        nums = [int(x * lcm) for x in pi]
        print(f"{name} over LCM {lcm}: nums={nums} (sum={sum(nums)})")

    # Symbolic drift mu(gamma)
    g = sp.Symbol("gamma", real=True)
    _, _, pC0_g = p_vecs(g, eps0)
    _, _, pC1_g = p_vecs(g, eps1)
    PC6_g = lift_6x6(mod3_matrix(pC0_g), mod3_matrix(pC1_g), q01, q10)
    rC_g = [2 * x - 1 for x in pC0_g + pC1_g]

    # Solve analytically via 2-block structure or direct linear solve
    # For faster exact symbolic solve, use SymPy LUsolve on (P^T - I) with row 5 = [1..1]
    A_sys = PC6_g.T - sp.eye(6)
    A_sys[5, :] = sp.Matrix([[1, 1, 1, 1, 1, 1]])
    b_sys = sp.Matrix([0, 0, 0, 0, 0, 1])
    pi_g = A_sys.LUsolve(b_sys)
    mu_g = sp.factor(sum(pi_g[i] * rC_g[i] for i in range(6)))
    num_g, den_g = sp.fraction(mu_g)
    num_g = sp.expand(num_g)
    den_g = sp.expand(den_g)
    print("\n=== SYMBOLIC DRIFT mu(gamma) ===", flush=True)
    print("Check mu(1/2) == dC6:", sp.simplify(mu_g.subs(g, sp.Rational(1, 2)) - dC6) == 0)
    print("Check mu(0)   == dB6:", sp.simplify(mu_g.subs(g, 0) - dB6) == 0)
    print("Check mu(1)   == dA6:", sp.simplify(mu_g.subs(g, 1) - dA6) == 0)
    num_poly = sp.Poly(num_g, g)
    den_poly = sp.Poly(den_g, g)
    print("Numerator degree:", num_poly.degree(), "Denominator degree:", den_poly.degree())
    print("num(gamma) =", sp.factor(num_g))
    print("den(gamma) =", sp.factor(den_g))
    print("mu(gamma) simplified =", mu_g, flush=True)

    # Roots in [0, 1] using cancelled degree-5 numerator
    roots = sp.nroots(num_poly, n=30, maxsteps=200)
    real_roots_01 = sorted([float(r.as_real_imag()[0]) for r in roots if abs(r.as_real_imag()[1]) < 1e-20 and 0 <= float(r.as_real_imag()[0]) <= 1])
    print("Real roots of num(gamma) in [0, 1]:", real_roots_01)
    print("Exact rational isolating intervals (Sturm):")
    for (lo, hi), mult in num_poly.intervals(eps=sp.Rational(1, 10**6)):
        if 0 <= lo <= 1:
            print(f"  [{lo}, {hi}] (mult={mult})  (~ [{float(lo):.8f}, {float(hi):.8f}])")
    if len(real_roots_01) == 2:
        gmin, gmax = real_roots_01
        print(f"Positive-drift interval: ({gmin:.10f}, {gmax:.10f})")
        den_vals = [float(den_g.subs(g, x / 20)) for x in range(21)]
        print(f"den(gamma) range on [0,1]: [{min(den_vals):.4e}, {max(den_vals):.4e}]")
        for pt in [0.0, gmin - 1e-4, gmin + 1e-4, 0.5, gmax - 1e-4, gmax + 1e-4, 1.0]:
            print(f"  mu({pt:.6f}) = {float(mu_g.subs(g, pt)):+.8e}")

    # Optimal gamma maximizing mu(gamma)
    dmu_g = sp.factor(sp.diff(mu_g, g))
    dnum, _ = sp.fraction(dmu_g)
    droots = sp.nroots(sp.Poly(sp.expand(dnum), g), n=25, maxsteps=200)
    crit_01 = sorted([float(r.as_real_imag()[0]) for r in droots if abs(r.as_real_imag()[1]) < 1e-18 and 0 < float(r.as_real_imag()[0]) < 1])
    print("Critical points of mu(gamma) in (0, 1):", crit_01)
    for c in crit_01:
        print(f"  mu({c:.8f}) = {float(mu_g.subs(g, c)):+.8f}", flush=True)

    # Also compute regime-0 only and regime-1 only classical drifts vs gamma for phase diagram
    # And stationary drift for a few eps1 values
    def drift_vs_gamma_classical(e_val):
        _, _, pc = p_vecs(g, e_val)
        M = mod3_matrix(pc)
        As = M.T - sp.eye(3)
        As[2, :] = sp.Matrix([[1, 1, 1]])
        p = As.LUsolve(sp.Matrix([0, 0, 1]))
        rc = [2 * x - 1 for x in pc]
        return sp.cancel(sum(p[i] * rc[i] for i in range(3)))

    mu_r0 = drift_vs_gamma_classical(eps0)
    mu_r1 = drift_vs_gamma_classical(eps1)
    mu_avg = drift_vs_gamma_classical((q10 * eps0 + q01 * eps1) / (q01 + q10))
    print("\n=== COMPARISON AT gamma=1/2 ===")
    print(f"Pure Regime 0 (eps=1/200): {mu_r0.subs(g, gamma_val)} (~ {float(mu_r0.subs(g, gamma_val)):+.8f})")
    print(f"Pure Regime 1 (eps=1/50):  {mu_r1.subs(g, gamma_val)} (~ {float(mu_r1.subs(g, gamma_val)):+.8f})")
    print(f"Avg-eps proxy (eps=1/100): {mu_avg.subs(g, gamma_val)} (~ {float(mu_avg.subs(g, gamma_val)):+.8f})")
    print(f"True 6-state regime-sw:    {dC6} (~ {float(dC6):+.8f})")

    # Fast exact rational horizon computation using integer scaling (no GCD blowup)
    print("\n=== FINITE-HORIZON EXACT DRIFT FROM (X0=0, S0=1) [index 3] ===", flush=True)
    N_max = 120
    # Common denominator of PC6 entries and rC entries
    D_P = sp.ilcm(*[sp.denom(PC6[i, j]) for i in range(6) for j in range(6)])
    D_r = sp.ilcm(*[sp.denom(x) for x in rC])
    P_int = [[int(PC6[i, j] * D_P) for j in range(6)] for i in range(6)]
    r_int = [int(x * D_r) for x in rC]
    print(f"Scaled integer step denominator: D_P={D_P}, D_r={D_r}", flush=True)

    state_labels = ["(0,0)", "(1,0)", "(2,0)", "(0,1)", "(1,1)", "(2,1)"]
    cum_by_state = {}
    for s0 in range(6):
        v = [1 if j == s0 else 0 for j in range(6)]
        cum_num = 0
        pow_d = 1
        vals = []
        breakeven = None
        for n in range(1, N_max + 1):
            step_num = sum(v[j] * r_int[j] for j in range(6))
            cum_num = cum_num * int(D_P) + step_num
            scale = int(D_r) * pow_d
            vals.append(cum_num / scale)
            if breakeven is None and cum_num > 0:
                breakeven = (n, cum_num, scale)
            v = [sum(v[i] * P_int[i][j] for i in range(6)) for j in range(6)]
            pow_d *= int(D_P)
        cum_by_state[s0] = vals
        if breakeven:
            print(f"  init {s0}={state_labels[s0]}: break-even N* = {breakeven[0]}, cum(N*) = {breakeven[1]/breakeven[2]:+.10f}")
        else:
            print(f"  init {s0}={state_labels[s0]}: break-even N* > {N_max}, cum({N_max}) = {vals[-1]:+.10f}")

    # Exact rational report around break-even for worst-case init state 3 = (0,1)
    v = [1 if j == 3 else 0 for j in range(6)]
    cum_num = 0
    pow_d = 1
    n_star = None
    exact_steps = []
    for n in range(1, N_max + 1):
        step_num = sum(v[j] * r_int[j] for j in range(6))
        cum_num = cum_num * int(D_P) + step_num
        scale = int(D_r) * pow_d
        exact_steps.append((n, step_num / scale, cum_num / scale, cum_num > 0))
        if n_star is None and cum_num > 0:
            n_star = n
            break
        v = [sum(v[i] * P_int[i][j] for i in range(6)) for j in range(6)]
        pow_d *= int(D_P)

    print(f"\nWorst-case (X0=0, S0=1) exact break-even horizon N* = {n_star}")
    if n_star:
        for n, sd, cm, pos in exact_steps[:5]:
            print(f"  N={n:2d}: step_drift={sd:+.8f}, cum_drift={cm:+.8f}")
        print("  ...")
        for n, sd, cm, pos in exact_steps[max(0, len(exact_steps) - 5):]:
            print(f"  N={n:2d}: step_drift={sd:+.8f}, cum_drift={cm:+.8f}  exact_sign={'+' if pos else '-'}")

    # Also compute cumulative drift for A6 and B6 from (0,1) using pure Python float
    PA_fl = [[float(PA6[i, j]) for j in range(6)] for i in range(6)]
    PB_fl = [[float(PB6[i, j]) for j in range(6)] for i in range(6)]
    rA_fl = [float(x) for x in rA]
    rB_fl = [float(x) for x in rB]
    vA = [1.0 if j == 3 else 0.0 for j in range(6)]
    vB = [1.0 if j == 3 else 0.0 for j in range(6)]
    cum_A3, cum_B3 = [], []
    cA = cB = 0.0
    for _ in range(N_max):
        cA += sum(vA[j] * rA_fl[j] for j in range(6))
        cB += sum(vB[j] * rB_fl[j] for j in range(6))
        cum_A3.append(cA)
        cum_B3.append(cB)
        vA = [sum(vA[i] * PA_fl[i][j] for i in range(6)) for j in range(6)]
        vB = [sum(vB[i] * PB_fl[i][j] for i in range(6)) for j in range(6)]

    # Fast float evaluation of symbolic curves via Poly.eval
    num_p = sp.Poly(num_g, g)
    den_p = sp.Poly(den_g, g)
    num_r0, den_r0 = sp.Poly(sp.expand(sp.fraction(mu_r0)[0]), g), sp.Poly(sp.expand(sp.fraction(mu_r0)[1]), g)
    num_r1, den_r1 = sp.Poly(sp.expand(sp.fraction(mu_r1)[0]), g), sp.Poly(sp.expand(sp.fraction(mu_r1)[1]), g)
    num_av, den_av = sp.Poly(sp.expand(sp.fraction(mu_avg)[0]), g), sp.Poly(sp.expand(sp.fraction(mu_avg)[1]), g)

    # Save float data for plotting (exact computations already verified above)
    gs = [i / 400 for i in range(401)]
    data = {
        "params": {"eps0": "1/200", "eps1": "1/50", "q01": "1/10", "q10": "1/5", "gamma": "1/2"},
        "dA6": float(dA6), "dB6": float(dB6), "dC6": float(dC6),
        "roots": real_roots_01,
        "crit_opt": crit_01,
        "mu_opt": float(mu_g.subs(g, crit_01[0])) if crit_01 else None,
        "N_star": n_star,
        "N_star_00": next((i + 1 for i, y in enumerate(cum_by_state[0]) if y > 0), None),
        "gammas": gs,
        "mu_6state": [float(num_p.eval(x)) / float(den_p.eval(x)) for x in gs],
        "mu_r0": [float(num_r0.eval(x)) / float(den_r0.eval(x)) for x in gs],
        "mu_r1": [float(num_r1.eval(x)) / float(den_r1.eval(x)) for x in gs],
        "mu_avg": [float(num_av.eval(x)) / float(den_av.eval(x)) for x in gs],
        "cum_by_state": cum_by_state,
        "cum_A3": cum_A3,
        "cum_B3": cum_B3,
        "N_max": N_max,
    }
    with open("regime_data.json", "w") as f:
        json.dump(data, f, indent=2)
    print("\nSaved regime_data.json")


if __name__ == "__main__":
    main()
