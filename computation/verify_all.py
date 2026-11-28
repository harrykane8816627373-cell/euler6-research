#!/usr/bin/env python3
"""
verify_all.py — Complete reproducible verification suite for Round 1 of the
Euler Sixth-Power Conjecture Arithmetic Geometry Research Repository.

Verifies:
  1. Mod 2, 3, 7 constraints & strengthened congruences (mod 32, 243, 7^6) for k <= 5.
  2. Higher-prime filters at p = 13, 19, 31 for k = 2, 3, 4, 5.
  3. Global 10-pair factorization properties of D = u^6 + v^6 (gcd=1, v_3=0, p=1 mod 12).
  4. Exact birational correspondence A^3+B^3=D <-> E_{-432D^2} and product identity.
  5. Complete 10-dimensional Q-isogeny decomposition of Jac(C_D) via H^0(C_D, Omega^1) pullbacks.
  6. Eisenstein factorization GCDs and valuations for f^6 - a^6.
  7. Known exact sixth-power identities: (6,3,3), the 1141 example, Newton-Rouse Thm 1.
"""

import math
import sympy as sp
from sympy import symbols, diff, simplify, Matrix, factorint, primerange

def test_1_elementary_mod_2_3_7():
    print("[1/7] Verifying mod 2, 3, 7 constraints & strengthened congruences...")
    # Mod 8, 9, 7 unit 6th powers are all {1}
    assert {pow(x, 6, 8) for x in range(8) if x % 2 != 0} == {1}
    assert {pow(x, 6, 9) for x in range(9) if x % 3 != 0} == {1}
    assert {pow(x, 6, 7) for x in range(1, 7)} == {1}

    # Strengthened mod 64: odd x, f satisfy x^6 == f^6 mod 64 <=> x == +-f mod 32
    for f in range(1, 64, 2):
        for x in range(1, 64, 2):
            lhs = (pow(x, 6, 64) == pow(f, 6, 64))
            rhs = ((x - f) % 32 == 0 or (x + f) % 32 == 0)
            assert lhs == rhs

    # Strengthened mod 729: 3!|x,f satisfy x^6 == f^6 mod 729 <=> x == +-f mod 243
    for f in range(1, 729):
        if f % 3 == 0:
            continue
        f6 = pow(f, 6, 729)
        for delta in [0, 243, 486]:
            for sign in [1, -1]:
                x = (sign * f + delta) % 729
                assert pow(x, 6, 729) == f6
    # Verify exact count of solutions to x^6 == 1 mod 729 is 6 (3 lifts of +1, 3 lifts of -1)
    sols_729 = [x for x in range(729) if pow(x, 6, 729) == 1]
    assert sols_729 == [1, 242, 244, 485, 487, 728]
    assert all((x % 243 in (1, 242)) for x in sols_729)
    print("      PASSED.")

def test_2_higher_prime_filters():
    print("[2/7] Verifying p = 13, 19, 31 filters for k = 2, 3, 4, 5...")
    def allowed_counts(p, k):
        unit_r = sorted({pow(x, 6, p) for x in range(1, p)})
        reach = {0: {0}}
        for m in range(1, k + 1):
            reach[m] = {(s + r) % p for s in reach[m - 1] for r in unit_r}
        f_div = [m for m in range(1, k + 1) if 0 in reach[m]]
        f_ndiv = [m for m in range(1, k + 1) if any(r in reach[m] for r in unit_r)]
        return f_div, f_ndiv

    assert allowed_counts(13, 5) == ([2, 4], [1, 3, 5])
    assert allowed_counts(19, 5) == ([3], [1, 4, 5])
    assert allowed_counts(19, 4) == ([3], [1, 4])
    assert allowed_counts(19, 3) == ([3], [1])
    assert allowed_counts(31, 5) == ([5], [1, 2, 3, 4, 5])
    print("      PASSED.")

def test_3_global_pair_factorization():
    print("[3/7] Verifying D = u0^6 + v0^6 coprimality and prime classes (u0,v0 <= 120)...")
    for u0 in range(1, 121):
        for v0 in range(u0, 121):
            if math.gcd(u0, v0) != 1:
                continue
            A = u0**2 + v0**2
            B = u0**4 - u0**2 * v0**2 + v0**4
            assert math.gcd(A, B) == 1
            assert (A * B) % 3 != 0
            for p in factorint(A):
                assert p == 2 or p % 4 == 1
            for p in factorint(B):
                assert p % 12 == 1
    print("      PASSED.")

def test_4_ED_birational_and_square_classes():
    print("[4/7] Verifying A^3+B^3=D <-> E_{-432D^2} and product identity...")
    u, v, A, B, D, Xv, Yv = symbols('u v A B D X Y')
    X = 12 * D / (A + B)
    Y = 36 * D * (A - B) / (A + B)
    assert simplify((Y**2 - (X**3 - 432 * D**2)).subs(D, A**3 + B**3)) == 0

    A_inv = (36 * D + Yv) / (6 * Xv)
    B_inv = (36 * D - Yv) / (6 * Xv)
    num, _ = sp.fraction(sp.together(A_inv**3 + B_inv**3 - D))
    rem = sp.rem(sp.Poly(num, Yv), sp.Poly(Yv**2 - (Xv**3 - 432 * D**2), Yv))
    assert rem.as_expr() == 0

    Z = (u**6 + v**6) / (u**2 + v**2)
    assert simplify((u**6 + v**6)**2 - Z**3 - 3 * (Z * u * v)**2) == 0
    print("      PASSED.")

def test_5_jacobian_decomposition_rank10():
    print("[5/7] Verifying complete 10-dimensional Jac(C_D) decomposition via pullbacks...")
    u, v, D = symbols('u v D')
    dv_du = -u**5 / v**5
    basis = [(i, j) for i in range(4) for j in range(4 - i)]
    assert len(basis) == 10

    maps = [
        (-u**2,               v**3,                           D),
        (-v**2,               u**3,                           D),
        (D / u**2,            D * v**3 / u**3,                -D**2),
        (D / v**2,            D * u**3 / v**3,                -D**2),
        (D * v**2 / u**2,     D**2 / u**3,                    D**3),
        (D * u**2 / v**2,     D**2 / v**3,                    D**3),
        (2 * u * v,           2 * (u**3 + v**3),              4 * D),
        (-2 * u * v,          2 * (u**3 - v**3),              4 * D),
        (-4 * u**2 * v**2,    4 * (u**6 - v**6),              16 * D**2),
        (D**2 / (u**2 * v**2), D**2 * (u**6 - v**6) / (u**3 * v**3), -4 * D**4),
    ]
    rows = []
    for X, Y, k_param in maps:
        assert simplify((Y**2 - (X**3 + k_param)).subs(D, u**6 + v**6)) == 0
        dX_du = diff(X, u) + diff(X, v) * dv_du
        pb = sp.expand(simplify((dX_du / (2 * Y) * v**5).subs(D, u**6 + v**6)))
        poly = sp.Poly(pb, u, v)
        vec = [poly.coeff_monomial(u**i * v**j) for (i, j) in basis]
        rows.append(vec)
    M = Matrix(rows)
    assert M.rank() == 10
    print("      PASSED (rank = 10, all 10 curve equations & pullbacks exact).")

def test_6_eisenstein_factorization():
    print("[6/7] Verifying f0^6 - a0^6 Eisenstein factorization GCDs & valuations...")
    for f0 in range(2, 100):
        for a0 in range(1, f0):
            if math.gcd(f0, a0) != 1:
                continue
            F1, F2 = f0 - a0, f0 + a0
            F3, F4 = f0**2 + f0 * a0 + a0**2, f0**2 - f0 * a0 + a0**2
            assert math.gcd(F1, F2) in (1, 2)
            assert math.gcd(F1, F3) in (1, 3)
            assert math.gcd(F2, F4) in (1, 3)
            assert math.gcd(F1, F4) == 1 and math.gcd(F2, F3) == 1 and math.gcd(F3, F4) == 1
            if F3 % 3 == 0:
                assert F3 % 9 != 0
            if F4 % 3 == 0:
                assert F4 % 9 != 0
    print("      PASSED.")

def test_7_known_identities():
    print("[7/7] Verifying known sixth-power identities with arbitrary-precision integers...")
    assert 3**6 + 19**6 + 22**6 == 10**6 + 15**6 + 23**6
    assert sum(x**6 for x in [74, 234, 402, 474, 702, 894, 1077]) == 1141**6
    assert (44**6 + 117**6) == 164634913 * (5**6)
    print("      PASSED.")

if __name__ == "__main__":
    test_1_elementary_mod_2_3_7()
    test_2_higher_prime_filters()
    test_3_global_pair_factorization()
    test_4_ED_birational_and_square_classes()
    test_5_jacobian_decomposition_rank10()
    test_6_eisenstein_factorization()
    test_7_known_identities()
    print("\nALL 7 VERIFICATION SUITES PASSED SUCCESSFULLY.")
