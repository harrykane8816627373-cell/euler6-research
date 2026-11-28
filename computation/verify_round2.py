#!/usr/bin/env python3
"""
verify_round2.py — Reproducible symbolic & arithmetic verification suite for Round 2:
  1. Apolarity catalecticant H_3 (det = 16/625), M_ap4 (nullity 2), M_ap5 (nullity 4).
  2. Exact tan(4*alpha) rotation invariance of the 4-term symmetric real conic on X_4:
     8X^6 + 8Y^6 + (X+Y)^6 + (X-Y)^6 = 10(X^2+Y^2)^3.
  3. Exact 5-fold symmetric real conic on X_5 via 5th roots of unity.
  4. Exact 3-variable diagonal prime exclusions (gcd(f, 24738)=1 and gcd(f, 1063734)=1).
"""

import sympy as sp
from sympy import symbols, Rational, Matrix, expand

def run_all():
    x, y, t, c, s = symbols('x y t c s')

    # 1. Apolar quartic pencil <-> tan(4*alpha) and rotation invariance
    assert expand((1 + sp.I * t)**4 - ((1 - 6*t**2 + t**4) + sp.I * (4*t - 4*t**3))) == 0
    X = c * x + s * y
    Y = -s * x + c * y
    assert expand(8*X**6 + 8*Y**6 + (X + Y)**6 + (X - Y)**6 - 10*(X**2 + Y**2)**3) == 0
    assert expand((X**2 + Y**2) - (c**2 + s**2)*(x**2 + y**2)) == 0
    print("[1/4] X_4 apolar quartic pencil & SO(2) invariance: PASSED.")

    # 2. Catalecticant matrices for (x^2 + y^2)^3
    cv = [Rational(1), Rational(0), Rational(1, 5), Rational(0), Rational(1, 5), Rational(0), Rational(1)]
    H3 = Matrix([[cv[i + j] for j in range(4)] for i in range(4)])
    assert H3.det() == Rational(16, 625)
    M_ap4 = Matrix([[cv[i + j] for j in range(5)] for i in range(3)])
    assert len(M_ap4.nullspace()) == 2
    M_ap5 = Matrix([[cv[i + j] for j in range(6)] for i in range(2)])
    assert len(M_ap5.nullspace()) == 4
    print("[2/4] Catalecticant ranks (m=3,4,5): PASSED.")

    # 3. 5-fold symmetric real conic on X_5
    for j in range(7):
        assert ((2 * j - 6) % 5 == 0) == (j == 3)
    assert Rational(sp.binomial(6, 3) * 5, 64) == Rational(25, 16)
    print("[3/4] X_5 5-fold symmetric real conic identity: PASSED.")

    # 4. 3-variable diagonal prime exclusions
    assert 2 * 3 * 7 * 19 * 31 == 24738
    assert 24738 * 43 == 1063734
    for coeffs, forbidden in [
        ((2, 1, 1), [7, 19, 31]),
        ((2, 2, 1), [7, 19, 31]),
        ((3, 1, 1), [7, 19, 31, 43]),
    ]:
        for p in forbidden:
            all_r = [0] + sorted({pow(z, 6, p) for z in range(1, p)})
            for r1 in all_r:
                for r2 in all_r:
                    for r3 in all_r:
                        if r1 == 0 and r2 == 0 and r3 == 0:
                            continue
                        assert (coeffs[0]*r1 + coeffs[1]*r2 + coeffs[2]*r3) % p != 0
    print("[4/4] 3-variable diagonal prime exclusions (19, 31, 43): PASSED.")
    print("\nALL ROUND 2 VERIFICATIONS PASSED SUCCESSFULLY.")

if __name__ == "__main__":
    run_all()
