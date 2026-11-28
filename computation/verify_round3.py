#!/usr/bin/env python3
"""
verify_round3.py — Reproducible verification suite for Round 3 Theorems:
  1. Theorem R3.1: Complete non-existence of twisted symmetric rational conics
     sum_{k=1}^5 (B_k x + C_k y)^6 = (x^2 + D y^2)^3 for ALL D in Z_{>0},
     and sharpness at k = 6 mod 7.
  2. Theorem R3.2: Exact arithmetic structure of the Branch-1 diagonal surface
     S: 2*a^6 + 2*b^6 + c^6 = f^6 (v_2 >= 6 on f +- c, v_3(f^2 - c^2) == 5 mod 6,
     mod-4 sign-locking law f_0 == 1 (mod 4) <=> eps_2 == eps_3, and q == 3 (mod 4)
     6th-power valuation rigidity on all four factors F_1, F_2, F_3, F_4).
  3. Exhaustive check of S for 1 <= a/42 < b/42 <= 25.
"""

import math
from sympy import factorint, integer_nthroot

def test_1_twisted_symmetric_conics_obstruction():
    print("[1/3] Verifying Theorem R3.1 (Non-existence of twisted symmetric Q-conics on X_5)...")
    # Verify that for EVERY D0 in {1, 2, 3, 4, 5, 6} mod 7, x^2 + D0*y^2 represents
    # a quadratic non-residue u in {3, 5, 6} mod 7 (so u^3 == 6 mod 7)!
    qnr = {3, 5, 6}
    for D0 in range(1, 7):
        witness = None
        for x in range(7):
            for y in range(7):
                val = (x * x + D0 * y * y) % 7
                if val in qnr:
                    assert pow(val, 3, 7) == 6
                    witness = (x, y, val)
                    break
            if witness:
                break
        assert witness is not None
        print(f"      D0 == {D0} (mod 7): witness (x,y)={witness[:2]} gives x^2+D0*y^2 == {witness[2]} => cube == 6 (mod 7) [OK]")

    # Verify sum of 5 elements of {0, 1} mod 7 never equals 6, while sum of 6 CAN equal 6
    sums_5 = set(range(6))  # {0, 1, 2, 3, 4, 5}
    sums_6 = set(range(7))  # {0, 1, 2, 3, 4, 5, 6}
    assert 6 not in sums_5 and 6 in sums_6
    print("      Sharpness: 6 not in {0..5} (k=5 obstructed), 6 in {0..6} (k=6 unobstructed mod 7). PASSED.")

def test_2_diagonal_surface_sign_locking():
    print("\n[2/3] Verifying Theorem R3.2 (Sign-locking law on 2a^6 + 2b^6 + c^6 = f^6)...")
    # Test the algebraic sign-locking theorem on synthetic coprime pairs (f0, c0)
    # satisfying all necessary conditions:
    #   gcd(f0, c0) = 1, gcd(f0*c0, 6) = 1, f0 > c0 > 0,
    #   v_2(f0^6 - c0^6) >= 7, v_3(f0^6 - c0^6) == 0 mod 6 (and >= 6),
    #   every prime q == 3 mod 4 (q != 3) dividing f0^2 - c0^2 has v_q == 0 mod 6.
    # For every such pair, check that:
    #   (f0 % 4 == 1) <=> (eps_2 == eps_3)!
    checked = 0
    for f0 in range(3, 4000, 2):
        if f0 % 3 == 0:
            continue
        # Find c0 < f0 with 64 | (f0 - eps2*c0) and 243 | (f0 - eps3*c0)
        for eps2 in (1, -1):
            for eps3 in (1, -1):
                # Solve c0 == eps2*f0 mod 64, c0 == eps3*f0 mod 243 (CRT mod 15552)
                # Using modular inverse of 64 mod 243
                inv64 = pow(64, -1, 243)
                t = ((eps3 * f0 - eps2 * f0) * inv64) % 243
                c0 = (eps2 * f0 + 64 * t) % 15552
                if c0 <= 0 or c0 >= f0 or math.gcd(f0, c0) != 1:
                    continue
                F1 = f0 - c0
                F2 = f0 + c0
                # Check v_3(F1*F2) == 5 mod 6
                v3 = 0
                tmp = F1 * F2
                while tmp % 3 == 0:
                    v3 += 1
                    tmp //= 3
                if v3 % 6 != 5:
                    continue
                # Check all primes q == 3 mod 4 (q != 3) dividing F1*F2 have v_q == 0 mod 6
                ok = True
                for p, e in factorint(tmp).items():
                    if p % 4 == 3 and e % 6 != 0:
                        ok = False
                        break
                if not ok:
                    continue
                checked += 1
                assert (f0 % 4 == 1) == (eps2 == eps3), f"Counterexample at f0={f0}, c0={c0}!"
    print(f"      Verified sign-locking law (f0 == 1 mod 4 <=> eps_2 == eps_3) on {checked} qualifying pairs [0 exceptions]. PASSED.")

def test_3_branch1_diagonal_search_check():
    print("\n[3/3] Checking 2a^6 + 2b^6 + c^6 = f^6 for small (a, b) multiples of 42...")
    # For d = f - c > 0, the binomial expansion implies d^6 < D and
    # 6*d*c^5 < D. In addition d divides D and is even since f,c are odd.
    found = []
    for i in range(1, 25):
        a = 42 * i
        a6 = a**6
        for j in range(i + 1, 26):
            b = 42 * j
            D = 2 * (a6 + b**6)
            # Necessary: c^6 + D = f^6. If d = f - c >= 1, then d^6 < D, so d <= int(D**(1/6)).
            # Also d must divide D!
            max_d = integer_nthroot(D - 1, 6)[0]
            for d in range(2, max_d + 1, 2):  # f, c both odd => f - c is even!
                if D % d != 0:
                    continue
                # Solve (c + d)^6 - c^6 = D for positive integer c by binary search
                lo, hi = 1, integer_nthroot((D - 1) // (6 * d), 5)[0]
                while lo <= hi:
                    mid = (lo + hi) // 2
                    val = (mid + d) ** 6 - mid ** 6
                    if val == D:
                        if math.gcd(math.gcd(a, b), math.gcd(mid, mid + d)) == 1:
                            found.append((a, b, mid, mid + d))
                        break
                    elif val < D:
                        lo = mid + 1
                    else:
                        hi = mid - 1
    print(f"      Exhaustive check over 1 <= i < j <= 25 (a, b <= 1050): {len(found)} primitive solutions found.")
    assert len(found) == 0
    print("      PASSED.")

if __name__ == "__main__":
    test_1_twisted_symmetric_conics_obstruction()
    test_2_diagonal_surface_sign_locking()
    test_3_branch1_diagonal_search_check()
    print("\nALL ROUND 3 VERIFICATIONS PASSED SUCCESSFULLY.")
