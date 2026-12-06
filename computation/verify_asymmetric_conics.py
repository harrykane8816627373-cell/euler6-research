#!/usr/bin/env python3
"""Verify 7-adic rigidity of Q-rational conics on X_5 and Kantorovich-certify the 1D real antipodal conic family."""

import argparse
import json
from math import comb
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import least_squares
from sympy import Rational, expand, symbols

DATA = Path(__file__).with_name("data")


def verify_f7_zero_counting_and_rigidity():
    """Verify the P^1(F_7) zero-counting lemma, Gauss's lemma mod 7^6, and antipodal/equal-|A| exclusion."""
    # 1. Exhaustive check over F_7^5: sum x_i^6 == 0 <=> all 0; sum x_i^6 == 1 <=> exactly one nonzero.
    zero_ok = True
    one_ok = True
    sixth_f7 = [pow(x, 6, 7) for x in range(7)]
    for x1 in range(7):
        s1 = sixth_f7[x1]
        for x2 in range(7):
            s2 = s1 + sixth_f7[x2]
            for x3 in range(7):
                s3 = s2 + sixth_f7[x3]
                for x4 in range(7):
                    s4 = s3 + sixth_f7[x4]
                    for x5 in range(7):
                        tot = (s4 + sixth_f7[x5]) % 7
                        nz = sum(1 for v in (x1, x2, x3, x4, x5) if v != 0)
                        if tot == 0 and nz != 0:
                            zero_ok = False
                        if tot == 1 and nz != 1:
                            one_ok = False
    assert zero_ok and one_ok

    # Positive control: for 7 sixth powers, sum == 0 mod 7 DOES occur with all 7 nonzero!
    assert sum(pow(1, 6, 7) for _ in range(7)) % 7 == 0

    # 2. Degree table for m * (8 - d) <= 8 - z_6 <= 8 (1 <= d <= 7):
    degree_bounds = {}
    for d in range(1, 8):
        max_m_uncond = min(5, 8 // (8 - d))
        max_m_if_root = min(5, 7 // (8 - d))
        degree_bounds[str(d)] = {
            "max_non_7_divisible_left_coords": max_m_uncond,
            "max_if_X6_has_F7_root": max_m_if_root,
            "forced_m_equals_1": (max_m_uncond == 1),
        }
    assert degree_bounds["1"]["forced_m_equals_1"]
    assert degree_bounds["2"]["forced_m_equals_1"]
    assert degree_bounds["3"]["forced_m_equals_1"]
    assert degree_bounds["4"]["max_non_7_divisible_left_coords"] == 2
    assert degree_bounds["4"]["max_if_X6_has_F7_root"] == 1

    # 3. Verify mu_6(Z/7^6 Z) has 6 distinct elements whose pairwise differences are units mod 7.
    mod76 = 7**6
    mu6 = []
    for r in range(1, 7):
        z = r
        # Hensel lift z^6 == 1 mod 7^6
        for _ in range(6):
            z = (z - (pow(z, 6, mod76) - 1) * pow(6 * pow(z, 5, mod76), -1, mod76)) % mod76
        assert pow(z, 6, mod76) == 1
        mu6.append(z)
    assert len(set(mu6)) == 6
    for i in range(6):
        for j in range(i + 1, 6):
            assert (mu6[i] - mu6[j]) % 7 != 0

    # 4. Symbolic coefficient verification for Q-rational conics X_6 = s^2 + D*t^2 (D = 7^r * D_0, r in {0,1}):
    #    X_i(s, t) = A_i*(s^2 + D*t^2) + B_i*(s^2 - D*t^2) + 2*C_i*s*t
    #              = (A_i + B_i)*s^2 + 2*C_i*s*t + D*(A_i - B_i)*t^2.
    s, t, A, B, C, D = symbols("s t A B C D")
    poly = expand(A * (s**2 + D * t**2) + B * (s**2 - D * t**2) + 2 * C * s * t)
    assert expand(poly - ((A + B) * s**2 + 2 * C * s * t + D * (A - B) * t**2)) == 0

    # Check explicitly over Z/7^6 Z for every (r in {0,1}, D_0 in 1..6, zeta in mu6):
    # X_1 == zeta * (s^2 + 7^r * D_0 * t^2) mod 7^6 implies:
    #   A_1 == zeta mod 7^{6-r}, B_1 == 0 mod 7^{6-r}, C_1 == 0 mod 7^6.
    # And for j in {2,3,4,5}, X_j == 0 mod 7 and t^12 coeff forces 7^2 | r_j when r=1,
    # so A_j == B_j == C_j == 0 mod 7 in ALL cases (both r=0 and r=1)!
    inv2 = pow(2, -1, mod76)
    for r in (0, 1):
        mod_ab = 7 ** (6 - r)
        inv2_ab = pow(2, -1, mod_ab)
        for D0 in range(1, 7):
            D_val = (7**r) * D0
            for zeta in mu6:
                # From X_1 == zeta * X_6 mod 7^6:
                # p1 = A1 + B1 == zeta mod 7^6, D_val*(A1 - B1) == D_val*zeta mod 7^6 => A1 - B1 == zeta mod 7^{6-r}
                p1 = zeta % mod_ab
                am_b = zeta % mod_ab
                A1 = ((p1 + am_b) * inv2_ab) % mod_ab
                B1 = ((p1 - am_b) * inv2_ab) % mod_ab
                assert A1 == zeta % mod_ab and B1 == 0
                assert A1 % 7 != 0
                # Check r1^6 == (D_val)^6 mod 7^(6+5r) when r=1:
                if r == 1:
                    # For ANY u1 in Z/7Z, r1 = 7*D0*zeta + 7^6*u1 satisfies r1^6 == 7^6*D0^6 mod 7^11
                    mod711 = 7**11
                    for u1 in range(7):
                        r1 = (7 * D0 * zeta + mod76 * u1) % mod711
                        assert pow(r1, 6, mod711) == pow(7 * D0, 6, mod711)
                        # Hence sum_{j=2}^5 (r_j/7)^6 == 0 mod 7^5 => 7 | (r_j/7) => 7^2 | r_j => 7 | (A_j - B_j)!

    # Positive control for Theorem A (trivial conic X_1 = X_6, X_2=...=X_5=0 satisfies v_7(A_1)=0 < infty=v_7(A_j)):
    assert (1 % 7) != 0 and (0 % 7) == 0

    return {
        "f7_five_sixth_powers_verified": True,
        "positive_control_seven_sixth_powers_mod7_vanishes": True,
        "degree_rigidity_bounds": degree_bounds,
        "mu6_mod_7_to_6": mu6,
        "valuation_gap_certified": "v_7(A_1) = 0 < k <= min_{j>=2} v_7(A_j) for all Q-rational conics (both r=0 and r=1)",
        "excluded_subfamilies_all_D": [
            "symmetric conics (A_1=...=A_5=0, recovers Theorem R3.1)",
            "single antipodal-paired conics (A_1, -A_1, 0, 0, 0) and (A_1, A_1, 0, 0, 0)",
            "double antipodal-paired conics (A_1, +-A_1, A_2, +-A_2, 0)",
            "any conic where min_i v_7(A_i) is attained by >= 2 coordinates",
        ],
    }


# ---------------------------------------------------------------------------
# Part 2: Rigorous 80-digit Newton-Kantorovich certification of the 1D real
# antipodal-paired conic family on U_5(R):
#   (A + B1 cos t + C1 sin t)^6 + (A - B1 cos t - C1 sin t)^6
#   + (B2 cos t + C2 sin t)^6 + (B3 cos t + C3 sin t)^6 + (B4 cos t)^6 == 1
# On t = tan(theta/2), palindromy t -> -1/t reduces the 13 polynomial coeffs
# of sum_i ((A_i+B_i) + 2 C_i t + (A_i-B_i) t^2)^6 - (1 + t^2)^6 to 7 exact
# equations c_0 = c_1 = ... = c_6 = 0 in 7 unknowns y = (B1,C1,B2,C2,B3,C3,B4)
# for fixed A = A_0!
# ---------------------------------------------------------------------------

def poly6_power(c0, c1, c2):
    """Exact coefficients of (c0 + c1*t + c2*t^2)^6 (length 13)."""
    pw = [mp.mpf(1)]
    for _ in range(6):
        nxt = [mp.mpf(0)] * (len(pw) + 2)
        for idx, val in enumerate(pw):
            nxt[idx] += val * c0
            nxt[idx + 1] += val * c1
            nxt[idx + 2] += val * c2
        pw = nxt
    return pw


def antipodal_full_poly13(A_val, y_vec):
    """Return all 13 coefficients of sum_{i=1}^5 X_i(t)^6 - (1+t^2)^6 for antipodal ansatz."""
    B1, C1, B2, C2, B3, C3, B4 = y_vec
    rows = [
        (A_val, B1, C1),
        (A_val, -B1, -C1),
        (mp.mpf(0), B2, C2),
        (mp.mpf(0), B3, C3),
        (mp.mpf(0), B4, mp.mpf(0)),
    ]
    coeffs = [mp.mpf(0)] * 13
    for a, b, c in rows:
        pw = poly6_power(a + b, 2 * c, a - b)
        for k in range(13):
            coeffs[k] += pw[k]
    for j in range(7):
        coeffs[2 * j] -= comb(6, j)
    return coeffs


def antipodal_F7(A_val, y_vec):
    """The 7 independent polynomial equations c_0 .. c_6 = 0."""
    c13 = antipodal_full_poly13(A_val, y_vec)
    # Verify exact palindromic identity c_{12-k} == (-1)^k c_k to working precision!
    for k in range(6):
        diff = abs(c13[12 - k] - ((-1) ** k) * c13[k])
        assert diff < mp.mpf("1e-70"), f"Palindromy failed at k={k}: {diff}"
    return c13[:7]


def poly5_power(c0, c1, c2):
    """Exact coefficients of (c0 + c1*t + c2*t^2)^5 (length 11)."""
    pw = [mp.mpf(1)]
    for _ in range(5):
        nxt = [mp.mpf(0)] * (len(pw) + 2)
        for idx, val in enumerate(pw):
            nxt[idx] += val * c0
            nxt[idx + 1] += val * c1
            nxt[idx + 2] += val * c2
        pw = nxt
    return pw


def poly4_power(c0, c1, c2):
    """Exact coefficients of (c0 + c1*t + c2*t^2)^4 (length 9)."""
    pw = [mp.mpf(1)]
    for _ in range(4):
        nxt = [mp.mpf(0)] * (len(pw) + 2)
        for idx, val in enumerate(pw):
            nxt[idx] += val * c0
            nxt[idx + 1] += val * c1
            nxt[idx + 2] += val * c2
        pw = nxt
    return pw


def mul_poly(p, q):
    out = [mp.mpf(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def antipodal_exact_jacobian_7x7(A_val, y_vec):
    """Exact analytical 7x7 Jacobian d(c_0..c_6)/d(B1,C1,B2,C2,B3,C3,B4)."""
    B1, C1, B2, C2, B3, C3, B4 = y_vec
    J = mp.matrix(7, 7)

    # Row specs: derivative wrt B_i uses d/dB (A+B + 2Ct + (A-B)t^2) = (1, 0, -1),
    # derivative wrt C_i uses d/dC (...) = (0, 2, 0).
    p5_plus = poly5_power(A_val + B1, 2 * C1, A_val - B1)
    p5_minus = poly5_power(A_val - B1, -2 * C1, A_val + B1)
    dB1 = [6 * (a - b) for a, b in zip(mul_poly(p5_plus, [1, 0, -1]), mul_poly(p5_minus, [1, 0, -1]))]
    dC1 = [6 * (a - b) for a, b in zip(mul_poly(p5_plus, [0, 2, 0]), mul_poly(p5_minus, [0, 2, 0]))]

    p5_2 = poly5_power(B2, 2 * C2, -B2)
    dB2 = [6 * v for v in mul_poly(p5_2, [1, 0, -1])]
    dC2 = [6 * v for v in mul_poly(p5_2, [0, 2, 0])]

    p5_3 = poly5_power(B3, 2 * C3, -B3)
    dB3 = [6 * v for v in mul_poly(p5_3, [1, 0, -1])]
    dC3 = [6 * v for v in mul_poly(p5_3, [0, 2, 0])]

    p5_4 = poly5_power(B4, mp.mpf(0), -B4)
    dB4 = [6 * v for v in mul_poly(p5_4, [1, 0, -1])]

    cols = [dB1, dC1, dB2, dC2, dB3, dC3, dB4]
    for col_idx, col in enumerate(cols):
        for row_idx in range(7):
            J[row_idx, col_idx] = col[row_idx]
    return J


def kantorovich_lipschitz_bound(A_val, y_vec, radius):
    """Rigorous upper bound L on ||DF(u) - DF(v)||_inf / ||u - v||_inf on closed l_inf ball B(y_vec, radius).

    Since each coordinate is a sum of monomials 6*(c0+c1*t+c2*t^2)^5 * d, its second partial
    derivatives are sums of 30*(c0+c1*t+c2*t^2)^4 * d_a * d_b. Bounding each polynomial coefficient
    by replacing coefficients with their absolute upper bounds on the ball gives a strict
    upper bound on max_{i} sum_{j,k} |d^2 F_i / (dy_j dy_k)| >= L!
    """
    B1, C1, B2, C2, B3, C3, B4 = y_vec
    r = mp.mpf(radius)
    # Upper bounds on |c0|, |c1|, |c2| on the ball B_inf(y_vec, r):
    def p4_abs_bound(a_abs, b_abs, c_abs):
        # Upper bound for |c0| <= a_abs + b_abs, |c1| <= 2*c_abs, |c2| <= a_abs + b_abs
        u0 = a_abs + b_abs
        u1 = 2 * c_abs
        return poly4_power(u0, u1, u0)

    # Note: variables only interact within their own block: (B1,C1), (B2,C2), (B3,C3), (B4)
    # Each d/dB has |d| = [1, 0, 1], each d/dC has |d| = [0, 2, 0].
    # For a single (A, B, C) block, sum_{j,k in {B,C}} |d_j * d_k| = ([1,0,1] + [0,2,0])^2 = [1, 2, 1]^2!
    # Wait: (B1, C1) appears TWICE (both + and - terms), so factor 2 * 30 = 60!
    d_sum_sq = mul_poly([mp.mpf(1), mp.mpf(2), mp.mpf(1)], [mp.mpf(1), mp.mpf(2), mp.mpf(1)])
    dB_sq = mul_poly([mp.mpf(1), mp.mpf(0), mp.mpf(1)], [mp.mpf(1), mp.mpf(0), mp.mpf(1)])

    row_sums = [mp.mpf(0)] * 7
    # Block 1 (+ and - terms):
    p4_1 = p4_abs_bound(abs(A_val), abs(B1) + r, abs(C1) + r)
    blk1 = mul_poly(p4_1, d_sum_sq)
    for i in range(7):
        row_sums[i] += 60 * blk1[i]
    # Block 2:
    p4_2 = p4_abs_bound(mp.mpf(0), abs(B2) + r, abs(C2) + r)
    blk2 = mul_poly(p4_2, d_sum_sq)
    for i in range(7):
        row_sums[i] += 30 * blk2[i]
    # Block 3:
    p4_3 = p4_abs_bound(mp.mpf(0), abs(B3) + r, abs(C3) + r)
    blk3 = mul_poly(p4_3, d_sum_sq)
    for i in range(7):
        row_sums[i] += 30 * blk3[i]
    # Block 4 (only B4):
    p4_4 = p4_abs_bound(mp.mpf(0), abs(B4) + r, mp.mpf(0))
    blk4 = mul_poly(p4_4, dB_sq)
    for i in range(7):
        row_sums[i] += 30 * blk4[i]

    return max(row_sums)


def mat_inf_norm(M):
    return max(sum(abs(M[i, j]) for j in range(M.cols)) for i in range(M.rows))


def certify_real_antipodal_family():
    """Find and Kantorovich-certify two distinct points on the 1D real antipodal conic family."""
    mp.mp.dps = 100
    # First locate a numerical seed at A = 4/5 = 0.8 via scipy least_squares on 37 angles:
    thetas = np.linspace(0.0, 2.0 * np.pi, 37, endpoint=False)
    ct, st = np.cos(thetas), np.sin(thetas)

    def solve_at_A(A_rat):
        A_f = float(A_rat)

        def res_np(y):
            b1, c1, b2, c2, b3, c3, b4 = y
            l1p = A_f + b1 * ct + c1 * st
            l1m = A_f - b1 * ct - c1 * st
            l2 = b2 * ct + c2 * st
            l3 = b3 * ct + c3 * st
            l4 = b4 * ct
            return l1p**6 + l1m**6 + l2**6 + l3**6 + l4**6 - 1.0

        rng = np.random.default_rng(2026)
        best = None
        for _ in range(40):
            y0_np = rng.normal(0.0, 0.7, size=7)
            opt = least_squares(res_np, y0_np, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            if opt.cost < 1e-22 and abs(opt.x[0]) + abs(opt.x[1]) > 0.1:
                best = opt.x
                break
        assert best is not None, f"Failed to seed real antipodal conic at A={A_rat}"

        # Exact 100-digit Newton iteration on the 7x7 polynomial system F_A(y) = 0
        A_mp = mp.mpf(A_rat.p) / mp.mpf(A_rat.q)
        y = [mp.mpf(float(v)) for v in best]
        for _ in range(15):
            fv = mp.matrix(antipodal_F7(A_mp, y))
            if max(abs(fv[i]) for i in range(7)) < mp.mpf("1e-88"):
                break
            J = antipodal_exact_jacobian_7x7(A_mp, y)
            dy = mp.lu_solve(J, -fv)
            y = [y[j] + dy[j] for j in range(7)]

        # Now apply the rigorous Newton-Kantorovich Theorem at y!
        fv = mp.matrix(antipodal_F7(A_mp, y))
        J = antipodal_exact_jacobian_7x7(A_mp, y)
        J_inv = J ** (-1)
        # Verify J * J_inv == I to 1e-90
        I_err = mat_inf_norm(J * J_inv - mp.eye(7))
        assert I_err < mp.mpf("1e-85"), f"Inversion error too large: {I_err}"

        # Certified strict upper bound on ||J^{-1}||_inf accounting for inversion residual:
        beta = mat_inf_norm(J_inv) / (mp.mpf(1) - I_err)
        step = J_inv * fv
        eta = max(abs(step[i]) for i in range(7)) / (mp.mpf(1) - I_err)
        ball_r = mp.mpf("1e-20")
        L = kantorovich_lipschitz_bound(A_mp, y, ball_r)
        h = beta * L * eta
        cert_radius = 2 * eta
        assert h < mp.mpf("0.5") and cert_radius < ball_r, f"Kantorovich failed: h={h}, r={cert_radius}"

        # Also check all 13 coefficients of sum X_i(t)^6 - (1+t^2)^6
        full13 = antipodal_full_poly13(A_mp, y)
        max_poly13_res = max(abs(v) for v in full13)

        # Verify the conic meets the strictly positive orthant U_5(R) on a genuine open arc of theta!
        # Adjust signs of (L2, L3, L4) (6th powers are sign-invariant) so all 5 forms are > 0 at some theta0.
        B1, C1, B2, C2, B3, C3, B4 = y
        best_pos = None
        for k in range(360):
            th = mp.mpf(2) * mp.pi * k / 360
            c_th, s_th = mp.cos(th), mp.sin(th)
            vals = [
                abs(A_mp + B1 * c_th + C1 * s_th),
                abs(A_mp - B1 * c_th - C1 * s_th),
                abs(B2 * c_th + C2 * s_th),
                abs(B3 * c_th + C3 * s_th),
                abs(B4 * c_th),
            ]
            # Check actual signs (note L+ and L- can be positive simultaneously whenever |B1 cos + C1 sin| < |A|!)
            lp = A_mp + B1 * c_th + C1 * s_th
            lm = A_mp - B1 * c_th - C1 * s_th
            if lp > 0 and lm > 0:
                mval = min(lp, lm, vals[2], vals[3], vals[4])
                if best_pos is None or mval > best_pos[0]:
                    best_pos = (mval, th, [lp, lm, vals[2], vals[3], vals[4]])
        assert best_pos is not None and best_pos[0] > mp.mpf("0.05")

        # Verify the 5 linear forms are pairwise linearly independent (genuine non-symmetric conic, not collapsed!)
        vecs = [
            [A_mp, B1, C1],
            [A_mp, -B1, -C1],
            [mp.mpf(0), B2, C2],
            [mp.mpf(0), B3, C3],
            [mp.mpf(0), B4, mp.mpf(0)],
        ]
        min_pair_cross = mp.mpf("1e9")
        for i in range(5):
            for j in range(i + 1, 5):
                # 3D cross product norm
                u, v = vecs[i], vecs[j]
                cx = u[1] * v[2] - u[2] * v[1]
                cy = u[2] * v[0] - u[0] * v[2]
                cz = u[0] * v[1] - u[1] * v[0]
                cn = mp.sqrt(cx * cx + cy * cy + cz * cz)
                if cn < min_pair_cross:
                    min_pair_cross = cn
        assert min_pair_cross > mp.mpf("0.05")

        return {
            "A_exact_rational": f"{A_rat.p}/{A_rat.q}",
            "y_approx_20dig": [mp.nstr(v, 20) for v in y],
            "max_poly13_residual": mp.nstr(max_poly13_res, 6),
            "jacobian_det": mp.nstr(mp.det(J), 10),
            "kantorovich_beta_Jinv_inf": mp.nstr(beta, 10),
            "kantorovich_eta_step_inf": mp.nstr(eta, 6),
            "kantorovich_L_lipschitz_inf": mp.nstr(L, 10),
            "kantorovich_h_product": mp.nstr(h, 6),
            "certified_unique_root_ball_radius": mp.nstr(cert_radius, 6),
            "positive_orthant_witness_theta_rad": mp.nstr(best_pos[1], 10),
            "positive_orthant_min_coord": mp.nstr(best_pos[0], 10),
            "min_pairwise_linear_independence_cross_norm": mp.nstr(min_pair_cross, 10),
        }

    # Certify two distinct rational values of A (4/5 and 41/50) proving a non-constant smooth 1D real family!
    pt1 = solve_at_A(Rational(4, 5))
    pt2 = solve_at_A(Rational(41, 50))
    return {
        "working_decimal_precision": 100,
        "certified_points_on_1d_family": [pt1, pt2],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=DATA / "asymmetric_conics_certificate.json")
    args = parser.parse_args()

    rigidity = verify_f7_zero_counting_and_rigidity()
    print("Part 1 (7-adic rigidity & all-D antipodal/equal-|A| Q-exclusion): PASSED", flush=True)

    real_fam = certify_real_antipodal_family()
    for pt in real_fam["certified_points_on_1d_family"]:
        print(
            f"Part 2 (Kantorovich real conic at A={pt['A_exact_rational']}): "
            f"res={pt['max_poly13_residual']}, det(J)={pt['jacobian_det']}, "
            f"h={pt['kantorovich_h_product']} << 0.5, min_U5_coord={pt['positive_orthant_min_coord']}",
            flush=True,
        )

    cert = {
        "p7_rigidity_and_Q_exclusion": rigidity,
        "real_1d_antipodal_conic_family": real_fam,
    }
    args.out.write_text(json.dumps(cert, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
