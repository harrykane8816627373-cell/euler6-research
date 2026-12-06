#!/usr/bin/env python3
"""Certify Z[sqrt(3)] unique-factorization descent and close all matches in triangle_norm_seed_matches."""

import argparse
import json
import sys
from math import gcd, prod
from pathlib import Path

from sympy import factorint, primerange, sqrt_mod

from reverse_projective_blocks import certified_prime
from sieve_gaussian_ratio_lattices import integer_signature
from weighted_sixth_local_join import allowed_scales, fails_at

DATA = Path(__file__).with_name("data")
EPS = (2, 1)
DYADIC_RAMIFIED = (1, 1)
CUBES27_UNIT = frozenset(pow(x, 3, 27) for x in range(1, 27) if x % 3 != 0)


def mul3(x, y):
    return (x[0] * y[0] + 3 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def pow3(x, n):
    res = (1, 0)
    base = x
    while n > 0:
        if n & 1:
            res = mul3(res, base)
        base = mul3(base, base)
        n >>= 1
    return res


def mul3_mod(x, y, mod):
    return ((x[0] * y[0] + 3 * x[1] * y[1]) % mod, (x[0] * y[1] + x[1] * y[0]) % mod)


def pow3_mod(x, e, mod):
    res = (1, 0)
    base = (x[0] % mod, x[1] % mod)
    while e > 0:
        if e & 1:
            res = mul3_mod(res, base, mod)
        base = mul3_mod(base, base, mod)
        e >>= 1
    return res


def nearest_div(num, den):
    """Exact nearest-integer quotient round(num / den) using arbitrary-precision integers."""
    if den < 0:
        num, den = -num, -den
    return (2 * num + den) // (2 * den)


def sqrt3_split(p):
    """Find (a, b) with a > 0, b > 0 and a^2 - 3*b^2 == p for prime p == 1 mod 12."""
    assert p % 12 == 1 and certified_prime(p)
    r = int(sqrt_mod(3, p))
    u, v = (p, 0), (r, -1)
    while v != (0, 0):
        nv = v[0] * v[0] - 3 * v[1] * v[1]
        q0 = nearest_div(u[0] * v[0] - 3 * u[1] * v[1], nv)
        q1 = nearest_div(-u[0] * v[1] + u[1] * v[0], nv)
        r0 = u[0] - (q0 * v[0] + 3 * q1 * v[1])
        r1 = u[1] - (q0 * v[1] + q1 * v[0])
        assert abs(r0 * r0 - 3 * r1 * r1) < abs(nv)
        u, v = v, (r0, r1)
    a, b = abs(u[0]), abs(u[1])
    assert a > 0 and b > 0 and a * a - 3 * b * b == p
    return a, b


def pass_k_prime(g, q):
    """Exact O(log q) criterion for exists (u,v)!=0 mod q with g*(u+v*sqrt(3))^6 in (F_q^*)^3."""
    if pow(3, (q - 1) // 2, q) == q - 1:
        # q is inert in Z[sqrt(3)]: (F_q^*)^3 subset (F_{q^2}^*)^6 since 6 | (q+1)*gcd(3, q-1),
        # so exists beta in F_{q^2}^* with g*beta^6 in (F_q^*)^3 iff g in (F_{q^2}^*)^6.
        return pow3_mod(g, (q * q - 1) // 6, q) == (1, 0)
    s3 = int(sqrt_mod(3, q))
    gp = (g[0] + g[1] * s3) % q
    gm = (g[0] - g[1] * s3) % q
    if gp == 0 or gm == 0:
        return False
    g6 = gcd(6, q - 1)
    g3 = gcd(3, q - 1)
    ratio = (gm * pow(gp, -1, q)) % q
    return pow(ratio, (q - 1) // g6, q) == 1 and pow(gp, (q - 1) // g3, q) == 1


def pass_mod27(g, M, K):
    if M % 9 not in (2, 8):
        return False
    z_div_3 = (M % 9 == 8)
    for u in range(27):
        for v in range(27):
            if (u * u - 3 * v * v) % 3 == 0:
                continue
            re, im = mul3_mod(g, pow3_mod((u, v), 6, 27), 27)
            if re not in CUBES27_UNIT:
                continue
            if z_div_3 and im == 0:
                return True
            if not z_div_3 and any((K * c3) % 27 == im for c3 in CUBES27_UNIT):
                return True
    return False


def pass_split_M_prime(g, sa, sb, sb_sign, P, K):
    """Check cubic residue conditions at varpi and conj(varpi) above P = M // 2."""
    s3_vp = (-sb_sign * sa * pow(sb, -1, P)) % P
    assert (sa + sb_sign * sb * s3_vp) % P == 0
    if pow((-s3_vp * (K % P)) % P, (P - 1) // 3, P) != 1:
        return "varpi_ratio"
    s3_conj = (sb_sign * sa * pow(sb, -1, P)) % P
    assert (sa - sb_sign * sb * s3_conj) % P == 0
    g_conj = (g[0] + g[1] * s3_conj) % P
    if pow((g_conj * pow(2, -1, P)) % P, (P - 1) // 3, P) != 1:
        return "conj_varpi_real"
    if pow((g_conj * pow(2 * s3_conj * (K % P), -1, P)) % P, (P - 1) // 3, P) != 1:
        return "conj_varpi_imag"
    return None


def pass_good_prime(g, K, l):
    cubes_l = {pow(x, 3, l) for x in range(l)}
    kl = K % l
    target_im = {(kl * c3) % l for c3 in cubes_l}
    for u, v in [(1, v) for v in range(l)] + [(0, 1)]:
        re, im = mul3_mod(g, pow3_mod((u, v), 6, l), l)
        if re == 0 and im == 0:
            continue
        if re in cubes_l and im in target_im:
            return True
    return False


def sieve_sqrt3_prime_join(P, K, K_factors, good_primes=()):
    """Audit all 24 Z[sqrt(3)] classes for c^6 + 2*P*s^6 = 3*K^2*z^6 with P == 1 mod 12 prime."""
    M = 2 * P
    assert gcd(6 * M, K) == 1
    assert prod(q**e for q, e in K_factors.items()) == K
    assert all(1 <= e <= 2 and certified_prime(q) for q, e in K_factors.items())
    sa, sb = sqrt3_split(P)
    k_primes = sorted(K_factors)
    records = []
    survivors = []
    for sgn in (1, -1):
        for k in range(6):
            ek = pow3(EPS, k)
            for sb_sign in (1, -1):
                g0, g1 = mul3(mul3(ek, DYADIC_RAMIFIED), (sa, sb_sign * sb))
                g = (sgn * g0, sgn * g1)
                assert g[0] * g[0] - 3 * g[1] * g[1] == -M
                obstruction = None
                if not pass_mod27(g, M, K):
                    obstruction = {"stage": "mod_27", "modulus": 27}
                if obstruction is None:
                    p_fail = pass_split_M_prime(g, sa, sb, sb_sign, P, K)
                    if p_fail is not None:
                        obstruction = {"stage": p_fail, "prime": str(P)}
                if obstruction is None:
                    for q in k_primes:
                        if not pass_k_prime(g, q):
                            kind = "inert_norm_torus" if pow(3, (q - 1) // 2, q) == q - 1 else "split_k_prime"
                            obstruction = {"stage": kind, "prime": q}
                            break
                if obstruction is None:
                    for l in good_primes:
                        if l == P or l in K_factors:
                            continue
                        if not pass_good_prime(g, K, l):
                            obstruction = {"stage": "good_prime_projective", "prime": l}
                            break
                entry = {"sign": sgn, "unit_exponent": k, "varpi_sign": sb_sign, "obstruction": obstruction}
                records.append(entry)
                if obstruction is None:
                    survivors.append(entry)
    return {
        "P": str(P),
        "M": str(M),
        "K": str(K),
        "sqrt3_generator": [str(sa), str(sb)],
        "total_classes": len(records),
        "surviving_count": len(survivors),
        "surviving_classes": survivors,
        "class_records": records,
    }


def common_curve_classes(P):
    """Audit the 12 sign-reduced Z[sqrt(3)] classes for a^6 + 2*P*b^6 = 3*w^2 (common genus-2 curve)."""
    M = 2 * P
    sa, sb = sqrt3_split(P)
    surviving = []
    blocked = []
    for k in range(6):
        ek = pow3(EPS, k)
        for sb_sign in (1, -1):
            g = mul3(mul3(ek, DYADIC_RAMIFIED), (sa, sb_sign * sb))
            ok9 = any(
                (u * u - 3 * v * v) % 3 != 0
                and mul3_mod(g, pow3_mod((u, v), 6, 9), 9)[0] in (1, 8)
                for u in range(9)
                for v in range(9)
            )
            if not ok9:
                blocked.append({"unit_exponent": k, "varpi_sign": sb_sign, "obstruction": "mod_9"})
                continue
            s3_conj = (sb_sign * sa * pow(sb, -1, P)) % P
            g_conj = (g[0] + g[1] * s3_conj) % P
            if pow((g_conj * pow(2, -1, P)) % P, (P - 1) // 3, P) != 1:
                blocked.append({"unit_exponent": k, "varpi_sign": sb_sign, "obstruction": "conj_varpi"})
                continue
            surviving.append({"unit_exponent": k, "varpi_sign": sb_sign})
    return {"surviving_sign_reduced": surviving, "blocked_sign_reduced": blocked}


def controls():
    # 1. Cross-check closed-form K-prime criterion against exhaustive P^1(F_q) enumeration.
    for q in primerange(5, 80):
        q = int(q)
        cubes_q = {pow(x, 3, q) for x in range(1, q)}
        for g0 in range(1, min(q, 9)):
            for g1 in range(min(q, 9)):
                if (g0 * g0 - 3 * g1 * g1) % q == 0:
                    continue
                g = (g0, g1)
                brute = any(
                    im == 0 and re in cubes_q
                    for u, v in [(1, v) for v in range(q)] + [(0, 1)]
                    for re, im in [mul3_mod(g, pow3_mod((u, v), 6, q), q)]
                )
                assert brute == pass_k_prime(g, q), (q, g)

    # 2. Positive Control A (integral solution z = 1, K = 85 = 5 * 17 with two 5 mod 12 primes):
    #    1^6 + 2 * 10837 * 1^6 == 3 * 85^2 * 1^6.
    c1, s1, z1, K1, P1 = 1, 1, 1, 85, 10837
    assert c1**6 + 2 * P1 * s1**6 == 3 * K1**2 * z1**6
    res1 = sieve_sqrt3_prime_join(P1, K1, {5: 1, 17: 1}, tuple(primerange(5, 120)))
    assert res1["surviving_count"] >= 1

    # 3. Positive Control B (non-integral rational solution with denominator z = 7 > 1, K = 85 = 5 * 17):
    #    (1/7)^6 + 2 * 1275021037 * (1/7)^6 == 3 * 85^2.
    c2, s2, z2, K2, P2 = 1, 1, 7, 85, 1275021037
    assert gcd(c2, z2) == gcd(s2, z2) == 1 and z2 > 1
    assert c2**6 + 2 * P2 * s2**6 == 3 * K2**2 * z2**6
    res2 = sieve_sqrt3_prime_join(P2, K2, {5: 1, 17: 1}, tuple(primerange(5, 120)))
    assert res2["surviving_count"] >= 1
    return {
        "exhaustive_p1_checked_primes_below": 80,
        "integral_positive_control": {"c": c1, "s": s1, "z": z1, "K": K1, "P": P1, "survivors": res1["surviving_count"]},
        "rational_denominator_control": {"c": c2, "s": s2, "z": z2, "K": K2, "P": P2, "survivors": res2["surviving_count"]},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matches", type=Path, default=DATA / "triangle_norm_seed_matches.json")
    parser.add_argument("--out", type=Path, default=DATA / "sqrt3_weighted_join_closure.json")
    args = parser.parse_args()

    sys.set_int_max_str_digits(0)
    ctrl = controls()

    match_data = json.loads(args.matches.read_text(encoding="utf-8"))
    known_pyth = {}
    for fname in ("constructive_attachment_inputs.json", "triangle_crt_pool.json"):
        for row in json.loads((DATA / fname).read_text(encoding="utf-8"))["triangle_pool"]:
            known_pyth[tuple((row["m"], row["n"]))] = row

    small_good = tuple(int(p) for p in primerange(5, 200))
    closed_entries = []

    # Witness primes for the partially factored two-divisor seeds in triangle_norm_seed_matches.json
    extra_witness_primes = (704269, 452893360009)
    for wp in extra_witness_primes:
        assert certified_prime(wp)

    for idx, seed_row in enumerate(match_data["current_seeds"]):
        if not seed_row["matches"]:
            continue
        M = int(seed_row["M"])
        for m_item in seed_row["matches"]:
            R = int(m_item["R"])
            source = m_item["source"]
            tag = m_item["tag"]
            if m_item["fully_locally_soluble"]:
                assert M % 2 == 0
                P = M // 2
                assert certified_prime(P)
                pyth = known_pyth[tuple(tag)]
                K = int(pyth["K"])
                assert 3 * K * K == R
                k_fac = {int(q): int(e) for q, e in factorint(K).items()}
                descent = sieve_sqrt3_prime_join(P, K, k_fac, small_good)
                assert descent["surviving_count"] == 0
                closed_entries.append({
                    "seed_index": idx,
                    "M": str(M),
                    "denominator": seed_row["denominator"],
                    "source": source,
                    "tag": tag,
                    "R": str(R),
                    "method": "global_Z_sqrt3_unique_factorization_descent",
                    "status": "excluded_all_coordinate_heights",
                    "common_curve_classes": common_curve_classes(P),
                    "descent_certificate": descent,
                })
            else:
                witness_p = next((wp for wp in extra_witness_primes if M % wp == 0 and fails_at(R, M, wp)), None)
                assert witness_p is not None, f"No local witness found for seed {idx}, tag {tag}"
                assert M % (witness_p * witness_p) != 0
                assert not allowed_scales(witness_p, integer_signature(R, witness_p), integer_signature(M, witness_p))
                closed_entries.append({
                    "seed_index": idx,
                    "M_digits": len(str(M)),
                    "denominator": seed_row["denominator"],
                    "source": source,
                    "tag": tag,
                    "R": str(R),
                    "method": "certified_support_prime_local_obstruction",
                    "witness_prime": witness_p,
                    "M_valuation_at_witness": 1,
                    "R_signature": list(integer_signature(R, witness_p)),
                    "M_signature": list(integer_signature(M, witness_p)),
                    "status": "excluded_all_coordinate_heights",
                })

    total_input_matches = sum(len(s["matches"]) for s in match_data["current_seeds"])
    assert len(closed_entries) == total_input_matches == 5
    report = {
        "controls": ctrl,
        "input_matches_file": args.matches.name,
        "total_seed_match_records": len(closed_entries),
        "excluded_all_coordinate_heights": len(closed_entries),
        "undecided": 0,
        "closures": closed_entries,
    }
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(
        f"Certified {len(closed_entries)}/{len(closed_entries)} seed-join closures "
        f"(undecided=0) -> {args.out}",
        flush=True,
    )


if __name__ == "__main__":
    main()
