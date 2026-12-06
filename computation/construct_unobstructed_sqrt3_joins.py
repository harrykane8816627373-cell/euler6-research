#!/usr/bin/env python3
"""Construct globally Z[sqrt(3)]-unobstructed Pythagorean joins and run C++ lattice cube search."""

import argparse
import json
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod
from pathlib import Path
from time import perf_counter

from sympy import GF, Poly, factorint, integer_nthroot, isprime, primerange
from sympy.abc import x as SYM_X

from certify_sqrt3_weighted_joins import (
    DYADIC_RAMIFIED,
    EPS,
    certified_prime,
    mul3,
    pow3,
    sieve_sqrt3_prime_join,
    sqrt3_split,
)
from construct_triangle_crt_pool import crt_rows, valuation
from construct_triangle_square_norm_seeds import materialize
from search_elliptic_quadruples import certify_candidate
from sieve_gaussian_ratio_lattices import gauss_reduce, integer_signature
from weighted_sixth_local_join import allowed_scales

DATA = Path(__file__).with_name("data")
PLACES_SMALL = tuple(int(p) for p in primerange(2, 422))
FAST_PRIMES = (2, 3, 5, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 53, 61, 67, 73, 79, 97, 139, 223)
GOOD_DESCENT_PRIMES = tuple(int(p) for p in primerange(5, 200))
CPP_SIEVE_PRIMES = tuple(int(p) for p in primerange(7, 160) if p % 3 == 1)


def xgcd(a, b):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        return -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def im_poly_coeffs(g):
    """Coefficients [c6, c5, c4, c3, c2, c1, c0] of Im((g0+g1*sqrt(3))*(u+v*sqrt(3))^6)."""
    g0, g1 = g
    return (g1, 6 * g0, 45 * g1, 60 * g0, 135 * g1, 54 * g0, 27 * g1)


def eval_im(g, u, v):
    return mul3(g, pow3((u, v), 6))[1]


def projective_im_congruences(g, q, e):
    """Return all linear congruences (a, b, q^e) with gcd(a,b,q)=1 for q^e | Im(g*(u+v*sqrt(3))^6).

    If every projective direction modulo q^e satisfies the congruence, returns [(0, 0, 1)]
    representing the full lattice Z^2.
    """
    coeffs = im_poly_coeffs(g)
    # 1) Affine chart v == 1: f(u) = sum c_k u^k == 0 mod q
    poly_q = Poly([c % q for c in coeffs], SYM_X, domain=GF(q))
    if poly_q.is_zero:
        roots_q = list(range(q))
    else:
        roots_q = sorted(int(r) for r in poly_q.ground_roots())

    # Infinity chart q | v (u == 1): c6 == 0 mod q
    inf_q = (coeffs[0] % q == 0)

    if e == 1:
        if len(roots_q) == q and inf_q:
            return [(0, 0, 1)]
        out = [(1, (-r) % q, q) for r in roots_q]
        if inf_q:
            out.append((0, 1, q))
        return out

    assert e == 2
    m = q * q
    # Derivative f'(u) for fast Hensel lifting
    dcoeffs = [coeffs[k] * (6 - k) for k in range(6)]
    aff_m = []
    for r in roots_q:
        val = eval_im(g, r, 1) % m
        deriv = sum(dcoeffs[k] * pow(r, 5 - k, q) for k in range(6)) % q
        if deriv != 0:
            assert val % q == 0
            t = (-(val // q) * pow(deriv, -1, q)) % q
            r2 = r + t * q
            assert eval_im(g, r2, 1) % m == 0
            aff_m.append(r2)
        else:
            for t in range(q):
                r2 = r + t * q
                if eval_im(g, r2, 1) % m == 0:
                    aff_m.append(r2)
    inf_m = []
    if inf_q:
        for t in range(q):
            if eval_im(g, 1, t * q) % m == 0:
                inf_m.append(t * q)
    if len(aff_m) == m and len(inf_m) == q:
        return [(0, 0, 1)]
    out = [(1, (-r2) % m, m) for r2 in aff_m]
    for s0 in inf_m:
        out.append(((-s0) % m, 1, m))
    return out


def congruence_to_reduced_basis(A, B, M):
    """Convert A*u + B*v == 0 (mod M) with gcd(A,B,M)=1 to a Gauss-reduced 2D basis."""
    if M == 1:
        return (1, 0), (0, 1)
    g = gcd(A, B)
    assert gcd(g, M) == 1
    ap, bp = A // g, B // g
    d, x0, y0 = xgcd(ap, bp)
    assert d == 1 and ap * x0 + bp * y0 == 1
    v1 = (-bp, ap)
    v2 = (M * x0, M * y0)
    b1, b2 = gauss_reduce(v1, v2)
    assert abs(b1[0] * b2[1] - b1[1] * b2[0]) == M
    assert (A * b1[0] + B * b1[1]) % M == 0 and (A * b2[0] + B * b2[1]) % M == 0
    return b1, b2


def build_im_lattices(g, k_factors):
    """Build all Gauss-reduced 2D sublattices of Z^2 where K | Im(g*(u+v*sqrt(3))^6)."""
    per_prime = []
    for q in sorted(k_factors):
        e = k_factors[q]
        congs = projective_im_congruences(g, q, e)
        if not congs:
            return [], 1
        if congs != [(0, 0, 1)]:
            per_prime.append(congs)

    if not per_prime:
        return [((1, 0), (0, 1))], 1

    # Iteratively CRT-combine linear congruences (A, B, M)
    cur = [(0, 0, 1)]
    for congs in per_prime:
        nxt = []
        m2 = congs[0][2]
        for A1, B1, m1 in cur:
            M = m1 * m2
            inv1 = pow(m1, -1, m2) if m1 > 1 else 1
            for A2, B2, _ in congs:
                if m1 == 1:
                    A, B = A2, B2
                else:
                    A = (A1 + m1 * ((A2 - A1) * inv1 % m2)) % M
                    B = (B1 + m1 * ((B2 - B1) * inv1 % m2)) % M
                nxt.append((A, B, M))
        cur = nxt

    det_M = cur[0][2]
    bases = [congruence_to_reduced_basis(A, B, M) for A, B, M in cur]
    return bases, det_M


def run_cpp_lattice_search(exe, bound, g, P, K, k_factors, bases):
    """Invoke the compiled C++17 OpenMP lattice searcher and verify all survivors exactly."""
    sieve_primes = [p for p in CPP_SIEVE_PRIMES if p != P and p not in k_factors][:14]
    lines = [f"{bound} {len(sieve_primes)}"]
    for p in sieve_primes:
        lines.append(f"{p} {g[0] % p} {g[1] % p} {K % p}")
    lines.append(str(len(bases)))
    for idx, (b1, b2) in enumerate(bases):
        lines.append(f"{idx} {b1[0]} {b1[1]} {b2[0]} {b2[1]}")
    payload = "\n".join(lines) + "\n"

    proc = subprocess.run(
        [str(exe)],
        input=payload,
        text=True,
        capture_output=True,
        check=True,
    )
    visited = parity_ok = cand_count = 0
    exact_solutions = []
    for line in proc.stdout.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "STATS":
            visited, parity_ok, cand_count = map(int, parts[1:4])
        elif parts[0] == "CAND":
            u, v = int(parts[2]), int(parts[3])
            X, Y = mul3(g, pow3((u, v), 6))
            if Y % K != 0:
                continue
            c, ok_c = integer_nthroot(abs(X), 3)
            z, ok_z = integer_nthroot(abs(Y // K), 3)
            if ok_c and ok_z and c > 0 and z > 0:
                s = abs(u * u - 3 * v * v)
                assert c**6 + 2 * P * s**6 == 3 * K * K * z**6
                exact_solutions.append({"u": u, "v": v, "c": int(c), "s": int(s), "z": int(z)})
    return {
        "visited_vectors": visited,
        "parity_mod3_vectors": parity_ok,
        "cpp_modular_survivors": cand_count,
        "exact_solutions": exact_solutions,
    }


def controls(exe):
    """End-to-end positive control through Z[sqrt(3)] descent, lattice builder, and C++ searcher."""
    # Exact non-integral positive control with s=11 > 1, denominator z=400003 > 1, K=85=5*17:
    # 622309^6 + 2 * 25041958444867139600165372952397 * 11^6 == 3 * 85^2 * 400003^6
    c0, s0, z0, K0, P0 = 622309, 11, 400003, 85, 25041958444867139600165372952397
    assert c0**6 + 2 * P0 * s0**6 == 3 * K0 * K0 * z0**6
    assert certified_prime(P0)
    k_fac = {5: 1, 17: 1}
    desc = sieve_sqrt3_prime_join(P0, K0, k_fac, tuple(primerange(5, 100)))
    assert desc["surviving_count"] >= 2
    sa, sb = sqrt3_split(P0)

    # Test non-conjugate sign=+1 surviving classes through C++ searcher with bound=200!
    found = []
    seen_conj = set()
    for row in desc["surviving_classes"]:
        if row["sign"] != 1:
            continue
        k, sbs = row["unit_exponent"], row["varpi_sign"]
        pair_key = min((k, sbs), ((5 - k) % 6, -sbs))
        if pair_key in seen_conj:
            continue
        seen_conj.add(pair_key)
        g = mul3(mul3(pow3(EPS, k), DYADIC_RAMIFIED), (sa, sbs * sb))
        bases, det_M = build_im_lattices(g, k_fac)
        assert det_M == 17 and len(bases) == 6
        out = run_cpp_lattice_search(exe, 200, g, P0, K0, k_fac, bases)
        found.extend(out["exact_solutions"])

    assert any(sol["c"] == c0 and sol["s"] == s0 and sol["z"] == z0 for sol in found), found
    return {
        "positive_control": {"c": c0, "s": s0, "z": z0, "K": K0, "P": str(P0)},
        "recovered_solutions": found,
    }


def generate_prime_seeds(r_bound):
    seeds = {}
    for r in range(1, r_bound + 1):
        for s in range(r):
            if gcd(r, s) != 1:
                continue
            row = materialize(r, s, 1)
            if not row:
                continue
            M = int(row["M"])
            P = M // 2
            if P > 1 and isprime(P):
                seeds[M] = row
    return sorted(seeds.values(), key=lambda x: int(x["M"]))


def generate_pythagorean_pool(n_bound):
    fcache = {i: factorint(i) for i in range(1, 2 * n_bound + 5)}
    pyth_by_K = {}
    for n in range(2, n_bound + 1):
        if n % 2 == 0 and (n & -n).bit_length() % 3:
            continue
        m0, slopes = crt_rows(n)
        for a in slopes:
            if (a + n) % 2 == 0:
                a += m0
            for m in range(a or 2 * m0, n, 2 * m0):
                if gcd(m, n) > 1 or (m % 2 == 0 and (m & -m).bit_length() % 3):
                    continue
                A, B, F = 2 * m * n, n * n - m * m, n * n + m * m
                if valuation(A * B * F, 3) % 3 or valuation(A * B * F, 7) % 3:
                    continue
                f = Counter({2: 1})
                for x in (m, n, n - m, n + m):
                    for p, e in fcache[x].items():
                        f[p] += e
                for p, e in factorint(F).items():
                    f[p] += e
                g = 1
                k = 1
                kfac = {}
                for p, e in f.items():
                    if e >= 3:
                        g *= int(p) ** (e // 3)
                    rem = e % 3
                    if rem:
                        k *= int(p) ** rem
                        kfac[int(p)] = rem
                if k % 7 not in (1, 6):
                    continue
                if k not in pyth_by_K or F < pyth_by_K[k]["F"]:
                    pyth_by_K[k] = {"m": m, "n": n, "A": A, "B": B, "F": F, "G": g, "K": k, "kfac": kfac}
    return sorted(pyth_by_K.values(), key=lambda x: x["K"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True, help="Compiled search_sqrt3_join_lattices binary")
    parser.add_argument("--r-bound", type=int, default=240)
    parser.add_argument("--n-bound", type=int, default=30000)
    parser.add_argument("--lattice-bound", type=int, default=100_000_000_000)
    parser.add_argument("--out", type=Path, default=DATA / "unobstructed_sqrt3_joins.json")
    args = parser.parse_args()

    sys.set_int_max_str_digits(0)
    t0 = perf_counter()
    ctrl = controls(args.exe)
    print(f"End-to-end C++ positive control PASSED: recovered {ctrl['recovered_solutions']}", flush=True)

    seeds = generate_prime_seeds(args.r_bound)
    targets = generate_pythagorean_pool(args.n_bound)
    print(f"Generated {len(seeds)} prime-P seeds (r<={args.r_bound}) and {len(targets)} Pythagorean K's (n<={args.n_bound}) in {perf_counter()-t0:.1f}s", flush=True)

    t_fast = [(row, 3 * row["K"] ** 2, tuple(integer_signature(3 * row["K"] ** 2, p) for p in FAST_PRIMES)) for row in targets]

    local_total = 0
    closed_by_sqrt3 = 0
    unobstructed_records = []
    five_term_hits = []

    for srow in seeds:
        M = int(srow["M"])
        P = M // 2
        msigs_fast = tuple(integer_signature(M, p) for p in FAST_PRIMES)
        for trow, R, rsigs_fast in t_fast:
            if not all(allowed_scales(p, rsig, msig) for p, rsig, msig in zip(FAST_PRIMES, rsigs_fast, msigs_fast)):
                continue
            if not all(allowed_scales(p, integer_signature(R, p), integer_signature(M, p)) for p in PLACES_SMALL):
                continue
            extra = (set(trow["kfac"].keys()) | {P}) - set(PLACES_SMALL)
            if not all(allowed_scales(p, integer_signature(R, p), integer_signature(M, p)) for p in extra):
                continue
            local_total += 1
            assert certified_prime(P) and all(certified_prime(q) for q in trow["kfac"])
            desc = sieve_sqrt3_prime_join(P, trow["K"], trow["kfac"], GOOD_DESCENT_PRIMES)
            if desc["surviving_count"] == 0:
                closed_by_sqrt3 += 1
                continue

            # Globally unobstructed pair! Build lattices for non-conjugate sign=+1 representatives
            sa, sb = map(int, desc["sqrt3_generator"])
            seen_conj = set()
            class_searches = []
            for cls in desc["surviving_classes"]:
                if cls["sign"] != 1:
                    continue
                k, sbs = cls["unit_exponent"], cls["varpi_sign"]
                pair_key = min((k, sbs), ((5 - k) % 6, -sbs))
                if pair_key in seen_conj:
                    continue
                seen_conj.add(pair_key)
                g = mul3(mul3(pow3(EPS, k), DYADIC_RAMIFIED), (sa, sbs * sb))
                t_lat = perf_counter()
                bases, det_M = build_im_lattices(g, trow["kfac"])
                min_vec_norm_sq = min(b1[0] * b1[0] + b1[1] * b1[1] for b1, _ in bases)
                # Ensure lattice bound covers at least several multiples of shortest vector
                eff_bound = max(args.lattice_bound, 4 * integer_nthroot(min_vec_norm_sq, 2)[0])
                search_res = run_cpp_lattice_search(args.exe, eff_bound, g, P, trow["K"], trow["kfac"], bases)
                dt = perf_counter() - t_lat
                print(
                    f"  Searched H={srow['H']} x ({trow['m']},{trow['n']}) class=({k},{sbs:+d}): "
                    f"{len(bases)} lattices (det={det_M}), B={eff_bound:,}, "
                    f"visited={search_res['visited_vectors']:,}, surv={search_res['cpp_modular_survivors']}, "
                    f"exact={len(search_res['exact_solutions'])} ({dt:.2f}s)",
                    flush=True,
                )
                for sol in search_res["exact_solutions"]:
                    d0 = int(srow["denominator"])
                    u0, v0 = map(int, srow["numerators"])
                    G = trow["G"]
                    c_rat = Fraction(G * sol["c"], sol["z"])
                    s_rat = Fraction(G * sol["s"], sol["z"])
                    cert = certify_candidate(
                        (Fraction(trow["F"]), Fraction(trow["A"]), Fraction(trow["B"]), c_rat),
                        (s_rat * Fraction(u0, d0), s_rat * Fraction(v0, d0)),
                    )
                    print("!!! VERIFIED FIVE-TERM COUNTEREXAMPLE FOUND !!!", cert, flush=True)
                    five_term_hits.append(list(map(str, cert)))
                class_searches.append({
                    "unit_exponent": k,
                    "varpi_sign": sbs,
                    "conjugate_partner": [(5 - k) % 6, -sbs],
                    "lattice_count": len(bases),
                    "lattice_determinant": str(det_M),
                    "min_basis_norm_sq": str(min_vec_norm_sq),
                    "uv_bound": eff_bound,
                    **search_res,
                })

            unobstructed_records.append({
                "seed": srow,
                "target": {k_name: (str(v_val) if k_name in ("K", "F", "A", "B", "G") else v_val)
                           for k_name, v_val in trow.items()},
                "surviving_total_classes": desc["surviving_count"],
                "non_conjugate_searches": class_searches,
            })

    report = {
        "controls": ctrl,
        "r_bound": args.r_bound,
        "n_bound": args.n_bound,
        "prime_p_seed_count": len(seeds),
        "pythagorean_k_count": len(targets),
        "pairs_tested": len(seeds) * len(targets),
        "everywhere_locally_soluble_pairs": local_total,
        "closed_all_heights_by_Z_sqrt3": closed_by_sqrt3,
        "globally_unobstructed_pairs": len(unobstructed_records),
        "default_uv_bound": args.lattice_bound,
        "five_term_counterexamples": five_term_hits,
        "unobstructed_joins": unobstructed_records,
    }
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(
        f"COMPLETE in {perf_counter()-t0:.1f}s: tested={len(seeds)*len(targets):,}, "
        f"local={local_total}, Z[sqrt(3)]-closed={closed_by_sqrt3}, "
        f"unobstructed={len(unobstructed_records)}, counterexamples={len(five_term_hits)}",
        flush=True,
    )


if __name__ == "__main__":
    main()
