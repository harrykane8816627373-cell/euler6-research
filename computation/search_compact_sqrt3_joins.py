#!/usr/bin/env python3
"""Multi-prime Z[sqrt(3)] descent and C++17 lattice search for compact M = (u0^6 + v0^6)/d^6 joins."""

import argparse
import json
import subprocess
import sys
from fractions import Fraction
from itertools import product
from math import gcd, prod
from pathlib import Path
from time import perf_counter

from sympy import factorint, integer_nthroot, primerange

from certify_sqrt3_weighted_joins import (
    DYADIC_RAMIFIED,
    EPS,
    certified_prime,
    mul3,
    mul3_mod,
    pass_good_prime,
    pass_k_prime,
    pass_mod27,
    pow3,
    pow3_mod,
    sqrt3_split,
)
from construct_triangle_square_norm_seeds import materialize
from construct_unobstructed_sqrt3_joins import (
    CPP_SIEVE_PRIMES,
    FAST_PRIMES,
    GOOD_DESCENT_PRIMES,
    PLACES_SMALL,
    build_im_lattices,
    generate_pythagorean_pool,
)
from search_elliptic_quadruples import certify_candidate
from sieve_gaussian_ratio_lattices import integer_signature
from weighted_sixth_local_join import allowed_scales

DATA = Path(__file__).with_name("data")


def pass_shared_prime_re_zero(g, k_red, q):
    """For shared prime q with v_q(M) = 2*v_q(K), c = q*c1 gives q | Re(g*beta^6) and Im/k_red in (F_q^*)^3."""
    cubes_q = {pow(x, 3, q) for x in range(1, q)}
    kr = k_red % q
    target_im = {(kr * c3) % q for c3 in cubes_q}
    for u, v in [(1, v) for v in range(q)] + [(0, 1)]:
        re, im = mul3_mod(g, pow3_mod((u, v), 6, q), q)
        if re == 0 and im in target_im:
            return True
    return False


def sieve_sqrt3_multiprime_join(M, m_odd_factors, K, k_factors, good_primes=()):
    """Audit all Z[sqrt(3)] classes for c^6 + M*s^6 = 3*K^2*z^6 where every p | M/2 satisfies p == 1 mod 12.

    Supports both gcd(M, K) == 1 and shared primes q | gcd(M, K) with v_q(M) == 2*v_q(K)
    (after factoring out q^{2*v_q(K)} via q | c).
    """
    assert M == 2 * prod(p**e for p, e in m_odd_factors.items())
    assert K == prod(q**e for q, e in k_factors.items())
    assert all(p % 12 == 1 and 1 <= e < 6 and certified_prime(p) for p, e in m_odd_factors.items())
    assert all(1 <= e <= 2 and certified_prime(q) for q, e in k_factors.items())

    shared_primes = sorted(set(m_odd_factors) & set(k_factors))
    m_red_fac = dict(m_odd_factors)
    k_red_fac = dict(k_factors)
    for q in shared_primes:
        em, ek = m_odd_factors[q], k_factors[q]
        if em != 2 * ek:
            raise ValueError(f"Unsupported shared valuation at q={q}: v_q(M)={em}, v_q(K)={ek}")
        del m_red_fac[q]
        del k_red_fac[q]

    M_red = 2 * prod(p**e for p, e in m_red_fac.items())
    K_red = prod(q**e for q, e in k_red_fac.items())
    assert gcd(6 * M_red, K_red) == 1

    splits = [(p, e, sqrt3_split(p)) for p, e in sorted(m_red_fac.items())]
    k_red_primes = sorted(k_red_fac)
    bad_primes = set(m_odd_factors) | set(k_factors)

    survivors = []
    obstruction_counts = {}
    total_sign_reduced = 6 * (2 ** len(splits))

    # Note: for c^6 + M*s^6 = 3*K^2*z^6, negating g merely negates (c, z), which leaves all
    # cubic/6th-power residue tests invariant; we audit all sign=+1 classes (sign=-1 is identical).
    for k in range(6):
        ek = pow3(EPS, k)
        base0 = mul3(ek, DYADIC_RAMIFIED)
        for signs in product((1, -1), repeat=len(splits)):
            g = base0
            for (p, e, (sa, sb)), sg in zip(splits, signs):
                g = mul3(g, pow3((sa, sg * sb), e))
            assert g[0] * g[0] - 3 * g[1] * g[1] == -M_red

            stage = None
            if not pass_mod27(g, M_red, K_red):
                stage = "mod_27"
            if stage is None:
                for q in k_red_primes:
                    if not pass_k_prime(g, q):
                        stage = f"k_prime_{q}"
                        break
            if stage is None:
                for q in shared_primes:
                    if not pass_shared_prime_re_zero(g, K_red, q):
                        stage = f"shared_prime_{q}"
                        break
            if stage is None:
                for (p, e, (sa, sb)), sg in zip(splits, signs):
                    s3_vp = (-sg * sa * pow(sb, -1, p)) % p
                    assert (sa + sg * sb * s3_vp) % p == 0
                    if pow((-s3_vp * (K_red % p)) % p, (p - 1) // 3, p) != 1:
                        stage = f"varpi_ratio_{p}"
                        break
                    s3_conj = (sg * sa * pow(sb, -1, p)) % p
                    g_conj = (g[0] + g[1] * s3_conj) % p
                    if pow((g_conj * pow(2, -1, p)) % p, (p - 1) // 3, p) != 1:
                        stage = f"conj_varpi_real_{p}"
                        break
                    if pow((g_conj * pow(2 * s3_conj * (K_red % p), -1, p)) % p, (p - 1) // 3, p) != 1:
                        stage = f"conj_varpi_imag_{p}"
                        break
            if stage is None:
                for l in good_primes:
                    if l in bad_primes:
                        continue
                    if not pass_good_prime(g, K_red, l):
                        stage = f"good_prime_{l}"
                        break

            if stage is None:
                survivors.append({"unit_exponent": k, "varpi_signs": list(signs), "g": g})
            else:
                obstruction_counts[stage] = obstruction_counts.get(stage, 0) + 1

    return {
        "M_red": M_red,
        "K_red": K_red,
        "shared_primes": shared_primes,
        "total_sign_reduced_classes": total_sign_reduced,
        "surviving_sign_reduced_count": len(survivors),
        "survivors": survivors,
        "obstruction_counts": obstruction_counts,
    }


def run_cpp_multiprime_search(exe, bound, g, M_red, m_odd_factors, K_red, k_factors, bases, shared_primes=()):
    """Run compiled C++17 OpenMP lattice searcher and verify every survivor in arbitrary precision."""
    bad = set(m_odd_factors) | set(k_factors)
    sieve_primes = [p for p in CPP_SIEVE_PRIMES if p not in bad][:14]
    lines = [f"{bound} {len(sieve_primes)}"]
    for p in sieve_primes:
        lines.append(f"{p} {g[0] % p} {g[1] % p} {K_red % p}")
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
    # For each shared prime q with e = v_q(K) in {1, 2} and v_q(M) = 2*e:
    # c = q*c1 gives q^{6-2e}*c1^6 + M_red*s^6 = 3*K_red^2*z^6, so X = Re(g*beta^6) = q^{3-e}*c1^3.
    c_scale = prod(q for q in shared_primes)
    x_scale = prod(q ** (3 - k_factors[q]) for q in shared_primes)
    k_scale = prod(q ** k_factors[q] for q in shared_primes)
    for line in proc.stdout.splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "STATS":
            visited, parity_ok, cand_count = map(int, parts[1:4])
        elif parts[0] == "CAND":
            u, v = int(parts[2]), int(parts[3])
            X, Y = mul3(g, pow3((u, v), 6))
            if Y % K_red != 0 or X % x_scale != 0:
                continue
            c1, ok_c = integer_nthroot(abs(X) // x_scale, 3)
            z, ok_z = integer_nthroot(abs(Y // K_red), 3)
            if ok_c and ok_z and c1 > 0 and z > 0:
                c = c1 * c_scale
                s = abs(u * u - 3 * v * v)
                M_full = M_red * (k_scale * k_scale)
                K_full = K_red * k_scale
                assert c**6 + M_full * s**6 == 3 * K_full * K_full * z**6
                exact_solutions.append({"u": u, "v": v, "c": int(c), "s": int(s), "z": int(z)})
    return {
        "visited_vectors": visited,
        "parity_mod3_vectors": parity_ok,
        "cpp_modular_survivors": cand_count,
        "exact_solutions": exact_solutions,
    }


def positive_control_multiprime(exe):
    """End-to-end positive control with 3 distinct 1-mod-12 primes in M/2, s=11>1, and denominator z=100141>1."""
    c0, s0, z0, K0 = 496577, 11, 100141, 85
    m_odd_fac = {61: 1, 13297: 1, 2388732387712637804389: 1}
    M0 = 2 * prod(p**e for p, e in m_odd_fac.items())
    k_fac = {5: 1, 17: 1}
    assert c0**6 + M0 * s0**6 == 3 * K0 * K0 * z0**6
    desc = sieve_sqrt3_multiprime_join(M0, m_odd_fac, K0, k_fac, tuple(primerange(5, 100)))
    assert desc["surviving_sign_reduced_count"] >= 2

    found = []
    for cls in desc["survivors"]:
        g = cls["g"]
        bases, det_M = build_im_lattices(g, k_fac)
        assert det_M == 17 and len(bases) == 6
        out = run_cpp_multiprime_search(exe, 200, g, M0, m_odd_fac, K0, k_fac, bases)
        found.extend(out["exact_solutions"])

    assert any(sol["c"] == c0 and sol["s"] == s0 and sol["z"] == z0 for sol in found), found
    return {
        "c": c0,
        "s": s0,
        "z": z0,
        "K": K0,
        "M": str(M0),
        "M_odd_factors": {str(p): e for p, e in sorted(m_odd_fac.items())},
        "surviving_sign_reduced_classes": desc["surviving_sign_reduced_count"],
        "recovered_solutions": found,
    }


def collect_compact_seeds(v0_bound, r_bound):
    """Collect compact all-(1 mod 12) seeds M = (u0^6 + v0^6)/d^6 across integral & rational-denominator pools."""
    seeds = {}

    def add_seed(u0, v0, d, fac_odd, pool_name):
        u0, v0 = sorted((abs(u0), abs(v0)))
        if u0 == 0 or gcd(u0, v0) != 1 or gcd(42, u0 * v0) != 1 or (u0 % 2 == 0) or (v0 % 2 == 0):
            return
        if len(fac_odd) > 4 or any(p % 12 != 1 or e >= 6 for p, e in fac_odd.items()):
            return
        M = (u0**6 + v0**6) // (d**6)
        assert (u0**6 + v0**6) % (d**6) == 0
        assert M == 2 * prod(p**e for p, e in fac_odd.items())
        if M not in seeds:
            seeds[M] = {"u0": u0, "v0": v0, "d": d, "M": M, "fac": fac_odd, "pool": pool_name}

    # Pool 1: Integral seeds d = 1, 1 <= u0 < v0 <= v0_bound
    for v0 in range(1, v0_bound + 1, 2):
        if v0 % 3 == 0 or v0 % 7 == 0:
            continue
        for u0 in range(1, v0, 2):
            if u0 % 3 == 0 or u0 % 7 == 0 or gcd(u0, v0) != 1:
                continue
            U = (u0 * u0 + v0 * v0) // 2
            facU = factorint(U)
            if any(p % 12 != 1 or e >= 6 for p, e in facU.items()):
                continue
            V = u0**4 - u0 * u0 * v0 * v0 + v0**4
            facV = factorint(V)
            fm = dict(facU)
            for p, e in facV.items():
                fm[p] = fm.get(p, 0) + e
            if len(fm) <= 4 and all(e < 6 for e in fm.values()):
                add_seed(u0, v0, 1, fm, "integral_d1")

    # Pool 2: Rational denominators d in {5, 13, 17} with small all-(1 mod 12) Gaussian cofactor w
    for r0, s0, w_lim in ((2, 1, 25), (3, 2, 10), (4, 1, 10)):
        d = r0 * r0 + s0 * s0
        base = (1 + 1j) * ((r0 + 1j * s0) ** 6)
        bx, by = int(round(base.real)), int(round(base.imag))
        for a in range(1, w_lim + 1):
            for b in range(-w_lim, w_lim + 1):
                W = a * a + b * b
                if W % 2 == 0 or gcd(a, b) != 1:
                    continue
                facW = factorint(W)
                if any(p % 12 != 1 or e >= 6 for p, e in facW.items()):
                    continue
                u0 = abs(bx * a - by * b)
                v0 = abs(bx * b + by * a)
                if gcd(u0, v0) != 1 or gcd(42, u0 * v0) != 1:
                    continue
                V = u0**4 - u0 * u0 * v0 * v0 + v0**4
                facV = factorint(V)
                fm = dict(facW)
                for p, e in facV.items():
                    fm[p] = fm.get(p, 0) + e
                if len(fm) <= 4 and all(e < 6 for e in fm.values()):
                    add_seed(u0, v0, d, fm, f"rat_d{d}")

    # Pool 3: Gaussian square-norm seeds materialize(r, s, 1) (both composite and prime M/2) for r <= r_bound
    for r in range(2, r_bound + 1):
        for s in range(1, r):
            if gcd(r, s) != 1:
                continue
            row = materialize(r, s, 1)
            if not row:
                continue
            M = int(row["M"])
            if M in seeds:
                continue
            fac = factorint(M // 2)
            if len(fac) <= 4 and all(p % 12 == 1 and e < 6 for p, e in fac.items()):
                u0, v0 = map(int, row["numerators"])
                d = int(row["denominator"])
                add_seed(u0, v0, d, fac, f"materialize_r{r_bound}")

    return sorted(seeds.values(), key=lambda x: x["M"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True, help="Compiled search_sqrt3_join_lattices binary")
    parser.add_argument("--v0-bound", type=int, default=600)
    parser.add_argument("--r-bound", type=int, default=26)
    parser.add_argument("--n-bound", type=int, default=30000)
    parser.add_argument("--lattice-bound", type=int, default=1_000_000_000_000)
    parser.add_argument("--out", type=Path, default=DATA / "compact_sqrt3_joins.json")
    args = parser.parse_args()

    sys.set_int_max_str_digits(0)
    t0 = perf_counter()

    ctrl = positive_control_multiprime(args.exe)
    print(f"Multi-prime C++ positive control PASSED: recovered {len(ctrl['recovered_solutions'])} solutions (exact c={ctrl['c']}, s={ctrl['s']}, z={ctrl['z']})", flush=True)

    seeds = collect_compact_seeds(args.v0_bound, args.r_bound)
    targets = generate_pythagorean_pool(args.n_bound)
    print(f"Collected {len(seeds)} compact all-(1 mod 12) seeds and {len(targets)} Pythagorean K's (n<={args.n_bound}) in {perf_counter()-t0:.1f}s", flush=True)

    t_fast = [(row, 3 * row["K"] ** 2, tuple(integer_signature(3 * row["K"] ** 2, p) for p in FAST_PRIMES)) for row in targets]

    local_total = 0
    closed_total = 0
    shared_prime_closed = 0
    unobstructed_records = []
    five_term_hits = []

    for srow in seeds:
        M = srow["M"]
        msigs_fast = tuple(integer_signature(M, p) for p in FAST_PRIMES)
        m_primes = set(srow["fac"].keys())
        for trow, R, rsigs_fast in t_fast:
            if not all(allowed_scales(p, rsig, msig) for p, rsig, msig in zip(FAST_PRIMES, rsigs_fast, msigs_fast)):
                continue
            if not all(allowed_scales(p, integer_signature(R, p), integer_signature(M, p)) for p in PLACES_SMALL):
                continue
            extra = (set(trow["kfac"].keys()) | m_primes) - set(PLACES_SMALL)
            if not all(allowed_scales(p, integer_signature(R, p), integer_signature(M, p)) for p in extra):
                continue
            local_total += 1
            desc = sieve_sqrt3_multiprime_join(M, srow["fac"], trow["K"], trow["kfac"], GOOD_DESCENT_PRIMES)
            if desc["surviving_sign_reduced_count"] == 0:
                closed_total += 1
                if desc["shared_primes"]:
                    shared_prime_closed += 1
                    print(
                        f"  Closed shared-prime pair ({srow['u0']},{srow['v0']})/{srow['d']} x ({trow['m']},{trow['n']}) "
                        f"shared={desc['shared_primes']} obstructions={desc['obstruction_counts']}",
                        flush=True,
                    )
                continue

            # Globally unobstructed pair! Search ALL surviving sign=+1 classes up to args.lattice_bound!
            k_red_fac = {q: e for q, e in trow["kfac"].items() if q not in desc["shared_primes"]}
            class_searches = []
            for cls in desc["survivors"]:
                g = cls["g"]
                t_lat = perf_counter()
                bases, det_M = build_im_lattices(g, k_red_fac)
                min_vec_norm_sq = min(b1[0] * b1[0] + b1[1] * b1[1] for b1, _ in bases)
                eff_bound = max(args.lattice_bound, 4 * integer_nthroot(min_vec_norm_sq, 2)[0])
                search_res = run_cpp_multiprime_search(
                    args.exe,
                    eff_bound,
                    g,
                    desc["M_red"],
                    srow["fac"],
                    desc["K_red"],
                    trow["kfac"],
                    bases,
                    desc["shared_primes"],
                )
                dt = perf_counter() - t_lat
                print(
                    f"  Searched [{srow['pool']}] ({srow['u0']},{srow['v0']})/{srow['d']} x ({trow['m']},{trow['n']}) "
                    f"class=(k={cls['unit_exponent']}, signs={cls['varpi_signs']}): "
                    f"{len(bases)} lattices (det={det_M}), B={eff_bound:,}, "
                    f"visited={search_res['visited_vectors']:,}, surv={search_res['cpp_modular_survivors']}, "
                    f"exact={len(search_res['exact_solutions'])} ({dt:.2f}s)",
                    flush=True,
                )
                for sol in search_res["exact_solutions"]:
                    G = trow["G"]
                    c_rat = Fraction(G * sol["c"], sol["z"])
                    s_rat = Fraction(G * sol["s"], sol["z"])
                    cert = certify_candidate(
                        (Fraction(trow["F"]), Fraction(trow["A"]), Fraction(trow["B"]), c_rat),
                        (s_rat * Fraction(srow["u0"], srow["d"]), s_rat * Fraction(srow["v0"], srow["d"])),
                    )
                    print("!!! VERIFIED FIVE-TERM COUNTEREXAMPLE FOUND !!!", cert, flush=True)
                    five_term_hits.append(list(map(str, cert)))
                class_searches.append({
                    "unit_exponent": cls["unit_exponent"],
                    "varpi_signs": cls["varpi_signs"],
                    "lattice_count": len(bases),
                    "lattice_determinant": str(det_M),
                    "min_basis_norm_sq": str(min_vec_norm_sq),
                    "uv_bound": eff_bound,
                    **search_res,
                })

            unobstructed_records.append({
                "seed": {
                    "pool": srow["pool"],
                    "u0": srow["u0"],
                    "v0": srow["v0"],
                    "d": srow["d"],
                    "M": str(M),
                    "M_odd_factors": {str(p): e for p, e in sorted(srow["fac"].items())},
                },
                "target": {
                    k_name: (str(v_val) if k_name in ("K", "F", "A", "B", "G") else v_val)
                    for k_name, v_val in trow.items()
                },
                "shared_primes": desc["shared_primes"],
                "total_sign_reduced_classes": desc["total_sign_reduced_classes"],
                "surviving_sign_reduced_classes": desc["surviving_sign_reduced_count"],
                "all_sign_reduced_class_searches": class_searches,
            })

    report = {
        "positive_control_multiprime": ctrl,
        "v0_bound": args.v0_bound,
        "r_bound": args.r_bound,
        "n_bound": args.n_bound,
        "compact_seed_count": len(seeds),
        "pythagorean_k_count": len(targets),
        "pairs_tested": len(seeds) * len(targets),
        "everywhere_locally_soluble_pairs": local_total,
        "closed_all_heights_by_Z_sqrt3": closed_total,
        "shared_prime_closed_count": shared_prime_closed,
        "globally_unobstructed_pairs": len(unobstructed_records),
        "default_uv_bound": args.lattice_bound,
        "five_term_counterexamples": five_term_hits,
        "unobstructed_joins": unobstructed_records,
    }
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(
        f"COMPLETE in {perf_counter()-t0:.1f}s: tested={len(seeds)*len(targets):,}, "
        f"local={local_total}, Z[sqrt(3)]-closed={closed_total} (shared_prime={shared_prime_closed}), "
        f"unobstructed={len(unobstructed_records)}, counterexamples={len(five_term_hits)}",
        flush=True,
    )


if __name__ == "__main__":
    main()
