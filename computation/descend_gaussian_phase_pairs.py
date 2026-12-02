#!/usr/bin/env python3
"""Projective local descent and CRT construction for fixed Gaussian phase/left pairs."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import islice, product
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from sympy import nthroot_mod, primerange, sqrt_mod

from generate_joint_norm_frontier import (
    DATA, PROBES, combine_signature, gaussian_norm_classes, gaussian_parameters,
    independent_left, signature, sixth_scale,
)
from search_elliptic_quadruples import add_mod, certify_candidate, modular_indices, pencil, reduce
from sieve_gaussian_ratio_lattices import integer_signature, split_unit, unit_class
from verify_eisenstein_lifts import norm as eisenstein_norm
from verify_joint_norm_cubic_seeds import (
    gaussian_multiply, gaussian_norm, gaussian_power, gaussian_sixths, gaussian_squared_images,
)


def quartic(x, y):
    return x**4-x*x*y*y+y**4


def gaussian_power_mod(z, exponent, p):
    result = (1, 0)
    while exponent:
        if exponent & 1:
            result = tuple(c % p for c in gaussian_multiply(result, z))
        z = tuple(c % p for c in gaussian_multiply(z, z))
        exponent >>= 1
    return result


@cache
def scalar_classes(p):
    representatives = {}
    for n in range(1, p):
        representatives.setdefault(unit_class(n, p), n)
        if len(representatives) == gcd(p-1, 6):
            break
    return representatives


@cache
def projective_profiles(p):
    """One primitive (X,Y) per Gaussian phase and quartic unit class or root."""
    profiles = defaultdict(dict)
    scalars = scalar_classes(p)
    d = len(scalars)
    directions = [(1, 0), *((x, 1) for x in range(p))]
    if p % 4 == 3:
        exponent = (p*p-1)//6
        powers = {u: pow(u, d*(p+1)//6, p) for u in scalars}
        for x, y in directions:
            a, b = gaussian_power_mod((x, y), exponent, p)
            value = quartic(x, y) % p
            assert value
            q = unit_class(value, p)
            for u, scale in scalars.items():
                t = powers[u]
                phase = a*t % p, b*t % p
                profiles[phase].setdefault(q*pow(u, 4, p) % p, (scale*x % p, scale*y % p))
    else:
        j = int(sqrt_mod(-1, p))
        for x, y in directions:
            a = unit_class(x+j*y, p)
            b = unit_class(x-j*y, p)
            q = unit_class(quartic(x, y), p)
            for u, scale in scalars.items():
                a_phases = (a*u % p,) if a else (0, *scalars)
                b_phases = (b*u % p,) if b else (0, *scalars)
                for phase in product(a_phases, b_phases):
                    profiles[phase].setdefault(q*pow(u, 4, p) % p, (scale*x % p, scale*y % p))
    return profiles


def phase_profile(g, p):
    if p % 4 == 3:
        phase = gaussian_power_mod(g, (p*p-1)//6, p)
    else:
        j = int(sqrt_mod(-1, p))
        phase = unit_class(g[0]+j*g[1], p), unit_class(g[0]-j*g[1], p)
    return projective_profiles(p).get(phase, {})


@cache
def ramified_profile(g, p):
    modulus = 16 if p == 2 else 27
    result = {}
    for z in sorted(gaussian_sixths(modulus)):
        x, y = (c % modulus for c in gaussian_multiply(g, z))
        if x % p or y % p:
            result.setdefault(unit_class(quartic(x, y), p), (x, y))
    return result


def profile(g, p):
    if p >= 5:
        return phase_profile(g, p)
    modulus = 16 if p == 2 else 27
    return ramified_profile(tuple(c % modulus for c in g), p)


def allowed_classes(profile_at_p, linear, p):
    if 0 in profile_at_p:
        return None
    return {combine_signature(linear, (0, q), p) for q in profile_at_p}


def local_witness(g, K, p):
    """Pick one integral chart with the required class, including cancellation."""
    L = gaussian_norm(g)
    linear = integer_signature(L, p)
    target = integer_signature(K, p)
    base = 8 if p == 2 else 9 if p == 3 else p
    e = (target[0]-linear[0]) % 6
    q = target[1]*pow(linear[1], -1, base) % base
    candidates = profile(g, p)
    if e == 0 and q in candidates:
        x, y = candidates[q]
        modulus = 16 if p == 2 else 27 if p == 3 else p
    elif 0 in candidates:
        x, y = candidates[0]
        e = e or 6
        wanted = p**e*scalar_classes(p)[q]
        derivative = (4*x**3-2*x*y*y) % p
        inverse = pow(derivative, -1, p)
        modulus = p
        for _ in range(e):
            correction = ((wanted-quartic(x, y))//modulus)*inverse % p
            x += modulus*correction
            modulus *= p
    else:
        return None
    assert x % p or y % p
    assert integer_signature(quartic(x, y) % modulus, p) == (e % 6, q)
    return x, y, modulus


def coprime_part(n, other):
    """Strip every factor of n supported on other, without factoring either."""
    while (common := gcd(n, other)) != 1:
        n //= common
    return n


def gaussian_preimage(g, x, y, p, modulus):
    """Recover gamma in the same chart, so its CRT yields an exact Gaussian power."""
    if p < 5:
        for z in product(range(modulus), repeat=2):
            w = gaussian_multiply(g, gaussian_power(z, 6))
            if tuple(c % modulus for c in w) == (x, y):
                return z
    elif p % 4 == 1:
        j = int(sqrt_mod(-1, modulus))
        roots = []
        for sign in (j, -j):
            target = (x+sign*y) % modulus
            factor = (g[0]+sign*g[1]) % modulus
            ratio = target*pow(factor, -1, modulus) % modulus if target else 0
            roots.append(int(nthroot_mod(ratio, 6, modulus)))
        return (roots[0]+roots[1])*pow(2, -1, modulus) % modulus, (
            (roots[0]-roots[1])*pow(2*j, -1, modulus) % modulus)
    else:
        for i in range(p+1):
            a, b = (1, 0) if i == p else (i, 1)
            c, d = gaussian_multiply(g, gaussian_power_mod((a, b), 6, p))
            if (x*d-y*c) % p:
                continue
            ratio = x*pow(c, -1, p) % p if c % p else y*pow(d, -1, p) % p
            root = nthroot_mod(ratio, 6, p)
            if root is not None:
                return int(root)*a % p, int(root)*b % p
    raise ArithmeticError("missing Gaussian sixth preimage")


def primitive_crt_pair(u, v, modulus):
    u = u or modulus
    outside = coprime_part(u, modulus)
    v += modulus*((1-v)*pow(modulus, -1, outside) % outside)
    v = v or modulus*outside
    assert gcd(u, v) == 1
    return u, v


def crt_parameter(g, K, primes):
    """Construct both an independent eta and an exact right sixth pair by CRT."""
    rows = []
    u, v, a, b, modulus = 0, 0, 0, 0, 1
    for p in primes:
        witness = local_witness(g, K, p)
        if witness is None:
            return None
        x, y, m = witness
        h, k = gaussian_preimage(g, x, y, p, m)
        assert tuple(c % m for c in gaussian_multiply(g, gaussian_power((h, k), 6))) == (x % m, y % m)
        inv = pow(modulus, -1, m)
        u += modulus*((x*x-u)*inv % m)
        v += modulus*((y*y-v)*inv % m)
        a += modulus*((h-a)*inv % m)
        b += modulus*((k-b)*inv % m)
        modulus *= m
        rows.append([p, m, x, y])
    u, v = primitive_crt_pair(u, v, modulus)
    gamma = primitive_crt_pair(a, b, modulus)
    x, y = gaussian_multiply(g, gaussian_power(gamma, 6))
    assert x and y
    right = x**6+y**6
    L = gaussian_norm(g)
    Q = eisenstein_norm((u, v))
    if modulus % 2 == 0 and coprime_part(L, modulus) == 1:
        assert gcd(x, y) == 1
    assert all((u-r*r) % m == (v-s*s) % m == (x-r) % m == (y-s) % m == 0 for _, m, r, s in rows)
    assert all(integer_signature(L*Q, p) == integer_signature(K, p) for p in primes)
    assert all(integer_signature(right, p) == integer_signature(K, p) for p in primes)
    scale = sixth_scale(K, L*Q)
    right_scale = sixth_scale(K, right)
    return {"eta": [str(u), str(v)], "norm": str(Q), "rows": rows,
            "combined_modulus": str(modulus), "exact_scale": str(scale) if scale else None,
            "gamma": list(map(str, gamma)), "right_pair": [str(abs(x)), str(abs(y))],
            "right_gcd": str(gcd(x, y)), "right_exact_scale": str(right_scale) if right_scale else None}


@cache
def trial_prime_batches(bound):
    primes = iter(map(int, primerange(2, bound+1)))
    batches = []
    while group := tuple(islice(primes, 256)):
        batches.append((prod(group), group))
    return batches


def detected_factors(K, bound):
    for squarefree, primes in trial_prime_batches(bound):
        common = gcd(K, squarefree)
        if common != 1:
            for p in primes:
                if common % p == 0:
                    yield p, split_unit(K, p)[0]


def cancellation_phases(g, p):
    """Required and allowed projective characters at a split quartic prime."""
    j = int(sqrt_mod(-1, p))
    a, b = g
    wanted = unit_class((a+j*b)*pow(a-j*b, -1, p), p)
    classes = {unit_class((x+j)*pow(x-j, -1, p), p)
               for x in map(int, nthroot_mod(p-1, 6, p, all_roots=True)) if (x*x+1) % p}
    return wanted, classes


def support_audit(g, K, bound):
    L = gaussian_norm(g)
    factors = list(detected_factors(K, bound))
    failures = []
    for p, valuation in factors:
        if p <= 3 or valuation % 6 == 0:
            continue
        if p % 4 == 3:
            failures.append({"p": p, "valuation": valuation, "condition": "no_primitive_right_sum"})
        elif L % p != 0 and p % 12 == 5:
            failures.append({"p": p, "valuation": valuation, "condition": "forced_gaussian_support"})
        elif L % p != 0:
            wanted, classes = cancellation_phases(g, p)
            if wanted not in classes:
                failures.append({"p": p, "valuation": valuation, "condition": "quartic_root_character",
                                 "required": wanted, "allowed": sorted(classes)})
    return {"trial_bound": bound, "factors": factors, "obstructions": failures}


def block_audit(g, K, coordinates, identifier):
    """Detect forbidden quartic support even when the relevant primes are unknown."""
    if identifier[0] != "elliptic":
        return None
    f, a, r, s = identifier[1:5]
    F, A, R, S = coordinates
    num, den = f*f-a*a, r*r+s*s
    common = gcd(num, den)
    M, N = num//common, den//common
    first_divisor = gcd(F-A, M)
    minus, plus = (F-A)//first_divisor, (F+A)//(M//first_divisor)
    H = minus*plus
    assert N*H == R*R+S*S and M*H == F*F-A*A
    last, remainder = divmod(K, H)
    assert not remainder
    L = gaussian_norm(g)
    rows = []
    for name, block in zip(("F-A", "F+A", "quartic"), (minus, plus, last)):
        clean = coprime_part(block, 6*L*(K//block))
        rows.append({"block": name, "bits": block.bit_length(), "isolated_bits": clean.bit_length(),
                     "isolated_mod_12": clean % 12})
    return {"pencil_mu": [M, N], "blocks": rows,
            "obstruction": any(row["isolated_mod_12"] != 1 for row in rows)}


def reduced_order(curve, p):
    mu, k2, lam, x, y = (reduce(value, p) for value in (curve.mu, curve.k**2, curve.lam, *curve.point))
    if not mu*k2*(k2+1) % p:
        raise ValueError(f"the pencil has an exceptional reduction at {p}")
    a2, a4 = (2*k2+1) % p, k2*(k2+1) % p
    point = current = (x, y)
    for order in range(2, p+3+2*isqrt(p)):
        current = add_mod(current, point, a2, a4, p)
        if current is None:
            return order
    raise ArithmeticError("no finite-field point order within the Hasse bound")


def phase_index_certificate(seed, g, primes):
    """Check a complete common period in the odd-multiple pencil chart."""
    curve = pencil(*seed)
    L = gaussian_norm(g)
    orders = [reduced_order(curve, p) for p in primes]
    period = lcm(2, *orders)
    keep = set(range(1, period, 2))
    initial = len(keep)
    steps = []
    for p, order in zip(primes, orders):
        allowed = allowed_classes(profile(g, p), integer_signature(L, p), p)
        if allowed is None:
            continue
        units = [v for v in range(1, p) if (0, unit_class(v, p)) in allowed]
        keep = modular_indices(curve, keep, [(p, set(units))]) if keep else set()
        steps.append({"p": p, "order": order, "allowed_units": units, "remaining": len(keep)})
    return {"seed": seed, "gaussian": g, "period": period, "initial_odd_classes": initial,
            "steps": steps, "surviving_classes": sorted(keep)}


def controls():
    phases = ((1, 0), (1, 1), (3, 2), (6, 1), (12, 7), (19, 2))
    primes = (2, 3, 5, 7, 11, 13, 17, 19, 29, 31, 37, 43, 61, 109)
    comparisons = 0
    for p, g in product(primes, phases):
        L = gaussian_norm(g)
        reading = profile(g, p)
        modulus = 16 if p == 2 else 27 if p == 3 else p
        brute = {unit_class(eisenstein_norm(z), p) for z in gaussian_squared_images(g, p, modulus)}
        assert set(reading) == brute
        assert allowed_classes(reading, integer_signature(L, p), p) == gaussian_norm_classes(g, L, p)
        comparisons += 1
    denominator_cases = []
    for x, y, q, g, D in ((117, 44, 5, (1, 0), 164634913),
                          (861642, 1, 13, (861642, 1), 84781490394051150240543196105)):
        K = x**6+y**6
        assert K == D*q**6
        sample = crt_parameter(g, D, primes)
        assert sample is not None
        x1, y1, m = local_witness(g, D, q)
        assert x1 % q or y1 % q
        denominator_cases.append({"pair": [f"{x}/{q}", f"{y}/{q}"], "D": str(D),
                                  "gaussian": g, "crt": sample, "denominator_chart": [m, x1, y1]})
    # Force a positive reduced valuation class in the split cancellation chart.
    g = (861642, 1)
    x, y, m = local_witness(g, 13*gaussian_norm(g), 13)
    assert m == 13**2 and integer_signature(quartic(x, y), 13) == (1, 1)
    cancelled = 0
    for p, g in product((13, 37, 61, 73, 97, 109), phases):
        if gaussian_norm(g) % p != 0:
            wanted, allowed = cancellation_phases(g, p)
            assert (wanted in allowed) == (0 in profile(g, p))
            cancelled += 1
    periodic = phase_index_certificate((78919, 26124, 13776, 75978), (28, 1), (19, 43, 61))
    assert periodic["period"] == 360 and not periodic["surviving_classes"]
    return {"exhaustive_comparisons": comparisons, "denominator_cases": denominator_cases,
            "positive_valuation_chart": [13, m, x, y], "cancellation_comparisons": cancelled,
            "crossed_pencil": periodic}


def initial_pairs(left_rows, gaussian_bound, support_bound):
    pairs = []
    counts = Counter()
    for g, factors, source in gaussian_parameters(left_rows, gaussian_bound, support_bound):
        counts["gaussian_phases"] += 1
        compatible = [(key, K, identifier) for key, _, K, identifier in left_rows
                      if all(split_unit(K, p)[0] % 6 == e for p, e in factors)]
        if not compatible:
            continue
        counts["with_linear_support"] += 1
        L = prod(p**e for p, e in factors)
        for i, p in enumerate(PROBES):
            allowed = allowed_classes(profile(g, p), integer_signature(L, p), p)
            if allowed is not None:
                compatible = [(key, K, identifier) for key, K, identifier in compatible if key[i] in allowed]
            if not compatible:
                break
        if compatible:
            counts["gaussian_phases_after_old_primes"] += 1
        pairs.extend((g, L, factors, source, K, identifier) for _, K, identifier in compatible)
    return pairs, counts


def run(args):
    checks = controls()
    left_rows = [(signature(K), coordinates, K, identifier) for coordinates, K, identifier
                 in independent_left(args.left, args.archive_count, args.left_input)]
    pairs, counts = initial_pairs(left_rows, args.gaussian, args.support_primes)
    base = {"left_rows": len(left_rows), **counts, "initial_pairs": len(pairs)}
    eliminated = []
    steps = []
    last_prime = None
    for p in (int(p) for p in primerange(5, args.prime_bound+1) if p not in PROBES):
        if not pairs:
            break
        last_prime = p
        kept = []
        for row in pairs:
            g, L, factors, source, K, identifier = row
            required = integer_signature(K, p)
            allowed = allowed_classes(profile(g, p), integer_signature(L, p), p)
            if allowed is None or required in allowed:
                kept.append(row)
            else:
                eliminated.append({"gaussian": g, "sources": factors, "source": source, "left": identifier,
                                   "p": p, "required": required, "allowed": sorted(allowed)})
        if len(kept) != len(pairs):
            steps.append({"p": p, "removed": len(pairs)-len(kept), "remaining": len(kept)})
        pairs = kept
    coordinates_by_id = {identifier: coordinates for _, coordinates, _, identifier in left_rows}
    support_checks = []
    survivors = []
    for g, _, factors, source, K, identifier in pairs:
        row = {"gaussian": g, "sources": factors, "source": source, "left": identifier}
        support = support_audit(g, K, args.trial_bound)
        blocks = block_audit(g, K, coordinates_by_id[identifier], identifier)
        support_checks.append({**row, "trial": support, "blocks": blocks})
        if not (support["obstructions"] or blocks and blocks["obstruction"]):
            survivors.append(row)
    examples = []
    for g, _, factors, _, K, identifier in pairs[:args.examples]:
        crt_primes = sorted(set(PROBES) | {p for p, _ in factors})
        sample = crt_parameter(g, K, crt_primes)
        assert sample is not None
        example = {"gaussian": g, "left": identifier, "primes": crt_primes, "crt": sample}
        if sample["right_exact_scale"]:
            scale = Fraction(sample["right_exact_scale"])
            right = tuple(scale*int(value) for value in sample["right_pair"])
            example["integer_counterexample"] = certify_candidate(coordinates_by_id[identifier], right)
        examples.append(example)
    parameters = {key: value for key, value in vars(args).items() if key != "output"}
    return {"parameters": parameters, "counts": base, "controls": checks,
            "last_new_prime": last_prime, "steps": steps, "eliminated": eliminated,
            "support_checks": support_checks, "survivors": survivors, "examples": examples}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left", type=int, default=100)
    parser.add_argument("--left-input", type=Path)
    parser.add_argument("--archive-count", type=int, default=9)
    parser.add_argument("--gaussian", type=int, default=67)
    parser.add_argument("--support-primes", type=int, default=211)
    parser.add_argument("--prime-bound", type=int, default=1009)
    parser.add_argument("--trial-bound", type=int, default=2000000)
    parser.add_argument("--examples", type=int, default=2)
    parser.add_argument("--output", type=Path, default=DATA/"gaussian_phase_pair_audit.json")
    args = parser.parse_args()
    result = run(args)
    args.output.write_text(json.dumps(result, indent=2, default=str)+"\n", encoding="utf-8")
    print(json.dumps({"counts": result["counts"], "steps": result["steps"],
                      "survivors": len(result["survivors"])}, indent=2))


if __name__ == "__main__":
    main()
