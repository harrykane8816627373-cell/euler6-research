#!/usr/bin/env python3
"""Certificates and an exact integral-local sieve for four sixth powers."""

import argparse
from itertools import combinations, combinations_with_replacement
from math import gcd, prod

import sympy as sp


EDGES = tuple(combinations(range(4), 2))
MATCHINGS = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))
TRIANGLE = (0, 2, 2, 2)
STAR = (1, 1, 1, 3)


def valuation(n, p):
    exponent = 0
    while n % p == 0:
        n //= p
        exponent += 1
    return exponent


def integral_local_obstructions(residual, all_even=False):
    """Return the primes obstructing four nonzero integral local coordinates."""
    if residual <= 0:
        raise ValueError("R must be positive")
    failures = []
    for p, modulus in ((2, 8), (3, 9), (7, 7)):
        scale = valuation(residual, p) // 6
        normalized = residual // p**(6 * scale)
        if normalized % modulus not in (1, 2, 3, 4) or (p == 2 and all_even and scale == 0):
            failures.append(p)
    if residual % 13 not in (0, 1, 2, 3, 4, 9, 10, 11, 12):
        failures.append(13)
    if valuation(residual, 31) % 6:
        failures.append(31)
    return failures


def pair_obstructions(f, a):
    """Sieve a chosen odd a and f using a primitive integral-local completion."""
    if not (0 < a < f and a % 2 and gcd(f, 42) == 1):
        raise ValueError("require 0 < a < f, a odd and gcd(f, 42) = 1")
    failures = integral_local_obstructions(f**6 - a**6, all_even=True)
    return sorted(set(failures) | ({31} if gcd(f, a) % 31 == 0 else set()))


def sumset(values, count, p):
    reached = {0}
    for _ in range(count):
        reached = {(a + b) % p for a in reached for b in values}
    return reached


def verify_complete_local_table():
    misses = {}
    for p in sp.primerange(5, 421):
        units = {pow(t, 6, p) for t in range(1, p)}
        rest = sumset(units | {0}, 3, p)
        reached = {(a + b) % p for a in rest for b in units}
        if len(reached) != p:
            misses[p] = set(range(p)) - reached
    assert misses == {7: {0, 5, 6}, 13: {5, 6, 7, 8}, 31: {0}}
    assert {pow(t, 6, 8) for t in range(1, 8, 2)} == {1}
    assert {pow(t, 6, 27) for t in range(27) if t % 3} == {1, 10, 19}
    assert (421 + 1 - 6) ** 2 > 400 * 421
    assert (439 + 1 - 18) ** 2 > 400 * 439
    print("Integral local table verified exactly for all small primes.")


def marked_degrees(xs, p):
    degrees = [0] * 4
    for i, j in EDGES:
        sign = pow((xs[i] + xs[j]) % p, (p - 1) // 2, p)
        assert sign in (1, p - 1)
        if sign == p - 1:
            degrees[i] += 1
            degrees[j] += 1
    return tuple(sorted(degrees))


def verify_shapes_and_identity():
    misses3, misses4 = [], []
    for p in sp.primerange(5, 439):
        if p % 4 != 3:
            continue
        units = {pow(t, 6, p) for t in range(1, p)}
        if 0 not in sumset(units, 3, p):
            misses3.append(p)
        if 0 not in sumset(units, 4, p):
            misses4.append(p)
    assert misses3 == [7, 31, 67, 79, 139, 223]
    assert misses4 == [7, 19, 31, 43]
    for p, expected in [(67, {TRIANGLE: 22}), (79, {STAR: 26})]:
        units = sorted({pow(t, 6, p) for t in range(1, p)})
        counts = {}
        for xs in combinations_with_replacement(units, 4):
            if sum(xs) % p == 0:
                shape = marked_degrees(xs, p)
                counts[shape] = counts.get(shape, 0) + 1
        assert counts == expected

    xs = sp.symbols("x1:5")
    e1, e2, e3, e4 = [
        sum(prod(group) for group in combinations(xs, degree)) for degree in range(1, 5)
    ]
    product_of_pair_sums = prod(xs[i] + xs[j] for i, j in EDGES)
    assert sp.expand(product_of_pair_sums - e1 * e2 * e3 + e3**2 + e1**2 * e4) == 0

    bs = (42, 84, 126, 168)
    residual = sum(b**6 for b in bs)
    for p, expected in [(3, TRIANGLE), (163, STAR)]:
        assert valuation(residual, p) % 6
        m = min(valuation(b, p) for b in bs)
        xs = [(b // p**m)**6 % p for b in bs]
        assert marked_degrees(xs, p) == expected
        for (i, j), (k, l) in MATCHINGS:
            assert (xs[i] + xs[j] + xs[k] + xs[l]) % p == 0
            assert pow((xs[i] + xs[j]) * (xs[k] + xs[l]) % p, (p - 1) // 2, p) == p - 1
    print("Complementary signs, the symmetric identity, and the exceptional shapes verified.")


def verify_factor_triggers_and_examples():
    for f in range(3, 70, 2):
        if f % 3 == 0:
            continue
        for a in range(1, f, 2):
            if gcd(f, a) != 1:
                continue
            eps2 = 1 if (f - a) % 4 == 0 else -1
            eps3 = 1 if (f - a) % 3 == 0 else -1
            qplus, qminus = f*f + f*a + a*a, f*f - f*a + a*a
            factors = sp.factorint(f**6 - a**6)
            active = {p for p, exponent in factors.items() if p % 12 == 7 and exponent % 2}
            if a % 3 == 0:
                assert active
                target = qplus if eps2 == 1 else qminus
                assert any(target % p == 0 for p in active)
            elif eps2 != eps3:
                assert any(qplus % p == 0 for p in active)
                assert any(qminus % p == 0 for p in active)

    f, a = 372675286840447, 1
    moduli = (2**9, 3**8, 7**7, 31**2)
    assert tuple(f % m for m in moduli) == (127, 487, 152617, 32)
    assert all(pow(f, 6, m) == (1 + 4 * 42**6) % m for m in moduli[:3])
    assert valuation(f**6 - a**6, 31) == 1
    assert pair_obstructions(f, a) == [31]

    f, a = 4673425, 49
    inert_free_factors = {2: 6, 3: 6, 601: 1, 13: 1, 179749: 1, 7280376743617: 1, 21840672235201: 1}
    assert prod(p**e for p, e in inert_free_factors.items()) == f**6 - a**6
    assert all(sp.isprime(p) and (p % 4 != 3 or e % 6 == 0) for p, e in inert_free_factors.items())
    assert pair_obstructions(f, a) == []
    print("Factor triggers and both fixed (f,a) examples verified.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pair", nargs="*", type=int, metavar="F A")
    args = parser.parse_args()
    if not args.pair:
        verify_complete_local_table()
        verify_shapes_and_identity()
        verify_factor_triggers_and_examples()
        return
    if len(args.pair) != 2:
        parser.error("supply exactly two integers F A")
    f, a = args.pair
    try:
        failures = pair_obstructions(f, a)
    except ValueError as error:
        parser.error(str(error))
    print(f"f={f}, a={a}, R={f**6 - a**6}")
    print(f"Obstructing primes: {failures}" if failures else "All primitive integral-local conditions pass.")


if __name__ == "__main__":
    main()
