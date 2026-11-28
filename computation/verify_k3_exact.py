#!/usr/bin/env python3
"""Independent exact verification of the k=3 bound, with no Selmer rejection."""

import argparse
from bisect import bisect_right
from collections import Counter
from math import gcd, prod

from sympy import factorint, isprime


STEP = 2**5 * 3**5
PRIMITIVE_INERT_FILTER = (7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83)


def valuation(value, prime):
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


def checked_factorization(value):
    factors = factorint(value)
    if not all(isprime(p) for p in factors) or prod(p**e for p, e in factors.items()) != value:
        raise ArithmeticError(f"Incomplete factorization of {value}")
    return factors


def normalized_pairs(limit):
    for F in range(5, limit + 1, 4):
        if gcd(F, 42) != 1:
            continue
        for A in range(F % STEP, F, STEP):
            if A > 0 and gcd(F, A) == 1:
                yield F, A, 1
        for A in range(-F % STEP, F, STEP):
            if A > 0 and gcd(F, A) == 1:
                yield F, A, -1


def candidates(F, A, sign):
    """Apply only proven integer valuations and small-prime residue tests."""
    S = F**6 - A**6
    step = 1
    for p, modulus in ((2, 8), (3, 9), (7, 7)):
        exponent = valuation(S, p)
        h = p ** (exponent // 6)
        if S // h**6 % modulus not in (1, 2):
            return None
        step *= h
    # Outside {2,3}, the cyclotomic factors are pairwise coprime.
    factors = (F - A, F + A, F*F + F*A + A*A, F*F - F*A + A*A)
    if any(n % p == 0 and n % p**6 != 0 for p in PRIMITIVE_INERT_FILTER for n in factors):
        return None
    for n in factors:
        if any(p > 3 and p % 4 == 3 and e % 6 for p, e in checked_factorization(n).items()):
            return None
    assert (F - sign*A) % STEP == 0
    return S, step


def verify_bound(limit):
    sixths = [n**6 for n in range(limit + 1)]
    integers_by_sixth = {value: n for n, value in enumerate(sixths) if n}
    coarse = 0
    rays, pairs = Counter(), Counter()
    hits = []
    first_b2 = None
    for F, A, sign in normalized_pairs(limit):
        coarse += 1
        candidate = candidates(F, A, sign)
        if candidate is None:
            continue
        S, step = candidate
        branch = "B2" if A % 7 == 0 else "B1"
        rays[branch] += 1
        if branch == "B2" and first_b2 is None:
            first_b2 = (F, A)
        for g in range(1, limit // F + 1):
            if gcd(g, 42) != 1 or any(p % 4 != 1 for p in checked_factorization(g)):
                continue
            f, a = g * F, g * A
            R = g**6 * S
            pairs[branch] += 1
            b_max = bisect_right(sixths, R // 2) - 1
            for b in range(step, b_max + 1, step):
                other = R - sixths[b]
                if other % 7 not in (0, 1) or other % 13 not in (0, 1, 12):
                    continue
                c = integers_by_sixth.get(other)
                if c is not None:
                    hits.append((a, b, c, f))
    print(f"f <= {limit}: {coarse} normalized pairs, rays={dict(rays)}, integral pairs={dict(pairs)}")
    print(f"First B2 ray surviving the necessary tests: {first_b2}")
    print(f"Solutions: {hits}")
    return coarse, rays, pairs, hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=100_000)
    args = parser.parse_args()
    if args.limit <= 0:
        parser.error("--limit must be positive")
    coarse, rays, pairs, hits = verify_bound(args.limit)
    if args.limit == 100_000:
        assert coarse == 168_672
        assert rays == Counter(B2=347)
        assert pairs == Counter(B2=375)
        assert not hits


if __name__ == "__main__":
    main()
