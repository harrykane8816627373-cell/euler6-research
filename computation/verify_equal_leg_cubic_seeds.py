#!/usr/bin/env python3
"""Certify diagonal local fibers and signed/positive cubic seeds in the equal-leg chart."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, prod
from pathlib import Path
from zipfile import ZipFile

from sympy import factorint, integer_nthroot, isprime, primerange

from search_conic_pencil import add_points
from verify_k3_cubic_rank import cubic_image_dimensions


@cache
def factors(n):
    out = {int(p): int(e) for p, e in factorint(abs(n)).items()}
    assert all(p < 2**64 and isprime(p) for p in out)
    assert prod(p**e for p, e in out.items()) == abs(n)
    return out


def valuation_unit(n, prime):
    assert n
    e = 0
    while n % prime == 0:
        n //= prime
        e += 1
    return e, n


@cache
def sixths(prime):
    return {pow(x, 6, prime) for x in range(prime)}


def diagonal_local(coefficients, prime):
    """Exact Q_p decision, including nonintegral affine points."""
    return diagonal_local_from_units([valuation_unit(c, prime) for c in coefficients], prime)


def diagonal_local_from_units(v_u, prime):
    """Use coefficient valuations and units modulo p, 8 at 2 or 9 at 3."""
    residues = [v % 6 for v, _ in v_u]
    for level in sorted(set(residues)):
        group = [u for (v, u) in v_u if v % 6 == level]
        if len(group) < 2:
            continue
        if prime in (2, 3):
            modulus = 8 if prime == 2 else 9
            terms = [pow(prime, (r-level) % 6, modulus)*u % modulus for r, (_, u) in zip(residues, v_u)]
            for choices in product((0, 1), repeat=3):
                if not any(active and r == level for active, r in zip(choices, residues)):
                    continue
                if sum(t for t, active in zip(terms, choices) if active) % modulus == 0:
                    return True
        elif len(group) == 2:
            ratio = -group[0]*pow(group[1], -1, prime) % prime
            if pow(ratio, (prime-1)//gcd(6, prime-1), prime) == 1:
                return True
        elif prime >= 401:
            return True
        else:
            x, y, z = group
            powers = sixths(prime)
            right = {y*r % prime for r in powers}
            if any((-z-x*r) % prime in right for r in powers):
                return True
            if (-y*pow(x, -1, prime)) % prime in powers:
                return True
    return False


SMALL_PRIMES = tuple(map(int, primerange(2, 401)))


def local_check(coefficients, factorizations):
    assert prod(coefficients)
    bad = set().union(*factorizations)
    for prime in sorted(bad):
        if not diagonal_local(coefficients, prime):
            return prime
    return next((p for p in SMALL_PRIMES if p not in bad and not diagonal_local(coefficients, p)), None)


def local_equal_leg(height):
    count, kept = 0, []
    for v in range(2, height+1):
        for u in range(1, v):
            if gcd(u, v) != 1 or (u+v) % 2 == 0:
                continue
            m, n = v*v-u*u, 2*u*v
            for a, b in ((m, n), (n, m)):
                if not 0 < a < b or a % 84 or gcd(b, 42) != 1:
                    continue
                count += 1
                U, V, W = b*b+2*a*a, 2*b*b+a*a, b*b-a*a
                assert V == U+W and gcd(U, V) == 1
                coefficients = (U, V, -W)
                if local_check(coefficients, [factors(c) for c in coefficients]) is None:
                    kept.append({"a": a, "b": b, "hypotenuse": v*v+u*u, "U": U, "V": V, "W": W,
                                 "pyth": [u, v], "factorV": factors(V), "factorW": factors(W)})
    return count, kept


def cube_root(value):
    root, exact = integer_nthroot(abs(value.numerator), 3)
    d, exact_den = integer_nthroot(value.denominator, 3)
    return Fraction(root if value >= 0 else -root, d) if exact and exact_den else None


def square_at_three(value):
    if not value:
        return True
    e, num = valuation_unit(value.numerator, 3)
    f, den = valuation_unit(value.denominator, 3)
    return (e-f) % 2 == 0 and num % 3 == den % 3


def cubic_points(row, limit):
    U, V, W = (row[key] for key in "UVW")
    a = row["a"]
    B = U*V*W//2
    coefficients = (0, 0, B*B)
    P = Fraction(U*V), Fraction(-U*V*(U+V), 2)
    T = Fraction(0), Fraction(B)
    assert P[1]**2 == P[0]**3+B*B and add_points(coefficients, P, P)[0].denominator > 1
    assert add_points(coefficients, T, T) == (0, -B)

    R = add_points(coefficients, P, (0, -B))
    assert R == (-U*W, Fraction(-3*U*W*a*a, 2))
    twice = add_points(coefficients, R, R)
    formal = -twice[0]/twice[1]
    assert -W*formal and valuation_unit((-W*formal).numerator, 3)[0] - valuation_unit(
        (-W*formal).denominator, 3)[0] == 2*valuation_unit(a, 3)[0]
    e, num = valuation_unit((-W*formal).numerator, 3)
    f, den = valuation_unit((-W*formal).denominator, 3)
    assert (e-f) % 2 == 0 and num % 3 == den % 3
    assert cube_root(Fraction(U, W)) is None

    found, counts, Q = None, [], None
    for index in range(1, limit+1):
        Q = add_points(coefficients, P, Q)
        if index % 3 != 1:
            continue
        cube_u, cube_v = (B+Q[1])/(U*U*V), (B-Q[1])/(U*V*V)
        u, v = cube_root(cube_u), cube_root(cube_v)
        assert u is not None and v is not None and U*u**3+V*v**3 == W
        assert not (square_at_three(u) and square_at_three(v))
        if min(u, v) > 0:
            counts.append(index)
            if found is None:
                found = [index, str(u), str(v)]

    norm = U*V*W
    support = {p: e % 3 for val in (U, V, W) for p, e in factors(val).items() if e % 3}
    assert (norm//prod(p**e for p, e in support.items())) == prod(
        p**(3*(e//3)) for val in (U,V,W) for p,e in factors(val).items())
    image = cubic_image_dimensions(support)
    return {"a": row["a"], "b": row["b"], "signed_mordell_point": [int(t) for t in P],
            "positive_indices": counts, "first_positive_seed": found,
            "three_isogeny_image_upper_dimensions": image, "rank_upper": sum(image)-1,
            "formal_2R_v3": e-f, "entire_generated_subgroup_excluded": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=500)
    parser.add_argument("--multiples", type=int, default=25)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    count, rows = local_equal_leg(args.height)
    if args.archive:
        with ZipFile(args.archive) as archive:
            original = json.loads(archive.read("euler6_kq_joint_followup/equal_leg_local_500.json"))
        assert count == original["tested"] and json.loads(json.dumps(rows)) == original["certified"]
    cubics = [cubic_points(row, args.multiples) for row in rows]
    result = {"generator_height": args.height, "tested": count, "everywhere_local": rows,
              "signed_cubic_multiple_bound": args.multiples, "cubic_seeds": cubics,
              "rank_upper_histogram": dict(sorted(Counter(r["rank_upper"] for r in cubics).items()))}
    if args.json:
        args.json.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(f"{len(rows)} locally soluble fibers from {count}; "
          f"{sum(r['first_positive_seed'] is not None for r in cubics)} have an exact positive cubic seed.")


if __name__ == "__main__":
    main()
