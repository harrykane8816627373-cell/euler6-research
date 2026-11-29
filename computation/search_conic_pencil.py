#!/usr/bin/env python3
"""Search a residual-conic pencil via exact arithmetic on two elliptic curves."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, lcm
from typing import NamedTuple


class Seed(NamedTuple):
    f: int
    a: int
    u: int
    v: int
    y: Fraction
    z: Fraction


def square_root(value):
    if value <= 0:
        return None
    value = Fraction(value)
    numerator = isqrt(value.numerator)
    denominator = isqrt(value.denominator)
    if (numerator**2, denominator**2) == (value.numerator, value.denominator):
        return Fraction(numerator, denominator)
    return None


def add_points(coefficients, p, q):
    """Add on y^2 = x^3 + a2*x^2 + a4*x + a6, with None at infinity."""
    if p is None or q is None:
        return q if p is None else p
    a2, a4, _ = coefficients
    x, y = p
    z, w = q
    if x == z:
        if y == -w:
            return None
        slope = (3*x*x + 2*a2*x + a4) / (2*y)
    else:
        slope = (w - y) / (z - x)
    result_x = slope*slope - a2 - x - z
    return result_x, slope*(x - result_x) - y


def multiples(coefficients, point, count):
    r = None
    a2, a4, a6 = coefficients
    for index in range(1, count + 1):
        r = add_points(coefficients, r, point)
        if r is not None:
            x, y = r
            assert y*y == x**3 + a2*x*x + a4*x + a6
            yield index, r


def integer_cube_seeds(bound):
    sixths = [a**6 for a in range(bound + 1)]
    cubes = [a**3 for a in range(bound**2 + 1)]
    sums = defaultdict(list)
    for y in range(1, len(cubes)):
        for z in range(y, len(cubes)):
            total = cubes[y] + cubes[z]
            if total >= sixths[bound]:
                break
            sums[total].append((y, z))
    for f in range(2, bound + 1):
        for a, u, v in combinations_with_replacement(range(1, f), 3):
            residual = sixths[f] - sixths[a] - sixths[u] - sixths[v]
            if residual not in sums or gcd(f, a, u, v) > 1:
                continue
            fixed_terms = {(a, u, v), (u, a, v), (v, a, u)}
            for fixed, left, right in sorted(fixed_terms):
                for y, z in sums[residual]:
                    yield Seed(f, fixed, left, right, Fraction(y), Fraction(z))


def cube_multiples(seed, count):
    """Vary the sum of the two cube bases, keeping their sum of cubes fixed."""
    y, z = seed.y, seed.z
    D = y**3 + z**3
    point = 12*D/(y + z), 36*D*(y - z)/(y + z)
    for _, (x, w) in multiples((0, 0, -432*D**2), point, count):
        if x == 0:
            continue
        r, s = sorted(((36*D + w)/(6*x), (36*D - w)/(6*x)))
        if r > 0:
            assert r**3 + s**3 == D
            yield seed._replace(y=r, z=s)


def pencil(seed):
    A = seed.f**2 - seed.a**2
    B = seed.y + seed.z
    N = seed.u**6 + seed.v**6
    alpha = A/B
    gamma = (A**3 - B**3/4 - N)/(3*B)
    assert A > 0 and B > 0 and N > 0
    coefficients = -alpha*A, alpha*gamma, 0
    base_point = alpha*seed.f**2, alpha*seed.f*(seed.y - B/2)
    return A, B, alpha, coefficients, base_point


def lift_point(fixed_terms, A, B, alpha, point):
    x, w = point
    f = square_root(x/alpha)
    if f is None:
        return 0, None
    a = square_root(f*f - A)
    if a is None:
        return 1, None
    offset = w/(alpha*f)
    r = square_root(B/2 + offset)
    s = square_root(B/2 - offset)
    if r is None or s is None:
        return 2 + int(r is not None or s is not None), None
    rational = (a, r, s, *fixed_terms, f)
    denominator = lcm(*(value.denominator for value in rational))
    integers = tuple(int(value*denominator) for value in rational)
    divisor = gcd(*integers)
    primitive = tuple(value//divisor for value in integers)
    if min(primitive) <= 0 or sum(value**6 for value in primitive[:-1]) != primitive[-1]**6:
        raise ArithmeticError("the lifted point did not satisfy the original equation")
    return 4, primitive


@lru_cache
def local_tables(modulus):
    sums, differences = defaultdict(set), defaultdict(set)
    powers = {(x*x % modulus, x**6 % modulus) for x in range(modulus)}
    for (a, c), (b, d) in product(powers, repeat=2):
        sums[(a+b) % modulus].add((c+d) % modulus)
        differences[(a-b) % modulus].add((c-d) % modulus)
    return sums, differences


def local_rejections(A, B, N):
    for prime, modulus in ((2, 16), (3, 27), (7, 49)):
        if B.denominator % prime == 0:
            if prime != 2 and valuation(B.denominator, prime) % 2:
                yield prime
            continue
        # Any denominator of f or a would force v_p(A)+v_p(3) >= 4.
        if A % prime**(4 - int(prime == 3)) == 0:
            continue
        Bmod = B.numerator*pow(B.denominator, -1, modulus) % modulus
        sums, differences = local_tables(modulus)
        if not any((N+term) % modulus in differences[A % modulus] for term in sums[Bmod]):
            yield prime


def valuation(value, prime):
    exponent = 0
    while value % prime == 0:
        value //= prime
        exponent += 1
    return exponent


@lru_cache
def square_residues(modulus):
    return {x*x % modulus for x in range(modulus)}


def deep_local_rejections(A, B, N):
    for p, exponent in ((2, 12), (3, 8), (7, 6)):
        vB = valuation(B.numerator, p) - valuation(B.denominator, p)
        if p != 2 and vB % 2:
            yield p
            continue
        square_sum_denominator = max(0, -(vB//2))
        difference_denominator = (valuation(A, p) + int(p == 3) + 6*square_sum_denominator)//4
        scale = p**max(square_sum_denominator, difference_denominator)
        modulus = p**exponent
        a = A*scale**2 % modulus
        b_scaled = B*scale**2
        b = b_scaled.numerator*pow(b_scaled.denominator, -1, modulus) % modulus
        fixed_sum = N*scale**6 % modulus
        squares = square_residues(modulus)
        rhs = {(fixed_sum+y**3+(b-y)**3) % modulus for y in squares if (b-y) % modulus in squares}
        if not any((x**3-(x-a)**3) % modulus in rhs for x in squares if (x-a) % modulus in squares):
            yield p


def search(bound, cube_count, pencil_count, *, skip_coarse_rejected):
    counts = Counter()
    seen = set()
    for initial in integer_cube_seeds(bound):
        counts["integral cube seeds"] += 1
        for seed in cube_multiples(initial, cube_count):
            A, B, alpha, curve, point = pencil(seed)
            key = seed.f, seed.a, seed.u, seed.v, B
            if key in seen:
                continue
            seen.add(key)
            counts["seed and fibre pairs"] += 1
            N = seed.u**6 + seed.v**6
            rejected = tuple(local_rejections(A, B, N))
            counts["local rejection " + str(rejected)] += 1
            if not rejected:
                deep = tuple(deep_local_rejections(A, B, N))
                counts["deep local rejection " + str(deep)] += 1
            if skip_coarse_rejected and rejected:
                continue
            if curve[1] == 0 or curve[0]**2 == 4*curve[1]:
                counts["singular elliptic models"] += 1
                continue
            for _, point_on_curve in multiples(curve, point, pencil_count):
                counts["affine elliptic multiples"] += 1
                lifted, result = lift_point((seed.u, seed.v), A, B, alpha, point_on_curve)
                counts[f"{lifted} required square roots"] += 1
                if result:
                    print("Verified primitive counterexample candidate:", result)
                    return counts
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bound", type=int, default=40)
    parser.add_argument("--cube-multiples", type=int, default=4)
    parser.add_argument("--pencil-multiples", type=int, default=4)
    parser.add_argument("--skip-coarse-rejected", action="store_true")
    args = parser.parse_args()
    if min(args.bound, args.cube_multiples, args.pencil_multiples) < 1:
        parser.error("all bounds must be positive")
    print(dict(sorted(search(args.bound, args.cube_multiples, args.pencil_multiples,
                             skip_coarse_rejected=args.skip_coarse_rejected).items())))


if __name__ == "__main__":
    main()
