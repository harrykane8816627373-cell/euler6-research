#!/usr/bin/env python3
"""Exact necessary sixth-power lifting conditions in the Eisenstein integers."""

import argparse
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import gcd, prod

from sympy import primerange, sqrt_mod

from verify_k3_exact import candidates, checked_factorization, normalized_pairs
from verify_primitive_rows import equations, lift_system, satisfies


ONE = (1, 0)
UNITS = ((1, 0), (-1, 0), (0, 1), (0, -1), (-1, -1), (1, 1))
EXTRA_PRIMES = (5, 11, 17, 19)
EDGES = tuple(combinations(range(4), 2))


def norm(value):
    a, b = value
    return a*a - a*b + b*b


def conjugate(value):
    a, b = value
    return a-b, -b


def multiply(left, right):
    a, b = left
    c, d = right
    return a*c - b*d, a*d + b*c - b*d


def reduce_pair(value, modulus):
    return tuple(coefficient % modulus for coefficient in value)


def power(value, exponent, modulus=None):
    result = ONE
    while exponent:
        if exponent % 2:
            result = multiply(result, value)
            if modulus:
                result = reduce_pair(result, modulus)
        value = multiply(value, value)
        if modulus:
            value = reduce_pair(value, modulus)
        exponent //= 2
    return result


@cache
def split_factor(p):
    root = (-1 + int(sqrt_mod(-3, p))) * pow(2, -1, p) % p
    left, right = (p, 0), (-root, 1)
    while right != (0, 0):
        denominator = norm(right)
        numerator = multiply(left, conjugate(right))
        quotient = tuple((2*n + denominator) // (2*denominator) for n in numerator)
        multiple = multiply(quotient, right)
        left, right = right, (left[0] - multiple[0], left[1] - multiple[1])
    assert norm(left) == p and (left[0] + left[1]*root) % p == 0
    return left, root


@cache
def unit_power_sets(modulus):
    units = [t for t in range(modulus) if gcd(t, modulus) == 1]
    unit_sixths = {pow(t, 6, modulus) for t in units}
    ring_sixths = {
        power(value, 6, modulus)
        for value in product(range(modulus), repeat=2)
        if gcd(norm(value), modulus) == 1
    }
    squares = {t*t % modulus for t in range(modulus)}
    return unit_sixths, ring_sixths, squares


@cache
def residue_tables(modulus):
    unit_sixths, ring_sixths, squares = unit_power_sets(modulus)
    lifts = {}
    for coefficients in product(squares, repeat=2):
        if gcd(norm(coefficients), modulus) != 1:
            continue
        # These are the possible (K mod m, L0 mod m) for this square pair.
        for sixth in ring_sixths:
            seed = reduce_pair(multiply(coefficients, sixth), modulus)
            for t in unit_sixths:
                lifts.setdefault(seed, set()).add(sum(coefficients) * t % modulus)
    return lifts


def evaluate(value, root, p):
    return (value[0] + value[1]*root) % p


@cache
def prime_power_sets(p):
    rational_sixths = {pow(t, 6, p) for t in range(p)}
    ring_sixths = {power(value, 6, p) for value in product(range(p), repeat=2) if any(value)}
    squares = {t*t % p for t in range(p)}
    return rational_sixths, ring_sixths, squares


def good_prime_test(linear, seed, p):
    rational_sixths, ring_sixths, squares = prime_power_sets(p)
    linear_values = {linear * t % p for t in rational_sixths}
    for sixth in ring_sixths:
        a, b = reduce_pair(multiply(seed, sixth), p)
        if a in squares and b in squares and (a+b) % p in linear_values:
            return True
    return False


def split_linear_test(seed, p):
    _, root = split_factor(p)
    other = -1-root
    f = evaluate(seed, root, p) * pow((root-1) % p, -1, p) % p
    g = evaluate(seed, other, p) * pow((other-1) % p, -1, p) % p
    return pow(f, (p-1)//2, p) == 1 and pow(f, (p-1)//6, p) == pow(g, (p-1)//6, p)


def inert_linear_test(seed, p):
    # seed / (omega-1) = seed*(omega^2-1)/3.
    a, b = multiply(seed, (-2, -1))
    inverse = pow(3, -1, p)
    order = p*p-1
    return power((a*inverse % p, b*inverse % p), order//gcd(order, 6), p) == ONE


def quadratic_factor_test(seed, linear, p, root):
    opposite = evaluate(conjugate(seed), root, p)
    required = -root * linear % p
    return (
        pow(opposite, (p-1)//6, p) == pow(required, (p-1)//6, p)
        and pow(linear * pow((1-root) % p, -1, p) % p, (p-1)//2, p) == 1
    )


def lifting_classes(factors, *, use_support_primes=True):
    """Yield (linear factor class, oriented prime support, Eisenstein seed)."""
    if 3 in factors or any(p % 4 == 3 for p in factors) or factors.get(2, 0) > 1:
        return
    D = prod(p**e for p, e in factors.items())
    if D == 2:
        yield 2, (), (1, 1)
        return
    split = [(p, e) for p, e in sorted(factors.items()) if p % 3 == 1]
    inert = [p for p in factors if p % 3 == 2]
    for placement in product((0, 1, -1), repeat=len(split)):
        quadratic = [
            (p, e, direction) for (p, e), direction in zip(split, placement) if direction
        ]
        # For unequal coprime positive coordinates, B is never a square.
        if not any(e % 2 for _, e, _ in quadratic):
            continue
        linear = D
        seed = ONE
        for p, e, direction in quadratic:
            factor, _ = split_factor(p)
            if direction == -1:
                factor = conjugate(factor)
            seed = multiply(seed, power(factor, e))
            linear //= p**e
        for unit in UNITS:
            value = multiply(unit, seed)
            if any(
                linear % m not in residue_tables(m).get(reduce_pair(value, m), ())
                for m in (16, 27, 7)
            ):
                continue
            if use_support_primes:
                if any(not inert_linear_test(value, p) for p in inert):
                    continue
                if any(not split_linear_test(value, p) for (p, _), d in zip(split, placement) if not d):
                    continue
                if any(
                    not quadratic_factor_test(
                        value, linear, p, split_factor(p)[1] if d == 1 else (-1-split_factor(p)[1]) % p
                    )
                    for p, _, d in quadratic
                ):
                    continue
            yield linear, tuple((p, d) for p, _, d in quadratic), value


def sixth_free_factors(value):
    return {p: e % 6 for p, e in checked_factorization(value).items() if e % 6}


def normalized_difference_factors(F, A):
    factors = Counter()
    for value in (F-A, F+A, F*F+F*A+A*A, F*F-F*A+A*A):
        factors.update(checked_factorization(value))
    return {p: e % 6 for p, e in factors.items() if e % 6}


def first_extra_obstruction(factors, linear, seed):
    return next(
        (p for p in EXTRA_PRIMES if p not in factors and not good_prime_test(linear, seed, p)),
        None,
    )


def relative_signature(linear, seed, p, root):
    inverse = pow(linear % p, -1, p)
    values = [evaluate(seed, w, p) * inverse % p for w in (root, -1-root)]
    if not all(values):
        return None
    return tuple(pow(value, (p-1)//6, p) for value in values)


def certify_joint_mod19():
    p, root = 19, 7
    squares = {x*x % p for x in range(p)}
    slopes = {t: relative_signature(1+t, (1, t), p, root) for t in squares}
    assert slopes == {
        0: (1, 1), 1: (7, 7), 4: (8, 7), 5: (7, 8), 6: (11, 12),
        7: (1, 11), 9: (8, 12), 11: (11, 1), 16: (12, 11), 17: (12, 8),
    }
    assert relative_signature(1, (0, 1), p, root) == slopes[0]
    zeros = [xs for xs in product(squares, repeat=4) if any(xs) and sum(x**3 for x in xs) % p == 0]
    assert {sum(x != 0 for x in xs) for xs in zeros} == {3}
    allowed_patterns = {
        tuple(relative_signature(xs[i]+xs[j], (xs[i], xs[j]), p, root) for i, j in EDGES)
        for xs in zeros
    }
    bases = (2, 4, 8, 38)
    R = sum(x**6 for x in bases)
    assert R % p == 0 and R % p**2 != 0
    pairs = [(bases[i], bases[j]) for i, j in EDGES]
    pair_sums = [u**6 + v**6 for u, v in pairs]
    for i, j in ((0, 5), (1, 4), (2, 3)):
        assert pair_sums[i] + pair_sums[j] == R
        assert pow(pair_sums[i]*pair_sums[j], 9, p) == p-1
        assert pow(pair_sums[i], 6, p) == pow(pair_sums[j], 6, p) == 1
    pattern = [relative_signature(u*u+v*v, (u*u, v*v), p, root) for u, v in pairs]
    assert tuple(pattern) in allowed_patterns
    v, u = pairs[0]
    assert u**6 + v**6 == pair_sums[0]
    pattern[0] = relative_signature(u*u+v*v, (u*u, v*v), p, root)
    assert tuple(pattern) not in allowed_patterns
    assert pattern[:2] == [slopes[5], slopes[16]] and pattern[3] == slopes[4]
    assert 5 * 4 % p != 16
    print("Verified the mod-19 slope table and a joint incompatibility with unchanged pair sums.")


def verify_separation_from_quadratic_system():
    witnesses = ((5042, 2521), (451865, 90373))
    for D, beta in witnesses:
        assert next(lifting_classes(sixth_free_factors(D)), None) is None
        _, primes, matrix, extra = lift_system(D)
        rows, targets = equations(matrix, extra)
        assert satisfies(rows, targets, [int(beta % p == 0) for p in primes])
        for modulus, prime in ((16, 2), (27, 3)):
            assert any(
                (u % prime or v % prime) and (u**6 + v**6 - D) % modulus == 0
                for u, v in product(range(modulus), repeat=2)
            )
        for p in set(primerange(5, 421)) | set(checked_factorization(D)):
            sixths = {pow(t, 6, p) for t in range(p)}
            assert any((r or D % p) and (D-r) % p in sixths for r in sixths)
    print("Verified everywhere local witnesses with nontrivial quadratic classes: 5042, 451865.")


def verify_actual_lifts():
    witnesses = [1 + 8**6, 164634913, 2]
    witnesses.extend(
        r**6 + s**6
        for r in range(1, 65)
        for s in range(1, r)
        if gcd(r, s) == 1
    )
    assert (44**6 + 117**6) == 164634913 * 5**6
    for D in witnesses:
        factors = sixth_free_factors(D)
        assert any(
            first_extra_obstruction(factors, L, seed) is None for L, _, seed in lifting_classes(factors)
        ), D
    # At 5 the rational representation uses a denominator. The test must
    # permit the zero linear residue instead of requiring a unit sixth power.
    assert (44*44 + 117*117) % 5 == 0
    assert 164634913 % 5 != 0
    print(f"Passed {len(witnesses)} actual representations, including a nonintegral rational representation.")


def verify_k3_rays():
    counts = Counter()
    examples = {}
    extra_certificates = {}
    for F, A, sign in normalized_pairs(100_000):
        if candidates(F, A, sign) is None:
            continue
        assert A % 7 == 0
        factors = normalized_difference_factors(F, A)
        counts["initial"] += 1
        if next(lifting_classes(factors, use_support_primes=False), None) is None:
            stage = "small_moduli"
        else:
            lifts = list(lifting_classes(factors))
            if not lifts:
                stage = "support_primes"
            else:
                stage = "extra_primes"
                obstructions = [first_extra_obstruction(factors, L, seed) for L, _, seed in lifts]
                assert all(obstructions), (F, A, lifts, obstructions)
                extra_certificates[F, A] = sorted(obstructions)
        counts[stage] += 1
        examples.setdefault(stage, (F, A))
    assert counts == Counter(initial=347, small_moduli=163, support_primes=180, extra_primes=4)
    assert extra_certificates == {
        (9001, 1225): [11, 11], (14545, 6769): [5, 5], (46297, 38521): [19, 19],
        (95285, 5803): [5, 5, 17, 17],
    }
    print(f"B2 rays through F=100000: {dict(counts)}")
    print(f"First example at each stage: {examples}")
    print(f"Last four rays and prime obstructions on their individual classes: {extra_certificates}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("D", nargs="*", type=int)
    parser.add_argument("--k3-rays", action="store_true")
    args = parser.parse_args()
    if any(D <= 0 for D in args.D):
        parser.error("D must be positive")
    if args.D:
        for D in args.D:
            factors = sixth_free_factors(D)
            classes = [
                (linear, support, seed)
                for linear, support, seed in lifting_classes(factors)
                if first_extra_obstruction(factors, linear, seed) is None
            ]
            print(f"D={D}: {classes}")
    elif not args.k3_rays:
        verify_actual_lifts()
        verify_separation_from_quadratic_system()
        certify_joint_mod19()
    if args.k3_rays:
        verify_k3_rays()


if __name__ == "__main__":
    main()
