#!/usr/bin/env python3
"""Exact finite and symbolic certificates for the independent first round."""

from collections import Counter
from itertools import combinations, product
from math import gcd, lcm

import sympy as sp


def certify_divisibility_patterns():
    """Verify the elementary counts and excluded branches' CRT witnesses."""
    for p, modulus in ((2, 8), (3, 9), (7, 7)):
        for value in range(modulus):
            assert pow(value, 6, modulus) == int(value % p != 0)
        for k in range(2, 6):
            allowed = [
                (count, rhs)
                for count in range(k + 1)
                for rhs in range(2)
                if (count or rhs) and (count - rhs) % modulus == 0
            ]
            assert allowed == [(1, 1)]
        m = p**6
        roots = {r for r in range(m) if pow(r, 6, m) == 1}
        if p in (2, 3):
            assert roots == {r for r in range(m) if r % (p**5) in (1, p**5 - 1)}
        else:
            assert sorted(r % p for r in roots) == list(range(1, 7))

    moduli = (2**6, 3**6, 7**6)
    modulus = lcm(*moduli)
    for positions in ((0, 1, 0), (0, 1, 1), (0, 1, 2)):
        coordinates = [0, 0, 0]
        for position, local_modulus in zip(positions, moduli):
            m = modulus // local_modulus
            coordinates[position] += m * pow(m, -1, local_modulus)
        coordinates = [n % modulus or modulus for n in coordinates]
        f = modulus + 1
        assert max(coordinates) < f
        assert gcd(f, *coordinates) == 1
        assert (sum(n**6 for n in coordinates) - f**6) % modulus == 0
    print("Local residue classes and CRT witnesses: exact")


def add(left, right):
    return tuple((a + b) % 6 for a, b in zip(left, right))


def diagonal_subgroups(group):
    identity = frozenset({(0, 0)})
    known = {identity}
    pending = [identity]
    while pending:
        subgroup = pending.pop()
        for i, j in group - subgroup:
            enlarged = frozenset(add(h, (k * i, k * j)) for h in subgroup for k in range(6))
            if enlarged not in known:
                known.add(enlarged)
                pending.append(enlarged)
    return known


def certify_quotient_catalogue():
    group = set(product(range(6), repeat=2))
    weights = {(a, b) for a, b in group if min(a, b) > 0 and a + b <= 5}
    diagonal, mixed = Counter(), Counter()
    genus_two, mixed_genus_two = set(), set()
    for subgroup in diagonal_subgroups(group):
        invariant = {
            (a, b)
            for a, b in weights
            if all((a * i + b * j) % 6 == 0 for i, j in subgroup)
        }
        diagonal[len(invariant)] += 1
        if len(invariant) == 2:
            genus_two.add(subgroup)
        if any((j, i) not in subgroup for i, j in subgroup):
            continue
        for i, j in group:
            if (i, j) != min(add((i, j), h) for h in subgroup):
                continue
            sum_exponents = (i + j) % 6
            if (sum_exponents, sum_exponents) not in subgroup or add((i, j), (i, j)) not in subgroup:
                continue
            genus = sum(a < b or (a == b and a * sum_exponents % 6 == 3) for a, b in invariant)
            mixed[genus] += 1
            if genus == 2:
                mixed_genus_two.add((subgroup, (i, j)))
    assert diagonal == {0: 11, 1: 8, 2: 6, 4: 4, 10: 1}
    assert mixed == {0: 11, 1: 6, 2: 1, 4: 2}
    assert genus_two == {
        frozenset((k * i % 6, k * j % 6) for k in range(6))
        for i, j in ((0, 2), (2, 0), (2, 2), (1, 5), (1, 2), (2, 1))
    }
    assert mixed_genus_two == {(frozenset({(0, 0), (3, 3)}), (0, 3))}
    print("Quotients: 30 diagonal and 20 mixed Galois-stable subgroups")


def certify_symbolic_maps():
    u, v, t, w, a, b, d, x, s = sp.symbols("u v t w a b d x s")
    parameter = u**6 + v**6
    genus_two_maps = [
        (u, v**3, d, -1),
        (v / u, d / u**3, d, d),
        (u * v, u**6 - v**6, d**2, -4),
        (v / u**2, 1 + 2 * v**6 / u**6, 1, 4 * d),
    ]
    for t_value, w_value, constant, coefficient in genus_two_maps:
        equation = w_value**2 - constant - coefficient * t_value**6
        assert sp.cancel(equation.subs(d, parameter)) == 0
    t_value = u**2 + v**2
    w_value = 3 * t_value * u * v * (u**2 - v**2)
    assert sp.expand(w_value**2 - (t_value**3 - parameter) * (4 * parameter - t_value**3)) == 0
    X, Y = -3 * parameter / t_value, 9 * parameter * u * v / t_value
    assert sp.cancel(Y**2 - X**3 - 27 * parameter**2) == 0
    for sign in (-1, 1):
        quotient_x = sign * t / (1 + sign * t)**2
        cubic = 1 - 6 * quotient_x + 9 * quotient_x**2 - 2 * quotient_x**3
        assert sp.cancel(cubic - (1 + t**6) / (1 + sign * t)**6) == 0
    for X, Y, coefficient in ((b * t**2, b * w, a * b**2), (a / t**2, a * w / t**3, b * a**2)):
        assert sp.cancel((Y**2 - X**3 - coefficient).subs(w**2, a + b * t**6)) == 0

    X = 12 * parameter / (u**2 + v**2)
    Y = 36 * parameter * (u**2 - v**2) / (u**2 + v**2)
    c = -432 * parameter**2
    assert sp.cancel((X**3 + 4 * c) / (9 * X**2) + 4 * u**2 * v**2) == 0
    assert sp.cancel(Y * (X**3 - 8 * c) / (27 * X**3) - 4 * (u**6 - v**6)) == 0
    assert sp.expand((s**2 / 64 - (-x / 4)**3 - 27 * d**2).subs(s**2, 1728 * d**2 - x**3)) == 0

    h = (w + 1) / t**2
    X, Y = 2 + 2 * h, 2 * t * (h**2 - 1)
    numerator = sp.fraction(sp.cancel(Y**2 - X * (X - 3) * (X - 4)))[0]
    assert sp.rem(numerator, w**2 - t**4 + t**2 - 1, w) == 0
    A0 = u**2 + v**2
    B0 = u**4 - u**2 * v**2 + v**4
    assert sp.expand(parameter - A0 * B0) == 0
    assert sp.cancel(parameter * (v / u)**2 + parameter - B0 * (A0 / u)**2) == 0
    print("Genus-two maps, three-isogeny, and prescribed two-isogeny class: exact")


def certify_quartic_descent():
    for modulus in (8, 16):
        squares = {pow(value, 2, modulus) for value in range(modulus)}
        for u, v in product(range(modulus), repeat=2):
            dual_quartic = (-u**4 + 14 * u**2 * v**2 - v**4) % modulus
            if modulus == 8 and (u + v) % 2:
                assert dual_quartic == 7 and dual_quartic not in squares
            if modulus == 16 and u % 2 and v % 2:
                assert dual_quartic == 12 and dual_quartic not in squares
    for p in (5, 7):
        assert (16 * 3**2 * 4**2) % p != 0
        assert 1 + sum((y**2 - x * (x - 3) * (x - 4)) % p == 0 for x, y in product(range(p), repeat=2)) == 8
    print("Euler quartic: local descent obstructions and good-reduction counts exact")


def certify_local_example():
    primes = (5297, 5393)
    d = 28_566_721
    assert d == primes[0] * primes[1]
    assert all(sp.isprime(p) and p % 12 == 5 for p in primes)
    assert d % 64 == 1 and d % 9 == 1
    assert {pow(i, 6, 27) for i in range(27) if i % 3} == {1, 10, 19}
    for p in sp.primerange(5, 400):
        sixth_powers = {pow(i, 6, p) for i in range(p)}
        assert any((d - a) % p in sixth_powers and (a or d % p) for a in sixth_powers), p
    print("Local witness D = 28566721: prime support and all primes 5 <= p < 400 exact")


def certify_known_examples():
    seven = (74, 234, 402, 474, 702, 894, 1077)
    assert sum(n**6 for n in seven) == 1141**6
    assert all(sum(n**6 for n in subset) < 1141**6 for subset in combinations(seven, 5))
    assert 3**6 + 19**6 + 22**6 == 10**6 + 15**6 + 23**6 == 160_426_514
    assert 44**6 + 117**6 == 164_634_913 * 5**6
    print("Published identities and deletion of two terms from the fixed example: exact")


if __name__ == "__main__":
    certify_divisibility_patterns()
    certify_quotient_catalogue()
    certify_symbolic_maps()
    certify_quartic_descent()
    certify_local_example()
    certify_known_examples()
