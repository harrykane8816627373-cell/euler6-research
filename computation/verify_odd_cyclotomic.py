#!/usr/bin/env python3
"""Exact certificates for the odd-exponent trigger and reviewed patch results."""

from itertools import combinations, product
from math import gcd

import sympy as sp

from verify_coupled_selmer import eta, legendre_symbol, squarefree_part
from verify_four_residual import sumset, valuation
from verify_primitive_rows import equations, lift_system, satisfies


def certify_rank_zero_inputs():
    t, w = sp.symbols("t w")
    counts = {}
    for c in (1, 3):
        assert sp.expand((c*c*t*w)**2 - c*t*t*((c*t*t)**2 + c*c*t*t + c*c)) == (
            c**3*t*t*(c*w*w - t**4 - t*t - 1)
        ).expand()
        for p in (5, 7):
            assert (16 * c**4 * (c*c - 4*c*c)) % p != 0
            counts[c, p] = 1 + sum(
                (y*y - x*(x*x + c*x + c*c)) % p == 0
                for x, y in product(range(p), repeat=2)
            )
    assert counts == {(1, 5): 8, (1, 7): 8, (3, 5): 4, (3, 7): 8}
    assert 3 * (3*3 + 3*3 + 9) == 9**2
    slope = (3*3**2 + 6*3 + 9) // (2*9)
    assert (slope**2 - 3 - 2*3, slope*3 - 9) == (0, 0)
    for u, v in product(range(3), repeat=2):
        if v:
            assert (v**4 - 2*u*u*v*v - 3*u**4) % 3 != 0
    for F in range(2, 65):
        for A in range(1, F):
            if gcd(F, A) != 1:
                continue
            Q = F**4 + F*F*A*A + A**4
            assert any(p % 3 == 1 and e % 2 for p, e in sp.factorint(Q).items())
    print("Exact elliptic identities, good-reduction point counts, and odd prime valuations verified.")


def certify_matching_and_branch_corrections():
    bs = (2, 4, 6, 10)
    powers = [x**6 for x in bs]
    assert sorted(x % 13 for x in powers) == [1, 1, 12, 12]
    assert valuation(sum(powers), 13) == 1
    assert [valuation(x + y, 13) for x, y in combinations(powers, 2)] == [1, 0, 1, 1, 0, 1]

    F, A = 5081, 2695
    p, q = 6462097, 1193
    assert gcd(F, A) == 1 and A % 7 == 0 and gcd(F, 42) == 1
    assert F + A == 7776 and (F*F - F*A + A*A) // 3 == p
    assert (F - A) // 2 == q and sp.isprime(p) and sp.isprime(q)
    assert p % 84 in (13, 61, 73)
    assert legendre_symbol(p, 7) == legendre_symbol(q, 7) == -1
    for prime, modulus in ((2, 8), (3, 9), (7, 7)):
        S = F**6 - A**6
        assert S // prime**(6 * (valuation(S, prime) // 6)) % modulus in (1, 2)

    # The archived round-10 expression compared a signed integer without
    # reducing modulo 37. The actual lift from (1, 8) gives an audit witness.
    assert (-1)**((37 - 1)//12) * pow(3, (37 - 1)//4, 37) == -36
    assert eta(37) == 0
    D = 1 + 8**6
    beta = squarefree_part(1 - 8**2 + 8**4)
    _, primes, matrix, extra = lift_system(D)
    row = primes.index(37)
    vector = [int(beta % prime == 0) for prime in primes]
    rows, targets = equations(matrix, extra)
    assert beta == 37 * 109 and satisfies(rows, targets, vector)
    assert sum(x * y for x, y in zip(matrix[row], vector)) % 2 == 0
    assert vector[row] == 1
    print("Modulo-13 counterexample, true B2 local ray, and the modulo-37 Selmer regression verified.")


def certify_even_lifting():
    squares = {n*n % 32 for n in range(32)}
    for d_prime, beta, u, v in product(range(1, 16, 4), range(5, 32, 8), range(8), range(8)):
        if u % 2 == 0 and v % 2 == 0:
            continue
        # β inverse modulo 32 is sufficient even when the expression is divided by 4.
        rhs = (beta * u**4 - 6*d_prime*u*u*v*v + 12*d_prime*d_prime*pow(beta, -1, 32)*v**4) % 32
        assert rhs not in squares
    for p, exceptions in ((1621, [13, 37]), (31357, [])):
        D = 2*p
        assert sp.isprime(p) and p % 24 == 13
        assert lift_system(D) == (D, [p], [[0]], [(2, [1], 0)])
        assert D % 16 == (1 + 3**6) % 16
        assert any((u % 3 or v % 3) and (u**6 + v**6 - D) % 27 == 0 for u, v in product(range(27), repeat=2))
        infinity = []
        for q in sp.primerange(5, 421):
            sixths = {pow(t, 6, q) for t in range(q)}
            if any((r or D % q) and (D-r) % q in sixths for r in sixths):
                continue
            assert q - 1 in sixths and D % q
            infinity.append(q)
        assert infinity == exceptions
    print("Even-twist 2-adic rows and the two everywhere locally soluble witnesses verified.")


def certify_three_term_table():
    missing = {}
    for p in sp.primerange(5, 421):
        units = {pow(t, 6, p) for t in range(1, p)}
        two = sumset(units | {0}, 2, p)
        allowed = {(a+b) % p for a in two for b in units}
        if len(allowed) != p:
            missing[p] = set(range(p)) - allowed
        if p in (13, 19):
            differences = {(a-b) % p for a, b in product(units | {0}, repeat=2)}
            assert not (differences & missing[p])
    assert missing == {
        7: {0, 4, 5, 6}, 13: {4, 5, 6, 7, 8, 9}, 19: {5, 16, 17},
        31: {0, 15, 23, 27, 29, 30}, 67: {0}, 79: {0}, 139: {0}, 223: {0},
    }
    print("Three-term integral-local exception table verified.")


if __name__ == "__main__":
    certify_rank_zero_inputs()
    certify_matching_and_branch_corrections()
    certify_even_lifting()
    certify_three_term_table()
