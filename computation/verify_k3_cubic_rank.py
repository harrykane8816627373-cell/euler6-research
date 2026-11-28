#!/usr/bin/env python3
"""Certify a rank-one obstruction for a fixed three-summand parameter."""

from itertools import product
from math import gcd, prod

from sympy import primerange

from verify_eisenstein_lifts import (
    conjugate,
    evaluate,
    normalized_difference_factors,
    power,
    reduce_pair,
    split_factor,
)
from verify_k3_exact import checked_factorization, valuation


def rank_mod3(rows, columns):
    rows = [row[:] for row in rows]
    rank = 0
    for column in range(columns):
        pivot_index = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot_index is None:
            continue
        rows[rank], rows[pivot_index] = rows[pivot_index], rows[rank]
        pivot = rows[rank]
        for i in range(rank+1, len(rows)):
            scalar = rows[i][column]*pivot[column] % 3
            if scalar:
                rows[i] = [(a-scalar*b) % 3 for a, b in zip(rows[i], pivot)]
        rank += 1
    return rank


def rational_cube_log(value, p, root):
    powers = {pow(root, i, p): i for i in range(3)}
    return powers[pow(value, (p-1)//3, p)]


def inert_cube_log(value, p):
    powers = {(1, 0): 0, (0, 1): 1, (p-1, p-1): 2}
    return powers[power(reduce_pair(value, p), (p*p-1)//3, p)]


def prime_ratio_mod(pi, rational_prime, p):
    inverse = pow(rational_prime, -1, p)
    return tuple(a*inverse % p for a in power(pi, 2, p))


def diagonal_unit(D, p, e):
    return pow(D//p**e, -pow(e, -1, 3), p)


def split_rows(D, p, e, primes, split):
    _, root = split[p]
    diagonal = diagonal_unit(D, p, e)
    rational_row = [
        rational_cube_log(diagonal if q == p else q % p, p, root) for q in primes
    ]
    eisenstein_row = [rational_cube_log(root, p, root)]
    for q, (prime_factor, _) in split.items():
        conjugate_value = evaluate(conjugate(prime_factor), root, p)
        if q == p:
            value = diagonal*pow(conjugate_value, -2, p)
        else:
            value = evaluate(prime_factor, root, p)*pow(conjugate_value, -1, p)
        eisenstein_row.append(rational_cube_log(value % p, p, root))
    return rational_row, eisenstein_row


def cubic_rows(factors):
    """Return necessary rows for the two descent images when D is cube-free."""
    assert factors and 3 not in factors and all(e in (1, 2) for e in factors.values())
    primes = sorted(factors)
    D = prod(p**factors[p] for p in primes)
    split = {p: split_factor(p) for p in primes if p % 3 == 1}
    rational_rows, eisenstein_rows = [], []
    for p in split:
        rational_row, eisenstein_row = split_rows(D, p, factors[p], primes, split)
        rational_rows.append(rational_row)
        eisenstein_rows.append(eisenstein_row)
    for q in primes:
        if q % 3 == 2:
            eisenstein_rows.append([inert_cube_log((0, 1), q)] + [
                inert_cube_log(prime_ratio_mod(pi, p, q), q) for p, (pi, _) in split.items()
            ])
    if D % 9 in (1, 8):
        logs = {1: 0, 4: 1, 7: 2}
        rational_rows.append([logs[pow(p, 2, 9)] for p in primes])
    if D % 9 in (2, 7):
        row = [1]
        for p, (pi, _) in split.items():
            a, b = prime_ratio_mod(pi, p, 3)
            row.append(b*pow((a+b) % 3, -1, 3) % 3)
        eisenstein_rows.append(row)
    return rational_rows, eisenstein_rows, len(primes), 1+len(split)


def cubic_image_dimensions(factors):
    M, N, m, n = cubic_rows(factors)
    return m-rank_mod3(M, m), n-rank_mod3(N, n)


def verify_local_representation(D, factors):
    for p, modulus in ((2, 8), (3, 27)):
        assert any(
            (a % p or b % p) and (a**6 + b**6 - D) % modulus == 0
            for a, b in product(range(modulus), repeat=2)
        )
    for q in primerange(5, 421):
        p = int(q)
        sixths = {pow(t, 6, p) for t in range(p)}
        assert p-1 in sixths or (
            D % p and any((D-x) % p in sixths for x in sixths)
        ), p
    assert all(p == 2 or p % 4 == 1 for p in factors)


def verify_rank_one_witness():
    F, A = 11577313, 11569537
    R = F**6-A**6
    factors = normalized_difference_factors(F, A)
    assert gcd(F, A) == 1 and gcd(F, 42) == 1 and A % 7 == 0
    assert valuation(R, 2) == valuation(R, 3) == 6
    assert factors == {5: 2, 13: 1, 462937: 1, 10303400890789: 1, 133944171269473: 1}
    D = R//6**6
    assert D == prod(p**e for p, e in factors.items())
    verify_local_representation(D, factors)
    assert cubic_image_dimensions(factors) == (1, 1)
    print(f"Rank-one upper bound and everywhere-local sixth-power points verified for (F,A)=({F},{A}).")


def verify_small_inputs():
    for D, expected in ((2, (1, 0)), (65, (2, 1)), (262145, (2, 1))):
        factors = {p: e % 3 for p, e in checked_factorization(D).items() if e % 3}
        assert cubic_image_dimensions(factors) == expected


if __name__ == "__main__":
    verify_small_inputs()
    verify_rank_one_witness()
