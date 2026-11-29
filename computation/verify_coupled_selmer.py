#!/usr/bin/env python3
"""Exact certificates and a CLI for the supported two-isogeny Selmer space."""

import argparse
from itertools import combinations, product
from math import gcd, prod

from sympy import factorint, isprime, primerange


def squarefree_part(n):
    return prod(int(p) for p, exponent in factorint(n).items() if exponent % 2)


def legendre_symbol(a, p):
    residue = pow(a % p, (p - 1) // 2, p)
    return -1 if residue == p - 1 else residue


def eta(p):
    sign = (-1) ** ((p - 1) // 12) * pow(3, (p - 1) // 4, p)
    return int(sign % p == p - 1)


def supported_selmer_matrix(d, *, factors=None):
    """Return the odd-prime rows for the allowed odd and even twists."""
    if factors is None:
        factors = factorint(d)
    elif prod(p**e for p,e in factors.items()) != d:
        raise ValueError("factored squarefree part does not equal d")
    if d <= 0 or d % 8 not in (1, 2) or any(e != 1 or (p != 2 and p % 4 != 1) for p, e in factors.items()):
        raise ValueError("d must be positive, squarefree, 1 or 2 modulo 8, with odd primes 1 modulo 4")
    primes = sorted(int(p) for p in factors if p % 12 == 1)
    rows = []
    for p in primes:
        row = []
        for q in primes:
            if p == q:
                bit = (int(legendre_symbol(d // p, p) == -1) + eta(p)) % 2
            else:
                bit = int(legendre_symbol(q, p) == -1)
            row.append(bit)
        rows.append(row)
    return primes, rows


def kernel_basis(matrix):
    """Return the right-kernel basis over F_2 of a square binary matrix."""
    size = len(matrix)
    rows = [row.copy() for row in matrix]
    pivots = []
    for column in range(size):
        target = len(pivots)
        source = next((i for i in range(target, size) if rows[i][column]), None)
        if source is None:
            continue
        rows[target], rows[source] = rows[source], rows[target]
        for i in range(size):
            if i != target and rows[i][column]:
                rows[i] = [a ^ b for a, b in zip(rows[i], rows[target])]
        pivots.append(column)
    basis = []
    for free_column in range(size):
        if free_column in pivots:
            continue
        vector = [int(i == free_column) for i in range(size)]
        for i, column in enumerate(pivots):
            vector[column] = rows[i][free_column]
        basis.append(vector)
    return basis


def in_kernel(matrix, vector):
    return not any(sum(a * b for a, b in zip(row, vector)) % 2 for row in matrix)


def certify_selmer_matrix():
    for p in primerange(13, 850):
        if p % 12 != 1:
            continue
        roots = [t for t in range(p) if (t**2 - 3 * t + 3) % p == 0]
        assert len(roots) == 2
        assert {legendre_symbol(t, p) for t in roots} == {(-1) ** eta(p)}

    # Check the matrix against a separate direct finite residue test for
    # every supported square class, with and without extra 5 mod 12 primes.
    for d in (1, 65, 481, 2017, 13 * 37 * 73, 13 * 37 * 97, 5 * 13 * 17 * 73):
        primes, matrix = supported_selmer_matrix(d)
        for exponents in product(range(2), repeat=len(primes)):
            beta = prod(p for p, bit in zip(primes, exponents) if bit)
            local = True
            for p in factorint(d):
                p = int(p)
                if beta % p == 0:
                    b, h = beta // p, d // p
                    local &= any(
                        (b * u**4 - 3 * h * u**2 + 3 * h**2 * pow(b, -1, p)) % p == 0
                        for u in range(1, p)
                    )
                else:
                    squares = {x**2 % p for x in range(1, p)}
                    local &= beta % p in squares or (3 * pow(beta, -1, p)) % p in squares
            assert in_kernel(matrix, exponents) == local, (d, beta)
        basis = kernel_basis(matrix)
        assert all(in_kernel(matrix, vector) for vector in basis)
        assert 2 ** len(basis) == sum(
            in_kernel(matrix, vector) for vector in product(range(2), repeat=len(primes))
        )
    assert supported_selmer_matrix(65) == ([13], [[0]])
    print("Local Selmer formulas, binary matrices and kernel bases verified exactly.")


def certify_local_prime_witnesses():
    assert kernel_basis([[1]]) == []
    assert {pow(a, 6, 64) for a in range(1, 64, 2)} == set(range(1, 64, 8))
    assert {pow(a, 6, 27) for a in range(27) if a % 3} == {1, 10, 19}
    assert (3**6 + 2**6) % 64 == 25
    for d, residue_mod64, expected_infinity in ((2017, 33, [37]), (408241, 49, [])):
        assert isprime(d)
        assert (d % 64, d % 9, d % 7, d % 24) == (residue_mod64, 1, 1, 1)
        assert pow(3, (d - 1) // 4, d) == d - 1
        assert supported_selmer_matrix(d) == ([d], [[1]])
        infinity_primes = []
        for p in primerange(5, 400):
            residues = {pow(a, 6, p) for a in range(p)}
            if any((x or d % p) and (d - x) % p in residues for x in residues):
                continue
            assert p - 1 in residues, (d, p)
            infinity_primes.append(p)
        assert infinity_primes == expected_infinity
        print(f"D = {d}: full-rank matrix and all small-prime local witnesses verified.")


def cyclotomic_quartic(u, v):
    common = gcd(u, v)
    u, v = u // common, v // common
    return u**4 - u**2 * v**2 + v**4


def certify_pair_coupling():
    for p in primerange(13, 400):
        if p % 12 != 1:
            continue
        roots = [t for t in range(1, p) if (t**4 - t**2 + 1) % p == 0]
        assert len(roots) == 4
        assert len({t**2 % p for t in roots}) == 2
        for t, s in product(roots, repeat=2):
            assert (t**6 + s**6) % p == p - 2
            value = t**4 - t**2 * s**2 + s**4
            expected = 1 if t**2 % p == s**2 % p else legendre_symbol(-2, p)
            assert legendre_symbol(value, p) == expected
        for triple in product(roots, repeat=3):
            assert prod(
                legendre_symbol(t**4 - t**2 * s**2 + s**4, p)
                for t, s in combinations(triple, 2)
            ) == 1

    spokes = [(1, 2), (1, 28), (1, 54)]
    triangle = [(2, 6), (2, 28), (28, 54)]
    for u, v in spokes:
        assert (u**6 + v**6) % 13 == 0
        assert cyclotomic_quartic(u, v) % 13 == 0
        assert cyclotomic_quartic(u, v) % 169 != 0
    for u, v in triangle:
        assert (u**6 + v**6) % 13 == 11
    assert [legendre_symbol(cyclotomic_quartic(u, v), 13) for u, v in triangle] == [-1, 1, 1]
    assert pow(-3, 2, 13) != 1
    disjoint = [cyclotomic_quartic(1, v) for v in (42, 84, 126, 168)]
    assert all(gcd(a, b) == 1 for a, b in combinations(disjoint, 2))
    assert all(squarefree_part(a) > 1 for a in disjoint)
    print("Shared primes: the residue identities and incompatible mod-13 triangle are exact.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("D", nargs="*", type=int, help="positive odd-pair candidate parameters")
    args = parser.parse_args()
    if not args.D:
        certify_selmer_matrix()
        certify_local_prime_witnesses()
        certify_pair_coupling()
        return
    for parameter in args.D:
        if parameter <= 0 or parameter % 8 != 1:
            parser.error("each D must be positive and 1 modulo 8")
        d = squarefree_part(parameter)
        try:
            primes, matrix = supported_selmer_matrix(d)
        except ValueError as error:
            parser.error(str(error))
        basis = kernel_basis(matrix)
        classes = [prod(p for p, bit in zip(primes, vector) if bit) for vector in basis]
        print(f"D={parameter}, d={d}, primes={primes}, matrix={matrix}, basis={classes}")


if __name__ == "__main__":
    main()
