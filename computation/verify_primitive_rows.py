#!/usr/bin/env python3
"""Certify and apply the extra lifting rows beyond the two-isogeny Selmer matrix."""

import argparse
from itertools import combinations, product
from math import gcd, prod

from sympy import factorint, isprime, primerange

from verify_coupled_selmer import eta, legendre_symbol, squarefree_part, supported_selmer_matrix


def lift_system(parameter, *, factorization=None):
    """Return the odd-prime matrix and extra prime-labelled rows for D."""
    if parameter <= 0:
        raise ValueError("D must be positive")
    if factorization is None:
        factorization = {int(p): e for p, e in factorint(parameter).items()}
    elif prod(p**e for p,e in factorization.items()) != parameter:
        raise ValueError("factorization does not equal D")
    if factorization.get(2, 0) % 6 not in (0, 1):
        raise ValueError("D has an impossible 2-adic valuation for a two-term representation")
    odd_exponents = {p:1 for p, exponent in factorization.items() if exponent % 2}
    d = prod(odd_exponents)
    primes, matrix = supported_selmer_matrix(d,factors=odd_exponents)
    extra_rows = []
    if d % 8 == 2:
        extra_rows.append((2, [int(p % 8 == 5) for p in primes], 0))
    for q, exponent in sorted(factorization.items()):
        if q % 12 == 5 and exponent % 6 != 0:
            target = 1
        elif (
            q % 12 == 1
            and exponent % 6 in (2, 4)
            and int(legendre_symbol(d, q) == -1) == eta(q)
        ):
            target = 0
        else:
            continue
        row = [int(legendre_symbol(p, q) == -1) for p in primes]
        extra_rows.append((q, row, target))
    return d, primes, matrix, extra_rows


def solve_affine(rows, targets, columns):
    """Return a particular solution and a basis for the homogeneous kernel."""
    work = [row + [target] for row, target in zip(rows, targets)]
    pivots = []
    for column in range(columns):
        target = len(pivots)
        source = next((i for i in range(target, len(work)) if work[i][column]), None)
        if source is None:
            continue
        work[target], work[source] = work[source], work[target]
        for i in range(len(work)):
            if i != target and work[i][column]:
                work[i] = [a ^ b for a, b in zip(work[i], work[target])]
        pivots.append(column)

    if any(row[-1] for row in work[len(pivots):]):
        return None
    particular = [0] * columns
    for i, column in enumerate(pivots):
        particular[column] = work[i][-1]
    basis = []
    for free_column in range(columns):
        if free_column in pivots:
            continue
        vector = [int(i == free_column) for i in range(columns)]
        for i, column in enumerate(pivots):
            vector[column] = work[i][free_column]
        basis.append(vector)
    return particular, basis


def equations(matrix, extra):
    return matrix + [row for _, row, _ in extra], [0] * len(matrix) + [rhs for _, _, rhs in extra]


def satisfies(rows, targets, vector):
    return all(sum(a * b for a, b in zip(row, vector)) % 2 == rhs for row, rhs in zip(rows, targets))


def certify_rows():
    for u in range(1, 40):
        for v in range(u + 1, 40):
            parameter = u**6 + v**6
            _, primes, matrix, extra = lift_system(parameter)
            common = gcd(u, v)
            r, s = u // common, v // common
            beta = squarefree_part(r**4 - r**2 * s**2 + s**4)
            vector = [int(beta % p == 0) for p in primes]
            assert beta == prod(p for p, bit in zip(primes, vector) if bit)
            rows, targets = equations(matrix, extra)
            assert satisfies(rows, targets, vector), (u, v, beta)

    assert lift_system(65) == (65, [13], [[0]], [(5, [1], 1)])
    parameters = (1, 2, 25, 65, 481, 3242, 62714, 25321 * 25, 37633 * 169, 13 * 37 * 73)
    for parameter in parameters:
        _, primes, matrix, extra = lift_system(parameter)
        rows, targets = equations(matrix, extra)
        solution = solve_affine(rows, targets, len(primes))
        direct = [
            list(v) for v in product(range(2), repeat=len(primes))
            if satisfies(rows, targets, v)
        ]
        if solution is None:
            assert not direct
            continue
        point, basis = solution
        assert len(direct) == 2 ** len(basis)
        assert point in direct
        for v in basis:
            assert satisfies(rows, [0] * len(targets), v)
    print("Extra rows and affine elimination agree with exact integer pairs and direct enumeration.")


def certify_local_witnesses():
    examples = [
        (5, 25321, [13, 37, 73], [0], 1),
        (13, 37633, [61], [1], 0),
    ]
    for q, p, expected_infinity_primes, expected_row, expected_rhs in examples:
        d = q**2 * p
        assert isprime(p) and isprime(q) and p % 24 == 1
        assert pow(3, (p - 1) // 4, p) == 1
        assert d % 8 == d % 9 == d % 7 == 1
        assert lift_system(d) == (p, [p], [[0]], [(q, expected_row, expected_rhs)])
        assert not satisfies([expected_row], [expected_rhs], [1])
        infinity_primes = []
        for l in primerange(5, 400):
            residues = {pow(t, 6, l) for t in range(l)}
            if any((x or d % l) and (d - x) % l in residues for x in residues):
                continue
            assert l - 1 in residues and l % 4 == 1 and d % l != 0, (d, l)
            infinity_primes.append(l)
        assert infinity_primes == expected_infinity_primes
        print(f"D={d}: old matrix has a nontrivial class, new test excludes it, small local points verified.")


def valuation(n, p):
    count = 0
    while n % p == 0:
        n //= p
        count += 1
    return count


def certify_joint_signs():
    for x, y in combinations(range(1, 51), 2):
        common = gcd(x, y)
        r, s = x // common, y // common
        beta = squarefree_part(r**4 - r**2 * s**2 + s**4)
        e2 = valuation(x, 2) == valuation(y, 2)
        e3 = valuation(x, 3) == valuation(y, 3)
        minus2 = abs(valuation(x, 2) - valuation(y, 2)) == 1
        minus7 = r % 7 != 0 and s % 7 != 0 and (r**2 - s**2) % 7 != 0
        assert beta % 8 == (5 if minus2 else 1)
        assert legendre_symbol(beta, 7) == (-1 if minus7 else 1)
        assert sum(eta(int(q)) for q in factorint(beta)) % 2 == (e2 + e3) % 2

    independent = [(42, 336), (42, 630), (42, 84)]
    signs = []
    for x, y in independent:
        assert valuation(x, 7) == valuation(y, 7) == 1
        assert ((x**6 + y**6) // 7**6) % 7 == 2
        common = gcd(x, y)
        r, s = x // common, y // common
        signs.append(legendre_symbol(r**4 - r**2 * s**2 + s**4, 7))
    assert signs == [1, 1, -1]
    colors = {1, 2, 3}
    assert all(
        [1 if a == b else -1 for a, b in combinations(choice, 2)] != signs
        for choice in product(colors, repeat=3)
    )
    print("The joint 2-, 3-, and 7-adic sign formulas and the inconsistent 7-adic triangle are exact.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("D", nargs="*", type=int, help="parameter D of a two-term sixth-power fiber")
    args = parser.parse_args()
    if not args.D:
        certify_rows()
        certify_local_witnesses()
        certify_joint_signs()
        return
    for parameter in args.D:
        try:
            d, primes, matrix, extra = lift_system(parameter)
        except ValueError as error:
            parser.error(str(error))
        rows, targets = equations(matrix, extra)
        solution = solve_affine(rows, targets, len(primes))
        print(f"D={parameter}, d={d}, primes={primes}, matrix={matrix}, extra_rows={extra}")
        if solution is None or not (any(solution[0]) or solution[1]):
            print("No nontrivial supported class survives the necessary lifting conditions.")
        else:
            point, basis = solution
            representative = prod(p for p, bit in zip(primes, point) if bit)
            classes = [prod(p for p, bit in zip(primes, v) if bit) for v in basis]
            print(f"Surviving affine space: representative={representative}, direction_basis={classes}")


if __name__ == "__main__":
    main()
