#!/usr/bin/env python3
"""Verify the cubic probe tables and the local data for the pair-cycle certificates."""

from itertools import product
from math import prod

from verify_cubic_frobenius_probes import cubic_roots, sixth_power_roots
from verify_eisenstein_lifts import lifting_classes, sixth_free_factors
from verify_k3_cubic_rank import verify_local_representation
from verify_primitive_rows import equations, lift_system, satisfies


def verify_probe_table():
    rows = (
        (7, 1, (0, 1), (3, 0)),
        (7, 2, (1, 1), (0, 0)),
        (31, 5, (1, 4), (0, 3)),
        (43, 1, (0, 1), (3, 3)),
        (43, 9, (11, 41), (0, 0)),
        (67, 4, (9, 62), (3, 0)),
    )
    for p, residue, (a, b), root_counts in rows:
        sixths = sixth_power_roots(p)
        assert pow(residue, (p - 1) // 2, p) == 1
        assert {(x, y) for x, y in product(sixths, repeat=2) if (x + y) % p == residue} == {
            (a, b), (b, a)
        }
        for r, s in product(sixths[a], sixths[b]):
            assert (
                len(cubic_roots(-s * s, r**3, p)),
                len(cubic_roots(-r * r, s**3, p)),
            ) == root_counts
    assert 21 * pow(4, -1, 67) % 67 == 22 and 22 in sixth_power_roots(67)
    assert ((3 + 1) ** 2 % 7, (3 - 1) ** 2 % 7) == (2, 4)
    print("Verified the cubic characters in all finite probe rows.")


def in_sixth_power_orbit(value, representative, p):
    return value % p != 0 and pow(value, (p - 1) // 6, p) == pow(representative, (p - 1) // 6, p)


def verify_pair_witness():
    D = 21287162
    factors = sixth_free_factors(D)
    assert factors == {2: 1, 13: 1, 17: 2, 2833: 1}
    assert D % 9 == 2 and in_sixth_power_orbit(D, 4, 67)
    verify_local_representation(D, factors)
    d, primes, matrix, extra = lift_system(D)
    assert d == 73658
    rows, targets = equations(matrix, extra)
    survivors = {
        prod(p for p, bit in zip(primes, vector) if bit)
        for vector in product(range(2), repeat=len(primes))
        if any(vector) and satisfies(rows, targets, vector)
    }
    assert survivors == {2833}
    assert not list(lifting_classes(factors))
    print("D=21287162 is everywhere locally soluble, retains class 2833, and fails the old Eisenstein test.")


def verify_triangle():
    edges = (
        (5, 11, 209, 31, 5),
        (5, 19, 121, 67, 4),
        (1, 23, 95, 31, 5),
    )
    edge_values = []
    for r, s, scale, p, representative in edges:
        assert all(value % q for value, q in product((r, s, scale), (2, 3, 7)))
        assert in_sixth_power_orbit(r**6 + s**6, representative, p)
        edge_values.append((scale * r) ** 6 + (scale * s) ** 6)
    D12, D23, D13 = edge_values
    twice_vertices = (D12 + D13 - D23, D12 + D23 - D13, D13 + D23 - D12)
    assert all(value > 0 and value % 1008 == 2 for value in twice_vertices)
    assert not any(x != y and y != z and x != z for x, y, z in product((1, -1), repeat=3))
    print("All triangle edges have integer representations and glue locally at 2, 3, and 7.")


if __name__ == "__main__":
    verify_probe_table()
    verify_pair_witness()
    verify_triangle()
