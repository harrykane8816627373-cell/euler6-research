#!/usr/bin/env python3
"""Verify local solvability and survival of the older pair screens."""

from itertools import product

from sympy import expand, symbols

from verify_eisenstein_lifts import first_extra_obstruction, lifting_classes, sixth_free_factors
from verify_k3_cubic_rank import verify_local_representation
from verify_primitive_rows import equations, lift_system, satisfies


def verify_quotient_identities():
    r, s, z = symbols("r s z")
    d = r**6+s**6
    assert expand((r**6+2*s**6)**2-r**12-4*d*s**6) == 0
    assert expand(d**4-d**3*r**6-d**3*s**6) == 0
    assert expand((s**3+z)**2-(r**6+2*s**6+2*s**3*z)) == z*z-d


def verify_witness():
    D = 834492457
    factors = sixth_free_factors(D)
    assert factors == {113: 2, 65353: 1}
    assert D % 8 == D % 9 == 1
    verify_local_representation(D, factors)

    _, primes, matrix, extra_rows = lift_system(D)
    rows, targets = equations(matrix, extra_rows)
    assert any(
        any(vector) and satisfies(rows, targets, vector)
        for vector in product(range(2), repeat=len(primes))
    )
    survivors = [
        (linear, orientation)
        for linear, orientation, seed in lifting_classes(factors)
        if first_extra_obstruction(factors, linear, seed) is None
    ]
    assert set(survivors) == {
        (113**2, ((65353, 1),)),
        (113**2, ((65353, -1),)),
    }
    print("D=834492457: everywhere-local tests and both older pair screens survive.")


if __name__ == "__main__":
    verify_quotient_identities()
    assert all(pow(2, (p-1)//3, p) != 1 for p in (7, 13, 19))
    verify_witness()
