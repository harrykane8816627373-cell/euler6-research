#!/usr/bin/env python3
"""Check local solvability and earlier pair screens for the dyadic witness."""

from itertools import product
from math import prod

from verify_eisenstein_lifts import lifting_classes, sixth_free_factors
from verify_k3_cubic_rank import verify_local_representation
from verify_primitive_rows import equations, lift_system, satisfies


def verify_witness():
    D = 1002154393
    factors = sixth_free_factors(D)
    assert factors == {109: 1, 157: 2, 373: 1} and D % 8 == D % 9 == 1
    verify_local_representation(D, factors)

    d, primes, matrix, extra_rows = lift_system(D)
    assert d == 40657
    rows, targets = equations(matrix, extra_rows)
    survivors = {
        prod(p for p, bit in zip(primes, vector) if bit)
        for vector in product(range(2), repeat=len(primes))
        if any(vector) and satisfies(rows, targets, vector)
    }
    assert survivors == {373}
    assert not list(lifting_classes(factors))
    print("D=1002154393: local solubility, surviving class 373, and old Eisenstein exclusion verified.")


if __name__ == "__main__":
    verify_witness()
