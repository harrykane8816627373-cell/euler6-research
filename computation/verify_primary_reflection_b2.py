#!/usr/bin/env python3
"""Check the joint mod 67 table and earlier screens for the reflection witness."""

from itertools import product
from math import prod

from verify_cubic_frobenius_probes import cubic_roots, sixth_power_roots
from verify_eisenstein_lifts import lifting_classes, sixth_free_factors
from verify_k3_cubic_rank import verify_local_representation
from verify_primitive_rows import equations, lift_system, satisfies


def verify_67_table():
    p = 67
    sixths = sixth_power_roots(p)
    assert set(sixths[22]) == {15, 19, 33, 34, 48, 52}
    assert pow(17, 2, p) == 21
    for f in sixths[22]:
        assert len(cubic_roots(1, f**3, p)) == 3

    pairs = {(r6, (21 - r6) % p) for r6 in sixths if (21 - r6) % p in sixths}
    assert pairs == {(24, 64), (64, 24)}
    for r6, s6 in pairs:
        for r, s in product(sixths[r6], sixths[s6]):
            assert len(cubic_roots(-s * s, r**3, p)) == (3 if r6 == 64 else 0)
            assert len(cubic_roots(-r * r, s**3, p)) == (3 if s6 == 64 else 0)
    print("Verified the joint mod 67 trace-cubic types of both sum classes.")


def verify_witness():
    D = 75896439634
    factors = sixth_free_factors(D)
    assert factors == {2: 1, 41: 1, 97: 1, 3089: 2}
    verify_local_representation(D, factors)

    d, primes, matrix, extra_rows = lift_system(D)
    assert d == 7954
    rows, targets = equations(matrix, extra_rows)
    survivors = {
        prod(p for p, bit in zip(primes, vector) if bit)
        for vector in product(range(2), repeat=len(primes))
        if any(vector) and satisfies(rows, targets, vector)
    }
    assert survivors == {97}
    assert not list(lifting_classes(factors))
    print("D=75896439634: local solubility, retained class 97, and old Eisenstein exclusion verified.")


if __name__ == "__main__":
    verify_67_table()
    verify_witness()
