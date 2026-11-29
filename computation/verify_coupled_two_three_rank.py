#!/usr/bin/env python3
"""Verify the local and prior-sieve comparisons on the combined rank witness."""

from math import gcd, prod

from verify_cubic_frobenius_probes import PROBES, compare_probe
from verify_eisenstein_lifts import first_extra_obstruction, lifting_classes
from verify_k3_cubic_rank import verify_local_representation
from verify_k3_exact import checked_factorization, valuation


def verify_witness():
    F, A = 741817, 734041
    R = F**6 - A**6
    assert gcd(F, A) == gcd(F, 42) == 1 and A % 7 == 0
    assert valuation(R, 2) == valuation(R, 3) == 6 and (R // 3**6) % 9 == 1
    factors = {9421: 1, 97549: 1, 737929: 1, 5582677: 1, 57801109: 1}
    D = R // 6**6
    assert D == prod(factors) == 218833131941326278169617903913 and D % 8 == 1
    assert all(checked_factorization(p) == {p: 1} for p in factors)
    verify_local_representation(D, factors)

    nonsplit = "quadratic mirror does not split"
    assert PROBES == (43, 79, 127, 163, 211)
    assert [compare_probe(F, A, p) for p in PROBES] == [
        nonsplit, (0, {0, 3}), (0, {0, 3}), (0, {0}), nonsplit,
    ]
    assert all(first_extra_obstruction(factors, L, seed) is not None for L, _, seed in lifting_classes(factors))
    print("Local solubility certificate, five inconclusive Frobenius probes, and old Eisenstein exclusion verified.")


if __name__ == "__main__":
    verify_witness()
