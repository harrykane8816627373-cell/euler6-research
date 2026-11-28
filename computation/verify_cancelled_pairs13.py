#!/usr/bin/env python3
"""Verify the mod-13 joint constraints at cancelling pair edges."""

from itertools import combinations, product

from verify_eisenstein_lifts import relative_signature, sixth_free_factors
from verify_four_residual import pair_obstructions, valuation


Q = 13
ROOT = 3
OTHER_ROOT = 9
EDGES = tuple(combinations(range(4), 2))


def factor_with_zero(slope):
    factors = (1 + slope, 1 + ROOT*slope, 1 + OTHER_ROOT*slope)
    return tuple(i for i, value in enumerate(factors) if value % Q == 0)


def certify_slope_tables():
    squares = {x*x % Q for x in range(Q)}
    cube_roots = {x for x in squares if x**3 % Q == 1}
    opposite_roots = {x for x in squares if x**3 % Q == Q-1}
    assert {x: relative_signature(1+x, (1,x), Q, ROOT) for x in cube_roots} == {
        1: (4,12), 3: (3,10), 9: (12,9),
    }
    assert {x: factor_with_zero(x) for x in opposite_roots} == {
        12: (0,), 4: (1,), 10: (2,),
    }
    assert relative_signature(1, (1,0), Q, ROOT) == (1,1)
    assert relative_signature(1, (0,1), Q, ROOT) == (9,3)
    unit_counts = set()
    for xs in product(squares, repeat=4):
        if not any(xs) or sum(x**3 for x in xs) % Q:
            continue
        plus = [x for x in xs if x**3 % Q == 1]
        minus = [x for x in xs if x**3 % Q == Q-1]
        assert len(plus) == len(minus)
        unit_counts.add(len(plus)+len(minus))
        if len(plus) == 2:
            a, b = plus
            c, d = minus
            u = b*pow(a, -1, Q) % Q
            v = d*pow(c, -1, Q) % Q
            t = c*pow(a, -1, Q) % Q
            assert (u, v) in set(product(cube_roots, repeat=2))
            assert d*pow(a, -1, Q) % Q == t*v % Q
            assert c*pow(b, -1, Q) % Q == t*pow(u, -1, Q) % Q
            assert d*pow(b, -1, Q) % Q == t*v*pow(u, -1, Q) % Q
    assert unit_counts == {2, 4}


def certify_digit_projection():
    # With four units the first digits have the linear incidence map of K2,2.
    image = {
        ((a+c) % Q, (a+d) % Q, (b+c) % Q, (b+d) % Q)
        for a, b, c, d in product(range(Q), repeat=4)
    }
    assert image == {
        (a,b,c,d) for a,b,c,d in product(range(Q), repeat=4) if (a+d-b-c) % Q == 0
    }
    lift_squares = {u*u % Q**2 for u in range(Q**2)}
    for x in {u*u % Q for u in range(Q)}:
        digits = {h for h in range(Q) if x+Q*h in lift_squares}
        assert digits == (set(range(Q)) if x else {0})


def cofactor_mod13(D):
    factors = sixth_free_factors(D)
    assert factors.pop(Q) == 1
    cofactor = 1
    for p, exponent in factors.items():
        cofactor = cofactor * pow(p, exponent, Q) % Q
    return cofactor


def signed_sums(a, b):
    return {(i*a+j*b) % Q for i, j in product((1, -1), repeat=2)}


def certify_examples():
    bases = (2, 4, 6, 10)
    pair_sums = {(i,j): bases[i]**6+bases[j]**6 for i,j in EDGES}
    xs = tuple(b*b % Q for b in bases)
    r = sum(b**6 for b in bases)
    assert valuation(r, Q) == 1 and r//Q % Q == 11
    cross_matchings = (((0,1),(2,3)), ((0,3),(1,2)))
    for left, right in cross_matchings:
        assert pair_sums[left] + pair_sums[right] == r
        assert valuation(pair_sums[left], Q) == valuation(pair_sums[right], Q) == 1
    assert pow(pair_sums[0,2], 4, Q) == pow(pair_sums[1,3], 4, Q)
    # Swapping the order on edge 12 reverses the split-factor choice and
    # preserves the integer D on that edge, as well as every other sum.
    slope12 = xs[0]*pow(xs[1], -1, Q) % Q
    slope23 = xs[2]*pow(xs[1], -1, Q) % Q
    slope13 = xs[2]*pow(xs[0], -1, Q) % Q
    assert (slope12, slope23, slope13) == (10,12,9)
    assert factor_with_zero(slope12) == (2,)
    assert slope12*slope23 % Q != slope13

    F, A = 4673425, 49
    assert not pair_obstructions(F, A)
    target = F**6-A**6
    assert valuation(target, Q) == 1 and target//Q % Q == 5
    possibilities = [
        signed_sums(cofactor_mod13(pair_sums[left]), cofactor_mod13(pair_sums[right]))
        for left, right in cross_matchings
    ]
    assert possibilities == [{2,5,8,11}, {2,3,10,11}]
    assert 5 in possibilities[0] and 5 not in possibilities[1]


if __name__ == "__main__":
    certify_slope_tables()
    certify_digit_projection()
    certify_examples()
    print("Mod-13 nonunit slopes, first-digit projection, and two joint obstructions verified.")
