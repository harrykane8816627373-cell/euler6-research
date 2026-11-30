#!/usr/bin/env python3
"""Audit finite-field gaps and denominator restrictions on the Gaussian orbit."""

from fractions import Fraction

from sympy import primerange

from search_elliptic_quadruples import add_mod
from search_gaussian_multisection import witness_seed
from sieve_double_square_mw import point_mod


def sixth_sums(p):
    powers = {pow(x,6,p) for x in range(p)}
    return {(a+b)%p for a in powers for b in powers}


def mod(q,p):
    q = Fraction(q)
    return q.numerator*pow(q.denominator,-1,p)%p


def verify_orbit(curve, point, p, expected_cycle, expected_residues):
    a,b = mod(curve.a,p),mod(curve.b,p)
    assert a*b*(a-b)%p and mod(curve.scale,p)
    P = point_mod(point,p)
    assert P is not None
    other = None
    double = add_mod(P,P,(a+b)%p,a*b%p,p)
    cycle = []
    while not cycle or other is not None:
        other = add_mod(other,double,(a+b)%p,a*b%p,p)
        cycle.append(other)
        assert len(cycle) <= len(expected_cycle)
    assert cycle == expected_cycle
    residues = []
    for Q in cycle:
        W = 0 if Q is None else mod(curve.scale,p)*pow(Q[0],-1,p)%p
        t = mod(curve.h*curve.h,p)
        D = (W+t)*(25*W*W+(26*t-108)*W+25*t*t-108*t+144)*pow(64,-1,p)%p
        assert D and D not in sixth_sums(p)
        residues.append(D)
    assert residues == expected_residues
    print(f"p={p}: residues on even multiples {residues}; each forces right-side denominators")


def main():
    gaps = [int(p) for p in primerange(5,421) if len(sixth_sums(int(p))) < p]
    assert gaps == [7,13,19,31,37,43,61,67,73,79,109,139,223]
    split = [p for p in gaps if p%4 == 1]
    assert split == [13,37,61,73,109]
    for p in split:
        root = next(x for x in range(1,p) if (x**6+1)%p == 0)
        assert 6*root**5%p
    print(f"Finite-field unit gaps: {gaps}; split cases {split} permit rational cancellation")
    curve,point = witness_seed()
    assert curve.sigma == -1
    verify_orbit(curve,point,13,[None],[4])
    verify_orbit(curve,point,109,[(73,21),(73,88),None],[96,96,52])


if __name__ == "__main__":
    main()
