#!/usr/bin/env python3
"""Construct an exact right-first progression with simultaneous local lifts."""

from fractions import Fraction
from math import isqrt, lcm, prod

from sympy.ntheory.modular import crt

from search_conic_pencil import add_points
from search_elliptic_quadruples import add_mod
from verify_k3_exact import valuation


def ec_multiple(point, n, coeffs):
    if n < 0:
        point, n = (point[0], -point[1]), -n
    result = None
    while n:
        if n % 2:
            result = add_points(coeffs, result, point)
        n //= 2
        if n:
            point = add_points(coeffs, point, point)
    return result


def unit_data(z, p, modulus):
    e = valuation(z.numerator, p) - valuation(z.denominator, p)
    u = z / Fraction(p)**e
    return e, u.numerator * pow(u.denominator, -1, modulus) % modulus


def finite_order(point, p):
    current = None
    for m in range(1, p+3+2*isqrt(p)):
        current = add_mod(current, point, 0, 0, p)
        if current is None:
            return m
    raise ArithmeticError(f"point order exceeds the Hasse bound at {p}")


def right_progression(primes):
    k = 27*(2**6+1)
    P = (Fraction(2925), Fraction(157950))
    coeffs = (0, 0, -25*k*k)
    assert P[1]**2 == P[0]**3+coeffs[2]
    shot = ec_multiple(P, 2, coeffs)
    assert shot[0].denominator > 1  # Nagell–Lutz excludes torsion.
    bad_base = {2: 8, 3: 6, 5: 15, 13: 39}
    data = []
    for p in primes:
        modulus = 8 if p == 2 else p
        m = bad_base.get(p)
        if m is None:
            assert (6*k) % p
            m = finite_order(tuple(int(c) % p for c in P), p)
        x, y = ec_multiple(P, m, coeffs)
        t = -x/y
        e, u = unit_data(t, p, modulus)
        assert e >= (4 if p == 2 else 1)
        assert valuation(x.denominator,p)-valuation(x.numerator,p) == 2*e
        data.append((p,m,modulus,e,u))

    m_base = lcm(*(m for _,m,_,_,_ in data))
    parity_scale = prod(p**((e+valuation(m_base//m,p))%2) for p,m,_,e,_ in data)
    step = m_base*parity_scale
    units = []
    for p,m,modulus,e,u in data:
        tail = step//m
        count = valuation(tail,p)
        assert (e+count)%2 == 0 and e+count >= (4 if p==2 else 2)
        units.append(pow(u*(tail//p**count),-1,modulus))
    residue, period = map(int,crt([mod for _,_,mod,_,_ in data],units))
    for (p,m,modulus,e,u), target in zip(data,units):
        assert (residue-target)%modulus == 0
        tail = step*residue//m
        count = valuation(tail,p)
        assert (e+count)%2 == 0 and u*(tail//p**count)%modulus == 1
    return step*residue, step*period, data


if __name__ == "__main__":
    basic = (2,3,5,7,11,13,17,19,31,37,43)
    extended = (*basic,61,67,73,79,109,139,223)
    for places in (basic,extended):
        n,period,table = right_progression(places)
        print(f"{len(places)} primes: n = {n} + {period} z")
    print("(p,m_p,unit modulus,v_p(t([m_p]P)),unit residue)")
    for row in table:
        print(row)
