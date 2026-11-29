#!/usr/bin/env python3
"""Verify Gaussian multisection certificates without p-adic or large rational arithmetic."""

from fractions import Fraction
from functools import cache
from math import isqrt, lcm


def residue_w(curve, point, n, modulus):
    """Represent w^2 by a numerator and denominator modulo modulus."""
    a2, a4 = curve.a+curve.b, curve.a*curve.b
    assert a2.denominator==a4.denominator==1
    x,y = point
    x = 9*x+3*a2
    y = 27*y
    z = isqrt(x.denominator)
    X, Y = x*z*z, y*z**3
    A = (81*a4-27*a2*a2)*z**4
    B = (54*a2**3-243*a2*a4)*z**6
    assert all(Fraction(v).denominator==1 for v in (X,Y,A,B))
    assert Y*Y==X**3+A*X+B
    X,Y,A,B = (int(v)%modulus for v in (X,Y,A,B))

    # f_j = psi_j for odd j and psi_j/(2Y) for even j.
    t2 = (2*Y)**2 % modulus
    initial = (0, 1, 1, 3*X**4+6*A*X*X+12*B*X-A*A,
               2*(X**6+5*A*X**4+20*B*X**3-5*A*A*X*X-4*A*B*X-8*B*B-A**3))

    @cache
    def f(j):
        if j<=4:
            return initial[j]%modulus
        m = j//2
        if j%2:
            left, right = f(m+2)*f(m)**3, f(m-1)*f(m+1)**3
            return (left-right*t2*t2 if m%2 else left*t2*t2-right)%modulus
        return f(m)*(f(m+2)*f(m-1)**2-f(m-2)*f(m+1)**2)%modulus

    psi2 = f(n)**2*(1 if n%2 else t2)%modulus
    adjacent = f(n-1)*f(n+1)*(t2 if n%2 else 1)%modulus
    x_num = (X-3*int(a2)*z*z)*psi2-adjacent
    x_den = 9*z*z*psi2
    return curve.scale.numerator*x_den%modulus, curve.scale.denominator*x_num%modulus


def residual_status(curve, point, n, table, precision):
    """Return (v_p(D) mod 6, normalized D mod m, pass), or None if precision is insufficient."""
    p,m,allowed = table
    modulus = p**precision
    numerator, denominator = residue_w(curve,point,n,modulus)
    h2 = curve.h**2
    z = h2.denominator*denominator
    mixed = h2.denominator*numerator+h2.numerator*denominator
    c0, c1, c2 = 3*curve.M, 3*curve.A0-h2/2, Fraction(25,48)
    L = lcm(c0.denominator,c1.denominator,c2.denominator)
    bracket = int(L*c2)*mixed*mixed+int(L*c0)*z*z+int(L*c1)*denominator*numerator*h2.denominator**2
    N = 3*mixed*bracket%modulus
    J = 4*L*z**3%modulus
    if not N or not J:
        return None

    def remove_p(value):
        v = 0
        while value%p==0:
            v += 1
            value //= p
        return v,value

    e,u = remove_p(N)
    d,v = remove_p(J)
    if modulus//p**max(e,d)<m:
        return None
    exponent = (e-d)%6
    residue = u*pow(v,-1,m)*p**exponent%m
    return exponent,residue,int(residue in allowed if allowed else residue!=0)
