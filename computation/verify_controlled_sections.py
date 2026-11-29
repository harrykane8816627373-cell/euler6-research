#!/usr/bin/env python3
"""Verify first-layer points in pencils with controlled moving factor support."""

from fractions import Fraction
from time import perf_counter

from sympy import factorint

from search_conic_pencil import multiples, square_root
from search_elliptic_quadruples import pencil, reconstruct
from search_seven_specializations import local_tables, passes_small_primes
from verify_k3_exact import valuation


def gaussian_parameter(q):
    mu = Fraction(3,2)
    lam = 6*q/(1+6*q*q)
    d = Fraction(9,5)*(1-6*q*q)/(1+6*q*q)
    assert 3*(1-lam*lam/mu)==Fraction(25,27)*d*d
    return mu,lam,d


def gaussian_support(mu,lam,alpha,d):
    parameter_product = 2
    for value in (mu,lam,alpha,d):
        parameter_product *= abs(value.numerator)*value.denominator
    return set(factorint(parameter_product))


def run_gaussian(seed,q):
    curve = pencil(*seed)
    mu,lam,d = gaussian_parameter(q)
    assert (curve.mu,curve.lam)==(mu,lam)
    assert valuation(abs(lam.numerator),3)-valuation(lam.denominator,3) in (1,3)
    alpha = 1-1/(4*mu**3)
    bad = gaussian_support(mu,lam,alpha,d)
    tables = list(local_tables())
    k2 = curve.k**2
    checked = []
    for index,point in multiples((2*k2+1,k2*(k2+1),0),curve.point,5):
        if not index%2 or not point[0]:
            continue
        coords = reconstruct(curve,point)
        if coords is None:
            continue
        f,a,r,s = coords
        D = f**6-a**6-r**6-s**6
        delta = f*f-a*a
        assert D==alpha*delta*(delta**2+d*d*f*f*a*a)
        assert all(p<5 or p%4!=3 or valuation(D,p)%6==0 for p in bad)
        checked.append((index,len(str(D)),passes_small_primes(D,tables)))
    assert len(checked)==3 and all(not local for _,_,local in checked)
    print(seed,"bad support",sorted(bad),"[index,digits,small-local]",checked)


def verify_split():
    f,a,r,s = 16,1,12,14
    mu,lam,_,_ = pencil(f,a,r,s)
    alpha = 1-1/(4*mu**3)
    kappa = 3*(1-lam*lam/mu)
    d = square_root(4-kappa/alpha)
    assert (mu,lam,d)==(Fraction(3,4),Fraction(-13,8),Fraction(19,4))
    factors = (f-a,f+a,f*f+d*f*a+a*a,f*f-d*f*a+a*a)
    assert f**6-a**6-r**6-s**6==alpha*factors[0]*factors[1]*factors[2]*factors[3]
    print("Split quartic factors at the first-layer point:",factors)


if __name__ == "__main__":
    start = perf_counter()
    verify_split()
    run_gaussian((10,5,1,7),Fraction(-2))
    run_gaussian((50,11,19,35),Fraction(-4,27))
    print(f"seconds={perf_counter()-start:.3f}")
