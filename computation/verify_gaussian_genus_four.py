#!/usr/bin/env python3
"""Verify the four elliptic factors and the quadratic-twist obstruction."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import isqrt, prod

from sympy import Poly, fraction, integer_nthroot, sqrt_mod, symbols, together

from audit_elliptic_residuals import pari
from search_gaussian_linked_norm import model
from verify_gaussian_mordell_anchor import beta_support


RATIOS = ((7,2),(9,1),(10,9))


def elliptic_maps(N, X, W):
    U = X/W
    H = W**3+N/W**3
    return [(X,W**3,N),(U**2,H,4*N),
            (4*N/U**2,4*N*H/U**3,16*N*N),(-N*X/W**2,N*N/W**3,N**3)]


def verify_symbolic():
    X,W,N = symbols("X W N")
    relation = Poly(X**3-W**6+N,X)

    def is_zero(expression):
        numerator,_ = fraction(together(expression))
        return Poly(numerator,X).rem(relation).is_zero

    forms = (2*W**2/X**2,2/X,-2*W/X**2,-2/X**2)
    for (x,y,b),form in zip(elliptic_maps(N,X,W),forms):
        assert is_zero(y*y-x**3-b)
        assert is_zero(x.diff(W)+x.diff(X)*2*W**5/X**2-form*y)


def inverse_twist(point, n, h):
    x,y = map(Fraction,point)
    assert y*y==x*(x*x-3*n*x+3*n*n)
    if not y:
        return None
    ratio = h*n*n/abs(y)
    a,exact_a = integer_nthroot(ratio.numerator,3)
    b,exact_b = integer_nthroot(ratio.denominator,3)
    if not exact_a or not exact_b:
        return None
    W = Fraction(int(a),int(b))
    X = W*W*(1-x/n)
    assert W**6==X**3+h*h*n
    return X,W


def rank_rows(gp, ns):
    program = """default(factor_proven,1);setrand(1);
probe(n)={my(E=ellinit([0,-3*n,0,3*n^2,0]),r=ellrank(E,1),t=elltors(E));
 [r[1],r[2],r[3],#r[4],t[1]]};
"""
    program += f"foreach({ns},n,iferr(print(probe(n)),err,print(err);quit(1)));\nquit(0);\n"
    return [json.loads(row) for row in pari(gp,program).splitlines()]


def square_class_candidates(n, N, factors):
    split_primes = [p for p,e in factors.items() if e%2 and p%3==1]
    three = (3,) if (-N)%9 not in (1,8) else (1,3)
    # The v_3(W)>0 chart is then impossible; v_3(W)=0 was already excluded on T=18t^3.
    candidates = [t*prod(p for p,include in zip(split_primes,mask) if include)
                  for t in three for mask in product((False,True),repeat=len(split_primes))]

    def locally_possible(delta,p):
        def square(a):
            return pow(a,(p-1)//2,p)==1

        if delta%p:
            return square(delta) or square(3*delta)
        roots = sqrt_mod(-3,p,all_roots=True)
        coefficient = (n//p)*pow(2*(delta//p),-1,p)%p
        return any(square(coefficient*(3+int(r))) for r in roots)

    after = [d for d in candidates if all(locally_possible(d,p) for p,e in factors.items() if e%2)]
    return split_primes,candidates,sorted(after)


def finite_field_check(N, p=7):
    cubes = [pow(x,3,p) for x in range(p)]
    count = sum(cubes.count((pow(w,6,p)-N)%p) for w in range(p)) + cubes.count(1)
    squares = [x*x%p for x in range(p)]
    orders = [1+sum(squares.count((x**3+b)%p) for x in range(p)) for b in (N,4*N,16*N*N,N**3)]
    assert count==sum(orders)-3*(p+1)
    return count,orders


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    args = parser.parse_args()
    verify_symbolic()
    assert inverse_twist((Fraction(21,4),Fraction(147,8)),7,3)==(1,2)
    inputs = []
    for i,j in RATIOS:
        k,C,G = model(i,j)
        n,_,factors = beta_support(args.gp,i,j,k,C,G)
        N = C*G
        h = isqrt(N//n)
        assert N==h*h*n
        inputs.append((i,j,n,N,factors))
    ranks = rank_rows(args.gp,[row[2] for row in inputs])
    assert ranks==[[1,1,2,0,2],[0,0,2,0,2],[0,2,0,0,2]]
    for (i,j,n,N,factors),rank in zip(inputs,ranks):
        print(f"{i}:{j}: n={n}; (rank bounds, pairing, points, torsion) {rank}; F7={finite_field_check(N)}")
        if rank[1]==0:
            print("  Strictly excluded: y must be nonzero, but the rank-zero twist has just two points.")
            continue
        support,before,after = square_class_candidates(n,N,factors)
        print(f"  split support {support}; square classes {len(before)} -> {len(after)}: {after}")


if __name__ == "__main__":
    main()
