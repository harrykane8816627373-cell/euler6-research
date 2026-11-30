#!/usr/bin/env python3
"""Rank and joint square-lift sieve for the genus-19 linked-ratio curves."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from time import perf_counter

from audit_elliptic_residuals import pari
from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import add_mod, certify_candidate
from sieve_double_square_mw import combine, multiples, point_mod
from verify_gaussian_right_formal import ec_multiple


PRIMES = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59)


def model(i, j):
    d = i**6+j**6
    mixed = (i*j)**6
    return 27*d, 25*d*d-24*mixed, 19*d*d-96*mixed


def lift(point, k):
    if point is None:
        return None
    X,y = point
    z = square_root(X)
    if z is None or not y:
        return None
    y = abs(y)
    R = square_root(k*k+36*y*y)
    T = square_root(R+6*y) if R is not None else None
    if T is None:
        return None
    f,a = (T+k/T)/2, (T-k/T)/2
    assert a > 0 and f*f-a*a == k and f*a == 3*y
    return f,a,z


def allowed_reductions(p, k):
    squares = {x*x%p for x in range(p)}
    allowed_y = {y for y in range(p) if any((T2*(T2-12*y)-k*k)%p == 0 for T2 in squares)}
    return squares, allowed_y


def rank_rows(gp, pairs, effort):
    program = """default(factor_proven,1);setrand(1);
probe(b,effort)={
  my(E=ellinit([0,0,0,0,b]),r=ellrank(E,effort),T=elltors(E));
  [r[1],r[2],apply(P->apply(x->[numerator(x),denominator(x)],P),r[4]),T[1]]
};
"""
    constants = [[-C,C*C,-16*G,4*G*G] for _,_,_,C,G in pairs]
    program += f"foreach({constants},B,iferr(print(apply(b->probe(b,{effort}),B)),err,print(err);quit(1)));\nquit(0);\n"
    rows = [json.loads(line) for line in pari(gp,program,stack=128000000).splitlines()]
    assert len(rows) == len(pairs)
    return rows


def exact_exclusion(rows):
    for index,(lower,upper,_,order) in enumerate(rows):
        # For the two reciprocal quotients, an order-3 group is exactly O and the displayed x=0 points.
        if lower == upper == 0 and (order == 1 or (index in (1,3) and order == 3)):
            return index+1
    return None


def search_box(generators, k, C, bound, i, j):
    coeffs = (0,0,-C)
    for x,y in generators:
        assert y*y == x**3-C
    # E1 in the computed range has trivial torsion. Identify simultaneous sign reversal.
    vectors = [v for v in product(range(-bound,bound+1),repeat=len(generators))
               if next((n for n in v if n),0) > 0]
    raw = len(vectors)
    for p in PRIMES:
        if not vectors or C % p == 0:
            continue

        def add(P,Q):
            return add_mod(P,Q,0,0,p)

        def negate(P):
            return P[0],-P[1]%p

        squares,allowed_y = allowed_reductions(p,k)
        tables = [multiples(point_mod(P,p),bound,add,negate) for P in generators]
        keep = []
        for v in vectors:
            point = combine(tables,v,add)
            if point is None or point[0] in squares and point[1] in allowed_y:
                keep.append(v)
        vectors = keep
    x_pass = two_squares = hits = 0
    for v in vectors:
        P = None
        for G,n in zip(generators,v):
            P = add_points(coeffs,P,ec_multiple(G,n,coeffs))
        if P is None or square_root(P[0]) is None:
            continue
        x_pass += 1
        if square_root(k*k+36*P[1]**2) is not None:
            two_squares += 1
        out = lift(P,k)
        if out is None:
            continue
        f,a,z = out
        r,s = 3*(i**3+j**3),3*(i**3-j**3)
        coords = (f,a,Fraction(r),Fraction(s),3*i*z,3*j*z)
        exact = certify_candidate(coords[:4],coords[4:])
        print(f"EXACT INTEGER COUNTEREXAMPLE: {exact}")
        hits += 1
    return raw,len(vectors),x_pass,two_squares,hits


def control():
    # Plant an exact lift of the norm and conic charts independently of the linked constants.
    f,a,z = map(Fraction,(5,2,3))
    k,y = f*f-a*a,f*a/3
    assert lift((z*z,y),k) == (f,a,z)
    for p in PRIMES:
        square,allowed = allowed_reductions(p,int(k))
        if p != 3:
            assert 9%p in square and y.numerator*pow(y.denominator,-1,p)%p in allowed
    for i,j in ((2,1),(6,5),(10,3)):
        k,C,G = model(i,j)
        T = Fraction(k+1)
        f,a = (T+k/T)/2,(T-k/T)/2
        r,s = 3*(i**3+j**3),3*(i**3-j**3)
        assert f*f-a*a == Fraction(3,2)*(r*r+s*s) == k
        assert f**6-a**6-r**6-s**6 == 3**6*(i**6+j**6)*(C+(f*a/3)**2)
        assert 4*C-G == k*k//9 and C*G != 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--ratio-bound",type=int,default=10)
    parser.add_argument("--effort",type=int,default=1)
    parser.add_argument("--coefficient-bound",type=int,default=4)
    args = parser.parse_args()
    start = perf_counter()
    control()
    pairs = [(i,j,*model(i,j)) for i in range(2,args.ratio_bound+1) for j in range(1,i) if gcd(i,j)==1]
    rows = rank_rows(args.gp,pairs,args.effort)
    after_rank = perf_counter()
    tally = Counter()
    totals = [0,0,0,0,0]
    for (i,j,k,C,G),result in zip(pairs,rows):
        exclusion = exact_exclusion(result)
        bounds = [(r,s,len(P)) for r,s,P,_ in result]
        if exclusion is not None:
            tally[exclusion] += 1
            print((i,j),bounds,f"excluded by E{exclusion}")
            continue
        assert result[0][3] == 1
        generators = [tuple(Fraction(*pair) for pair in P) for P in result[0][2]]
        if not generators:
            tally["no point returned"] += 1
            print((i,j),bounds,"no E1 point returned")
            continue
        tally["searched"] += 1
        count = search_box(generators,k,C,args.coefficient_bound,i,j)
        totals = [a+b for a,b in zip(totals,count)]
        print((i,j),bounds,"box",count)
    print(f"{len(pairs)} ratios; stages {dict(tally)}; box totals {totals}")
    print(f"rank seconds={after_rank-start:.3f}; sieve seconds={perf_counter()-after_rank:.3f}")


if __name__ == "__main__":
    main()
