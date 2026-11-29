#!/usr/bin/env python3
"""Construct Gaussian first-layer points from a genus-three fibre's elliptic quotient."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import gcd
from time import perf_counter

from audit_elliptic_residuals import pari
from search_adelic_gaussian import is_critical
from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import add_mod
from sieve_double_square_mw import combine, multiples, point_mod
from verify_controlled_sections import gaussian_parameter


def model(m,n):
    c = Fraction(3*(m*m+n*n),2)
    b = m*m-n*n
    A = -2*c*c-Fraction(8*b*b,3)
    a2 = 36*A
    root = 72*c*c
    return c,b,a2,root


def from_quartic(a2,T,V):
    X = 72*(V+1)/(T*T)
    return X,12*(X+a2)/T


def lift(m,n,c,b,a2,P):
    if P is None or not P[1]:
        return None
    X,Y = P
    T = 12*(X+a2)/Y
    t = square_root(T)
    if t is None or 1-c*c*T*T==0:
        return None
    V = X*T*T/72-1
    offset = V/(1-c*c*T*T)
    lam = 2*b*T/(1-c*c*T*T)
    if not lam or offset==-1:
        return None
    q = lam/(3*(1+offset))
    assert gaussian_parameter(q)[1]==lam
    a = (1-c*T)/(1+c*T)
    r,s = (2*h*t/(1+c*T) for h in (m,n))
    assert 1-a*a==Fraction(3,2)*(r*r+s*s) and r*r-s*s==2*lam*a
    return (a,r,s),q


def box(m,n,generators,bound):
    c,b,a2,root = model(m,n)
    a4,a6 = -root**2,-a2*root**2
    torsion = [None,(-a2,Fraction(0)),(root,Fraction(0)),(-root,Fraction(0))]
    for x,y in generators:
        assert y*y==x**3+a2*x*x+a4*x+a6
    vectors = list(product(range(-bound,bound+1),repeat=len(generators)))
    indices = list(product(vectors,range(len(torsion))))
    total = len(indices)
    for p in (5,7,11,13,17,19,23,31,37):
        if not indices or len({-int(a2)%p,int(root)%p,-int(root)%p})!=3:
            continue
        def add(P,Q):
            return add_mod(P,Q,int(a2)%p,int(a4)%p,p)
        squares = {s*s%p for s in range(p)}
        tables = [multiples(point_mod(P,p),bound,add,lambda Q:(Q[0],-Q[1]%p))
                  for P in generators]
        translate = [point_mod(P,p) if P is not None else None for P in torsion]
        filtered = []
        for coeff,trans in indices:
            P = add(combine(tables,coeff,add),translate[trans])
            if P is None or P[1]==0 or 12*(P[0]+int(a2))*pow(P[1],-1,p)%p in squares:
                filtered.append((coeff,trans))
        indices = filtered
    def exact_add(P,Q):
        return add_points((a2,a4,a6),P,Q)
    tables = [multiples(P,bound,exact_add,lambda Q:(Q[0],-Q[1]))
              for P in generators] if indices else []
    hits = set()
    for coeff,trans in indices:
        result = lift(m,n,c,b,a2,exact_add(combine(tables,coeff,exact_add),torsion[trans]))
        if result:
            coords,q = result
            hits.add((tuple(abs(x) for x in coords),min(abs(q),1/(6*abs(q)))))
    return total,len(indices),hits


def controls():
    for (m,n),T,q,expected in (
        ((1,7),Fraction(1,225),Fraction(-2),(Fraction(1,2),Fraction(1,10),Fraction(7,10))),
        ((19,35),Fraction(1,3721),Fraction(-4,27),(Fraction(11,50),Fraction(19,50),Fraction(7,10)))):
        c,b,a2,_ = model(m,n)
        V = (1-c*c*T*T)*(1-6*q*q)/(1+6*q*q)
        generator = from_quartic(a2,T,V)
        assert lift(m,n,c,b,a2,generator)==(expected,q)
        assert (expected,min(abs(q),1/(6*abs(q)))) in box(m,n,[generator],1)[2]


def search(gp,bound):
    ratios = [(m,n) for m in (1,5,11,13,17,19,23)
              for n in (84,168,252) if gcd(m,n)==1]
    total_vectors = tested = count = 0
    all_hits = set()
    for m,n in ratios:
        _,_,a2,root = model(m,n)
        program = (
            "default(factor_proven,1);\n"
            f"E=ellinit([0,{a2},0,{-root**2},{-a2*root**2}]);r=ellrank(E,1);\n"
            "print([r[1],r[2],apply(P->apply(v->Str(v),P),r[4])]); quit(0);\n"
        )
        lower,upper,pts = json.loads(pari(gp,program,stack=256000000,timeout=30))
        generators = [tuple(Fraction(v) for v in row) for row in pts]
        if generators:
            count += 1
            total,exact,hits = box(m,n,generators,bound)
            total_vectors += total
            tested += exact
            all_hits.update(hits)
            if hits:
                print((m,n),(lower,upper),sorted(hits),flush=True)
    print("ratios, with points, original vectors, after finite field sieve, lifts, critical:",
          len(ratios),count,total_vectors,tested,len(all_hits),
          sum(is_critical(q) or is_critical(-q) for _,q in all_hits))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--bound",type=int,default=2)
    args = parser.parse_args()
    if args.bound<1:
        parser.error("positive coefficient bound required")
    start = perf_counter()
    controls()
    search(args.gp,args.bound)
    print(f"seconds={perf_counter()-start:.3f}")
