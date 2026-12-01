#!/usr/bin/env python3
"""Certify and search two switched Gaussian elliptic sections."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, gcd, prod
from pathlib import Path

from sympy import Poly, QQ, Symbol, factorint, isprime, resultant

from kq_local_points import InsufficientPrecision
from search_conic_pencil import square_root
from search_gaussian_multisection import CRITICAL_TABLES, Curve, exact_multiple, witness_seed
from search_gaussian_switched_slopes import (
    LocalObstruction, PRECISIONS, moved_width_squared, old_width_squared, relevant_tables, residual,
)
from verify_gaussian_multisection_modular import residue_w


X = Symbol("S")
A = Fraction(-3, 4)
INTEGRAL_13 = (13, 13, {1, 2, 11, 12})


def switch_normalization(s, t):
    F2 = 1+A*(s+t)
    return s/F2, t/F2


def final_widths(s, t, l, opposite):
    alpha = A
    if opposite:
        s, t = switch_normalization(s, t)
        alpha = -A
    return alpha, t, moved_width_squared(alpha, s, t, l)


def local_values(old, P, j, k, l, opposite, p, modulus, cached=None):
    if cached is None:
        cached = {}
    for precision in PRECISIONS:
        try:
            base = p, precision
            if base not in cached:
                cached[base] = old_width_squared(old, P, j, p, precision)
            s = cached[base]
            key = p, precision, k
            if key not in cached:
                cached[key] = moved_width_squared(A, old.h**2, s, k)
            t = cached[key]
            alpha, u, w = final_widths(s, t, l, opposite)
            D = residual(alpha, u, w)
            v = D.valuation()
            if p**(D.cutoff-v) >= modulus:
                return v, D.unit*p**(v % 6) % modulus, s, t, u, w
        except InsufficientPrecision:
            continue
    raise InsufficientPrecision((j, k, l, p))


def nodal_value(q2, d2, k):
    return sum(comb(k,i)*q2**((k-i)//2)*d2**((i-1)//2) for i in range(1,k+1,2))


def nodal_poly(l, opposite):
    numerator, denominator = (-3*X, 4-3*X) if opposite else (3*X, 4)
    C = sum(comb(l,i)*numerator**((i-1)//2)*denominator**((l-i)//2)
            for i in range(1,l+1,2))
    # Retain the content separately. Some odd indices are divisible by a prime.
    return Poly(C,X)


@cache
def finite_resultant(H, k, l, opposite):
    """Compute psi_k only modulo the second nodal polynomial."""
    full = nodal_poly(l, opposite)
    content, C = full.primitive()
    field_poly = C.set_domain(QQ)
    def reduced(z):
        return z.rem(field_poly)

    x = Poly(6*H.denominator*(4-3*X), X, domain=QQ)
    a = Poly(-18*H.numerator, X, domain=QQ)
    b = Poly(-2*(9+2*X)*H.numerator, X, domain=QQ)
    a2, a4 = a+b, a*b
    y4 = reduced(4*x*(x+a)*(x+b))
    square_y4 = reduced(y4*y4)
    one = Poly(1,X,domain=QQ)
    zero = Poly(0,X,domain=QQ)

    @cache
    def psi(n):
        if n==0:
            return zero
        if n in (1,2):
            return one
        if n==3:
            return reduced(3*x**4+4*a2*x**3+6*a4*x*x-a4*a4)
        if n==4:
            return reduced(2*x**6+4*a2*x**5+10*a4*x**4-10*a4*a4*x*x-4*a2*a4*a4*x-2*a4**3)
        m = n//2
        if n%2:
            left = reduced(psi(m+2)*psi(m)**3)
            right = reduced(psi(m-1)*psi(m+1)**3)
            return reduced(left-right*square_y4 if m%2 else left*square_y4-right)
        return reduced(psi(m)*(psi(m+2)*psi(m-1)**2-psi(m-2)*psi(m+1)**2))

    denominator, remainder = psi(k).clear_denoms(convert=True)
    value = abs(int(resultant(C,remainder,X)))
    if not value:
        raise ArithmeticError("a common rational branch prevents the finite resultant certificate")
    fixed = abs(int(content*C.LC()*denominator))
    return C, remainder, value, fixed


def homogeneous(poly, n, d, modulus):
    return sum(int(c)*pow(n,i[0],modulus)*pow(d,poly.degree()-i[0],modulus)
               for i,c in poly.terms()) % modulus


@cache
def checked_factors(n):
    factors = factorint(n)
    if prod(p**e for p,e in factors.items()) != n or any(p>=2**64 or not isprime(p) for p in factors):
        raise ArithmeticError(f"incomplete or uncertified factorization for {n}")
    return tuple(sorted(map(int,factors)))


def support(old, P, j, k, l, opposite):
    H = old.h**2
    zero = abs(nodal_value(1/H,-A,k).numerator)
    infinity = abs(nodal_value(A*A/H-A/6,-A/6,k).numerator)
    C, remainder, value, fixed = finite_resultant(H,k,l,opposite)
    if not (zero and infinity):
        raise ArithmeticError("the first nodal condition vanishes identically")
    fixed *= abs(old.h.numerator*old.h.denominator*old.M.numerator*old.M.denominator)
    primes = set(checked_factors(fixed))
    gcds = []
    for chart, modulus in (("zero",zero),("pole",infinity),("ordinary",value)):
        common = 1
        if modulus != 1:
            n,d = residue_w(old,P,j,modulus)
            if chart=="zero":
                common = gcd(modulus,n)
            elif chart=="pole":
                common = gcd(modulus,d)
            else:
                common = gcd(modulus,homogeneous(C,n,d,modulus),homogeneous(remainder,n,d,modulus))
        primes.update(checked_factors(common))
        gcds.append(common)
    return sorted(p for p in primes if p>3 and p%4==3), gcds, value.bit_length()


def certify(old, P, j, k, l, opposite):
    primes, gcds, result_bits = support(old,P,j,k,l,opposite)
    rows = {}
    for p,m,allowed in relevant_tables(primes):
        v,r,*_ = local_values(old,P,j,k,l,opposite,p,m)
        rows[p] = [v%6,r]
        if not (v%6==0 if allowed is None else r in allowed):
            raise LocalObstruction(f"local obstruction at {p}")
    v,r,s,t,u,w = local_values(old,P,j,k,l,opposite,7,7)
    depths = [x.valuation() for x in (s,t,u,w,u-w)]
    if not (min(depths)>0 and old.h.numerator%7==0):
        raise ArithmeticError("the two formal seeds and nonzero output were not certified at 7")
    r13 = list(local_values(old,P,j,k,l,opposite,13,13)[:2])
    return {"indices":[j,k,l],"opposite_second":opposite,"inert_support":primes,
            "support_gcds":[str(g) for g in gcds],"resultant_bits":result_bits,"valuation_rows":rows,
            "v7_initial_moved_final_and_difference":depths,"readout_13":r13}


def scan(job):
    begin,count,ks,ls,opposite=job
    old,P=witness_seed()
    critical = {p:(p,m,a) for p,m,a in CRITICAL_TABLES}
    tables=[critical[p] for p in (7,3,2)]
    tables.extend(t for t in relevant_tables(()) if t[0] not in critical)
    tables.append(INTEGRAL_13)
    stages={p:0 for p,_,_ in tables}
    kept=[]
    unresolved=[]
    for j in range(2+2*begin,2+2*(begin+count),2):
        shared={}
        for k,l in product(ks,ls):
            try:
                for p,m,allowed in tables:
                    v,r,*_=local_values(old,P,j,k,l,opposite,p,m,shared)
                    if r not in allowed or p==13 and v%6:
                        break
                    stages[p]+=1
                else:
                    kept.append((j,k,l))
            except InsufficientPrecision:
                unresolved.append((j,k,l,p))
    return stages,kept,unresolved


def fingerprints(old, P, witnesses):
    """Use unordered normalized width squares to certify different positive points."""
    result = []
    for row in witnesses:
        j,k,l = row["indices"]
        opposite = row["opposite_second"]
        values = []
        for p in (101,103,107,109,127,131):
            _,_,_,_,u,w = local_values(old,P,j,k,l,opposite,p,p**8)
            if opposite:
                F2 = 1-A*(u+w)
                u,w = u/F2,w/F2
            values.append(tuple(sorted((z.valuation(),z.unit%p) for z in (u,w))))
        result.append(tuple(values))
    return result


def mixed_tripling_slope(S, H):
    """Small exact specialization used to check the slope is nonconstant."""
    M = 1+A*S
    a = (2*A-S/6)*H/M
    b = A*(A-S/6)*H**2/M**2
    T = H*((3+4*a+6*b-b*b)/(4*a*b+3*b*b+6*b-1))**2
    return T/(1+A*(S+T))


def exact_controls():
    old,P=witness_seed()
    assert mixed_tripling_slope(Fraction(0),old.h**2) != mixed_tripling_slope(Fraction(1),old.h**2)
    for j,k,l in product((2,4,18,882),(3,9,27),(3,7,13)):
        assert local_values(old,P,j,k,l,True,13,13)[:2] == (0,1)
    for j,k,l,opposite in ((2,3,3,False),(2,3,5,True),(4,5,3,True),(6,3,3,True)):
        Q=exact_multiple(old,P,j)
        w=square_root(old.scale/Q[0])
        F=square_root(old.M+A*w*w)
        Z=square_root(F*F-old.h**2*w*w/6)
        E=Curve.plane(-1,w)
        R=exact_multiple(E,E.seed(old.h,F,Z),k)
        t=E.scale/R[0]
        z=square_root(t)
        F=square_root(1+A*(w*w+t))
        Z=square_root(F*F-w*w*t/6)
        if opposite:
            E=Curve.plane(1,z/F)
            Q=E.seed(w/F,1/F,Z/F**2)
        else:
            E=Curve.plane(-1,z)
            Q=E.seed(w,F,Z)
        R=exact_multiple(E,Q,l)
        _,_,D=E.coordinates(R)
        for p,m,_ in CRITICAL_TABLES:
            v,r,s0,t0,u,w0=local_values(old,P,j,k,l,opposite,p,m)
            for ball,exact in ((s0,w*w),(t0,t),(u,E.h**2),(w0,E.scale/R[0])):
                assert ball.cutoff >= ball.valuation()+3
                assert not (ball-exact).unit
            normalized = D/Fraction(p)**(6*(v//6))
            assert r==normalized.numerator*pow(normalized.denominator,-1,m)%m


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count",type=int,default=0)
    parser.add_argument("--ks",nargs="+",type=int,default=[3,9,15,21,27,33])
    parser.add_argument("--ls",nargs="+",type=int,default=list(range(3,38,2)))
    parser.add_argument("--same",action="store_true",help="retain f=1 at the second switch")
    parser.add_argument("--at",nargs=3,type=int,action="append",default=[])
    parser.add_argument("--workers",type=int,default=10)
    parser.add_argument("--json",type=Path)
    args=parser.parse_args()
    if args.count<0 or args.workers<1 or any(k<3 or k%2==0 for k in args.ks+args.ls):
        parser.error("choose nonnegative count, a positive worker count and positive odd indices >=3")
    if any(j<2 or j%2 or min(k,l)<3 or k%2==0 or l%2==0 for j,k,l in args.at):
        parser.error("--at requires a positive even first index and two odd indices >=3")
    exact_controls()
    old,P=witness_seed()
    opposite=not args.same
    entries=list(map(tuple,args.at))
    scans=[]
    if args.count:
        jobs=[(i,min(300,args.count-i),args.ks,args.ls,opposite) for i in range(0,args.count,300)]
        with ProcessPoolExecutor(max_workers=min(len(jobs),args.workers)) as pool:
            scans=list(pool.map(scan,jobs))
        entries.extend(x for _,part,_ in scans for x in part)
    accepted=[]
    failures=[]
    unresolved=[]
    for j,k,l in dict.fromkeys(entries):
        try:
            accepted.append(certify(old,P,j,k,l,opposite))
        except LocalObstruction as error:
            failures.append([[j,k,l],str(error)])
        except ArithmeticError as error:
            unresolved.append([[j,k,l],str(error)])
    stages = {p:sum(s[p] for s,_,_ in scans) for p in scans[0][0]} if scans else {}
    data={"count":args.count,"ks":args.ks,"ls":args.ls,"opposite_second":opposite,
          "tested":args.count*len(args.ks)*len(args.ls),"stages":stages,
          "unresolved_precision":[x for _,_,part in scans for x in part],
          "failed_local":failures,"unresolved_certificate":unresolved,"witnesses":accepted}
    data["distinct_certified_width_pairs"] = len(set(fingerprints(old,P,accepted)))
    document=json.dumps(data,indent=2)+"\n"
    if args.json:
        args.json.write_text(document,encoding="utf-8")
    print(document,end="")


if __name__=="__main__":
    main()
