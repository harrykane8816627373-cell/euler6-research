#!/usr/bin/env python3
"""Sieve a cyclic cubic orbit for either square, with exact good-prime zero and pole charts."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path

import numpy as np
from sympy import primerange

from kq_local_points import Ball, InsufficientPrecision, rational_multiple
from verify_equal_leg_cubic_seeds import cube_root, valuation_unit
from verify_kq_three_cosets import add


def exact(n, U, V, W):
    B = U*V*W//2
    P = Fraction(U*V), Fraction(-U*V*(U+V), 2)
    Q = rational_multiple((0,0,B*B),P if n>0 else (P[0],-P[1]),abs(n))
    u = cube_root((B+Q[1])/(U*U*V))
    v = cube_root((B-Q[1])/(U*V*V))
    assert u is not None and v is not None and U*u**3+V*v**3==W
    return u,v


def depth_and_unit(n, prime, B, P):
    for digits in (12,24,48,96,192):
        lift = lambda x: Ball.rational(prime,x,digits)
        try:
            x,y=rational_multiple(tuple(map(lift,(0,0,B*B))),tuple(map(lift,P)),n)
            z=-x/y
            assert z.valuation()>0
            if z.cutoff>z.v:
                return z.v,z.unit%prime
        except InsufficientPrecision:
            continue
    raise ArithmeticError(f"cannot determine formal depth at {prime}")


def local_masks(U,V,W,p):
    B=U*V*W//2
    P=U*V,-U*V*(U+V)//2
    seed=P[0]%p,P[1]%p
    square=np.zeros(p,dtype=bool)
    square[[x*x%p for x in range(p)]]=True
    masks=[[],[]]
    modes=[]
    Q=None
    while True:
        if Q is None:
            vals=(0,0)
            mode=1
        else:
            X,Y=Q
            vals=(V*(B+Y)%p,U*(B-Y)%p)
            mode=2 if vals[0]==0 else 3 if vals[1]==0 else 0
        modes.append(mode)
        for i in (0,1):
            masks[i].append(square[vals[i]])
        Q=add(Q,seed,p)
        if Q is None:
            break
    order=len(modes)
    depth,unit=depth_and_unit(order,p,B,P)
    return order,tuple(map(np.asarray,masks)),np.asarray(modes,dtype=np.int8),square,depth,unit


def refine_square(ns, side, p, U,V, data):
    order,masks,modes,square,depth,unit=data
    residue=ns%order
    kept=masks[side][residue].copy()
    mode=modes[residue]
    removed=0
    # 1 is infinity, 2 is -T with u=0, and 3 is T with v=0.
    for chart in (1,2+side):
        target=np.flatnonzero((mode==chart)&kept)
        if not len(target):
            continue
        scale=1 if chart==1 else 3
        values=scale*ns[target]
        assert not np.any(values%order)
        values=values//order
        unit_z=unit*pow(scale,-1,p)%p
        par=np.full(len(values),depth%2,dtype=bool)
        while np.any(divisible:=values%p==0):
            values[divisible]//=p
            par[divisible]=~par[divisible]
        factor=((-V,U)[side] if chart==1 else (V,-U)[side])*unit_z%p
        allowed=~par & square[(values%p)*factor%p]
        new_rejections=int(np.count_nonzero(~allowed))
        removed+=new_rejections
        kept[target]=allowed
    return ns[kept],removed


def is_local_square(x,p):
    a,m=valuation_unit(x.numerator,p)
    b,n=valuation_unit(x.denominator,p)
    return (a-b)%2==0 and pow(m*pow(n,-1,p)%p,(p-1)//2,p)==1


def controls(rows):
    odd_good=Counter()
    tests=0
    for row in rows[:6]:
        U,V,W=(row[k] for k in "UVW")
        ns=np.array([-8,-5,-2,1,4,7,10],dtype=np.int64)
        exact_points=[exact(int(n),U,V,W) for n in ns]
        for i,n in enumerate(ns):
            assert [is_local_square(v,3) for v in exact_points[i]]==[n%2==0,n%2==1]
        for p in map(int,primerange(5,300)):
            if U*V*W%p==0:
                continue
            data=local_masks(U,V,W,p)
            for side in (0,1):
                actual,_=refine_square(ns,side,p,U,V,data)
                expected=[int(n) for n,q in zip(ns,exact_points) if is_local_square(q[side],p)]
                assert actual.tolist()==expected
                tests+=len(ns)
                modes=data[2][ns%data[0]]
                for m in modes:
                    odd_good[int(m)]+=1
    return {"local_decisions":tests,"chart_counts":dict(odd_good)}


def sieve(row,H,prime_limit):
    a,b,U,V,W=(row[k] for k in ("a","b","U","V","W"))
    assert a%84==0 and gcd(a,b)==1 and U==b*b+2*a*a and W==b*b-a*a and V==U+W
    D=U*b**6+V*a**6
    assert isqrt(D)**2!=D and gcd(D,6*a*b*(a*a+b*b)*U*V*W)==1
    small=[p for p in map(int,primerange(5,prime_limit+1)) if valuation_unit(D,p)[0]%2]
    values=[np.arange(-H+((t+H)%6),H+1,6,dtype=np.int64) for t in (4,1)]
    # Every odd-valuation prime in D must divide n/4 when n is a multiple of four.
    before=len(values[0])
    if small:
        modulus=prod(small)
        if modulus>H:
            values[0]=values[0][values[0]%4!=0]
        else:
            values[0]=values[0][(values[0]%4!=0)|(values[0]%modulus==0)]
    initial_removed=before-len(values[0])
    steps=[]
    for p in map(int,primerange(5,prime_limit+1)):
        if U*V*W%p==0:
            continue
        data=local_masks(U,V,W,p)
        row_counts=[]
        for side in (0,1):
            values[side],refined=refine_square(values[side],side,p,U,V,data)
            row_counts.append([len(values[side]),refined])
        steps.append([p,data[0],data[4],data[5],*row_counts])
        assert -2 in values[0] and 1 in values[1]
        if len(values[0])==len(values[1])==1:
            break
    return {"a":a,"b":b,"tested_good_odd_primes_of_D":small,
            "initial_D_mask_rejections":initial_removed,
            "steps":steps,"u_candidates":values[0].tolist(),"v_candidates":values[1].tolist()}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fibres",type=Path)
    parser.add_argument("--height",type=int,default=10**7)
    parser.add_argument("--prime-bound",type=int,default=300)
    parser.add_argument("--json",type=Path,required=True)
    args=parser.parse_args()
    if not 2<=args.height<=10**8:
        parser.error("height must be between 2 and 10^8 for this array implementation")
    rows=json.loads(args.fibres.read_text(encoding="utf-8"))
    positive=controls(rows)
    results=[sieve(r,args.height,args.prime_bound) for r in rows]
    counts={"resolved_boxes":sum(r["u_candidates"]==[-2] and r["v_candidates"]==[1] for r in results),
            "stages":sum(len(r["steps"]) for r in results),
            "initial_D_mask_rejections":sum(r["initial_D_mask_rejections"] for r in results),
            "formal_chart_rejections":sum(step[i][1] for r in results for step in r["steps"] for i in (4,5))}
    outcome={"height":args.height,"prime_bound":args.prime_bound,"control":positive,"counts":counts,"rows":results}
    args.json.write_text(json.dumps(outcome,indent=2)+"\n",encoding="utf-8")
    print(counts)
if __name__=="__main__":
    main()
