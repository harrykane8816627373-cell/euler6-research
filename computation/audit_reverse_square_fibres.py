#!/usr/bin/env python3
"""Audit rational fixed coordinates, Pythagorean legs, and signed cubic anchors."""

import argparse
import csv
import json
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import factorint, integer_nthroot, primerange

from verify_eisenstein_lifts import first_extra_obstruction, lifting_classes
from verify_joint_residuals import descend, factor_in_gp, local_failure, valuation_unit


def signed_cube_sums(D, factors, denominator_factors):
    """Enumerate signed pairs of rational cubes with the given denominators."""
    for q, extra in enumerate(denominator_factors, 1):
        exponents = factors.copy()
        for p,e in extra.items():
            exponents[p] = exponents.get(p,0) + 3*e
        N = D*q**3
        cap = int(integer_nthroot(4*N,3)[0])
        sums = [1]
        for p,e in exponents.items():
            powers = [p**i for i in range(e+1) if p**i<=cap]
            sums = [s*p_power for s in sums for p_power in powers if s*p_power<=cap]
        for S in sums:
            T,r = divmod(4*(N//S)-S*S,3)
            if r:
                continue
            delta = isqrt(T)
            if delta*delta!=T or (S-delta)%2:
                continue
            u,v = (S+delta)//2,(S-delta)//2
            if gcd(u,v,q)==1:
                assert u**3+v**3==N
                yield u,v,q


def ratio_report(source, stats, gp, cube_denominator):
    meta = json.loads(stats.read_text(encoding="utf-8"))
    F,A,bound = (meta[k] for k in ("F","A","denominator_bound"))
    with source.open(newline="",encoding="utf-8") as stream:
        rows = [tuple(map(int,row)) for row in csv.reader(stream)]
    assert len(rows)==len(set(rows))==meta["emitted"]
    for q,b,c,D in rows:
        assert 1<=q<=bound and gcd(q,42*31)==gcd(q,b,c)==1
        assert 0<b<q*F and b%42==0 and 0<c<q*F and (c%42!=0 or c>=b)
        assert D==(q*F)**6-(q*A)**6-b**6-c**6>0
    factors = factor_in_gp(sorted({row[-1] for row in rows}),gp)
    stages = Counter()
    pending = []
    cubic = []
    qf = [factorint(q) for q in range(1,cube_denominator+1)]
    for q,b,c,D in rows:
        fs = factors[D]
        assert prod(p**e for p,e in fs.items())==D
        if local_failure(D,fs):
            stages["local_failure_after_prefilter"] += 1
            continue
        status,classes = descend(fs)
        stages[status] += 1
        if status=="unresolved":
            pending.append({"q":q,"B":b,"C":c,"residual":str(D),"remaining_classes":classes})
        if qf:
            for u,v,d in signed_cube_sums(D,fs,qf):
                cubic.append({"q":q,"B":b,"C":c,"residual":str(D),"cube_denominator":d,
                              "cube_numerators":[str(u),str(v)],"positive":v>0,"descent":status})
    return {**meta,"after_prefilter":dict(stages),"unresolved":pending,
            "cube_denominator_bound":cube_denominator,"cubic_points":cubic}


def leg_fibres(triples, cap, prime_bound, gp):
    primes = [p for p in primerange(5,prime_bound) if p%4==3]
    early = []
    candidates = 0
    for m,n,F,A,B,N in triples:
        assert F*F==A*A+B*B and F*A*B==42**3*N
        upper = min(cap,int(integer_nthroot(3*N*N-1,6)[0]))
        for c in range(1,upper+1):
            if gcd(c,42)!=1:
                continue
            candidates += 1
            D = 3*N*N-c**6
            if local_failure(D,{}) or any(D%p==0 and valuation_unit(D,p)[0]%6 for p in primes):
                continue
            early.append((F,A,B,N,c,D))
    factors = factor_in_gp(sorted({row[-1] for row in early}),gp)
    rows = []
    for F,A,B,N,c,D in early:
        fs = factors[D]
        assert prod(p**e for p,e in fs.items())==D
        if local_failure(D,fs):
            continue
        status,classes = descend(fs)
        reduced = {p:e%6 for p,e in fs.items() if e%6}
        obstructing_primes = []
        if status=="original_extra_primes":
            obstructing_primes = [first_extra_obstruction(reduced,linear,seed)
                                  for linear,_,seed in lifting_classes(reduced)]
        rows.append({"F":F,"A":A,"B":B,"N":str(N),"C":42*c,"residual_divided_by_42_to_6":str(D),
                     "factors":{str(p):e for p,e in sorted(fs.items())},
                     "descent":status,"remaining_classes":classes,"obstructing_primes":obstructing_primes})
    return {"triples":[row[:5]+(str(row[5]),) for row in triples],
            "normalized_c_bound":cap,"candidates":candidates,"partial_local":len(early),
            "fully_local":rows}


def pythagorean(m,n):
    return m*m+n*n,m*m-n*n,2*m*n


def pythagorean_report(gp):
    single = []
    m = 42**3//2
    for n in range(1,151):
        if gcd(n,42)!=1 or n%7 not in (1,6):
            continue
        F,A,B = pythagorean(m,n)
        single.append((m,n,F,A,B,F*A*B//42**3))
    divided = []
    for m in range(2,901):
        for n in range(1,m):
            if (m-n)%2==0 or m*n%4 or gcd(m,n)!=1:
                continue
            F,A,B = pythagorean(m,n)
            if A*B%42**3:
                continue
            N = F*A*B//42**3
            if gcd(N,6)==1 and N%7 in (1,6):
                divided.append((m,n,F,A,B,N))
    divided.sort(key=lambda r:r[2])
    return {"one_leg":leg_fibres(single,250,1800,gp),
            "distributed":leg_fibres(divided,3500,300,gp)}


def cubic_anchor(F,A,B,r,C):
    """Use the tangent at a signed cubic point to get two positive cubics."""
    C = Fraction(C)
    t = C*C
    assert F**6-A**6-B**6==r**3 and 0<2*t**3<r**3
    U = r*(r**3-2*t**3)/(r**3+t**3)
    V = t*(2*r**3-t**3)/(r**3+t**3)
    assert min(U,V)>0 and U**3+V**3==F**6-A**6-B**6-C**6
    D = int((F**6-A**6-B**6-C**6)*C.denominator**6)
    return {"coords":[F,A,B,str(C)],"r":r,"cube_bases":[str(U),str(V)],
            "first_local_failure":local_failure(D,factorint(D))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--ratio",nargs=3,metavar=("RESULT_CSV","SUMMARY_JSON","CUBE_DENOMINATOR"),
                        action="append",default=[])
    parser.add_argument("--anchor-run",type=Path)
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    ratios = []
    for source,stats,bound in args.ratio:
        if int(bound)<0:
            parser.error("cube denominator bounds must be nonnegative")
        ratios.append(ratio_report(Path(source),Path(stats),args.gp,int(bound)))
    report = {"ratios":ratios,"pythagorean":pythagorean_report(args.gp),
              "cubic_anchor_controls":[cubic_anchor(19,15,18,118,2),
                                       cubic_anchor(169,27,138,25402,2)]}
    if args.anchor_run:
        report["cube_anchor_run"] = json.loads(args.anchor_run.read_text(encoding="utf-8"))
    output = json.dumps(report,indent=2)+"\n"
    if args.json:
        args.json.write_text(output,encoding="utf-8")
    print(output,end="")


if __name__=="__main__":
    main()
