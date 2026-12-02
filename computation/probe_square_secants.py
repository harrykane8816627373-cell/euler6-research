#!/usr/bin/env python3
"""Test two-ended cubic interpolation on lines through exact square seeds."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import comb, gcd, isqrt
from pathlib import Path

from sympy import integer_nthroot

from search_elliptic_quadruples import certify_candidate

DATA = Path(__file__).with_name("data")
SQUARE_RESIDUES = [(p,{i*i%p for i in range(p)}) for p in (31,37,41,43,47,53)]


def seed_rows():
    data = json.loads((DATA/"exact_square_frontiers.json").read_text(encoding="utf-8"))
    return sorted(set(tuple(s["row"][:6]) for mode in ("auxiliary","local") for s in data[mode]["squares"]))


def coefficients(a,b):
    powers = [([u**i for i in range(7)],[v**i for i in range(7)]) for u,v in zip(a,b)]
    return [comb(6,i)*(powers[0][0][6-i]*powers[0][1][i]
                        -sum(u[6-i]*v[i] for u,v in powers[1:])) for i in range(7)]


def remainder(coeff,p,q,contact):
    _,c1,c2,c3,c4,c5,_ = coeff
    if contact=="2,2":
        k = 2*p*q
        a,b,c,d = k*p,q*c1,p*c5,k*q
        return k*k*c2-b*b-2*a*c,k*k*c3-2*a*d-2*b*c,k*k*c4-c*c-2*b*d
    k = 8*p**3
    a,b,c,d = k*p,4*p*p*c1,4*p*p*c2-c1*c1,k*q
    return k*k*c3-2*a*d-2*b*c,k*k*c4-c*c-2*b*d,k*k*c5-2*c*d


def roots(coeff):
    c,b,a = coeff
    if not a:
        if b:
            return {Fraction(-c,b)}
        return set() if c else None
    d = b*b-4*a*c
    if d<0 or any(d%p not in squares for p,squares in SQUARE_RESIDUES):
        return set()
    h = isqrt(d)
    return {Fraction(-b-h,2*a),Fraction(-b+h,2*a)} if h*h==d else set()


def controls():
    h = (1,1,2,3)
    base = [sum(h[i]*h[j] for i in range(4) for j in range(4) if i+j==k) for k in range(7)]
    for offset,contact in ((2,"2,2"),(3,"3,1")):
        coeff = base.copy()
        for i,d in enumerate((2,-3,1)):
            coeff[offset+i] += d
        assert roots(remainder(coeff,1,3,contact))=={1,2}
    assert roots((1,0,0))==set() and roots((0,0,0)) is None


def search():
    controls()
    source = seed_rows()
    bases = {row[:5] for row in source}
    counts = {name:Counter() for name in ("2,2","3,1")}
    hits = {}
    for seed in source:
        a,p = seed[:5],seed[5]
        candidates = set()
        for end in set(source[:20]+[seed]+source[-2:]):
            for order in set(permutations(end[1:5])):
                for signs in product((-1,1),repeat=4):
                    b = (end[0],*(u*s for u,s in zip(order,signs)))
                    if a!=b:
                        candidates.add((b,end[5]))
        for i in range(1,5):
            for s in (-1,1):
                candidates.add((tuple(int(k==0)+s*int(k==i) for k in range(5)),0))
        for b,y in sorted(candidates):
            coeff = coefficients(a,b)
            assert coeff[0]==p*p and coeff[6]==y*y
            for q in (y,-y) if y else (0,):
                for contact in ("2,2","3,1") if y else ("3,1",):
                    row = counts[contact]
                    row["lines_and_signs"] += 1
                    possible = roots(remainder(coeff,p,q,contact))
                    if possible is None:
                        row["identical_square"] += 1
                        continue
                    for t in sorted(possible-{0}):
                        row["nonendpoint_rational_roots"] += 1
                        point = [abs(x*t.denominator+z*t.numerator) for x,z in zip(a,b)]
                        if not all(point):
                            continue
                        g = gcd(*point)
                        core = (point[0]//g,*sorted(u//g for u in point[1:]))
                        n = core[0]**6-sum(u**6 for u in core[1:])
                        if n<=0:
                            continue
                        r = isqrt(n)
                        assert r*r==n
                        if core not in bases:
                            record = {"row":(*core,r),"seed":a,"other_endpoint":b,
                                      "right_sign":q,"contact":contact,"parameter":str(t)}
                            root,exact = integer_nthroot(r,3)
                            if exact:
                                record["counterexample"] = certify_candidate(core[:4],(core[4],int(root)))
                            hits.setdefault(core,record)
    return {"source_rows":len(source),"compact_endpoints":20,"counts":{k:dict(v) for k,v in counts.items()},
            "new_square_seeds":[hits[k] for k in sorted(hits)]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    result = search()
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result["counts"],len(result["new_square_seeds"]))


if __name__=="__main__":
    main()
