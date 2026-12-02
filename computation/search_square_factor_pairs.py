#!/usr/bin/env python3
"""Recover exact square remainders from factored four-term sixth-power shapes."""

import argparse
import json
from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd, prod
from pathlib import Path

from sympy import factorint, integer_nthroot, primerange

from audit_four_square_moment import local_sixth
from search_elliptic_quadruples import certify_candidate


CUBE_FILTERS = [(m,{j**3%m for j in range(m)}) for m in (13,19,31,37,43)]


def shape_rows(base,low,high):
    if base==2:
        common = range(21,high+1,21)
        unit_both = [a for a in range(1,high+1) if gcd(a,21)==1]
        unit_three = [a for a in range(7,high+1,7) if a%3]
        unit_seven = [a for a in range(3,high+1,3) if a%7]
        for a,b,c in combinations_with_replacement(common,3):
            for d in unit_both:
                if max(c,d)>=low and gcd(a,b,c,d)==1:
                    yield tuple(sorted((a,b,c,d)))
        for a,b in combinations_with_replacement(common,2):
            for c,d in product(unit_three,unit_seven):
                if max(b,c,d)>=low and gcd(a,b,c,d)==1:
                    yield tuple(sorted((a,b,c,d)))
        return
    place = {6:7,14:3,42:None}[base]
    for d in range(low,high+1):
        if place is None:
            triples = combinations_with_replacement(range(1,d+1),3)
        elif d%place:
            triples = combinations_with_replacement(range(place,d,place),3)
        else:
            triples = (tuple(sorted((a,b,c)))
                       for a,b in combinations_with_replacement(range(place,d+1,place),2)
                       for c in range(1,d) if c%place)
        for a,b,c in triples:
            if gcd(a,b,c,d)==1:
                yield a,b,c,d


def factor_pairs(base,shape_factors):
    """Allocate the powers supported on the fixed multiplier to one factor."""
    factors = dict(shape_factors)
    for p in (2,3,7):
        if base%p==0:
            factors[p] = factors.get(p,0)+(4 if p==2 else 6)
    twos = 2**factors.pop(2)
    fixed = [(twos,1)]
    for p in (3,7):
        if base%p==0:
            block = p**factors.pop(p)
            fixed = [(a*block,b) for a,b in fixed]+[(a,b*block) for a,b in fixed]
    divisors = [1]
    for p,e in factors.items():
        divisors = [d*p**j for d in divisors for j in range(e+1)]
    total = prod(p**e for p,e in factors.items())
    for a,b in fixed:
        for d in divisors:
            yield a*d,b*(total//d)


def extra_local_cube(y,p):
    power = p**3
    if not y or y%power:
        return False
    while y%power==0:
        y //= power
    return y%({3:9,7:7}[p]) in ({3:(1,8),7:(1,6)}[p])


def search(base,low,high,relax_extra=False):
    counts = Counter(shapes=0,factor_pairs=0,after_extra_local=0,exact_cube_tests=0)
    hits = []
    sixths = [j**6 for j in range(high+1)]
    extra = {2:(3,7),6:(7,),14:(3,),42:()}[base]
    primes = tuple(int(p) for p in primerange(5,500) if p!=7)
    for shape in shape_rows(base,low,high):
        counts["shapes"] += 1
        d = sum(sixths[t] for t in shape)
        factors = {int(p):int(e) for p,e in factorint(d).items()}
        for left,right in factor_pairs(base,factors):
            counts["factor_pairs"] += 1
            y = abs(left-right)
            if not relax_extra and any(not extra_local_cube(y,p) for p in extra):
                continue
            counts["after_extra_local"] += 1
            total = left+right
            if total%9 not in (1,8) or total%7 not in (1,6):
                continue
            if any(total%m not in residues for m,residues in CUBE_FILTERS):
                continue
            counts["exact_cube_tests"] += 1
            f,exact = integer_nthroot(total,3)
            if not exact:
                continue
            f = int(f)
            terms = tuple(base*t for t in shape)
            assert f**6-sum(t**6 for t in terms)==y*y
            failed = [p for p in (2,3,7) if not local_sixth(y*y,p)]
            assert gcd(f,42)==1 and (not failed or relax_extra and all(p in extra for p in failed))
            assert left*right==base**6*d//4 and gcd(f,*terms)==1
            bad = next((p for p in primes if not local_sixth(y*y,p)),None)
            history = {"F":f,"shape":shape,"Y":y,"failed_at_2_3_7":failed,"first_other_tested_bad_prime":bad,
                       "factor_pair":[left,right],"D":d}
            root,cube = integer_nthroot(y,3)
            if cube:
                history["counterexample"] = certify_candidate((f,*terms[:3]),(terms[3],int(root)))
            hits.append(history)
    return {"base":base,"height":[low,high],"relax_extra_local_cube":relax_extra,
            "counts":dict(counts),"hits":sorted(hits,key=lambda hit:hit["F"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base",type=int,choices=(2,6,14,42))
    parser.add_argument("height",type=int)
    parser.add_argument("--low-height",type=int,default=1)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--relax-extra",action="store_true")
    args = parser.parse_args()
    if not 1<=args.low_height<=args.height:
        parser.error("invalid shape height window")
    report = search(args.base,args.low_height,args.height,args.relax_extra)
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(report["counts"],len(report["hits"]))


if __name__=="__main__":
    main()
