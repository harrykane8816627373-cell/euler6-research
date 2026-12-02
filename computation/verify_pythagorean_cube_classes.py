#!/usr/bin/env python3
"""Check the five cube classes linking Pythagorean products and a sixth-power triple."""

import argparse
import csv
import json
import subprocess
from functools import cache
from itertools import product
from math import gcd, prod
from pathlib import Path

from sympy import nthroot_mod, primerange, sqrt_mod

from audit_elliptic_residuals import pari
from descend_four_block_difference import factored


SMALL_MODULI = ((2,6),(3,4),(7,2))
BASE_PRIMES = tuple(int(p) for p in primerange(5,114) if p!=7)
DEGREES = (1,1,1,1,2)


def five_blocks(o,e):
    return o,2*e,o+e,o-e,o*o+e*e


def allocations(factors):
    support = [(p,e%3) for p,e in factors if e%3]
    for indices in product(range(5),repeat=len(support)):
        if len(set(indices))<3:
            continue
        coefficients = tuple(prod(p**e for (p,e),i in zip(support,indices) if i==j)
                             for j in range(5))
        if coefficients[4]==1 and (coefficients[0]==1 or coefficients[1]==1):
            continue
        yield coefficients


@cache
def small_samples(p,k):
    modulus = p**k
    if p==2:
        pairs = product(range(1,modulus,2),range(0,modulus,2))
    else:
        pairs = ((o,e) for o,e in product(range(modulus),repeat=2) if o%p or e%p)
    return {tuple(t%modulus for t in five_blocks(o,e)) for o,e in pairs}


@cache
def cube_residues(c,modulus):
    return {c*pow(t,3,modulus)%modulus for t in range(modulus)}


def passes_small(coefficients,p,k):
    modulus = p**k
    images = [cube_residues(c%modulus,modulus) for c in coefficients]
    return any(all(t in image for t,image in zip(row,images)) for row in small_samples(p,k))


@cache
def direction_samples(p,support):
    if support==-1:
        pairs = [(r,1) for r in range(p)]+[(1,0)]
    elif support==4:
        pairs = [(int(r),1) for r in sqrt_mod(-1,p,all_roots=True)]
    else:
        pairs = [((0,1),(1,0),(-1,1),(1,1))[support]]
    d = gcd(p-1,3)
    exponent = (p-1)//d
    scale_classes = tuple(map(int,nthroot_mod(1,d,p,all_roots=True)))
    return {tuple(pow(v%p,exponent,p)*c**degree%p
                  for v,degree in zip(five_blocks(o,e),DEGREES))
            for o,e in pairs for c in scale_classes}


def passes_prime(coefficients,p):
    support = next((i for i,c in enumerate(coefficients) if c%p==0),-1)
    exponent = (p-1)//gcd(p-1,3)
    classes = tuple(pow(c%p,exponent,p) for c in coefficients)
    return any(all(v==0 or v==c for v,c in zip(row,classes))
               for row in direction_samples(p,support))


def audit_support(factors):
    rows = list(allocations(factors))
    initial = len(rows)
    trace = []
    for p,k in SMALL_MODULI:
        survivors = [row for row in rows if passes_small(row,p,k)]
        if len(survivors)!=len(rows):
            trace.append([p,k,len(survivors)])
        rows = survivors
    for p in dict.fromkeys((*BASE_PRIMES,*(p for p,_ in factors if p not in (2,3,7)))):
        if not rows:
            break
        survivors = [row for row in rows if passes_prime(row,p)]
        if len(survivors)!=len(rows):
            trace.append([p,1,len(survivors)])
        rows = survivors
    return {"initial_classes":initial,"steps":trace,"remaining_classes":rows}


def ranks(gp,constants):
    program = (f"foreach({list(constants)},k,E=ellinit([0,k]);r=ellrank(E);"
               "print([k,r[1],r[2],elltors(E)[1]]));quit(0);\n")
    return [json.loads(line) for line in pari(gp,program,stack=192000000,timeout=35).splitlines()]


def quotient_audit(gp,W):
    coefficients = (-4*W**2,4*W**2,16*W**4)
    rows = []
    for k in coefficients:
        try:
            row, = ranks(gp,[k])
        except (ArithmeticError,subprocess.TimeoutExpired) as error:
            rows.append({"coefficient":str(k),"error":type(error).__name__})
            continue
        _,lo,hi,torsion = row
        excluded = hi==0 and torsion==(1 if k<0 else 3)
        rows.append({"coefficient":str(k),"rank":[lo,hi],"torsion_order":torsion,"excluded":excluded})
        if excluded:
            break
    return rows


def controls(gp):
    rows = ranks(gp,(-1,-16,-1728,-6912))
    assert rows==[[-1,0,0,2],[-16,0,0,1],[-1728,0,0,2],[-6912,0,0,1]]
    test = (1,4,3,1,5)
    assert test in audit_support(factored(60))["remaining_classes"]
    return {"small_mordell_curves":rows,"primitive_pythagorean_product":[5,3,4,60],
            "cube_classes":test}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("counts",type=Path)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    counters = json.loads(args.counts.read_text(encoding="utf-8"))
    rows = []
    with args.input.open(newline="",encoding="utf-8") as stream:
        matches = [tuple(map(int,row)) for row in csv.reader(stream)]
    assert len(matches)==len(set(matches))==counters["hits"]
    for a,b,c,W in matches:
        assert 1<=a<=b<=c<=counters["bound"] and gcd(a,b,c)==1
        assert gcd(42,a*b*c)==1 and a**6+b**6+c**6==3*W**2
        factors = factored(W)
        support_size = sum(e%3!=0 for _,e in factors)
        row = {"three_terms":[a,b,c],"W":W,"factors":factors,"cube_support_size":support_size,
               "status":"fewer_than_three_support_primes"}
        if support_size>=3:
            report = audit_support(factors)
            quotients = quotient_audit(args.gp,W)
            status = ("cube_class_obstruction" if not report["remaining_classes"] else
                      "rank_zero_quotient" if any(q.get("excluded") for q in quotients) else "unresolved")
            row.update({"class_sieve":report,"quotients":quotients,"status":status})
        rows.append(row)
    output = json.dumps({"search":counters,"controls":controls(args.gp),"triples":rows},indent=2)+"\n"
    if args.json:
        args.json.write_text(output,encoding="utf-8")
    print(output,end="")


if __name__=="__main__":
    main()
