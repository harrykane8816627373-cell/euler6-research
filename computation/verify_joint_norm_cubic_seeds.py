#!/usr/bin/env python3
"""Couple the Gaussian and Eisenstein factor classes of an exact cubic sum."""

import argparse
import csv
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import primerange

from audit_elliptic_residuals import pari
from construct_gaussian_cubic_bridge import (multiply as gaussian_multiply, norm as gaussian_norm,
                                             power as gaussian_power, split_gaussian_prime)
from descend_four_block_difference import factored
from search_elliptic_quadruples import certify_candidate
from verify_eisenstein_lifts import multiply as eisenstein_multiply, power as eisenstein_power
from verify_joint_residuals import descend, local_failure


MODULI = ((2,16),(3,27),(7,7),(2,64),(3,81),(7,49))+tuple(
    (int(p),int(p)) for p in primerange(5,114) if p!=7
)
GAUSSIAN_UNITS = ((1,0),(-1,0),(0,1),(0,-1))


@cache
def gaussian_seeds(factors):
    seeds = {(1,0)}
    for p,e in factors:
        if p==2:
            options = (gaussian_power((1,1),e),)
        elif p%4==1:
            a,b = split_gaussian_prime(p)
            options = (gaussian_power((a,b),e),gaussian_power((a,-b),e))
        else:
            return ()
        seeds = {gaussian_multiply(w,pi) for w in seeds for pi in options}
    result = tuple(sorted({gaussian_multiply(w,unit) for w in seeds for unit in GAUSSIAN_UNITS}))
    assert all(gaussian_norm(w)==prod(p**e for p,e in factors) for w in result)
    return result


@cache
def gaussian_sixths(modulus):
    return {tuple(a%modulus for a in gaussian_power(z,6))
            for z in product(range(modulus),repeat=2)}


@cache
def eisenstein_sixths(modulus):
    return {eisenstein_power(z,6,modulus) for z in product(range(modulus),repeat=2)}


@cache
def gaussian_squared_images(seed,p,modulus):
    images = (gaussian_multiply(seed,z) for z in gaussian_sixths(modulus))
    return {(a*a%modulus,b*b%modulus) for a,b in images if a%p or b%p}


@cache
def eisenstein_images(seed,modulus):
    return {tuple(a%modulus for a in eisenstein_multiply(seed,z))
            for z in eisenstein_sixths(modulus)}


def joint_norm_report(factors,classes):
    support = tuple((p,e%6) for p,e in sorted(factors.items()) if e%6)
    D0 = prod(p**e for p,e in support)
    # For each placement of the Eisenstein primes the remaining product is the
    # norm of the Gaussian seed. Both residue images must use the same pair X,Y.
    rows = set()
    for row in classes:
        if row["extra_prime"] is not None:
            continue
        linear = tuple((p,e) for p,e in support if row["linear"]%p==0)
        assert prod(p**e for p,e in linear)==row["linear"]
        rows.update((g,tuple(row["seed"])) for g in gaussian_seeds(linear))
    initial = len(rows)
    steps = []
    for p,modulus in MODULI:
        keep = {(g,e) for g,e in rows if gaussian_squared_images(g,p,modulus)&eisenstein_images(e,modulus)}
        if len(keep)!=len(rows):
            steps.append({"p":p,"modulus":modulus,"remaining":len(keep)})
        rows = keep
        if not rows:
            break
    witnesses = sorted({tuple(sorted((abs(g[0]),abs(g[1])))) for g,_ in rows
                        if all(g) and g[0]**6+g[1]**6==D0})
    return {"sixth_free_residual":D0,"initial_pairs":initial,"steps":steps,
            "remaining_pairs":sorted(rows),"integer_sixth_witnesses":witnesses}


def rank_control(gp,D):
    k = -D**2
    program = f"E=ellinit([0,{k}]);r=ellrank(E);print([r[1],r[2],elltors(E)[1]]);quit(0);\n"
    lo,hi,torsion = json.loads(pari(gp,program,stack=192000000,timeout=35))
    counts = [[p,1+sum((y*y-x**3-k)%p==0 for x,y in product(range(p),repeat=2))]
              for p in (5,7) if D%p]
    return {"coefficient":str(k),"rank":[lo,hi],"torsion_order":torsion,
            "good_reduction_counts":counts}


def controls():
    D = 164634913
    X,Y,q = 44,117,5
    assert X**6+Y**6==D*q**6
    factors = dict(factored(D))
    status,classes = descend(factors)
    assert status=="unresolved"
    report = joint_norm_report(factors,classes)
    assert any(all((X*X%m,Y*Y%m) in gaussian_squared_images(g,p,m)&eisenstein_images(e,m)
                   for p,m in MODULI)
               for g,e in report["remaining_pairs"])
    return {"nonintegral_sixth_pair":["44/5","117/5"],**report}


def fixed_collision_report(counts,source):
    report = json.loads(counts.read_text(encoding="utf-8"))
    r,s = report["right_ratio"]
    with source.open(newline="",encoding="utf-8") as stream:
        rows = [tuple(map(int,row)) for row in csv.reader(stream)]
    assert len(rows)==report["hits"]
    complete = []
    for a,b,c,d,e,F in rows:
        assert F<=report["F_bound"] and d%r==e%s==0 and d//r==e//s
        assert gcd(d//r,report["coprime_scale_mod"])==1
        fixed = tuple(map(Fraction,(F,a,b,c)))
        pair = tuple(map(Fraction,(d,e)))
        complete.append(certify_candidate(fixed,pair))
    return {**report,"certified_primitive_solutions":sorted(set(complete))}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("counts",type=Path)
    parser.add_argument("--gp")
    parser.add_argument("--fixed-search",nargs=2,type=Path,metavar=("COUNTS_JSON","RESULT_CSV"))
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    counters = json.loads(args.counts.read_text(encoding="utf-8"))
    with args.input.open(newline="",encoding="utf-8") as stream:
        inputs = [tuple(map(int,row)) for row in csv.reader(stream)]
    assert len(inputs)==len(set(inputs))==counters["emitted"]
    outcomes = Counter()
    kept = []
    for U,V,D in inputs:
        assert 1<=V<U<=counters["bound"] and gcd(U,V)==1
        assert isqrt(U)**2!=U or isqrt(V)**2!=V
        L,Q = U+V,U*U-U*V+V*V
        assert D==L*Q==U**3+V**3
        factors = dict(Counter(dict(factored(L)))+Counter(dict(factored(Q))))
        if local_failure(D,factors):
            outcomes["local_failure_after_prefilter"] += 1
            continue
        status,classes = descend(factors)
        outcomes[status] += 1
        if status!="unresolved":
            continue
        row = {"D":D,"cube_bases":[U,V],"cubic_bases_already_squares":[x for x in (U,V) if isqrt(x)**2==x],
               "factors":sorted(factors.items()),"eisenstein_classes":classes,
               "joint_norm":joint_norm_report(factors,classes)}
        kept.append(row)
    if args.gp:
        for row in kept:
            if row["cubic_bases_already_squares"]:
                row["independent_elliptic_quotient"] = rank_control(args.gp,row["joint_norm"]["sixth_free_residual"])
    report = {"search":counters,"stages":dict(outcomes),"eisenstein_survivors":kept,
              "denominator_control":controls()}
    if args.fixed_search:
        fixed = fixed_collision_report(*args.fixed_search)
        assert any(fixed["right_ratio"] in map(list,r["joint_norm"]["integer_sixth_witnesses"]) for r in kept)
        report["fixed_collision_left_search"] = fixed
    output = json.dumps(report,indent=2)+"\n"
    if args.json:
        args.json.write_text(output,encoding="utf-8")
    print(output,end="")


if __name__=="__main__":
    main()
