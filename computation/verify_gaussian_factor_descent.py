#!/usr/bin/env python3
"""Derive required unscanned prime factors from the quadratic and quartic factors."""

import argparse
import json
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import factorint, isprime

from audit_elliptic_residuals import pari
from search_gaussian_multisection import witness_seed
from search_gaussian_projective_ratio import projective_lines, residue_table
from search_gaussian_valuation_lattices import lifted_roots, row_signature
from sieve_gaussian_ratio_lattices import integer_signature, split_unit, unit_class


PROBES = (3,19,17,5,7,31,2,13,43,67,73,79,139,223)


def factors(x, y):
    s,t = x*x,y*y
    return s+t,s*s-s*t+t*t


def quadratic_character(a, p):
    return 1 if pow(a%p,(p-1)//2,p)==1 else -1


def class_of(value, p):
    v,u = split_unit(value,p)
    return v%2,u%8 if p==2 else quadratic_character(u,p)


def allowed_squareclasses(p, v, unit):
    """Necessary local (valuation parity, quadratic unit class) for each factor."""
    e = v%6
    key = (e,unit_class(unit,p))
    result = [set(),set()]
    if p==2:
        pairs = [(x,1) for x in range(16)]+[(1,y) for y in range(0,16,2)]
        for x,y in pairs:
            if integer_signature(x**6+y**6,p)!=key:
                continue
            for a,part in zip(result,factors(x,y)):
                a.add(class_of(part,p))
        return result

    if e:
        directions = [(r,1) for r in lifted_roots(p,1)[1]] if p%4==1 else []
    else:
        directions = projective_lines(p,residue_table(p,key))
    for x,y in directions:
        U,V = factors(x,y)
        for a,part,other in ((result[0],U,V),(result[1],V,U)):
            if part%p:
                a.add((0,quadratic_character(part,p)))
            else:
                assert other%p
                # The other factor is a unit, so the stripped unit of this
                # factor is determined up to a square by that of the full sum.
                a.add((e%2,quadratic_character(unit*other,p)))
    return result


def candidate_classes(valuations, two_adic_exponent):
    odd = [p for p,v,_ in valuations if v%2]
    mandatory = prod(p for p in odd if p%12==5)
    if two_adic_exponent%2:
        mandatory *= 2
    optional = [p for p in odd if p%12==1]
    products = [1]
    for p in optional:
        products.extend(p*d for d in list(products))
    return sorted(mandatory*d for d in products),sorted(products)


def analyze(row):
    old,P = witness_seed()
    valuations = row["nonzero_valuation_mod_6"]
    if row["unresolved_primes"]:
        raise ArithmeticError("the prime-scan range must have no unresolved entries")
    for p,v,u in valuations:
        if p%4!=1 or not isprime(p) or not v%6 or row_signature(old,P,row,p)!=(v,u):
            raise ArithmeticError(f"invalid valuation evidence at {p}")
    primes = tuple(dict.fromkeys((*PROBES,*(p for p,_,_ in valuations))))
    data = {p:row_signature(old,P,row,p) for p in primes}
    allowed = {p:allowed_squareclasses(p,v,u) for p,(v,u) in data.items()}
    if any(not all(pair) for pair in allowed.values()):
        raise ArithmeticError("the local right-side class is already empty")
    candidates = candidate_classes(valuations,data[2][0])
    records = []
    for i,choices in enumerate(candidates):
        rejected = []
        remaining = []
        for d in choices:
            bad = next((p for p in primes if class_of(d,p) not in allowed[p][i]),None)
            if bad is None:
                remaining.append(d)
            else:
                rejected.append({"squareclass":d,"prime":bad,"required":class_of(d,bad),
                                 "allowed":sorted(allowed[bad][i])})
        records.append({"factor":("U","V")[i],"classes_within_prime_bound":choices,
                        "excluded":rejected,"remaining":remaining,
                        "requires_odd_exponent_prime_beyond_bound":not remaining})

    known_five_mod_twelve = sum(p%12==5 and v%2!=0 for p,v,_ in valuations)
    forced_U_five = data[3][0]%6==0 and data[3][1]%9==1 and known_five_mod_twelve%2==1
    return {"indices":row["indices"],"recorded_valuations":valuations,"squareclass_tests":records,
            "requires_new_5_mod_12_prime_in_U":forced_U_five,
            "requires_new_1_mod_12_prime_in_V":records[1]["requires_odd_exponent_prime_beyond_bound"]}


def rank_control(gp):
    """Independent rank-zero check for the final known-support quartic twist."""
    d = 337*4801
    program = (f"E=ellinit([0,-{d},0,{d*d},0]);"
               "print(ellrank(E));print(elltors(E));quit(0);\n")
    rank,torsion = map(json.loads,pari(gp,program,timeout=30).splitlines())
    counts = {}
    for p in (5,7,11,13,19):
        assert (6*d)%p
        counts[p] = 1+sum(1 if z%p==0 else 2 if quadratic_character(z,p)==1 else 0
                          for x in range(p) for z in [x*(x*x-d*x+d*d)])
    assert rank[:2]==[0,0] and torsion==[2,[2],[[0,0]]]
    assert gcd(*counts.values())==4
    # Halving (0,0) would require x=+d or x=-d, neither of which lifts.
    assert isqrt(d)**2!=d
    return {"d":d,"rank_bounds":rank[:2],"cassels_pairing_dimension":rank[2],
            "torsion":torsion,"good_reduction_counts":counts}


def controls():
    for x,y in ((117,44),(2,1),(19,7),(49,1)):
        U,V = factors(x,y)
        S = x**6+y**6
        assert gcd(x,y)==gcd(U,V)==1 and U*V==S
        for p in {*PROBES,*factorint(S)}:
            v,u = split_unit(S,p)
            if v%6==0 and p>223:
                continue
            a,b = allowed_squareclasses(p,v,u)
            assert class_of(U,p) in a and class_of(V,p) in b


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("--gp",help="optional independent PARI/GP rank-zero control")
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    controls()
    scan = json.loads(args.source.read_text(encoding="utf-8"))
    report = {"split_prime_bound":scan["prime_bound"],
              "witnesses":[analyze(row) for row in scan["witnesses"]]}
    if args.gp:
        report["independent_rank_control"] = rank_control(args.gp)
    document = json.dumps(report,indent=2)+"\n"
    if args.json:
        args.json.write_text(document,encoding="utf-8")
    print(document,end="")


if __name__=="__main__":
    main()
