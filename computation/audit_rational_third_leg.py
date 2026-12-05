"""Audit reduced nonintegral third legs with a bounded denominator and unrestricted complement."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, prod
from pathlib import Path

from sympy import factorint, integer_nthroot, primerange

from audit_split_norm_classes import audit_targets, load, product_failure, product_places, write_report


@cache
def denominator_obstructions():
    """A primitive triple of sixths cannot sum to zero at these places."""
    bad=[]
    for p,m in ((2,8),(3,9),*((p,p) for p in primerange(5,421))):
        units={pow(x,6,m) for x in range(1,m) if x%p}
        values={0,*units}
        if not any((u+v+w)%m==0 for u,v,w in product(units,values,values)):
            bad.append(p)
    return tuple(bad)


def reduced_count(H,d):
    primes=tuple(factorint(d))
    return sum((-1)**sum(choice)*(H//prod(p for p,t in zip(primes,choice) if t))
               for choice in product((0,1),repeat=len(primes)))


@cache
def residues(m,a,good):
    # A zero residue may lift to a discarded sixth power; keep it here.
    return tuple(x for x in range(m) if (a-pow(x,6,m))%m in good)


@cache
def pre_tables():
    return tuple((p,m,frozenset({0,*good})) for p,m,good in product_places())


def combine(left,right,cost):
    modulus,start=1,(0,)
    remaining=[]
    for p,m,opts in left:
        if len(start)*len(opts)>cost:
            remaining.append((p,m,opts))
            continue
        inverse=pow(modulus,-1,m)
        start=tuple(a+modulus*((b-a)*inverse%m) for a,b in product(start,opts))
        modulus*=m
    return modulus,start,remaining+right


def c_numerators(R,d,H,cost):
    tables=[]
    rd6=R*d**6
    for p,m,good in pre_tables():
        opts=residues(m,rd6%m,good)
        if not opts:
            return
        if len(opts)<m:
            tables.append((p,m,opts))
    tables.sort(key=lambda row:Fraction(len(row[2]),row[1]))
    # Use the first few sparse congruences to enumerate the numerator, then test the rest.
    modulus,starts,remainder=combine(tables[:6],tables[6:],cost)
    guard=[(m,set(opts)) for _,m,opts in remainder]
    for first in starts:
        for a in range(first or modulus,H+1,modulus):
            if gcd(a,d)==1 and all(a%m in opts for m,opts in guard):
                yield a


def moving_targets(rows,lower,upper,cost,counts,per_den):
    forbidden=denominator_obstructions()
    for row in rows:
        F=row["F"]
        A,B=row["kept"]
        R=F**6-A**6-B**6
        for d in range(lower,upper+1):
            rd6=R*d**6
            H=int(integer_nthroot(rd6-1,6)[0])
            current=per_den.setdefault(d,Counter())
            total=reduced_count(H,d)
            counts["reduced_fractions"]+=total
            current["reduced_fractions"]+=total
            if any(d%p==0 for p in forbidden):
                counts["denominator_excluded"]+=total
                current["denominator_excluded"]+=total
                continue
            for a in c_numerators(R,d,H,cost):
                N=rd6-a**6
                counts["coarse_candidates"]+=1
                current["coarse_candidates"]+=1
                if not product_failure(N):
                    current["product_passed"]+=1
                yield N,(F*d,A*d,B*d,a),(F,A,B,a,d),1


def controls():
    # Direct rational triple with a genuine nonintegral third coordinate.
    R=(146**6+35**6+322**6)//5**6
    assert R*5**6==146**6+35**6+322**6
    for d in range(1,16):
        H=180
        assert reduced_count(H,d)==sum(gcd(x,d)==1 for x in range(1,H+1))
        for value in (R,1,165):
            rd6=value*d**6
            top=min(H,int(integer_nthroot(rd6-1,6)[0]))
            got={a for a in c_numerators(value,d,top,32) if not product_failure(rd6-a**6)}
            wanted={a for a in range(1,top+1) if gcd(a,d)==1 and not product_failure(rd6-a**6)}
            assert got==wanted
    assert 322 in set(c_numerators(R,5,322,64)) and not product_failure(R*5**6-322**6)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lower-den",type=int,default=2)
    parser.add_argument("--upper-den",type=int,default=19)
    parser.add_argument("--lattice-cap",type=int,default=2500)
    parser.add_argument("--gp",required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if not 2<=args.lower_den<=args.upper_den or args.lattice_cap<1:
        parser.error("use a nonintegral denominator interval and a positive lattice bound")
    controls()
    counts=Counter()
    per_den={}
    inputs=moving_targets(load("ternary_sixth_frontier.json")["rows"],
                          args.lower_den,args.upper_den,args.lattice_cap,counts,per_den)
    audited=audit_targets(inputs,20000,229,args.gp)
    assert counts["coarse_candidates"]==audited["counts"]["targets"]
    assert sum(x["product_passed"] for x in per_den.values())==audited["counts"]["product_passed"]
    result={"denominator_window":[args.lower_den,args.upper_den],"lattice_cap":args.lattice_cap,
            "forbidden_denominator_primes":denominator_obstructions(),
            "enumeration":dict(counts),"by_denominator":per_den,**audited}
    write_report(result,args.out)
    print(result["enumeration"],result["counts"],flush=True)


if __name__=="__main__":
    main()
