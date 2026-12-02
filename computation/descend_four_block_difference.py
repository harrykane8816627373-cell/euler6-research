#!/usr/bin/env python3
"""Four-factor descent for positive rational differences of sixth powers."""

import argparse
import json
from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random

from sympy import factorint, integer_nthroot, isprime, nthroot_mod, primerange

from audit_elliptic_residuals import pari


SIEVE = (2,3,5,7,13,17,19,23,31,37,43,61,67,79,97)
REFINEMENT = tuple(map(int,primerange(2,450)))
DEFAULT_CASES = ((7,9,12,21),(1,1,1,2),(14,21,23,30),(3,11,20,35))
# Rank zero twists of y^2 = x^3 + d*x^2 + d^2*x. Only d=3 has torsion beyond (0,0).
RANK_ZERO_QUADRATIC = (1,3,7,13,31,37)


def four(F,A):
    return F-A,F+A,F*F+F*A+A*A,F*F-F*A+A*A


@cache
def factored(n):
    if n<1:
        raise ValueError("a positive integer is required")
    result = tuple(sorted((int(p),int(e)) for p,e in factorint(n).items()))
    if prod(p**e for p,e in result)!=n or any(p>=2**64 or not isprime(p) for p,_ in result):
        raise ArithmeticError(f"incomplete certified factorization of {n}")
    return result


def allocations(K):
    factors = dict(factored(K))
    if any(e>=6 for e in factors.values()):
        raise ValueError("normalize K by removing sixth powers before descent")
    e2 = factors.pop(2,0)
    e3 = factors.pop(3,0)
    parity = {(1,(e2-1)%6,0,0),((e2-1)%6,1,0,0)}
    ternary = {((e3-1)%6,0,1,0),(0,(e3-1)%6,0,1)}
    if not e2:
        parity.add((0,0,0,0))
    if not e3:
        ternary.add((0,0,0,0))
    rows = [tuple(2**x*3**y for x,y in zip(a,b)) for a,b in product(parity,ternary)]
    for p,e in factors.items():
        rows = [tuple(c*p**e if j==i else c for j,c in enumerate(row))
                for row in rows for i in range(4 if p%3==1 else 2)]
    return sorted(set(rows))


@cache
def class_at(n,p):
    v = 0
    while n%p==0:
        n //= p
        v += 1
    unit = n%8 if p==2 else n%9 if p==3 else pow(n,(p-1)//gcd(p-1,6),p)
    return v%6,unit


def masks(readings):
    """Group projected signature tuples according to the known coordinates."""
    out = defaultdict(set)
    for row in readings:
        exponents = tuple(i for i,s in enumerate(row) if s is not None)
        units = tuple(i for i in exponents if row[i][1] is not None)
        key = tuple(row[i][0] for i in exponents)+tuple(row[i][1] for i in units)
        out[exponents,units].add(key)
    return tuple(out.items())


@cache
def small_tables(p):
    m = 8 if p==2 else 9
    q = 64 if p==2 else 81
    table = [None]
    for r in range(1,q):
        v,u = class_at(r,p)
        table.append((v,u if q//p**v>=m else None))
    return masks(tuple(table[z%q] for z in four(F,A))
                 for F in range(q) for A in range(q) if F%p or A%p)


@cache
def ordinary_tables(p, divides_K):
    if divides_K:
        directions = [(int(r),1) for r in nthroot_mod(1,6,p,all_roots=True)]
    else:
        directions = [(r,1) for r in range(p)]+[(1,0)]
    d = gcd(p-1,6)
    units = list(map(int,nthroot_mod(1,d,p,all_roots=True)))
    assert len(units)==d
    readings = set()
    for F,A in directions:
        values = [pow(z%p,(p-1)//d,p) if z%p else None for z in four(F,A)]
        for u in units:
            scaled = tuple(z*u**e%p if z is not None else None for z,e in zip(values,(1,1,2,2)))
            readings.add(scaled)
    tables = defaultdict(set)
    for reading in readings:
        keys = tuple(i for i,x in enumerate(reading) if x is not None)
        tables[keys].add(tuple(reading[i] for i in keys))
    return tuple(tables.items())


def survives(row,p,divides_K):
    classes = tuple(class_at(c,p) for c in row)
    if p in (2,3):
        for (e,u),table in small_tables(p):
            if tuple(classes[i][0] for i in e)+tuple(classes[i][1] for i in u) in table:
                return True
    else:
        for keys,table in ordinary_tables(p,divides_K):
            if all(classes[i][0]==0 for i in keys) and tuple(classes[i][1] for i in keys) in table:
                return True
    return False


def cubefree(n):
    return prod(p**(e%3) for p,e in factored(n))


def block_classes(row):
    a,b,c,d = row
    return cubefree(a*c),cubefree(b*d)


def quadratic_product_class(row):
    return prod(p for p,e in factored(row[2]*row[3]) if e%2)


def analyze(K, primes, *, support_primes=False):
    rows = allocations(K)
    count = len(rows)
    stages = []
    all_primes = dict.fromkeys((*primes,*(p for p,_ in factored(K) if support_primes)))
    for p in all_primes:
        test = [row for row in rows if survives(row,p,K%p==0)]
        if len(test)!=len(rows):
            stages.append([p,len(test)])
        rows = test
        if not rows:
            break
    cube_classes = [block_classes(row) for row in rows]
    cubic_open = [row for row,c in zip(rows,cube_classes) if all(x not in (1,2) for x in c)]
    square_classes = [quadratic_product_class(row) for row in cubic_open]
    retained = [row for row,d in zip(cubic_open,square_classes) if d not in RANK_ZERO_QUADRATIC]
    return {"K":K,"factorization":factored(K),"allocations":count,"local_steps":stages,
            "locally_remaining":rows,"cubic_classes":cube_classes,
            "cubic_grouping_exclusions":len(rows)-len(cubic_open),"cubic_survivors":cubic_open,
            "quadratic_product_classes":square_classes,"survivors":retained}


def sixth_free(raw_K):
    scale = prod(p**(e//6) for p,e in factored(raw_K))
    return raw_K//scale**6,scale


def pool_report(source):
    tested = 0
    normalized = 0
    open_rows = []
    by_K = {}
    for terms in source:
        if gcd(*terms)>1:
            continue
        K,divisor = sixth_free(sum(t**6 for t in terms))
        tested += 1
        normalized += (divisor>1)
        if K not in by_K:
            by_K[K] = analyze(K,SIEVE)
        row = by_K[K]
        if row["cubic_survivors"]:
            open_rows.append({"terms":terms,"K":K,"scale":divisor,
                              "cubic_survivors":row["cubic_survivors"],
                              "quadratic_product_classes":row["quadratic_product_classes"],
                              "survivors_after_quadratic":row["survivors"]})
    refined = {K:analyze(K,REFINEMENT,support_primes=True)
               for K in sorted({row["K"] for row in open_rows})}
    return {"tested":tested,"distinct_normalized_constants":len(by_K),
            "nontrivial_scale":normalized,"prefilter_survivors":open_rows,
            "refinement":list(refined.values()),
            "survivors":[{**row,"survivors":refined[row["K"]]["survivors"]}
                         for row in open_rows if refined[row["K"]]["survivors"]]}


def local_first_pool(draws):
    """Assign the unit at 2, 3, and 7 to three distinct terms before descent."""
    seed = 17629
    random = Random(seed)
    second = tuple(n for n in range(1,42) if n%3)
    third = tuple(n for n in range(1,97) if n%7)
    terms = set()
    for _ in range(draws):
        sample = (21*(2*random.randrange(1,14)-1),14*random.choice(second),
                  6*random.choice(third),42*random.randrange(1,15))
        if len(set(sample))==4:
            terms.add(tuple(sorted(sample)))
    return {"draws":draws,"seed":seed,**pool_report(sorted(terms))}


def integer_bridge_report(path):
    """Check and descend exact matches emitted by search_compact_cubic_bridges."""
    header,*matches = [tuple(map(int,line.split())) for line in path.read_text().splitlines() if line.strip()]
    height,tuples,distinct,differences,count = header
    if height<4 or not 0<=distinct<=tuples or differences<count or not count==len(matches)==len(set(matches)):
        raise ValueError(f"invalid bridge counts in {path}")
    results = []
    by_K = {}
    for raw_K,F,A,*terms in matches:
        if (len(terms)!=4 or not 1<=terms[0]<terms[1]<terms[2]<terms[3]<=height
                or gcd(*terms)!=1 or not F>A>0 or raw_K!=sum(t**6 for t in terms)
                or raw_K!=F**3-A**3):
            raise ValueError(f"invalid exact cubic bridge {(raw_K,F,A,*terms)}")
        K,scale = sixth_free(raw_K)
        if K not in by_K:
            by_K[K] = analyze(K,REFINEMENT,support_primes=True)
        results.append({"terms":terms,"cube_bases":[F,A],"scale":scale,**by_K[K]})
    return {"range":height,"primitive_tuples":tuples,"distinct_sums":distinct,
            "cubic_differences":differences,"hits":results,
            "remaining":sum(bool(row["survivors"]) for row in results)}


def rational_bridges(K, max_denominator):
    """Generate F/q, A/q from L=F-A dividing K*q**3."""
    for q in range(1,max_denominator+1):
        n = K*q**3
        exponents = dict(factored(K))
        for p,e in factored(q):
            exponents[p] = exponents.get(p,0)+3*e
        for powers in product(*(tuple(p**i for i in range(e+1)) for p,e in exponents.items())):
            L = prod(powers)
            if L**3>=n:
                continue
            t,r = divmod(4*(n//L)-L*L,3)
            if r:
                continue
            S = isqrt(t)
            if S*S!=t or (S-L)%2:
                continue
            F,A = (S+L)//2,(S-L)//2
            if gcd(F,A,q)==1:
                assert F>A>0 and F**3-A**3==n
                yield F,A,q


def verify_gp(gp):
    program = ("for(i=1,2,K=i;E=ellinit([0,-432*K*K]);r=ellrank(E);"
               "print([i,r[1],r[2],elltors(E)[1]]));quit(0);\n")
    rows = list(map(json.loads,pari(gp,program,timeout=30).splitlines()))
    assert rows==[[1,0,0,3],[2,0,0,2]]
    return rows


def verify_quadratic_product_gp(gp):
    program = (f"D={list(RANK_ZERO_QUADRATIC)};for(i=1,#D,d=D[i];E=ellinit([0,d,0,d^2,0]);"
               "r=ellrank(E);print([d,r[1],r[2],elltors(E)[1]]));quit(0);\n")
    rows = list(map(json.loads,pari(gp,program,timeout=30).splitlines()))
    assert rows==[[d,0,0,4 if d==3 else 2] for d in RANK_ZERO_QUADRATIC]
    return rows


def four_sixth_local_exceptions():
    """List residues with no four-term representation smooth modulo p."""
    result = {}
    for p in REFINEMENT:
        if p<5:
            continue
        values = {pow(a,6,p) for a in range(p)}
        pair = {(a+b)%p for a,b in product(values,repeat=2)}
        pair_with_unit = {(a+b)%p for a,b in product(values-{0},values)}
        missing = sorted(set(range(p))-{(a+b)%p for a,b in product(pair,pair_with_unit)})
        if missing:
            result[p] = missing
    return result


def check_base_four_sixths(K, denominator_bound, exceptions):
    """Check the exact four-term equality on the base ratio's denominator window."""
    excluded_primes = [2,3]+[p for p,missing in exceptions.items() if 0 in missing]
    checks = []
    for q in range(1,denominator_bound+1):
        if any(q%p==0 for p in excluded_primes):
            continue
        target = K*q**6
        cap = int(integer_nthroot(target-3,6)[0])
        powers = [n**6 for n in range(1,cap+1)]
        pairs = set()
        for j,s in enumerate(powers):
            for i in range(j+1):
                total = powers[i]+s
                if total>target-2:
                    break
                pairs.add(total)
        assert not any(target-c in pairs for c in pairs)
        checks.append([q,cap,len(pairs)])
    return {"max_denominator":denominator_bound,"impossible_denominator_primes":excluded_primes,
            "denominator_checks":checks}


def construct_quadratic_product_gp(gp):
    """Generate exact ratios from odd multiples on a nonzero-rank twist."""
    d = 5419*1807
    program = (f"d={d};E=ellinit([0,d,0,d^2,0]);P=[d*(43/42)^2,d^2*43/42^3];"
               "print(ellorder(E,P));forstep(n=1,5,2,Q=ellmul(E,P,n);"
               "if(!issquare(Q[1]/d,&t),error(\"square class lost\"));"
               "if(t<1,t=1/t);print([n,numerator(t),denominator(t)]));quit(0);\n")
    order,*points = map(json.loads,pari(gp,program,timeout=30).splitlines())
    assert order==0 and [n for n,_,_ in points]==[1,3,5]
    exceptions = four_sixth_local_exceptions()
    assert exceptions=={7:[0,5,6],13:[5,6,7,8],31:[0]}
    witnesses = []
    for n,F,A in points:
        Z2,r = divmod(F**4+F*F*A*A+A**4,d)
        Z = isqrt(Z2)
        assert F>A>0 and gcd(F,A)==1 and not r and Z*Z==Z2
        residue = (pow(F,6,504)-pow(A,6,504))%504
        residues = {p:(pow(F,6,p)-pow(A,6,p))%p for p in exceptions}
        # At 2 and 3 one unit suffices when K is 1 modulo 8 and 9.
        locally_representable = (residue%72==1
                                 and all(s not in exceptions[p] for p,s in residues.items()))
        witnesses.append({"multiple":n,"F":str(F),"A":str(A),"Z":str(Z),
                          "difference_mod_504":residue,"difference_at_exceptional_primes":residues,
                          "integral_local_four_sixths_certified":locally_representable})
    assert [w["difference_mod_504"] for w in witnesses]==[1,503,1]
    assert [w["integral_local_four_sixths_certified"] for w in witnesses]==[True,False,True]
    base_K = 43**6-42**6
    return {"d":d,"starting_ratio":[43,42],"elliptic_point_order":order,"witnesses":witnesses,
            "smooth_local_exceptions_through_449":exceptions,
            "starting_difference":base_K,
            "starting_difference_search":check_base_four_sixths(base_K,49,exceptions)}


def controls():
    for F,A,q in ((2,1,1),(31,1,2),(242,1,3)):
        K = (F**6-A**6)//q**6
        assert F**6-A**6==K*q**6
        row = tuple(prod(p**(e%6) for p,e in factored(z)) for z in four(F,A))
        assert row in allocations(K)
        assert row in analyze(K,SIEVE,support_primes=True)["survivors"]
    for p in (5,7,13,19,31):
        d = (p-1)//gcd(p-1,6)
        raw = defaultdict(set)
        for F,A in product(range(p),repeat=2):
            if not (F or A):
                continue
            reading = tuple(pow(z%p,d,p) if z%p else None for z in four(F,A))
            support = tuple(i for i,x in enumerate(reading) if x is not None)
            raw[support].add(tuple(reading[i] for i in support))
        assert dict(ordinary_tables(p,False))==raw
        assert dict(ordinary_tables(p,True))=={k:v for k,v in raw.items() if len(k)<4}
    assert (459,194,1) in rational_bridges(89401195,1)
    assert (28,1,3) in rational_bridges(813,3)
    # t=2 gives Q+*Q-=7*3 and lies on the d=21 twist.
    row = four(2,1)
    assert quadratic_product_class(row)==21 and 882**2==84**3+21*84**2+21**2*84


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pool",type=int,default=0)
    parser.add_argument("--local-pilot",type=int,default=0)
    parser.add_argument("--terms",type=int,nargs=4,action="append")
    parser.add_argument("--integer-bridges",type=Path,action="append",default=[])
    parser.add_argument("--bridge-denominator",type=int,default=0)
    parser.add_argument("--gp")
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    if (args.pool<0 or args.pool in (1,2,3) or min(args.bridge_denominator,args.local_pilot)<0
            or any(min(row)<1 for row in args.terms or ())):
        parser.error("provide positive terms and a pool of at least four, or zero")
    controls()
    report = {"prefilter_primes":SIEVE,"refinement_prime_limit":REFINEMENT[-1],"cases":[]}
    for terms in args.terms or DEFAULT_CASES:
        K,scale = sixth_free(sum(t**6 for t in terms))
        row = {"terms":terms,"scale":scale,**analyze(K,REFINEMENT,support_primes=True)}
        report["cases"].append(row)
    if args.pool:
        report["pool"] = {"range":args.pool,**pool_report(combinations(range(1,args.pool+1),4))}
    if args.local_pilot:
        report["local_pilot"] = local_first_pool(args.local_pilot)
    if args.integer_bridges:
        report["integer_bridges"] = [integer_bridge_report(path) for path in args.integer_bridges]
    if args.bridge_denominator:
        sources = (report["cases"]+report.get("pool",{}).get("survivors",[])
                   +report.get("local_pilot",{}).get("survivors",[]))
        pending = sorted({row["K"] for row in sources if row["survivors"]})
        report["rational_bridges"] = {"max_denominator":args.bridge_denominator,
            "searches":[{"K":K,"points":list(rational_bridges(K,args.bridge_denominator))} for K in pending]}
    if args.gp:
        report["cubic_constants_1_2"] = verify_gp(args.gp)
        report["quadratic_product_rank_zero"] = verify_quadratic_product_gp(args.gp)
        report["quadratic_product_construction"] = construct_quadratic_product_gp(args.gp)
    document = json.dumps(report,indent=2)+"\n"
    if args.json:
        args.json.write_text(document,encoding="utf-8")
    print(document,end="")


if __name__=="__main__":
    main()
