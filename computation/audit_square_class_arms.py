#!/usr/bin/env python3
"""Search square-class compatible arm changes for exact conic and square seeds."""

import argparse
import json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path

from audit_linked_sixth_product import arms, factors
from audit_moving_sixth_pairs import cube_root, projective_conic
from audit_square_shape_cubics import mordell_rank
from probe_square_secants import seed_rows
from search_elliptic_quadruples import certify_candidate
from search_seven_specializations import certify_primes
from sieve_gaussian_ratio_lattices import lattice_pairs, reduce_basis


DATA = Path(__file__).with_name("data")


def square_class(n):
    return prod(p for p,e in factors(n).items() if e%2)


def sixth_roots_minus_one(p):
    if p==2:
        return [1]
    if p%4!=1:
        return []
    order = 2*gcd(6,p-1)
    for a in range(2,p):
        u = pow(a,(p-1)//order,p)
        if pow(u,order//2,p)==1 or (order%3==0 and pow(u,order//3,p)==1):
            continue
        result = sorted({pow(u,j,p) for j in range(1,order,2)})
        assert all((r**6+1)%p==0 for r in result) and len(result)==order//2
        return result
    raise ArithmeticError("No generator of the required order")


def square_class_lattice(d):
    roots,modulus = [0],1
    for p in sorted(factors(d)):
        expect = sixth_roots_minus_one(p)
        inv = pow(modulus,-1,p)
        roots = [r+modulus*((x-r)*inv%p) for r in roots for x in expect]
        modulus *= p
    assert modulus==d
    return roots


def search_class(d,roots,low,high,powers):
    count = 0
    hits = [(1,1,1)] if d==2 and low==1 else []
    for r in roots:
        for a,b in lattice_pairs(*reduce_basis(d,r),high):
            if a<low:
                continue
            count += 1
            z = powers[a]+powers[b] if a<len(powers) else a**6+b**6
            q = z//d
            y = isqrt(q)
            if y*y==q:
                hits.append((a,b,y))
    return {"low":low,"high":high,"ratios_checked":count,"roots":len(roots),"hits":sorted(hits)}


def historical_remainders():
    source = list(seed_rows())
    inverse = json.loads((DATA/"square_shape_cubics.json").read_text(encoding="utf-8"))
    for report in inverse["inverse_windows"]:
        for h in report["hits"]:
            if not h["already_known"]:
                source.append((h["F"],*(report["base"]*x for x in h["shape"]),h["Y"]))
    grouped = defaultdict(list)
    for f,a,b,c,d,y in source:
        for tail in sorted(set((a,b,c,d))):
            grouped[square_class(y*y+tail**6)].append(((f,a,b,c,d,y),tail))
    return len(source),grouped


def history_lifts(grouped,arm_hits):
    hits = []
    for d,group in grouped.items():
        for (f,a,b,c,e,y),tail in group:
            rest = [a,b,c,e]
            rest.remove(tail)
            for i,outer_e in enumerate(rest):
                x0,y0 = rest[:i]+rest[i+1:]
                g = gcd(x0,y0)
                u,v = x0//g,y0//g
                p = u**6+v**6
                for c,d0,w in arm_hits.get(d,()):
                    q = c**6+d0**6
                    numerator = isqrt((tail**6+y*y)//d)
                    s = Fraction(numerator,w)
                    k = f**6-outer_e**6
                    assert p*g**6+q*s*s==k
                    root = cube_root(s)
                    report = {"outer":[f,outer_e],"arms":[[u,v],[c,d0]],"first_scale":g,
                              "second_scale_power_3":str(s),"tail":tail}
                    if root is not None:
                        report["counterexample"] = certify_candidate((f,x0,y0,c*root),(d0*root,outer_e))
                    hits.append(report)
    return hits


def multiply_classes(x,y):
    return x*y//gcd(x,y)**2


def determinant_catalog(source,height):
    catalog = defaultdict(list)
    for a,b,p in arms(height):
        catalog[square_class(p)].append((a,b,p))
    candidates = []
    for row in source:
        p,q = row["P"],row["Q"]
        d = multiply_classes(square_class(p),square_class(q))
        for x,left in catalog.items():
            y = multiply_classes(d,x)
            if y<x or y not in catalog:
                continue
            for a,b,u in left:
                for c,e,v in catalog[y]:
                    if (x==y and (a,b,u)>(c,e,v)) or sorted((u,v))==sorted((p,q)):
                        continue
                    candidates.append({"F":row["F"],"E":row["E"],"original_arms":[row["arm1"],row["arm2"]],
                                       "new_arms":[[a,b],[c,e]],"determinant_class":d})
    return {"height":height,"catalog_size":sum(map(len,catalog.values())),
            "square_classes":len(catalog),"candidates":candidates}


def controls():
    roots = square_class_lattice(65)
    assert any((2-r)%65==0 for r in roots)
    assert search_class(65,roots,1,40,[a**6 for a in range(41)])["hits"]==[(2,1,1)]
    # Changing a coefficient by a square, with the scale induced by its root,
    # preserves the exact conic and can remove both cube classes at once.
    p,q,u,v = 65,793,5*2**3,11*3**3
    pp,qq = 25*p,121*q
    assert p*u*u+q*v*v==pp*2**6+qq*3**6
    assert cube_root(Fraction(u,5))==2 and cube_root(Fraction(v,11))==3
    assert projective_conic(p,q,Fraction(u),Fraction(v),1,0)==(u,-v)


def rank_probe(gp,record):
    d = int(record["square_class"])
    result = mordell_rank(gp,d**3,8)
    # A known arm supplies the two Kummer classes of the existing
    # noncubic-2 separation criterion.
    trigger = None
    for a,b,_ in record["uniform"]["hits"]:
        if a==b:
            continue
        trigger = next((p for p in sorted(factors(a*b))
                        if p in (2,3) or (p%3==1 and pow(2,(p-1)//3,p)!=1)),None)
        if trigger is not None:
            break
    return {**result,"known_pair_trigger":trigger}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--height",type=int,default=65536)
    parser.add_argument("--historical-cap",type=int,default=10**9)
    parser.add_argument("--catalog-height",type=int,default=256)
    parser.add_argument("--output",type=Path,default=DATA/"square_class_arm_lattices.json")
    args = parser.parse_args()
    controls()
    source = json.loads((DATA/"moving_sixth_pairs.json").read_text(encoding="utf-8"))["local_fibers"]
    current = defaultdict(set)
    for row in source:
        for key in ("P","Q"):
            current[square_class(row[key])].add(row[key])
    seed_count,historical = historical_remainders()
    powers = [i**6 for i in range(args.height+1)]
    prime_pool = set()
    records = []
    all_hits = {}
    for d in sorted(current.keys()|historical.keys()):
        roots = square_class_lattice(d)
        prime_pool.update(factors(d))
        first = search_class(d,roots,1,args.height,powers)
        record = {"square_class":str(d),"original_coefficients":sorted(current.get(d,())),
                  "historical_remainders":len(historical.get(d,())),"uniform":first}
        hits = first["hits"].copy()
        if d in historical and d>=10**9:
            top = min(args.historical_cap,isqrt(d*2000//max(1,len(roots))))
            if top>args.height:
                extra = search_class(d,roots,args.height+1,top,powers)
                record["extended_historical"] = extra
                hits.extend(extra["hits"])
        all_hits[d] = hits
        if d in current:
            assert current[d]<={a**6+b**6 for a,b,_ in hits}
        records.append(record)
    primes = sorted(prime_pool)
    for i in range(0,len(primes),128):
        certify_primes(primes[i:i+128],args.gp)
    known = [r for r in records if r["original_coefficients"]]
    with ThreadPoolExecutor(max_workers=4) as pools:
        for r,probe in zip(known,pools.map(lambda row:rank_probe(args.gp,row),known)):
            r["reciprocal_quotient"] = probe
    result = {"historical_seed_count":seed_count,"current_square_class_count":len(current),
              "historical_square_class_count":len(historical),"proved_primes":len(primes),
              "classes":records,"exact_historical_lifts":history_lifts(historical,all_hits),
              "determinant_catalog":determinant_catalog(source,args.catalog_height)}
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print("classes",len(records),"uniform ratios",sum(v["uniform"]["ratios_checked"] for v in records),
          "balanced historical lifts",len(result["exact_historical_lifts"]),flush=True)


if __name__=="__main__":
    main()
