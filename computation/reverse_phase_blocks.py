"""Construct 31-adic unit patterns directly from a primitive block of two or three legs."""
import argparse
import json
from collections import Counter
from itertools import combinations_with_replacement
from math import gcd, prod
from pathlib import Path

from sympy import integer_nthroot

from audit_exact_square_frontiers import integral_triple_obstructions
from invert_sixth_unit_phases import completion, unit_roots
from reverse_unit_owners import merge
from search_cube_ratio_lattices import lift_roots
from search_elliptic_quadruples import certify_candidate
from search_transposed_sextic import rectangle_lines
from sieve_gaussian_ratio_lattices import reduce_basis

SMALL=(2,3,7)
UNITS31={pow(i,6,31) for i in range(1,31)}
PAIR31={(a+b)%31 for a in UNITS31 for b in UNITS31}


def shapes(size,height):
    for row in combinations_with_replacement(range(1,height+1),size):
        if gcd(*row)!=1 or any(x%31==0 for x in row):
            continue
        if all(sum(x%p!=0 for x in row)==1 for p in SMALL):
            yield row


def chart(weight,primes):
    out=1,[0]
    for p in primes:
        if p in (2,3):
            modulus=32 if p==2 else 243
            roots=sorted({r%modulus for r in unit_roots(weight,p)})
        else:
            modulus,roots=lift_roots(1,-weight,p,6)
        out=merge(out,modulus,roots)
    return out


def anchors(weight,terms,scale,primes,height):
    limit=(height**6-terms*scale**6)//weight
    if limit<1:
        return
    t_max=int(integer_nthroot(limit,6)[0])
    m,roots=chart(weight,primes)
    for root in roots:
        for f,t,df,dt,n in rectangle_lines(*reduce_basis(m,root),height,t_max):
            for j in range(n):
                rhs,fac=f+j*df,t+j*dt
                if gcd(fac,prod(primes))!=1:
                    continue
                diff=rhs**6-weight*fac**6
                if diff>=terms*scale**6:
                    rem,mod=divmod(diff,scale**6)
                    assert not mod
                    yield rhs,fac,rem


def eligible_at_31(weight,k):
    # Normalize all sixth powers by the (unit) common block scale.
    return {r for r in range(1,31) if ((pow(r,6,31)-weight)%31 in PAIR31
            if k==5 else (pow(r,6,31)-weight)%31==0)}


def scan(name,size,unit_count,shape_height,height,budget):
    in_block=unit_count==size
    primes=(*SMALL,31) if in_block else SMALL
    scale=prod(primes)
    terms=5-size
    counts=Counter()
    rows=[]
    witnesses=[]
    first_open=height+1
    for shape in shapes(size,shape_height):
        counts["shapes_before_31"]+=1
        weight=sum(x**6 for x in shape)
        allowed=eligible_at_31(weight,unit_count)
        if not allowed:
            continue
        detail=Counter()
        examples=[]
        first_pending=None
        for f,t,n in anchors(weight,terms,scale,primes,height):
            detail["anchors_before_phase_filter"]+=1
            if t%31==0 or f%31==0 or f*pow(t,-1,31)%31 not in allowed:
                continue
            detail["phase_compatible_anchors"]+=1
            if terms==3 and integral_triple_obstructions(n):
                detail["integral_local_triple_rejections"]+=1
                continue
            result=completion(n,terms,budget)
            if terms==3 and len(examples)<3:
                examples.append({"F":f,"T":t,"residual":str(n),"status":result["status"]})
            if result["status"]!="completed":
                detail["budget_exhausted"]+=1
                first_open=min(first_open,f)
                first_pending=min(first_pending or f,f)
                continue
            detail["completed"]+=1
            for free in result["hits"]:
                legs=[*(x*t for x in shape),*(x*scale for x in free)]
                proof=certify_candidate((f,*legs[:3]),legs[3:])
                witnesses.append({"primitive":proof,"unit_count_31":sum(x%31!=0 for x in proof[:5])})
                first_open=min(first_open,proof[-1])
        counts.update(detail)
        rows.append({"shape":shape,"weight":weight,"allowed_F_over_T_mod31":sorted(allowed),
                     "counts":dict(detail),"examples":examples,"first_pending_rhs":first_pending})
    counts["shapes_after_31"]=len(rows)
    return {"name":name,"shape_height":shape_height,"rhs_height":height,"unit_count":unit_count,
            "scale":scale,"counts":dict(counts),"first_rhs_not_excluded":first_open,
            "shapes":rows,"counterexamples":witnesses}


def controls():
    # With a known nonzero free pair, recover a positive point in the full CRT chart.
    f=95
    weight=f**6-42**6*(1+2**6)
    assert (f,1,65) in set(anchors(weight,2,42,SMALL,f))
    assert (1,2) in completion(65,2,10000)["hits"]
    # Independent integer enumeration checks lattice coverage including common factors.
    weight=2**6+7**6
    h=260
    want={(f,t,(f**6-weight*t**6)//7**6) for f in range(1,h+1) for t in range(1,h//7+1)
          if t%7 and (f**6-weight*t**6)%7**6==0 and f**6-weight*t**6>=3*7**6}
    assert want==set(anchors(weight,3,7,(7,),h))
    assert eligible_at_31(2,2) and not eligible_at_31(3,2)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--shape-height",type=int,default=64)
    p.add_argument("--deep-height",type=int,default=2_000_000_000)
    p.add_argument("--five-height",type=int,default=10_000_000)
    p.add_argument("--budget",type=int,default=12_000_000)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if min(a.shape_height,a.deep_height,a.five_height,a.budget)<1:
        p.error("bounds and budget must be positive")
    controls()
    cases=[("two_units",2,2,a.deep_height),("three_units",3,3,a.deep_height),
           ("five_units",3,5,a.five_height)]
    report={"budget":a.budget,"cases":[]}
    for name,size,k,height in cases:
        result=scan(name,size,k,a.shape_height,height,a.budget)
        print(name,result["counts"],flush=True)
        report["cases"].append(result)
    a.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    main()
