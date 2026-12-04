"""Test projective F:T directions of three fixed legs at arbitrary common scale."""
import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd, prod
from pathlib import Path

from sympy import factorint, integer_nthroot, isprime

from audit_single_cube_seeds import pair_status
from reverse_phase_blocks import PAIR31, SMALL, anchors, eligible_at_31, shapes
from search_cube_ratio_lattices import extended_ratios
from search_elliptic_quadruples import certify_candidate
from search_seven_specializations import has_two_isogeny_class, local_tables

LOCAL=tuple(local_tables())


def first_failure(n):
    for p,m,good in LOCAL:
        unit=n
        while unit%p**6==0:
            unit//=p**6
        if unit%m not in good:
            return p
    return None


@cache
def certified_prime(p):
    if p<2**64:
        return bool(isprime(p))
    if not isprime(p):
        return False
    factors=factorint(p-1)
    if prod(q**e for q,e in factors.items())!=p-1 or not all(certified_prime(int(q)) for q in factors):
        return False
    # Lucas' converse to Fermat, using the full certified factorization of p-1.
    for q in factors:
        for a in range(2,512):
            if pow(a,p-1,p)==1 and gcd(pow(a,(p-1)//q,p)-1,p)==1:
                break
        else:
            return False
    return True


def descend(n):
    root,exact=integer_nthroot(n//2,6)
    if exact and 2*int(root)**6==n:
        return {"status":"equal_pair","ratio_search":{"hits":[{"ratio":[1,1],"scale":str(root)}]}}
    factors={int(p):e for p,e in factorint(n).items()}
    if prod(p**e for p,e in factors.items())!=n or not all(certified_prime(p) for p in factors):
        return {"status":"uncertified_factorization"}
    verdict=pair_status(n,factors)
    if verdict["status"]=="undecided" and not has_two_isogeny_class(n,factorization=factors):
        verdict["status"]="two_isogeny_obstruction"
    if verdict["status"]=="undecided":
        verdict["ratio_search"]=extended_ratios(1,1,n,factors,6,10**18,4000)
    return {"factors":factors,**verdict}


def study(shape_height,shallow,deep):
    rows=[]
    totals={}
    witnesses=[]
    for mode,height,places,scale in (("five_units",shallow,SMALL,42),("rhs_zero",shallow,SMALL,42),
                                      ("three_units",deep,(*SMALL,31),1302)):
        stats=Counter()
        extras=[]
        first_open=height+1
        for shape in shapes(3,shape_height):
            weight=sum(u**6 for u in shape)
            allowed={0} if mode=="rhs_zero" and -weight%31 in PAIR31 else set()
            if mode!="rhs_zero":
                allowed=eligible_at_31(weight,5 if mode=="five_units" else 3)
            if not allowed:
                continue
            stats["shapes"]+=1
            for f,t,n in anchors(weight,1,scale,places,height):
                if gcd(f,t)!=1 or t%31==0 or f*pow(t,-1,31)%31 not in allowed:
                    continue
                stats["reduced_directions"]+=1
                bad=first_failure(n)
                if bad:
                    stats[f"local_at_{bad}"]+=1
                    continue
                result=descend(n)
                stats[result["status"]]+=1
                extras.append({"shape":shape,"F":f,"T":t,"residual":str(n),**result})
                if result["status"] in ("undecided","uncertified_factorization","equal_pair"):
                    first_open=min(first_open,f)
                for hit in result.get("ratio_search",{}).get("hits",[]):
                    s=Fraction(hit["scale"])*scale
                    left=[*(t*u for u in shape),*(s*z for z in hit["ratio"])]
                    witnesses.append(certify_candidate((f,*left[:3]),left[3:]))
        totals[mode]={"height":height,"counts":dict(stats),"first_reduced_rhs_not_excluded":first_open}
        rows.append({"mode":mode,"passed_small_local_tests":extras})
        print(mode,dict(stats),flush=True)
    return {"shape_height":shape_height,"summary":totals,"descent":rows,"counterexamples":witnesses}


def controls():
    # A rational solution with a real denominator, and an obstructed positive input.
    assert descend(2*17**6)["status"]=="equal_pair"
    n=164634913
    assert 44**6+117**6==n*5**6 and first_failure(n) is None
    d=descend(n)
    assert d["status"]=="undecided"
    assert any(set(row["ratio"])=={44,117} and Fraction(row["scale"])==Fraction(1,5)
               for row in d["ratio_search"]["hits"])
    assert first_failure(3)==2 and certified_prime(2**89-1)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--shape-height",type=int,default=64)
    p.add_argument("--five-height",type=int,default=10_000_000)
    p.add_argument("--deep-height",type=int,default=10**10)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if min(a.shape_height,a.five_height,a.deep_height)<1:
        p.error("bounds must be positive")
    controls()
    result=study(a.shape_height,a.five_height,a.deep_height)
    a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
