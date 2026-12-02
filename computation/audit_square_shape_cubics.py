#!/usr/bin/env python3
"""Audit new square seeds and their fixed-shape rational sixth-power lifts."""

import argparse
import json
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path

from sympy import factorint, primerange

from audit_elliptic_residuals import pari
from audit_exact_square_frontiers import integral_triple_obstructions, two_term_filters
from audit_four_square_moment import local_sixth
from audit_ternary_sixth_frontier import run_search
from probe_square_secants import seed_rows
from search_elliptic_quadruples import certify_candidate
from search_seven_specializations import local_tables
from search_square_factor_pairs import factor_pairs


DATA = Path(__file__).with_name("data")
GOOD_PROBES = tuple(int(p) for p in primerange(11,200) if p%3==1)
CHARTS = ((1,1),(1,3),(-1,3),(1,2))
CUBIC_COEFFICIENT_CAP = 10**10


def factor(n):
    factors = {int(p):int(e) for p,e in factorint(n).items()}
    assert prod(p**e for p,e in factors.items())==n
    return factors


@cache
def residue_powers(modulus):
    return {x**6%modulus for x in range(modulus)},{x**3%modulus for x in range(modulus)}


def finite_cubes(left,right,base,p,modulus):
    squares,cubes = residue_powers(modulus)
    for s,t in product(squares,repeat=2):
        if s%p==0 and t%p==0:
            continue
        plus,minus = (left*s+right*t)%modulus,(right*t-left*s)%modulus
        if plus not in cubes or minus not in cubes:
            continue
        if p in (3,7):
            if not plus%p:
                continue
            unit = base%p==0 or s%p==0 or t%p==0
            if bool(minus%p)!=unit:
                continue
        return True
    return False


def valuation_unit(n,p):
    e = 0
    while n%p==0:
        e += 1
        n //= p
    return e,n%p


def support_cubes(left,right,p):
    a,A = valuation_unit(left,p)
    b,B = valuation_unit(right,p)
    mod = (p-1)//gcd(3,p-1)
    over = abs(a-b)//6+1
    valuations = [(a,b)]+[(a+6*i,b) for i in range(1,over+1)]+[(a,b+6*i) for i in range(1,over+1)]
    for u,v in valuations:
        if min(u,v)%3:
            continue
        if (u<v and pow(A,mod,p)==1) or (u>v and pow(B,mod,p)==1):
            return True
        if u==v:
            if p>199:
                return True
            sixths,cubes = residue_powers(p)
            if any((A*s+B)%p in cubes and (B-A*s)%p in cubes for s in sixths-{0}):
                return True
    return False


def allocation_audit(base,shape):
    d = sum(a**6 for a in shape)
    factors = factor(d)
    surviving = []
    eliminated = Counter()
    primes = sorted(set(factors)-{2,3,7})
    count = 0
    for left,right in factor_pairs(base,factors):
        count += 1
        assert 4*left*right==base**6*d
        first = next((p for p,m in ((3,27),(7,343)) if not finite_cubes(left,right,base,p,m)),None)
        if first is None:
            first = next((p for p in primes if not support_cubes(left,right,p)),None)
        if first is None:
            first = next((p for p in GOOD_PROBES if p not in factors
                          and not finite_cubes(left,right,base,p,p)),None)
        if first is None:
            surviving.append((left,right))
        else:
            eliminated[first] += 1
    return {"base":base,"shape":shape,"allocations":count,"obstructions":dict(sorted(eliminated.items())),
            "surviving_allocations":surviving}


def mordell_rank(gp,n,timeout):
    # A nonzero j=0 twist has at most one rational point of order two.
    # Hence its rational torsion subgroup is cyclic.
    command = (f"setrand(1);e=ellinit([0,0,0,0,{n}]);t=elltors(e);r=ellrank(e,0);"
               "if(#t[3]>1,quit(2));"
               "v=if(t[1]==1,[],vector(t[1]-1,i,ellmul(e,t[3][1],i)));"
               "print([r[1],r[2],t[1],vector(#v,i,[Str(v[i][1]),Str(v[i][2])])]);quit(0);\n")
    try:
        lo,hi,order,points = json.loads(pari(gp,command,stack=128000000,timeout=timeout))
    except subprocess.TimeoutExpired:
        return {"status":"timeout"}
    except (ArithmeticError,subprocess.CalledProcessError,json.JSONDecodeError):
        return {"status":"pari_error"}
    assert len(points)==order-1 and len({tuple(point) for point in points})==len(points)
    coordinates = [tuple(map(Fraction,point)) for point in points]
    assert all(y*y==x**3+n for x,y in coordinates)
    return {"status":"completed","rank":[lo,hi],"torsion_order":order,"torsion_points":points,
            "axis_torsion_only":all(not x or not y for x,y in coordinates)}


def audit_shape(gp,shape,timeout):
    d = sum(x**6 for x in shape)
    factors = factor(d)
    trials = []
    for sign,power in CHARTS:
        n = sign*prod(p**((power*e)%6) for p,e in factors.items())
        result = mordell_rank(gp,n,timeout)
        trials.append({"sign":sign,"power":power,"constant":str(n),**result})
        if result.get("rank")==[0,0] and result["axis_torsion_only"]:
            break
    closed = trials[-1].get("rank")==[0,0] and trials[-1]["axis_torsion_only"]
    return {"shape":shape,"D":d,"factorization":factors,"closed":closed,"quotients":trials}


@cache
def cubefree(n):
    return prod(p**(e%3) for p,e in factor(n).items())


def cubic_has_point(result,c):
    if result.get("rank")!=[0,0]:
        return True
    for x,y in (tuple(map(Fraction,p)) for p in result["torsion_points"]):
        if x>0 and y>0 and y!=36*c:
            return True
    return False


def descend_cubic_allocations(gp,allocations,timeout):
    coefficients = sorted({cubefree(2*k) for row in allocations for lr in row["surviving_allocations"]
                           for k in lr if cubefree(2*k)<=CUBIC_COEFFICIENT_CAP})
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = dict(zip(coefficients,pool.map(lambda c:mordell_rank(gp,-432*c*c,timeout),coefficients)))
    for row in allocations:
        closed,open_rows = [],[]
        for left,right in row["surviving_allocations"]:
            for side,c in (("sum",cubefree(2*right)),("difference",cubefree(2*left))):
                if c in results and not cubic_has_point(results[c],c):
                    closed.append({"factor_pair":[left,right],"side":side,"cubic_coefficient":c})
                    break
            else:
                open_rows.append((left,right))
        row["cubic_rank_exclusions"] = closed
        row["late_local_exclusions"] = [
            {"factor_pair":[left,right],"prime":229} for left,right in open_rows
            if not finite_cubes(left,right,row["base"],229,229)]
        removed = {tuple(x["factor_pair"]) for x in row["late_local_exclusions"]}
        row["remaining_allocations"] = [lr for lr in open_rows if lr not in removed]
    return results


def inverse_rows(paths):
    report = sorted((json.loads(p.read_text(encoding="utf-8-sig")) for p in paths),
                    key=lambda item:(item["base"],item["height"]))
    old = {r[:5] for r in seed_rows()}
    reconstructed = []
    for run in report:
        run.setdefault("relax_extra_local_cube",False)
        k = run["base"]
        low,high = run["height"]
        for hit in run["hits"]:
            f,y = hit["F"],hit["Y"]
            terms = tuple(k*a for a in hit["shape"])
            left,right = hit["factor_pair"]
            assert low<=max(hit["shape"])<=high and left+right==f**3 and abs(left-right)==y
            assert f**6-sum(a**6 for a in terms)==y*y
            failure = [p for p in (2,3,7) if not local_sixth(y*y,p)]
            assert failure==hit.setdefault("failed_at_2_3_7",[]) and (not failure or run["relax_extra_local_cube"])
            if "first_tested_bad_prime" in hit:
                hit["first_other_tested_bad_prime"] = hit.pop("first_tested_bad_prime")
            hit["already_known"] = (f,*terms) in old
            reconstructed.append((hit,k))
    return report,reconstructed


def released_terms(hit,base,exe=None):
    f = hit["F"]
    terms = tuple(base*a for a in hit["shape"])
    tables = list(local_tables())
    binary = []
    for fixed in sorted(set(combinations(terms,3))):
        n = f**6-sum(t**6 for t in fixed)
        binary.append({"kept":fixed,"N":str(n),**two_term_filters(n,tables)})
    ternary = []
    for fixed in sorted(set(combinations(terms,2))):
        n = f**6-sum(t**6 for t in fixed)
        local = integral_triple_obstructions(n)
        row = {"kept":fixed,"N":str(n),"integral_local_obstructions":local}
        scale = 3 if n%729==0 else 1
        normalized = n//scale**6
        if exe and not local and normalized%8==normalized%7==1 and normalized%9 in (1,2,3):
            counts,points = run_search(exe,normalized,f,scale,1,8192)
            certificates = [certify_candidate((f,*fixed,Fraction(scale*a,q)),
                                              (Fraction(scale*b,q),Fraction(scale*c,q))) for q,a,b,c in points]
            row["denominator_window"] = {"bound":8192,**counts,"counterexamples":certificates}
        ternary.append(row)
    return {"F":f,"terms":terms,"two_moving":binary,"three_moving":ternary}


def controls():
    # Local cubic obstructions must preserve actual projective witnesses.
    # F=3, E=1, scale numerator and denominator both 1.
    left,right = (3**3-1)//2,(3**3+1)//2
    for p in GOOD_PROBES:
        assert finite_cubes(left,right,42,p,p)
    assert support_cubes(left,right,13)
    f = 1+42**6
    left,right = (f**3-1)//2,(f**3+1)//2
    assert finite_cubes(left,right,42,3,27) and finite_cubes(left,right,42,7,343)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("windows",nargs="+",type=Path)
    parser.add_argument("--secants",type=Path,required=True)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--ternary-exe",type=Path,required=True)
    parser.add_argument("--rank-timeout",type=int,default=6)
    parser.add_argument("--output",type=Path,default=DATA/"square_shape_cubics.json")
    args = parser.parse_args()
    controls()
    windows,hits = inverse_rows(args.windows)
    shapes = {}
    for f,a,b,c,d,y in seed_rows():
        g = gcd(a,b,c,d)
        shapes.setdefault((a//g,b//g,c//g,d//g),set()).add(f)
    for hit,_ in hits:
        shapes.setdefault(tuple(hit["shape"]),set()).add(hit["F"])
    with ThreadPoolExecutor(max_workers=4) as pool:
        audits = list(pool.map(lambda shape:audit_shape(args.gp,shape,args.rank_timeout),sorted(shapes)))
    relaxed = [released_terms(hit,k,args.ternary_exe) for hit,k in hits if not hit["already_known"]]
    prime_pool = {p for row in audits for p in row["factorization"]}
    prime_pool.update(p for row in relaxed for chart in row["two_moving"] for p in chart.get("factorization",{}))
    prime_pool = sorted(prime_pool)
    cert = "v=["+",".join(map(str,prime_pool))+"];print(vecprod(apply(isprime,v)));quit(0);\n"
    assert pari(args.gp,cert,timeout=25).strip()=="1"
    for row in audits:
        row["source_F"] = sorted(shapes[row["shape"]])
    alloc_inputs = sorted({(k,tuple(hit["shape"])) for hit,k in hits})
    allocations = [allocation_audit(k,shape) for k,shape in alloc_inputs]
    cubics = descend_cubic_allocations(args.gp,allocations,args.rank_timeout)
    data = {"inverse_windows":windows,"secant_window":json.loads(args.secants.read_text(encoding="utf-8-sig")),
            "rank_timeout_per_quotient":args.rank_timeout,"mordell_audits":audits,"proved_primes":prime_pool,
            "cube_allocation_audits":allocations,"cube_coefficient_cap":CUBIC_COEFFICIENT_CAP,
            "cubic_curves":cubics,
            "relaxation_audits":relaxed}
    args.output.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    print("shapes",len(audits),"closed",sum(row["closed"] for row in audits),"inverse hits",len(hits),
          "new",sum(not hit["already_known"] for hit,_ in hits))


if __name__=="__main__":
    main()
