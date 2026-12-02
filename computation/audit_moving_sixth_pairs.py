#!/usr/bin/env python3
"""Construct moving five-term fibers with two independently chosen pair shapes."""

import argparse
import json
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
from math import gcd, prod
from pathlib import Path

from sympy import integer_nthroot, primerange

from audit_elliptic_residuals import pari
from audit_linked_sixth_product import arms, difference_factors, factors, split
from audit_square_shape_cubics import mordell_rank
from search_elliptic_quadruples import certify_candidate
from search_seven_specializations import certify_primes


DATA = Path(__file__).with_name("data")
SMALL_PRIMES = tuple(int(p) for p in primerange(5,421) if p!=7)
PARAMETER_PRIMES = (2,3,7)


@cache
def sixths(m):
    return frozenset(pow(x,6,m) for x in range(m))


def coefficient(n,p,m):
    e,u = split(n,p)
    return e%6,u%m


@cache
def local_signature(p,signature):
    exponents = {e for e,_ in signature}
    if p in (2,3):
        m = p**3
        for e in exponents:
            if sum(v==e for v,_ in signature)<2:
                continue
            weights = [u*p**((v-e)%6) for v,u in signature]
            for a,b,c in product(sixths(m),repeat=3):
                coords = (a,b,c)
                if any(v==e and x%p for (v,_),x in zip(signature,coords)):
                    if sum(w*x for w,x in zip(weights,coords))%m==0:
                        return True
        return False
    if len(exponents)==3:
        return False
    if len(exponents)==2:
        _,a,b = next((e,a,b) for (e,a),(f,b) in combinations(signature,2) if e==f)
        return pow((-a*pow(b,-1,p))%p,(p-1)//gcd(p-1,6),p)==1
    if p>=421:
        return True
    (_,a),(_,b),(_,c) = signature
    table = sixths(p)
    inv = pow(a,-1,p)
    return (-b*inv)%p in table or any((-(b*y+c)*inv)%p in table for y in table)


def local_at(p,*coeffs):
    m = p**3 if p in (2,3) else p
    return local_signature(p,tuple(coefficient(n,p,m) for n in coeffs))


def four_places(k):
    for p,m in ((2,8),(3,9),(7,7)):
        n = k
        while n%p**6==0:
            n //=p**6
        if n%m not in (1,2,3,4):
            return False
    return True


def candidates_from_support(rows,fact):
    active = tuple(p for p,e in sorted(fact.items()) if p not in PARAMETER_PRIMES and e%6)
    exponent = {p:(p-1)//gcd(p-1,6) for p in active}
    signs = tuple(pow(p-1,exponent[p],p) for p in active)
    regular = defaultdict(list)
    exceptional = []
    for i,(_,_,k) in enumerate(rows):
        if any(k%p==0 for p in active):
            exceptional.append(i)
        else:
            key = tuple(pow(k%p,exponent[p],p) for p in active)
            regular[key].append(i)
    for key,indices in regular.items():
        other = tuple(s*x%p for s,x,p in zip(signs,key,active))
        for i in indices:
            for j in regular.get(other,()):
                if i<j:
                    yield i,j
    exceptions = set(exceptional)
    for i in exceptional:
        for j in range(len(rows)):
            if i==j or (j<i and j in exceptions):
                continue
            yield min(i,j),max(i,j)


def fiber_grid(height,arm_height):
    arm_rows = list(arms(arm_height))
    signatures = {n:tuple(coefficient(n,p,p**3 if p in (2,3) else p) for p in PARAMETER_PRIMES)
                  for _,_,n in arm_rows}
    prime_pool = {p for _,_,n in arm_rows for p in factors(n)}
    counts = Counter()
    surviving = []
    power = [t**6 for t in range(height+1)]
    smooth = SMALL_PRIMES
    for f in range(2,height+1):
        if gcd(f,42)!=1:
            continue
        for e in range(1,f):
            if gcd(f,e)!=1:
                continue
            counts["outer_ratios"] += 1
            k = power[f]-power[e]
            if not four_places(k):
                continue
            fact = difference_factors(f,e)
            if fact.get(31,0)%6:
                continue
            counts["outer_after_four_units"] += 1
            normalized_k = tuple(coefficient(-k,p,p**3 if p in (2,3) else p) for p in PARAMETER_PRIMES)
            prime_pool.update(fact)
            for i,j in candidates_from_support(arm_rows,fact):
                a,b,p = arm_rows[i]
                c,d,q = arm_rows[j]
                counts["pairs_after_support_key"] += 1
                a_sig,b_sig = signatures[p],signatures[q]
                bad = next((l for idx,l in enumerate(PARAMETER_PRIMES)
                            if not local_signature(l,(a_sig[idx],b_sig[idx],normalized_k[idx]))),None)
                if bad is not None:
                    counts[f"at_{bad}"] += 1
                    continue
                support = (fact.keys()|factors(p).keys()|factors(q).keys())-set(PARAMETER_PRIMES)
                if any(not local_at(l,p,q,-k) for l in sorted(support)):
                    counts["at_support"] += 1
                    continue
                if any(not local_at(l,p,q,-k) for l in smooth if l not in support):
                    counts["at_good_small_prime"] += 1
                    continue
                surviving.append({"F":f,"E":e,"arm1":[a,b],"arm2":[c,d],
                                  "P":p,"Q":q,"K":str(k),"K_factorization":fact})
    result = {"height":height,"arm_height":arm_height,"arms":len(arm_rows),
              "full_parameter_fibers":counts["outer_ratios"]*len(arm_rows)*(len(arm_rows)-1)//2,
              "counts":dict(counts),"everywhere_local":len(surviving)}
    return result,sorted(surviving,key=lambda r:(r["P"]*r["Q"]*int(r["K"]),r["F"],r["E"],r["arm1"],r["arm2"])),prime_pool


def quotient_constant(a,b,c):
    exponents = Counter()
    for n,m in ((a,3),(b,2),(c,1)):
        for p,e in factors(abs(n)).items():
            exponents[p] += m*e
    constant = prod(p**(e%6) for p,e in exponents.items())
    return -constant if (a<0)==(c<0) else constant


def square_window(gp,k,p,q,height):
    program = (f"v=hyperellratpoints({q*k}-{p*q}*x^6,{height});"
               "print(vector(#v,i,[Str(v[i][1]),Str(v[i][2])]));quit(0);\n")
    values = json.loads(pari(gp,program,stack=128000000,timeout=40))
    result = []
    for x,v in (tuple(map(Fraction,point)) for point in values):
        assert v*v==q*(k-p*x**6)
        if x>0 and v>0:
            result.append((x,v/q))
    return result


def conic_point(p,q,u,v,t):
    return projective_conic(p,q,u,v,t.numerator,t.denominator)


def projective_conic(p,q,u,v,a,b):
    s = -2*(p*u*b+q*v*a)/(p*b*b+q*a*a)
    return u+b*s,v+a*s


def local_cube(value,p):
    if not value:
        return False
    a,x = split(abs(value.numerator),p)
    b,y = split(value.denominator,p)
    if (a-b)%3:
        return False
    if p==2:
        return True
    m = 9 if p==3 else p
    return (x*pow(y,-1,m))%m in (1,m-1)


def local_parameter(p,q,u,v,prime):
    previous = 0
    limit = {2:10,3:10,7:5}[prime]
    for j in range(1,limit+1):
        width = prime**j
        for a in range(previous,width):
            if all(local_cube(x,prime) for x in projective_conic(p,q,u,v,a,1)):
                return a,1
        start = previous+(-previous)%prime
        for b in range(start,width,prime):
            if all(local_cube(x,prime) for x in projective_conic(p,q,u,v,1,b)):
                return 1,b
        previous = width
    return None


def joint_conic_seed(p,q,u,v):
    local = [local_parameter(p,q,u,v,l) for l in PARAMETER_PRIMES]
    if any(t is None for t in local):
        return {"status":"chart_bound","local_parameters":local}
    for depth in range(1,19):
        moduli = [l**depth for l in PARAMETER_PRIMES]
        modulus = prod(moduli)
        crt = [modulus//m*pow(modulus//m,-1,m) for m in moduli]
        a,b = [sum(c*x for c,x in zip(crt,coords))%modulus for coords in zip(*local)]
        x,y = projective_conic(p,q,u,v,a,b)
        if all(local_cube(k,l) for k in (x,y) for l in PARAMETER_PRIMES):
            assert p*x*x+q*y*y==p*u*u+q*v*v
            return {"status":"completed","local_parameters":local,"precision":depth,
                    "parameter":[a,b],"cubic_locally":[str(abs(x)),str(abs(y))]}
    return {"status":"crt_depth","local_parameters":local}


def conic_seed(gp,k,p,q):
    program = (f"v=qfsolve(matdiagonal([{p},{q},{-k}]));"
               "if(type(v)!=\"t_COL\",quit(1));print([Str(v[1]),Str(v[2]),Str(v[3])]);quit(0);\n")
    a,b,c = map(Fraction,json.loads(pari(gp,program,stack=128000000,timeout=30)))
    assert c and p*a*a+q*b*b==k*c*c
    u,v = a/c,b/c
    if not u or not v:
        u,v = next((x,y) for t in range(1,6) for x,y in [conic_point(p,q,u,v,Fraction(t))] if x and y)
    u,v = abs(u),abs(v)
    assert u and v and p*u*u+q*v*v==k
    for t in (Fraction(-1),Fraction(1,2),Fraction(2)):
        x,y = conic_point(p,q,u,v,t)
        assert p*x*x+q*y*y==k
    return u,v


def cube_root(x):
    a,aa = integer_nthroot(x.numerator,3)
    b,bb = integer_nthroot(x.denominator,3)
    return Fraction(int(a),int(b)) if aa and bb else None


def audit_mordell(gp,row,timeout):
    p,q,k = row["P"],row["Q"],int(row["K"])
    constants = sorted({quotient_constant(a,b,c) for a,b,c in permutations((p,q,-k))},key=abs)
    readings = []
    closed = False
    for n in constants:
        rank = mordell_rank(gp,n,timeout)
        readings.append({"constant":str(n),**rank})
        if rank.get("rank")==[0,0] and rank["axis_torsion_only"]:
            closed = True
            break
    return {"input":{k:row[k] for k in ("F","E","arm1","arm2","P","Q","K")},
            "closed_by_rank_zero":closed,"mordell_quotients":readings}


def audit_conic(gp,row,height):
    p,q,k = row["P"],row["Q"],int(row["K"])
    u,v = conic_seed(gp,k,p,q)
    joint = joint_conic_seed(p,q,u,v)
    square_status = "completed"
    try:
        squares = square_window(gp,k,p,q,height)
    except subprocess.TimeoutExpired:
        squares = []
        square_status = "timeout"
    except (ArithmeticError,subprocess.CalledProcessError):
        squares = []
        square_status = "pari_error"
    hits = []
    for x,w in squares:
        y = cube_root(w)
        if y is None:
            continue
        a,b = row["arm1"]
        c,d = row["arm2"]
        hits.append(certify_candidate((row["F"],a*x,b*x,c*y),(d*y,row["E"])))
    if joint["status"]=="completed":
        x,y = [cube_root(Fraction(z)) for z in joint["cubic_locally"]]
        if x and y:
            a,b = row["arm1"]
            c,d = row["arm2"]
            hits.append(certify_candidate((row["F"],a*x,b*x,c*y),(d*y,row["E"])))
    return {"conic_seed":[str(u),str(v)],"joint_conic_seed":joint,
            "square_height":height,"square_status":square_status,
            "positive_square_points":[[str(x),str(w)] for x,w in squares],
            "counterexamples":sorted(set(hits))}


def controls():
    # Preserve an exact positive point with a nontrivial common denominator.
    p,q = 2**6+3**6,5**6+7**6
    k = p*3**6+q*5**6
    for l in sorted(set(SMALL_PRIMES)|set(PARAMETER_PRIMES)|factors(p*q*k).keys()):
        assert local_at(l,p*11**6,q*11**6,-k)
    demo = list(arms(8))
    fk = difference_factors(89,84)
    expected = {(i,j) for i,j in combinations(range(len(demo)),2)
                if all(local_at(l,demo[i][2],demo[j][2],-(89**6-84**6))
                       for l in fk if l not in PARAMETER_PRIMES and fk[l]%6)}
    found = list(candidates_from_support(demo,fk))
    assert len(found)==len(set(found)) and expected<=set(found)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--height",type=int,default=500)
    parser.add_argument("--arm-height",type=int,default=32)
    parser.add_argument("--rank-fibers",type=int,default=16)
    parser.add_argument("--rank-timeout",type=int,default=6)
    parser.add_argument("--square-height",type=int,default=500000)
    parser.add_argument("--output",type=Path,default=DATA/"moving_sixth_pairs.json")
    args = parser.parse_args()
    controls()
    report,local,pool = fiber_grid(args.height,args.arm_height)
    print({**report,"counts":report["counts"]},flush=True)
    with ThreadPoolExecutor(max_workers=4) as workers:
        bases = workers.map(lambda row:audit_conic(args.gp,row,args.square_height),local)
        for row,data in zip(local,bases):
            row.update(data)
    print("exact conic bases",len(local),flush=True)
    sample = local[:args.rank_fibers]
    with ThreadPoolExecutor(max_workers=4) as workers:
        audits = list(workers.map(lambda row:audit_mordell(args.gp,row,args.rank_timeout),sample))
    primes = sorted(pool)
    for i in range(0,len(primes),128):
        certify_primes(primes[i:i+128],args.gp)
    report.update({"proved_primes":len(primes),"rank_selection":"lowest P*Q*K",
                   "rank_timeout_per_quotient":args.rank_timeout,"local_fibers":local,"mordell_audits":audits})
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print("rank closed",sum(x["closed_by_rank_zero"] for x in audits),
          "square points",sum(len(x["positive_square_points"]) for x in local),flush=True)


if __name__=="__main__":
    main()
