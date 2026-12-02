#!/usr/bin/env python3
"""Audit a moving sixth-power grid made from the product of two sixth-power pairs."""

import argparse
import json
import subprocess
from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd, prod
from pathlib import Path

from sympy import factorint, integer_nthroot, isprime

from audit_elliptic_residuals import pari
from search_elliptic_quadruples import certify_candidate
from search_seven_specializations import certify_primes, has_two_isogeny_class, local_tables
from verify_eisenstein_lifts import first_extra_obstruction, lifting_classes


DATA = Path(__file__).with_name("data")


@cache
def factors(n):
    values = {int(p):int(e) for p,e in factorint(n).items()}
    assert prod(p**e for p,e in values.items())==n
    return values


def difference_factors(f,e):
    result = Counter()
    for block in (f-e,f+e,f*f+f*e+e*e,f*f-f*e+e*e):
        result.update(factors(block))
    return dict(result)


def arms(height):
    for a in range(1,height+1):
        for b in range(1,a+1):
            if gcd(a,b)==1:
                yield a,b,a**6+b**6


def split(n,p):
    v = 0
    while n%p==0:
        n //= p
        v += 1
    return v,n


def first_failure(n,tables):
    for p,m,allowed in tables:
        # Only divide out complete sixth powers. This also models negative
        # valuations after clearing a rational coefficient by a sixth power.
        unit = n
        step = p**6
        while unit%step==0:
            unit //= step
        if unit%m not in allowed:
            return p
    return None


def tandem_places(n):
    e,u = split(n,2)
    if e%6>2 or u%8 not in (1,5) or (e%6==0 and u%8!=1):
        return False
    for p,m in ((3,9),(7,7)):
        e,u = split(n,p)
        if e%6 or u%m not in (1,2,4):
            return False
    return True


def reduction(left,right):
    exponents = {p:(left.get(p,0)-right.get(p,0))%6 for p in left.keys()|right.keys()}
    return {p:e for p,e in sorted(exponents.items()) if e}


def sixth_root(x):
    a,aa = integer_nthroot(x.numerator,6)
    b,bb = integer_nthroot(x.denominator,6)
    return Fraction(int(a),int(b)) if aa and bb else None


def product_certificate(f,e,a,b,c,d):
    return certify_candidate((f,a*c,a*d,b*c),(b*d,e))


def binary_descent(red):
    n = prod(p**w for p,w in red.items())
    if n==1:
        return "fermat"
    if n==2:
        return "equal_terms"
    if not has_two_isogeny_class(n,factorization=red):
        return "two_isogeny"
    if not any(first_extra_obstruction(red,l,q) is None for l,_,q in lifting_classes(red)):
        return "eisenstein"
    return "open"


def factor_norm(gp,n):
    script = (f"f=factor({n});"
              "print(vector(matsize(f)[1],i,[Str(f[i,1]),f[i,2]]));quit(0);\n")
    try:
        result = {int(p):e for p,e in json.loads(pari(gp,script,stack=128000000,timeout=45))}
    except (ArithmeticError,subprocess.CalledProcessError,subprocess.TimeoutExpired):
        return None
    assert prod(p**e for p,e in result.items())==n
    return result


def rational_tangent(a,b):
    x,y = a**6,b**6
    delta = x-y
    norm = (x*x+7*x*y+y*y)**2-27*(x*y)**2
    f,e = Fraction(a*a*(x+2*y),delta),Fraction(b*b*(2*x+y),delta)
    assert f>e>0 and f**3-e**3==x+y and f**3+e**3==Fraction(norm,delta**3)
    return f,e,norm,delta


def tangent_search(height,tables,gp):
    counts = Counter()
    survivors = []
    prime_pool = set()
    hits = []
    sixths = [i**6 for i in range(height+1)]
    for a in range(2,height+1):
        for b in range(1,a):
            if gcd(a,b)!=1:
                continue
            x,y = sixths[a],sixths[b]
            delta = x-y
            norm = (x*x+7*x*y+y*y)**2-27*(x*y)**2
            first = first_failure(norm*delta**3,tables)
            if first is not None:
                counts[f"local_{first}"] += 1
                continue
            f,e,_,_ = rational_tangent(a,b)
            fd = difference_factors(a,b)
            p = next((p for p,w in sorted(fd.items()) if p>=5 and p%4==3 and w%2),None)
            if p is not None:
                exp = -3*split(delta,p)[0]
                assert norm%p
                block = "denominator"
            else:
                p = next((int(p) for p,w in factorint(norm,limit=100000).items()
                          if p>=5 and p%4==3 and w%6 and isprime(p)),None)
                exp = split(norm,p)[0] if p else None
                block = "numerator" if p else None
            row = {"ratio":[a,b],"F":str(f),"E":str(e)}
            if p is None:
                fn = factor_norm(gp,norm)
                if fn is not None:
                    prime_pool.update(fn)
                    prime_pool.update(fd)
                    red = reduction(fn,{q:3*k for q,k in fd.items()})
                    inert = next((q for q in red if q%4==3),None)
                    if inert is not None:
                        p = inert
                        exp = fn.get(p,0)-3*fd.get(p,0)
                        block = "numerator" if p in fn else "denominator"
                    else:
                        stage = binary_descent(red)
                        if stage=="equal_terms":
                            r = sixth_root(Fraction(norm,2*delta**3))
                            assert r is not None
                            hits.append(product_certificate(f,e,a,b,r,r))
                        row.update({"native_norm_factorization":fn,"delta_factorization":fd,
                                    "reduced_factorization":red,"global_check":stage})
                        block = "everywhere_local"
            if p:
                prime_pool.add(p)
                assert exp%6
            counts[block or "unresolved_support"] += 1
            row.update({"first_inert_prime":p,"valuation":exp,"obstruction_block":block})
            survivors.append(row)
    return {"height":height,"counts":dict(counts),"small_place_survivors":survivors,
            "counterexamples":hits},prime_pool


def product_search(height,arm_height,tables):
    counts = Counter()
    tested = Counter()
    open_rows = []
    rays = []
    prime_pool = set()
    arm_rows = [(a,b,n,factors(n)) for a,b,n in arms(arm_height)]
    for _,_,_,fact in arm_rows:
        prime_pool.update(fact)
    sixths = [i**6 for i in range(height+1)]
    example = None
    hits = []
    for f in range(2,height+1):
        if gcd(f,42)!=1:
            continue
        for e in range(1,f):
            if gcd(f,e)!=1:
                continue
            counts["primitive"] += 1
            k = sixths[f]-sixths[e]
            if not tandem_places(k):
                continue
            counts["three_places"] += 1
            fk = difference_factors(f,e)
            prime_pool.update(fk)
            assert prod(p**w for p,w in fk.items())==k
            if any(p%4==3 and w%6 for p,w in fk.items()):
                continue
            rays.append([f,e])
            for a,b,pair,fp in arm_rows:
                bad = first_failure(k*pair**5,tables)
                if bad is not None:
                    tested[f"local_{bad}"] += 1
                    continue
                tested["everywhere_local"] += 1
                red = reduction(fk,fp)
                n = prod(p**w for p,w in red.items())
                row = {"F":f,"E":e,"arm":[a,b],"D":str(n),"factorization":red}
                stage = binary_descent(red)
                if stage=="equal_terms":
                    r = sixth_root(Fraction(k,2*pair))
                    assert r is not None
                    hits.append(product_certificate(f,e,a,b,r,r))
                    stage = "counterexample"
                elif stage=="open":
                    open_rows.append(row)
                if example is None or n<int(example["D"]):
                    example = {**row,"stage":stage}
                tested[stage] += 1
    return {"height":height,"arm_height":arm_height,"arm_count":len(arm_rows),
            "outer_counts":dict(counts),"outer_ratios":rays,"fiber_counts":dict(tested),
            "open_fibers":open_rows,"lowest_local_D":example,"counterexamples":hits},prime_pool


def controls(tables):
    rational_tangent(3,2)
    # This exact positive pair has a genuine denominator.
    q = Fraction(2**6+3**6,5**6)
    assert sixth_root(q/793)==Fraction(1,5)
    assert first_failure(q.numerator*q.denominator**5,tables) is None
    left,right = factors(2**6+3**6),factors(5**6)
    assert reduction(left,right)==left
    assert has_two_isogeny_class(793,factorization=left)
    assert any(first_extra_obstruction(left,l,q) is None for l,_,q in lifting_classes(left))
    for a,b,c,d in ((2,3,5,7),(1,1,1,2)):
        k = (a**6+b**6)*(c**6+d**6)
        assert k==sum(t**6 for t in (a*c,a*d,b*c,b*d)) and tandem_places(k)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--tangent-height",type=int,default=1500)
    parser.add_argument("--outer-height",type=int,default=1250)
    parser.add_argument("--arm-height",type=int,default=64)
    parser.add_argument("--output",type=Path,default=DATA/"linked_sixth_product.json")
    args = parser.parse_args()
    tables = list(local_tables())
    controls(tables)
    tangent,prime_pool = tangent_search(args.tangent_height,tables,args.gp)
    print("tangent",len(tangent["small_place_survivors"]),flush=True)
    product_rows,primes = product_search(args.outer_height,args.arm_height,tables)
    prime_pool.update(primes)
    primes = sorted(prime_pool)
    for i in range(0,len(primes),128):
        certify_primes(primes[i:i+128],args.gp)
    report = {"tangent":tangent,"independent_product":product_rows,"proved_primes":len(primes)}
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(product_rows["fiber_counts"])


if __name__=="__main__":
    main()
