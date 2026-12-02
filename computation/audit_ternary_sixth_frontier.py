#!/usr/bin/env python3
"""Audit common denominators and globally exclude fixed ratios of ternary sixths."""

import argparse
import json
import subprocess
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import gcd, lcm, prod
from pathlib import Path

from sympy import factorint, integer_nthroot, primerange

from audit_elliptic_residuals import pari
from search_elliptic_quadruples import certify_candidate


DATA = Path(__file__).with_name("data")
SMALL = tuple(int(p) for p in primerange(5,421) if p!=7)
DENOMINATOR_PRIMES = (2,3,7,31,67,79,139,223)
SIXTHS = {m:set(pow(u,6,m) for u in range(m)) for m in (*SMALL,729)}
RANK_CASE_HEIGHT = 64
PRIORITY = (2245,1680,2016)


def source_rows():
    source = json.loads((DATA/"exact_square_frontiers.json").read_text(encoding="utf-8"))
    for row in source["release_two_terms"]:
        f = row["F"]
        for target in row["targets"]:
            if target["integral_local_obstructions"]:
                continue
            a,b = target["kept"]
            n = int(target["N"])
            assert n==f**6-a**6-b**6
            scale = 3 if n%729==0 else 1
            yield f,a,b,n//scale**6,scale


def factor(n):
    factors = {int(p):int(e) for p,e in factorint(n).items()}
    assert prod(p**e for p,e in factors.items())==n
    return factors


def allowed_projective(p,a,b,c):
    values = SIXTHS[p]
    return (-a*pow(b,-1,p))%p in values or any((-(b*y+c)*pow(a,-1,p))%p in values for y in values)


def allowed_support(n,m,p,nf,mf):
    # Remove individual p-adic sixth powers before comparing the valuations.
    v,w = mf.get(p,0),nf.get(p,0)
    terms = ((0,1),(v%6,m//p**v%p),(w%6,-n//p**w%p))
    for (e,a),(f,b) in combinations(terms,2):
        if e==f and pow(-a*pow(b,-1,p)%p,(p-1)//gcd(p-1,6),p)==1:
            return True
    return len({e for e,_ in terms})==1 and (
        p>=421 or allowed_projective(p,*(unit for _,unit in terms)))


def prescreen(n,nf,small_good,m):
    # At 2 and 7, n itself is a local sixth power. At 3 this is true
    # exactly when the normalized unit count is one.
    if n%9!=1 and not any((n-m*y)%729 in SIXTHS[729] for y in SIXTHS[729]):
        return 3
    for p,allowed in small_good:
        if m%p not in allowed:
            return p
    for p,e in nf.items():
        if p in (2,3,7) or e%6==0 or m%p==0:
            continue
        if pow(-m%p,(p-1)//gcd(p-1,6),p)!=1:
            return p
    return None


def local_ratios(n,height,factors):
    assert n%8==n%7==1 and n%9 in (1,2,3)
    # Exclude singular reductions from this smooth table and check them below.
    nf = factor(n)
    small_good = [(p,{0}|{m for m in range(1,p) if allowed_projective(p,1,m,-n)})
                  for p in SMALL if p not in nf]
    obstructions = Counter()
    survivors = []
    for b in range(1,height+1):
        for a in range(1,b+1):
            if gcd(a,b)!=1:
                continue
            m = a**6+b**6
            p = prescreen(n,nf,small_good,m)
            if p is None:
                if m not in factors:
                    factors[m] = factor(m)
                mf = factors[m]
                p = next((q for q in sorted((nf.keys()|mf.keys())-{2,3,7})
                          if not allowed_support(n,m,q,nf,mf)),None)
            if p is None:
                survivors.append((a,b))
            else:
                obstructions[p] += 1
            if a==b==1:
                equal = p
    return nf,dict(sorted(obstructions.items())),survivors,equal


def primitive(values):
    z = lcm(*(v.denominator for v in values))
    terms = tuple(sorted(int(v*z) for v in values))
    common = gcd(*terms)
    return tuple(t//common for t in terms)


def simultaneous_shapes(n,ratios):
    shapes = set()
    for (a,b),(c,d) in combinations_with_replacement(ratios,2):
        for u,v in product((Fraction(a,b),Fraction(b,a)),(Fraction(c,d),Fraction(d,c))):
            shapes.add(primitive((Fraction(1),u,v)))
    matching = []
    for shape in sorted(shapes):
        k = Fraction(n,sum(t**6 for t in shape))
        a,exact_a = integer_nthroot(k.numerator,6)
        b,exact_b = integer_nthroot(k.denominator,6)
        if exact_a and exact_b:
            matching.append(tuple(t*Fraction(int(a),int(b)) for t in shape))
    return len(shapes),matching


def reduced_mordell_constant(a,b,c):
    signs = -1 if (a<0)==(c<0) else 1
    factors = Counter()
    for value,exponent in ((a,3),(b,2),(c,1)):
        for p,e in factor(abs(value)).items():
            factors[p] += e*exponent
    return signs*prod(p**(e%6) for p,e in factors.items())


def rank_and_torsion(gp,D,timeout):
    # A failed external computation has no arithmetic consequence.
    command = (f"setrand(1);e=ellinit([0,0,0,0,{D}]);t=elltors(e);r=ellrank(e,0);"
               "print([r[1],r[2],t[1]]);quit(0);\n")
    try:
        return json.loads(pari(gp,command,stack=128000000,timeout=timeout))
    except subprocess.TimeoutExpired:
        return "timeout"
    except (ArithmeticError,subprocess.CalledProcessError,json.JSONDecodeError):
        return "pari_error"


def mordell_certificate(gp,n,ratio,timeout):
    a,b = ratio
    m = a**6+b**6
    order = ((m,1,-n),(-n,1,m),(1,m,-n),(1,-n,m),(m,-n,1),(-n,m,1))
    trials = []
    for chart in order:
        D = reduced_mordell_constant(*chart)
        result = rank_and_torsion(gp,D,timeout)
        trials.append({"coefficients":[str(x) for x in chart],"D":str(D),"result":result})
        if result==[0,0,1]:
            return True,trials
    return False,trials


def run_search(exe,n,f,scale,low,high):
    result = subprocess.run([str(exe.resolve()),str(n),str(f),str(scale),str(low),str(high)],
                            check=True,text=True,capture_output=True)
    *hits,last = result.stdout.splitlines()
    label,*values = last.split()
    assert label=="counts" and len(values)==6
    counts = dict(zip(("denominators","anchors","paired_anchors","targets","exact_root_checks","hits"),map(int,values)))
    hits = [tuple(map(int,line.split())) for line in hits]
    assert counts["hits"]==len(hits)
    assert counts["denominators"]==sum(all(q%p for p in DENOMINATOR_PRIMES) for q in range(low,high+1))
    assert len(set(hits))==len(hits)
    for d,a,b,c in hits:
        assert low<=d<=high and gcd(d,a,b,c)==1 and a**6+b**6+c**6==n*d**6
    return counts,hits


def controls(exe):
    for triple in ((11,42,84),(11,14,42)):
        n = sum(t**6 for t in triple)
        found = run_search(exe,n,100,1,1,1)[1]
        assert (1,*triple) in found
    n = 71957042193
    found = run_search(exe,n,80,1,5,5)[1]
    assert (5,146,35,322) in found
    assert (5,46) in local_ratios(n,46,{})[2]
    reference = (Fraction(11),Fraction(42),Fraction(84))
    assert reference in simultaneous_shapes(sum(t**6 for t in reference),[(1,2),(11,42)])[1]
    blocked = tuple(p for p in SMALL if not any(
        (a or b) and (-a-b)%p in SIXTHS[p] for a in SIXTHS[p] for b in SIXTHS[p]))
    assert blocked==DENOMINATOR_PRIMES[3:]


def priority_square_points(gp,n,ratios,height):
    readings = []
    for a,b in ratios:
        m = a**6+b**6
        command = (f"v=hyperellratpoints({n}-{m}*x^6,{height});"
                   "print(vector(#v,i,[Str(v[i][1]),Str(v[i][2])]));quit(0);\n")
        points = json.loads(pari(gp,command,stack=128000000,timeout=70))
        assert all(y*y==n-m*x**6 for x,y in (map(Fraction,p) for p in points))
        readings.append({"ratio":[a,b],"height":height,"affine_points":points})
    return readings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--denominator",type=int,default=8192)
    parser.add_argument("--priority-denominator",type=int,default=32768)
    parser.add_argument("--ratio-height",type=int,default=256)
    parser.add_argument("--rank-timeout",type=int,default=8)
    parser.add_argument("--square-height",type=int,default=2000000)
    parser.add_argument("--output",type=Path,default=DATA/"ternary_sixth_frontier.json")
    args = parser.parse_args()
    if args.denominator<5 or args.priority_denominator<args.denominator or args.ratio_height<1 or args.rank_timeout<1 or args.square_height<2:
        parser.error("invalid bound")
    controls(args.exe)
    factors = {}
    prime_pool = set()
    rows = []
    for f,a,b,n,scale in source_rows():
        fact,bads,local,equal = local_ratios(n,args.ratio_height,factors)
        prime_pool.update(fact)
        shapes,possible = simultaneous_shapes(n,local)
        counts,hits = run_search(args.exe,n,f,scale,1,args.denominator)
        certificates = [certify_candidate((f,a,b,scale*t[0]),tuple(scale*v for v in t[1:])) for t in possible]
        for q,u,v,w in hits:
            certificates.append(certify_candidate((f,a,b,Fraction(scale*u,q)),
                                                   (Fraction(scale*v,q),Fraction(scale*w,q))))
        ranks = []
        for ratio in local:
            if ratio[1]>RANK_CASE_HEIGHT:
                continue
            closed,trials = mordell_certificate(args.gp,n,ratio,args.rank_timeout)
            ranks.append({"ratio":ratio,"rank_zero_exclusion":closed,"trials":trials})
        row = {"F":f,"kept":[a,b],"normalized_residue":str(n),"numerator_scale":scale,
               "factorization":{str(p):e for p,e in fact.items()},"equal_pair_first_obstruction":equal,
               "local_obstructions":bads,"everywhere_local_ratios":local,"two_small_pair_shapes":shapes,
               "denominator_window":counts,"mordell_checks":ranks,"counterexamples":certificates}
        if (f,a,b)==PRIORITY:
            if args.priority_denominator>args.denominator:
                low = args.denominator+1
                extra,extra_hits = run_search(args.exe,n,f,scale,low,args.priority_denominator)
                row["extra_denominator_window"] = {"low":low,"high":args.priority_denominator,**extra}
                for q,u,v,w in extra_hits:
                    certificates.append(certify_candidate((f,a,b,Fraction(scale*u,q)),
                                                           (Fraction(scale*v,q),Fraction(scale*w,q))))
            row["square_quotient_windows"] = priority_square_points(args.gp,n,local,args.square_height)
        rows.append(row)
        print(f,[a,b],"local ratios",len(local),"joint shapes",shapes,"denominator hits",len(hits),flush=True)
    for mf in factors.values():
        prime_pool.update(mf)
    # Certify all prime factors used by the complete local sieve in compact batches.
    primes = sorted(prime_pool)
    for i in range(0,len(primes),128):
        script = "v=["+",".join(map(str,primes[i:i+128]))+"];print(vecprod(apply(isprime,v)));quit(0);\n"
        assert pari(args.gp,script,timeout=30).strip()=="1"
    report = {"denominator_bound":args.denominator,"pair_ratio_height":args.ratio_height,
              "rank_probe_ratio_height":RANK_CASE_HEIGHT,"rank_timeout_per_quotient":args.rank_timeout,
              "prime_factors_certified":len(primes),"rows":rows}
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
