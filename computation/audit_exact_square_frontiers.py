#!/usr/bin/env python3
"""Audit exact square seeds, their reciprocal quotients, and binary lifts."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt, prod
from pathlib import Path
from subprocess import run

from sympy import factorint, integer_nthroot, primerange

from audit_elliptic_residuals import pari
from audit_four_square_moment import local_sixth, quotient_models
from search_elliptic_quadruples import certify_candidate
from search_seven_specializations import has_two_isogeny_class, local_tables, passes_small_primes
from verify_eisenstein_lifts import first_extra_obstruction, lifting_classes
from verify_primitive_rows import lift_system


DATA = Path(__file__).with_name("data")
CHART = (2,3,7)
SEVENTH = 7**6


def read_report(lines):
    rows = []
    for line in lines:
        fields = line.split()
        if fields[0]=="counts":
            counts = dict(zip(("positive_tuples","through_2_3_7","root_tests","exact_squares"),map(int,fields[1:])))
            assert counts["exact_squares"]==len(rows)
            return counts,sorted(rows)
        assert len(fields)==7
        rows.append(tuple(map(int,fields)))
    raise ValueError("search output has no final count")


def independent_window(mode,high):
    accepted = []
    tested = passing = root_tests = 0
    chart_squares = [(m,{t*t%m for t in range(m)}) for m in (64,63,65,17,19)]
    auxiliary_squares = [(m,{t*t%m for t in range(m)}) for m in (256,63)]
    six = [t**6 for t in range(high+1)]
    for f in range(2,high+1):
        if mode=="local" and gcd(f,42)!=1:
            continue
        for terms in combinations_with_replacement(range(1,f),4):
            K = six[f]-sum(six[t] for t in terms)
            if K<=0:
                continue
            if mode=="auxiliary":
                h2 = f*f-sum(t*t for t in terms)
                if h2<0 or isqrt(h2)**2!=h2:
                    continue
                label = isqrt(h2)
                tested += 1
                modular = auxiliary_squares
            else:
                units = [[t for t in terms if t%p] for p in CHART]
                if any(len(row)>1 or (row and (six[f]-six[row[0]])%p**6)
                       for p,row in zip(CHART,units)):
                    continue
                tested += 1
                if any(not local_sixth(K,p) for p in CHART):
                    continue
                passing += 1
                label = sum(1<<i for i,row in enumerate(units) if row)
                modular = chart_squares
            if not all(K%m in allowed for m,allowed in modular):
                continue
            root_tests += 1
            y = isqrt(K)
            if y*y==K and gcd(f,*terms)==1:
                accepted.append((f,*terms,y,label))
    return dict(positive_tuples=tested,through_2_3_7=passing,root_tests=root_tests,
                exact_squares=len(accepted)),accepted


def run_search(exe,mode,high,low=2):
    result = run([str(exe.resolve()),mode,str(high),str(low)],capture_output=True,text=True,check=True)
    return read_report(result.stdout.splitlines())


def provenance(row,mode):
    f,a,b,c,d,Y,label = row
    assert 0<a<=b<=c<=d<f and gcd(f,a,b,c,d)==1
    assert f**6-a**6-b**6-c**6-d**6==Y*Y
    P = f*f-a*a-b*b-c*c-d*d
    if mode=="auxiliary":
        assert label*label==P
        u,v = Fraction(label),Fraction(0)
    else:
        assert gcd(f,42)==1 and all(local_sixth(Y*Y,p) for p in CHART)
        assert label==sum(1<<i for i,p in enumerate(CHART) if any(t%p for t in (a,b,c,d)))
        u,v = abs(Fraction(P+1,2)),abs(Fraction(P-1,2))
    assert u*u-v*v==P
    S = Fraction(f-a,f+a)
    x,y,z = (Fraction(t,f+a) for t in (b,c,d))
    assert S==x*x+y*y+z*z+(u*u-v*v)/(f+a)**2 and 0<S<1
    gamma = 30-48*(x**6+y**6+z**6)/S**3
    W = Fraction(4*Y,(f+a)**3)
    assert gamma**2!=324 and W*W==S*(3+gamma*S*S/3+3*S**4)
    X = 3*(S+1/S)
    models = quotient_models(gamma)
    images = {}
    for name,sign in (("plus",1),("minus",-1)):
        V = 3*W*(S+sign)/S**2
        a2,a4,a6 = models[name]
        assert V*V==X**3+a2*X**2+a4*X+a6
        assert W==V*S*S/(3*(S+sign))
        images[name] = str(V)
    assert X*X-36==(3*(1/S-S))**2
    return {"moment_defect":P,"signed_legs":[str(u),str(v)],"S":str(S),"gamma":str(gamma),
            "W":str(W),"X":str(X),"ordinates":images}


def first_bad_power(Y):
    support = {int(p):int(e) for p,e in factorint(Y).items()}
    assert prod(p**e for p,e in support.items())==Y
    covered = sorted(set(support)|set(map(int,primerange(2,422))))
    first = next((p for p in covered if not local_sixth(Y*Y,p)),None)
    assert (first is None)==integer_nthroot(Y,3)[1]
    return first,support


def two_term_filters(N,tables):
    for p,modulus,allowed in tables:
        if not passes_small_primes(N,[(p,modulus,allowed)]):
            return {"stage":"small_prime","prime":p}
    factors = {int(p):int(e) for p,e in factorint(N).items()}
    assert prod(p**e for p,e in factors.items())==N
    reduced = {p:e%6 for p,e in factors.items() if e%6}
    inert = next((p for p in sorted(reduced) if p%4==3),None)
    if inert:
        return {"stage":"inert_prime","prime":inert,"factorization":factors}
    D = prod(p**e for p,e in reduced.items())
    desc = [(L,Q) for L,_,Q in lifting_classes(reduced)
            if first_extra_obstruction(reduced,L,Q) is None]
    matrix = lift_system(D,factorization=reduced)
    allowed = has_two_isogeny_class(D,factorization=reduced)
    return {"stage":"everywhere_local","factorization":factors,"reduced":D,
            "two_isogeny":allowed,"matrix":matrix,"eisenstein_classes":desc}


def audit_rows(rows,mode):
    power_failures = Counter()
    paired_failures = Counter()
    all_primes = set()
    tables = list(local_tables())
    rows_with_proof = []
    fibers = {}
    for row in rows:
        f,*terms,Y,label = row
        first,support = first_bad_power(Y)
        all_primes.update(support)
        power_failures[first] += 1
        detail = {"row":row,"root_factorization":support,"first_bad_prime":first,
                  "reciprocal":provenance(row,mode)}
        if first is None:
            root,exact = integer_nthroot(Y,3)
            assert exact
            detail["counterexample"] = certify_candidate((f,*terms[:3]),(terms[3],int(root)))
        rows_with_proof.append(detail)
        for t in sorted(set(terms)):
            kept = terms.copy()
            kept.remove(t)
            key = f,*kept
            N = t**6+Y**2
            assert N==f**6-sum(i**6 for i in kept)
            if key not in fibers:
                info = two_term_filters(N,tables)
                all_primes.update(info.get("factorization",{}))
                key_name = f"{info['stage']}:{info['prime']}" if "prime" in info else info["stage"]
                paired_failures[key_name] += 1
                fibers[key] = {"F":f,"kept":kept,"N":str(N),"seeds":[],**info}
            fibers[key]["seeds"].append([t,Y])
    local = [info for info in fibers.values() if info["stage"]=="everywhere_local"]
    return {"squares":rows_with_proof,"first_bad_primes":dict(power_failures),"paired_fibers":len(fibers),
            "paired_obstructions":dict(paired_failures),"everywhere_local_pairs":local},all_primes


def integral_triple_obstructions(N):
    bad = []
    for p in (2,3,7,31,67,79,139,223):
        unit = N
        while unit%p**6==0:
            unit //= p**6
        if p in CHART:
            if unit%{2:8,3:9,7:7}[p] not in (1,2,3):
                bad.append(p)
        elif unit%p in ({0,15,23,27,29,30} if p==31 else {0}):
            bad.append(p)
    if N%13 in range(4,10):
        bad.append(13)
    if N%19 in (5,16,17):
        bad.append(19)
    return sorted(bad)


def seventh_triple_matches(N,unit_residues,limit,pair_powers):
    assert all(r**6%SEVENTH==N%SEVENTH for r in unit_residues)
    trials, hits = 0,[]
    for r in unit_residues:
        for u in range(r,limit,SEVENTH):
            pair = N-u**6
            if pair<=0:
                continue
            for v6,v in pair_powers.items():
                if 2*v6>pair:
                    break
                trials += 1
                w = pair_powers.get(pair-v6)
                if w is not None:
                    hits.append(tuple(sorted((u,v,w))))
    return trials,sorted(set(hits))


def release_two_terms(rows,bound=64):
    unity = [v for v in range(1,SEVENTH) if pow(v,6,SEVENTH)==1]
    assert len(unity)==6
    assert seventh_triple_matches(37**6+7**6+14**6,[37*r%SEVENTH for r in unity],
                                 40,{v**6:v for v in range(7,40,7)})[1]==[(7,14,37)]
    test_rhs = 1124444595*5**6
    assert test_rhs==35**6+73**6+161**6 and gcd(5,35,73,161)==1
    assert (35,73,161) in seventh_triple_matches(test_rhs,[73*r%SEVENTH for r in unity],
                                                170,{v**6:v for v in range(7,170,7)})[1]
    frontiers = []
    for f,a,b,c,d,_,_ in rows:
        assert all(t%7==0 for t in (a,b,c,d))
        targets = []
        for p,q in sorted(set(combinations((a,b,c,d),2))):
            N = f**6-p**6-q**6
            targets.append({"kept":[p,q],"N":str(N),"integral_local_obstructions":integral_triple_obstructions(N),
                            "last_targets":0,"hits":[]})
        for den in range(1,bound+1):
            if gcd(den,42)!=1:
                continue
            max_term = f*den
            unit_residues = [max_term*r%SEVENTH for r in unity]
            powers = {v**6:v for v in range(7,max_term,7)}
            for t in targets:
                N = int(t["N"])*den**6
                trials,hits = seventh_triple_matches(N,unit_residues,max_term,powers)
                t["last_targets"] += trials
                for hit in hits:
                    if gcd(den,*hit)==1:
                        t["hits"].append(certify_candidate((f,*t["kept"],Fraction(hit[0],den)),
                                                           tuple(Fraction(x,den) for x in hit[1:])))
        frontiers.append({"F":f,"common_denominator_bound":bound,
                          "denominators_checked":sum(gcd(q,42)==1 for q in range(1,bound+1)),
                          "targets":targets})
    return frontiers


def genus_two_polynomial(x,direction):
    a,b,c,h = direction
    L = a**6+b**6+c**6
    P = 27*h**6-L
    Q = 27*h**6+2*L
    return 3*(1-x*x)*(P*(1+x**4)+Q*x*x)


def genus_two_windows(gp,height):
    directions = [(7,13,17,13),(5,17,19,15)]
    models = []
    for direction in directions:
        coefs = [int(genus_two_polynomial(0,direction))]
        a,b,c,h = direction
        L = a**6+b**6+c**6
        coefs.extend((0,9*L,0,-9*L,0,-coefs[0]))
        polynomial = "+".join(f"({z})*x^{i}" for i,z in enumerate(coefs) if z)
        command = (f"v=hyperellratpoints({polynomial},{height});"
                   "print(vector(#v,i,[Str(v[i][1]),Str(v[i][2])]));quit(0);\n")
        points = json.loads(pari(gp,command,stack=256000000,timeout=60))
        assert all(y*y==genus_two_polynomial(x,direction) for x,y in (map(Fraction,p) for p in points))
        models.append({"direction":direction,"coefficients_low_to_high":coefs,"height":height,"affine_points":points})
    return models


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("auxiliary",type=Path)
    parser.add_argument("local",type=Path)
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--hyperelliptic-height",type=int,default=2000000)
    parser.add_argument("--output",type=Path,default=DATA/"exact_square_frontiers.json")
    args = parser.parse_args()
    report = {}
    prime_pool = set()
    for mode,high in (("auxiliary",900),("local",4000)):
        small = 24
        assert run_search(args.exe,mode,small)==independent_window(mode,small)
        counts,rows = read_report(getattr(args,mode).read_text(encoding="utf-8-sig").splitlines())
        assert rows and all(row[0]<=high for row in rows)
        _,positive = run_search(args.exe,mode,rows[0][0],rows[0][0])
        assert rows[0] in positive
        result,primes = audit_rows(rows,mode)
        prime_pool.update(primes)
        report[mode] = {"height":high,"counts":counts,"independent_control_height":small,**result}
    sample = two_term_filters(2**6+3**6,list(local_tables()))
    assert sample["stage"]=="everywhere_local" and sample["two_isogeny"] and sample["eisenstein_classes"]
    prime_vector = ",".join(map(str,sorted(prime_pool)))
    assert pari(args.gp,f"v=[{prime_vector}];print(vecprod(apply(isprime,v)));quit(0);\n").strip()=="1"
    report["proved_prime_factors"] = sorted(prime_pool)
    report["binary_lift_control"] = [2,3,2**6+3**6]
    report["release_two_terms"] = release_two_terms([item["row"] for item in report["local"]["squares"]])
    report["genus_two_windows"] = genus_two_windows(args.gp,args.hyperelliptic_height)
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print({mode:report[mode]["counts"] for mode in ("auxiliary","local")})


if __name__=="__main__":
    main()
