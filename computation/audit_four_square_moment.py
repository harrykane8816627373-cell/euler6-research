#!/usr/bin/env python3
"""Audit reciprocal quotient curves for the four-square sextic moment family."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, lcm
from pathlib import Path
from subprocess import run

from sympy import factorint, integer_nthroot, primerange

from audit_elliptic_residuals import pari
from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import add_mod, certify_candidate
from sieve_gaussian_ratio_lattices import split_unit, unit_class


DATA = Path(__file__).with_name("data")


def sphere_directions(bound):
    for h in range(1,bound+1):
        for a in range(1,h+1):
            for b in range(a,isqrt((3*h*h-a*a)//2)+1):
                c2 = 3*h*h-a*a-b*b
                c = isqrt(c2)
                if c*c==c2 and gcd(a,b,c,h)==1:
                    yield a,b,c,h


def coefficients(direction):
    a,b,c,h = direction
    assert a*a+b*b+c*c==3*h*h
    moment = Fraction(a**6+b**6+c**6,27*h**6)
    gamma = 30-48*moment
    assert gamma and gamma**2!=324
    return moment,gamma


def quotient_models(gamma):
    delta = gamma-18
    return {"fourth":(gamma,81,0), "plus":(6,delta,6*delta), "minus":(-6,delta,-6*delta)}


def rank_reading(gp,curve,effort):
    a,b,c = curve
    program = (f"setrand(1);e=ellinit([0,{a},0,{b},{c}]);"
               f"r=ellrank(e,{effort});t=elltors(e);v=r[4];"
               "print([r[1],r[2],t[1],vector(#v,i,[Str(v[i][1]),Str(v[i][2])])]);quit(0);\n")
    lo,hi,torsion,points = json.loads(pari(gp,program,stack=256000000,timeout=50))
    assert all(y*y==x**3+a*x*x+b*x+c for x,y in (map(Fraction,p) for p in points))
    return {"rank":[lo,hi],"torsion_order":torsion,"points":points}


def good_reciprocal_prime(delta,p):
    return delta.denominator%p!=0 and delta.numerator%p!=0 and (delta+36).numerator%p!=0


def reduction_trace(curve,p):
    a,b,c = [v.numerator*pow(v.denominator,-1,p)%p for v in curve]
    squares = {i*i%p for i in range(1,p)}
    values = [(x**3+a*x*x+b*x+c)%p for x in range(p)]
    return sum(-1 if v in squares else 1 for v in values if v)


def prepare_quadratic_chabauty(gp,models,ranks):
    names = ("plus","minus")
    saturation_bound = 100
    saturated = {}
    for name in names:
        a,b,c = models[name]
        points = ranks[name]["points"]
        assert len(points)==1
        x,y = points[0]
        program = (f"e=ellinit([0,{a},0,{b},{c}]);"
                   f"v=ellsaturation(e,[[{x},{y}]],{saturation_bound});"
                   "print(vector(#v,i,[Str(v[i][1]),Str(v[i][2])]));quit(0);\n")
        saturated[name] = json.loads(pari(gp,program,stack=256000000,timeout=50))
        assert all(yy*yy==xx**3+a*xx*xx+b*xx+c for xx,yy in (map(Fraction,p) for p in saturated[name]))
    ordinary = []
    for p in map(int,primerange(5,40)):
        if good_reciprocal_prime(models["plus"][1],p):
            traces = [reduction_trace(models[name],p) for name in names]
            if all(t%p for t in traces):
                ordinary.append([p,*traces])
    return {"saturation_prime_bound":saturation_bound,"saturated_points":saturated,
            "ordinary_good_primes_with_traces":ordinary}


def t_row(direction,t):
    a,b,c,h = direction
    S = 3*t*t
    return 1+S,1-S,2*t*a/h,2*t*b/h,2*t*c/h


def primitive_row(values):
    scale = lcm(*(v.denominator for v in values))
    integers = tuple(int(v*scale) for v in values)
    common = gcd(*integers)
    return tuple(v//common for v in integers)


def residue(values,auxiliary=0):
    f,*terms = values
    assert f*f==sum(t*t for t in terms)+auxiliary*auxiliary and f>0 and all(t>0 for t in terms)
    return f**6-sum(t**6 for t in terms)


def local_sixth(n,p):
    e,u = split_unit(n,p)
    return e%6==0 and unit_class(u,p)==1


def verify_candidate(values,K):
    _,square = integer_nthroot(K,2)
    _,cube = integer_nthroot(K,3)
    result = {"square":bool(square),"cube":bool(cube)}
    if square and cube:
        r,exact = integer_nthroot(K,6)
        assert exact
        result["counterexample"] = certify_candidate(tuple(map(Fraction,values[:4])),(values[4],int(r)))
    return result


def finite_prefix(values,primes):
    K = residue(values)
    failures = [p for p in primes if not local_sixth(K,p)]
    return failures[0] if failures else None


def unit_z_rows(gamma,primes):
    """Build a sufficient local chart of z=6t to the power 1/3."""
    base = 1
    units = {}
    for p in primes:
        if p in (2,3,7) or gamma.denominator%p==0:
            desired = {2:3,3:2}.get(p,1)
            vg = split_unit(abs(gamma.numerator),p)[0]-split_unit(gamma.denominator,p)[0]
            v6 = int(p in (2,3))
            e = 1
            while min(4*(3*e-v6)+vg,8*(3*e-v6)+4*int(p==3))<desired:
                e += 1
            base *= p**e
            continue
        coeff = gamma.numerator*pow(gamma.denominator,-1,p)%p
        inv = pow(6,-4,p)
        allowed = set()
        for z in range(1,p):
            w = pow(z,12,p)*inv%p
            f = (1+coeff*w+81*w*w)%p
            if unit_class(f,p)==1:
                allowed.add(z)
        if allowed:
            units[p] = allowed
        else:
            base *= p
    return base,units


def least_denominator(u,units,primes,width):
    rows = {p:({u*pow(z,-1,p)%p for z in units[p]} if p in units and u%p
               else set(range(1,p))) for p in primes}
    modulus,residues = 1,[0]
    for p in sorted(primes,key=lambda p:(Fraction(len(rows[p]),p),p)):
        if modulus>=100000:
            break
        inv = pow(modulus,-1,p)
        residues = [v+modulus*((r-v)*inv%p) for v,r in product(residues,rows[p])]
        modulus *= p
    best = None
    for r in residues:
        for v in range(u+(r-u)%modulus,u+width+1,modulus):
            if best is not None and v>=best:
                break
            if gcd(u,v)==1 and all(v%p in rows[p] for p in primes):
                best = v
                break
    return best


def construct_local(direction,gamma,prime_bound=53):
    primes = sorted(set(map(int,primerange(2,prime_bound+1)))|set(map(int,factorint(gamma.denominator))))
    base,units = unit_z_rows(gamma,primes)
    tests = list(map(int,primerange(2,998)))
    samples = []
    for k in range(1,13):
        u = base*k
        v = least_denominator(u,units,primes,100000)
        if v is None:
            continue
        t = Fraction(u,v)**3/6
        values = primitive_row(t_row(direction,t))
        K = residue(values)
        assert all(local_sixth(K,p) for p in primes)
        samples.append({"z":[u,v],"t":str(t),"primitive":[str(v) for v in values],
                        "K":str(K),"first_bad_prime_through_997":finite_prefix(values,tests),
                        **verify_candidate(values,K)})
    return {"probe_primes":primes,"crt_numerator_base":base,"multipliers_checked":12,
            "denominator_window":100000,"generated":len(samples),
            "smallest_F":min(samples,key=lambda row:int(row["primitive"][0])) if samples else None,
            "longest_prefix":max(samples,key=lambda row:(row["first_bad_prime_through_997"] or 998,
                                                         -int(row["primitive"][0]))) if samples else None}


def compact_local_chart(bound=16):
    """Generate left parameters in a valuation chart before reading the residue."""
    primes = [2,3,7,*[p for p in map(int,primerange(5,128)) if p!=7]]
    visited,accepted = 0,0
    classes = {}
    for u in range(1,bound+1):
        if gcd(u,21)!=1 or (u%2==0 and u%8!=4):
            continue
        s = 343*u
        step = 36 if u%2 else 9
        legs = [step*i for i in range(1,s//step+1,2) if i%3]
        for x,y,z in combinations_with_replacement(legs,3):
            S = x*x+y*y+z*z
            if S>=s*s or S%7==0 or gcd(s,x,y,z)!=1:
                continue
            visited += 1
            values = s*s+S,s*s-S,2*s*x,2*s*y,2*s*z
            K = residue(values)
            if not all(local_sixth(K,p) for p in (2,3,7)):
                continue
            accepted += 1
            depth = next((i for i,p in enumerate(primes) if not local_sixth(K,p)),len(primes))
            g = gcd(*values)
            core = tuple(t//g for t in values)
            if depth in classes and core[0]>=classes[depth]["primitive"][0]:
                continue
            K //= g**6
            reads = [[p,split_unit(K,p)[0],unit_class(split_unit(K,p)[1],p)]
                     for p in primes[:depth]]
            classes[depth] = {"parameters":[s,x,y,z],"primitive":core,"K":str(K),
                              "local_readings":reads,"first_bad_prime":primes[depth] if depth<len(primes) else None,
                              **verify_candidate(core,K)}
    return {"s_multiplier_bound":bound,"tested":visited,"through_2_3_7":accepted,
            "smallest_F_by_prefix":[{"prefix_length":n,**v} for n,v in sorted(classes.items())]}


def auxiliary_local_chart():
    """Use the auxiliary square to solve the 2, 3, 5, 7 local charts first."""
    modulus = 128*2187*7
    tests = list(map(int,primerange(11,128)))
    results = []
    for s in (343,3773,4459):
        s3 = 243*pow(s,-10,9)
        s7 = 5*(s//343)**2%7
        base = 48+128*((s3-48)*pow(128,-1,2187)%2187)
        target = base+128*2187*((s7-base)*pow(128*2187,-1,7)%7)
        legs = [x for x in range(6,s,12) if x%9]
        aux_squares = defaultdict(list)
        for h in range(18,s,36):
            if h%5:
                aux_squares[h*h%modulus].append(h)
        counts = Counter()
        powers = Counter(square=0,cube=0,sixth=0)
        hits = []
        best_depth = -1
        best = None
        for x,y,z in combinations_with_replacement(legs,3):
            triple_norm = x*x+y*y+z*z
            if triple_norm>=s*s:
                continue
            for h in aux_squares.get((target-triple_norm)%modulus,()):
                S = triple_norm+h*h
                if S>=s*s or gcd(s,x,y,z,h)!=1:
                    continue
                values = s*s+S,s*s-S,2*s*x,2*s*y,2*s*z
                H = 2*s*h
                K = residue(values,H)
                assert K%5==H*H%5 and all(local_sixth(K,p) for p in (2,3,5,7))
                outcome = verify_candidate(values,K)
                powers.update({name:outcome[name] for name in ("square","cube")})
                if "counterexample" in outcome:
                    powers["sixth"] += 1
                    hits.append(outcome["counterexample"])
                depth = next((i for i,p in enumerate(tests) if not local_sixth(K,p)),len(tests))
                bad_prime = tests[depth] if depth<len(tests) else None
                counts[bad_prime] += 1
                if depth>best_depth or (depth==best_depth and values[0]<best["terms"][0]):
                    best_depth = depth
                    best = {"parameters":[s,x,y,z,h],"terms":values,"H":H,"K":str(K),
                            "first_bad_prime":bad_prime}
        results.append({"s":s,"target_modulus":modulus,"target_residue":target,
                        "tested":sum(counts.values()),"first_bad_primes":dict(counts),
                        "exact_powers":dict(powers),"counterexamples":hits,"longest_prefix":best})
    return results


def reduced(point,p):
    if any(v.denominator%p==0 for v in point):
        return None
    return tuple(v.numerator*pow(v.denominator,-1,p)%p for v in point)


def signed_mod_orbit(point,bound,a,b,p):
    point = reduced(point,p)
    positive = [None]
    for _ in range(bound):
        positive.append(add_mod(positive[-1],point,a,b,p))
    return [None if T is None else (T[0],-T[1]%p) for T in reversed(positive[1:])]+positive


def exact_multiple(curve,point,n):
    result = None
    if n<0:
        point = point[0],-point[1]
    for _ in range(abs(n)):
        result = add_points(curve,result,point)
    return result


def recover(X,Y,sign):
    if X<=6:
        return None
    up,down = square_root(X+6),square_root(X-6)
    if up is None or down is None:
        return None
    t = (up-down)/6
    S = 3*t*t
    root_K = abs(2*Y*S*S/(3*(S+sign)))
    assert 0<S<1 and X==3*(S+1/S)
    return t,root_K


def lift_curve(direction,curve,points,sign,bound=12):
    points = [tuple(map(Fraction,point)) for point in points]
    dim = len(points)
    n = 2*bound+1
    # The rational two-torsion abscissa is -6 for plus and +6 for minus.
    torsion = Fraction(-6*sign),Fraction(0)
    live = {(row,e):True for row in product(range(n),repeat=dim) if any(i!=bound for i in row)
            for e in (0,1)}
    delta = curve[1]
    a2 = Fraction(curve[0])
    initial = len(live)
    stages = []
    for p in map(int,primerange(5,174)):
        if not good_reciprocal_prime(delta,p):
            continue
        a,b = int(a2)%p,delta.numerator*pow(delta.denominator,-1,p)%p
        arrays = [signed_mod_orbit(P,bound,a,b,p) for P in points]
        square = {i*i%p for i in range(p)}
        cubical = {i*i*i%p for i in range(p)}
        next_rows = {}
        for (row,e),had_cubic in live.items():
            T = (-6*sign%p,0) if e else None
            for k,i in enumerate(row):
                T = add_mod(T,arrays[k][i],a,b,p)
            if T is None:
                next_rows[row,e] = had_cubic
                continue
            X = T[0]
            if (X-6)%p in square and (X+6)%p in square:
                next_rows[row,e] = had_cubic and 36*(X*X+b)%p in cubical
        if len(next_rows)!=len(live) or sum(next_rows.values())!=sum(live.values()):
            stages.append([p,len(next_rows),sum(next_rows.values())])
        live = next_rows
    exact = []
    for (row,e),passed in live.items():
        indices = tuple(i-bound for i in row)
        T = torsion if e else None
        for m,P in zip(indices,points):
            T = add_points(curve,T,exact_multiple(curve,P,m))
        if T is None:
            continue
        recovered = recover(*T,sign)
        if recovered is None:
            continue
        t,root_K = recovered
        values = primitive_row(t_row(direction,t))
        K = residue(values)
        assert root_K*root_K==residue(t_row(direction,t))
        proof = verify_candidate(values,K)
        assert proof["square"]
        exact.append({"indices":indices,"torsion_shift":e,"t":str(t),"primitive":values,**proof})
    return {"coefficient_bound":bound,"subgroup_directions":dim,"initial_indices":initial,
            "stages":stages,"remaining_square":len(live),
            "remaining_square_and_cubic":sum(live.values()),"exact_lifts":exact}


def ranks_and_lifts(gp,bound):
    results = []
    for direction in sphere_directions(bound):
        moment,gamma = coefficients(direction)
        models = quotient_models(gamma)
        ranks = {name:rank_reading(gp,curve,0) for name,curve in models.items()}
        excluded = [name for name,row in ranks.items() if row["rank"]==[0,0] and row["torsion_order"]==2]
        row = {"direction":direction,"moment":str(moment),"gamma":str(gamma),"quotients":ranks,
               "rank_zero_obstructions":excluded}
        if direction==(1,1,5,3):
            row["fourth_quotient_with_points"] = rank_reading(gp,models["fourth"],3)
        if not excluded:
            row["local_construction"] = construct_local(direction,gamma)
            scans = {}
            for name,sign in (("plus",1),("minus",-1)):
                result = rank_reading(gp,models[name],3)
                ranks[name] = result
                if result["points"]:
                    scans[name] = lift_curve(direction,models[name],result["points"],sign)
            row["subgroup_scans"] = scans
            if all(ranks[name]["rank"]==[1,1] for name in ("plus","minus")):
                row["quadratic_chabauty_inputs"] = prepare_quadratic_chabauty(gp,models,ranks)
        results.append(row)
        print(direction,"closed" if excluded else "open",flush=True)
    return results


def independent_box(height,primes):
    counts = [0]*(len(primes)+1)
    hits = []
    for s in range(2,height+1):
        for x in range(1,s):
            for y in range(x,s):
                for z in range(y,s):
                    S = x*x+y*y+z*z
                    if S>=s*s or gcd(s,x,y,z)!=1:
                        continue
                    left = s*s+S,s*s-S,2*s*x,2*s*y,2*s*z
                    K = residue(left)
                    depth = next((i for i,p in enumerate(primes) if not local_sixth(K,p)),len(primes))
                    counts[depth] += 1
                    a = isqrt(K)**2==K
                    b = integer_nthroot(K,3)[1]
                    if a or b:
                        hits.append([s,x,y,z,int(a),int(b),depth])
    return counts,hits


def controls(exe):
    # An arithmetic control for the inverse maps, with gamma deliberately
    # chosen from t,w; it is not a claimed spherical direction.
    t = Fraction(1,4)
    w = 1+t**4
    S = 3*t*t
    gamma = (w*w-1-81*t**8)/t**4
    Z,B = 3*(S+1/S),3*t*w
    for name,sgn in (("plus",1),("minus",-1)):
        Y = 3*B*(S+sgn)/(S*S)
        a2,a4,a6 = quotient_models(gamma)[name]
        assert Y*Y==Z**3+a2*Z*Z+a4*Z+a6
        assert recover(Z,Y,sgn)==(t,2*B)
    h = 18
    raw = json.loads(run([str(exe),str(h)],text=True,capture_output=True,check=True).stdout)
    counts,hits = independent_box(h,raw["probe_primes"])
    assert counts==raw["prefix_counts"] and hits==raw["exact_hits"]
    return {"independent_box_height":h,"parameters":sum(counts),"moment_quotient_inverse":True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("integer_window",type=Path)
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--direction-denominator",type=int,default=18)
    parser.add_argument("--output",type=Path,default=DATA/"four_square_moment.json")
    args = parser.parse_args()
    window = json.loads(args.integer_window.read_text(encoding="utf-8-sig"))
    checks = controls(args.exe.resolve())
    directions = ranks_and_lifts(args.gp,args.direction_denominator)
    report = {"integer_window":window,"controls":checks,"compact_local_chart":compact_local_chart(),
              "auxiliary_local_chart":auxiliary_local_chart(),
              "direction_max_denominator":args.direction_denominator,
              "directions":directions}
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"directions":len(directions),"closed":sum(bool(d["rank_zero_obstructions"]) for d in directions),
                      "whole_box":sum(window["prefix_counts"])}))


if __name__=="__main__":
    main()
