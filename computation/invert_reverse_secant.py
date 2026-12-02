#!/usr/bin/env python3
"""Recover rational secant parameters by projecting the second plane from a target."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import permutations
from pathlib import Path

from sympy import Poly, Symbol, primerange

from construct_reverse_tangent_seeds import secant_projection, tangent_projection
from search_conic_pencil import integer_cube_seeds


def dot(left,right):
    return sum(x*y for x,y in zip(left,right))


def projection_polynomial(point,target,permutation):
    R = sum(x**3 for x in point)
    inverse = tuple(permutation.index(i) for i in range(3))
    normal = tuple(point[i]**2 for i in inverse)
    height = dot(normal,target)-R
    if not height:
        return None
    s = Symbol("s")
    D,N = tangent_projection(point,1,s)
    u = dot(normal,N)-R*D
    polar_112 = dot(tuple(x*x for x in N),target)-R*D*D
    polar_122 = dot(N,tuple(x*x for x in target))-R*D
    return Poly(u*polar_122-height*polar_112,s).clear_denoms()[1].primitive()[1]


def projective_obstruction(polynomial):
    if polynomial.degree()!=6:
        return None
    for p in map(int,primerange(5,500)):
        coefficients = [int(c)%p for c in polynomial.all_coeffs()]
        if not coefficients[0]:
            continue
        for x in range(p):
            value = 0
            for coefficient in coefficients:
                value = (value*x+coefficient)%p
            if not value:
                break
        else:
            return p
    return None


def inverse_case(point,target,permutation):
    R = sum(x**3 for x in point)
    assert sum(z**3 for z in target)==R
    polynomial = projection_polynomial(point,target,permutation)
    if polynomial is None or polynomial.is_zero:
        return {"status":"exceptional_projection"}
    assert polynomial.degree()<=6
    p = projective_obstruction(polynomial)
    if p:
        return {"status":"excluded","degree":6,"no_projective_root_mod":p}

    left_parameters = [(1,Fraction(z)) for z in polynomial.ground_roots()]
    if polynomial.degree()<6:
        left_parameters.append((0,1))
    inverse = tuple(permutation.index(i) for i in range(3))
    normal = tuple(point[i]**2 for i in inverse)
    h = dot(normal,target)-R
    preimages = []
    for left in left_parameters:
        d,n = tangent_projection(point,*left)
        if not d:
            continue
        j = dot(normal,n)-R*d
        e = h*d-j
        if not e or not j:
            continue
        right_point = tuple(Fraction(h*n[i]-j*target[i],e) for i in inverse)
        right = tuple(right_point[i]-point[i] for i in (1,2))
        if not any(right):
            continue
        den,num = secant_projection(point,left,right,permutation)
        if den and tuple(Fraction(x,den) for x in num)==target:
            preimages.append({"left":list(map(str,left)),"right":list(map(str,right))})
    return {"status":"recovered" if preimages else "excluded","degree":polynomial.degree(),
            "rational_projective_left_roots":len(left_parameters),"preimages":preimages}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--historical",action="store_true")
    parser.add_argument("--json",type=Path)
    args = parser.parse_args()
    perms = list(permutations(range(3)))[1:]
    controls = []
    for F,A,B,C,u,v in ((45,24,36,41,594,992),(31,15,14,21,636,807)):
        point = (F**2,-A**2,-B**2)
        rows = [{"permutation":perm,"target":target,**inverse_case(point,target,perm)}
                for perm in perms for target in permutations((C*C,u,v))]
        assert all(row["status"]=="excluded" for row in rows)
        controls.append({"coords":[F,A,B,C],"cubes":[u,v],"inverse_checks":rows})
    point = (1139**2,-336**2,-126**2)
    D,N = secant_projection(point,(1,-7),(7,12))
    target = tuple(Fraction(x,D) for x in N)
    assert min(target)>0
    roundtrip = inverse_case(point,target,(0,2,1))
    assert roundtrip["status"]=="recovered" and any(r["left"]==["1","-7"] for r in roundtrip["preimages"])
    report = {"outside_both_tangent_planes":controls,
              "roundtrip":{"cubic_bases":list(map(str,target)),**roundtrip}}
    if args.historical:
        counts = Counter()
        seed_count = 0
        for seed in integer_cube_seeds(45):
            seed_count += 1
            point = (seed.f**2,-seed.a**2,-seed.u**2)
            for target in sorted(set(permutations((seed.v**2,seed.y,seed.z)))):
                result = inverse_case(point,target,(0,2,1))
                counts[result["status"]] += 1
                if "no_projective_root_mod" in result:
                    counts["small_prime_certificate"] += 1
        report["historical_box"] = {"F_bound":45,"cube_seeds":seed_count,**counts}
    output = json.dumps(report,indent=2)+"\n"
    if args.json:
        args.json.write_text(output,encoding="utf-8")
    print(output,end="")


if __name__=="__main__":
    main()
