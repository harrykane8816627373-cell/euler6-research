#!/usr/bin/env python3
"""Certify norm phases and search the rank-four single-square quotient of 40:189."""

import argparse
import json
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path

from sympy import factorint, integer_nthroot, primerange

from audit_elliptic_residuals import pari
from construct_dual_cubic_seeds import mod_multiple
from kq_local_points import rational_multiple
from search_conic_pencil import add_points
from search_elliptic_quadruples import add_mod
from verify_joint_norm_cubic_seeds import (
    eisenstein_images, gaussian_multiply, gaussian_power, joint_norm_report,
)
from verify_joint_residuals import descend


DATA = Path(__file__).with_name("data")
D = 40**6+189**6
CURVE = 0,0,D
POINTS = tuple(tuple(map(Fraction,p)) for p in (
    (-189**2,40**3), (-40**2,189**3),
    ("-1585660548352180/107177009641","228326011716123200894409/35087502239260939"),
    ("345547704048/744769","203170711767481979/642735647"),
))
CRT_MODULI = ((2,16),(5,5),(7,7),(19,19))
PROBE_MODULI = ((43,43),(61,61),(31,31),(3,27),(13,13),(37,37),(11,11),(17,17))


def reduce_point(point,p):
    if any(x.denominator%p==0 for x in point):
        return None
    return tuple(x.numerator*pow(x.denominator,-1,p)%p for x in point)


def assert_rank(gp):
    coords = "["+",".join(f"[{x},{y}]" for x,y in POINTS)+"]"
    program = (f"e=ellinit([0,{D}]);b={coords};"
               "r=ellrank(e,0,b);s=ellsaturation(e,b,100);"
               "print([version(),r[1],r[2],elltors(e)[1],Set(b)==Set(s)]);quit(0);\n")
    version, lo, hi, torsion, saturated = json.loads(pari(gp,program,stack=256000000,timeout=90))
    assert lo==hi==4 and torsion==1
    return {"version":version,"rank":[lo,hi],"torsion_order":torsion,
            "unchanged_after_saturation_below_100":bool(saturated)}


def independence():
    assert isqrt(D)**2!=D
    # The 3-division polynomial is 3x(x^3+4D). Neither factor can
    # give a rational point of order 3, by D nonsquare and D>0.
    live = set(product(range(3),repeat=4))
    certificate = []
    for p in map(int,primerange(5,2000)):
        if D%p==0:
            continue
        squares = [0]*p
        for y in range(p):
            squares[y*y%p] += 1
        order = 1+sum(squares[(x*x*x+D)%p] for x in range(p))
        if order%3:
            continue
        reduced = [mod_multiple(reduce_point(P,p),order//3,p) for P in POINTS]
        digits = [[None,P,add_mod(P,P,0,0,p)] for P in reduced]
        keep = set()
        for row in live:
            point = None
            for i,a in enumerate(row):
                point = add_mod(point,digits[i][a],0,0,p)
            if point is None:
                keep.add(row)
        if keep!=live:
            certificate.append({"p":p,"order":order,"remaining":sorted(keep)})
        live = keep
        if len(live)==1:
            break
    assert live=={(0,0,0,0)}
    return certificate


def orbit(point, bound, p):
    point = reduce_point(point,p)
    start = mod_multiple(point,bound,p)
    result = [(start[0],-start[1]%p) if start else None]
    for _ in range(2*bound):
        result.append(add_mod(result[-1],point,0,0,p))
    return result


def index_slots(index,width,bound):
    result = []
    for _ in range(4):
        index,k = divmod(index,width)
        result.append(k-bound)
    return result[::-1]


def exact_class(indices):
    point = None
    for P,n in zip(POINTS,indices):
        if n:
            x,y = rational_multiple(CURVE,P,abs(n))
            point = add_points(CURVE,point,(x,y if n>0 else -y))
    x,y = point
    assert y*y==x**3+D
    u,u_exact = integer_nthroot(abs(y.numerator),3)
    v,v_exact = integer_nthroot(y.denominator,3)
    result = {"indices":indices,"point":[str(x),str(y)],"y_is_cube":u_exact and v_exact}
    if result["y_is_cube"] and y and x<0:
        t = Fraction(u,v)
        assert t**6+(-x)**3==D
        result["positive_sixth_plus_cube"] = [str(t),str(-x)]
        result["second_cube_base_is_square"] = (isqrt(-x.numerator)**2==-x.numerator and
                                                isqrt(x.denominator)**2==x.denominator)
    return result


def cube_sieve(bound, prime_bound):
    width = 2*bound+1
    block = width*width
    size = block*block
    origin = (size-1)//2
    known = {origin+d for t in (width**3,width**2) for d in (-t,t)}
    live = (i for i in range(size) if i!=origin)
    count = size-1
    stages = []
    for p in map(int,primerange(7,prime_bound+1)):
        if p%3!=1 or D%p==0:
            continue
        arrays = [orbit(P,bound,p) for P in POINTS]
        first,second = ([add_mod(a,b,0,0,p) for a in arrays[i] for b in arrays[i+1]] for i in (0,2))
        cubes = {x*x*x%p for x in range(p)}
        # Cache sums of two finite-field points. Infinity keeps the valid denominator chart.
        allowed = {(a,b): (R is None or R[1] in cubes)
                   for a in set(first) for b in set(second) for R in [add_mod(a,b,0,0,p)]}
        keep = [i for i in live if allowed[first[i//block],second[i%block]]]
        assert known.issubset(keep)
        if len(keep)!=count:
            stages.append((p,len(keep)))
        count = len(keep)
        live = keep
        if count==len(known):
            break
    classified, deferred = [], []
    for i in live:
        row = index_slots(i,width,bound)
        if sum(map(abs,row))<=32:
            classified.append(exact_class(row))
        else:
            deferred.append(row)
    return {"coefficient_bound":bound,"prime_bound":prime_bound,"initial_indices":size-1,
            "reductions":stages,"exact_survivors":classified,"deferred_large_indices":deferred,
            "new_positive_single_square":sum(i.get("positive_sixth_plus_cube") is not None
                                             and (sum(map(abs,i["indices"]))!=1 or any(i["indices"][2:]))
                                             for i in classified)}


def norms():
    factors = factorint(D)
    status, candidates = descend(factors)
    assert status=="unresolved"
    report = joint_norm_report(factors,candidates)
    assert set(report["integer_sixth_witnesses"])=={(40,189)}
    assert {(sum(t*t for t in g),sum(t*t for t in eta)-eta[0]*eta[1])
            for g,eta in report["remaining_pairs"]}=={(37321,D//37321)}
    phase_orbit = set()
    for g,eta in (((40,189),(1600,35721)),((189,40),(35721,1600))):
        for sx,sy in product((-1,1),repeat=2):
            phase_orbit.add(((sx*g[0],sy*g[1]),eta))
    assert set(report["remaining_pairs"])==phase_orbit
    return {"initial_quartic_allocations":candidates,**report}


def gamma_rows(g, eta, p, modulus):
    target = eisenstein_images(eta,modulus)
    allowed = []
    for a in range(modulus):
        row = set()
        for b in range(modulus):
            x,y = gaussian_multiply(g,gaussian_power((a,b),6))
            if (x%p or y%p) and (x*x%modulus,y*y%modulus) in target:
                row.add(b)
        allowed.append(row)
    return allowed


def norm_search(g, eta, D, bound):
    L = sum(t*t for t in g)
    Q0 = sum(t*t for t in eta)-eta[0]*eta[1]
    assert L*Q0==D
    tables = {m:gamma_rows(g,eta,p,m) for p,m in CRT_MODULI+PROBE_MODULI}
    modulus = 1
    joins = []
    for _,m in CRT_MODULI:
        joins.append((modulus,m,pow(modulus,-1,m)))
        modulus *= m

    @cache
    def inverse_rows(a):
        residues = [0]
        for stride,m,inv in joins:
            residues = [v+stride*((b-v)*inv%m) for v,b in product(residues,tables[m][a%m])]
        return residues

    expanded, locally_accepted = 0, 0
    exact = set()
    for a in range(1,isqrt(bound)+1):
        max_b = isqrt(bound-a*a)
        for r in inverse_rows(a%modulus):
            for b in range(r,max_b+1,modulus):
                expanded += 1
                if not all(b%m in tables[m][a%m] for _,m in PROBE_MODULI) or gcd(a,b)!=1:
                    continue
                locally_accepted += 1
                x,y = gaussian_multiply(g,gaussian_power((a,b),6))
                if not x or not y or gcd(x,y)!=1:
                    continue
                Q = x**4-x*x*y*y+y**4
                z,rem = divmod(Q,Q0)
                if rem:
                    continue
                bnorm,perfect = integer_nthroot(z,6)
                if not perfect:
                    continue
                W = (a*a+b*b)*bnorm
                assert x**6+y**6==D*W**6
                exact.add(tuple(sorted((Fraction(abs(x),W),Fraction(abs(y),W)))))
    return {"gaussian_norm_bound":bound,"crt_modulus":modulus,"generated_by_crt":expanded,
            "after_probes":locally_accepted,"exact_right_pairs":[list(map(str,p)) for p in sorted(exact)]}


def denominator_bound(norm_bound):
    Q0, L = D//37321,37321
    # Q(X,Y) > (X^2+Y^2)^2/4 holds strictly for a primitive pair here.
    minimum, _ = integer_nthroot((L*L*(norm_bound+1)**18)//(4*Q0),6)
    return int(minimum)+1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",type=Path,required=True)
    parser.add_argument("--coefficient-bound",type=int,default=24)
    parser.add_argument("--prime-bound",type=int,default=421)
    parser.add_argument("--gaussian-norm-bound",type=int,default=1000000000)
    parser.add_argument("--output",type=Path,default=DATA/"fixed_40_189_cube_cover.json")
    args = parser.parse_args()
    if not 1<=args.coefficient_bound<=32 or args.prime_bound<7:
        parser.error("use a coefficient bound in 1..32 and a prime bound of at least 7")
    if not 1<=args.gaussian_norm_bound<=10**10:
        parser.error("use a Gaussian norm bound in 1..10000000000")
    assert all(y*y==x**3+D for x,y in POINTS)
    assert D==28105**3+28596**3
    ranks = assert_rank(args.gp)
    ranks["independence"] = independence()
    norm_phases = norms()
    control = norm_search((1,0),(13689,1936),164634913,5)
    assert ["44/5","117/5"] in control["exact_right_pairs"]
    norm_cover = norm_search((40,189),(1600,35721),D,args.gaussian_norm_bound)
    if norm_cover["exact_right_pairs"]==[["40","189"]]:
        norm_cover["other_pair_minimum_reduced_denominator"] = denominator_bound(args.gaussian_norm_bound)
    results = {"D":D,"points":[list(map(str,point)) for point in POINTS],"rank_certificate":ranks,
               "norm_phases":norm_phases,"cube_sieve":cube_sieve(args.coefficient_bound,args.prime_bound),
               "norm_cover":norm_cover,"denominator_control":control}
    args.output.write_text(json.dumps(results,indent=2)+"\n",encoding="utf-8")
    trial = results["cube_sieve"]
    print(json.dumps({"rank":ranks["rank"],"stages":trial["reductions"],
                      "positive":trial["new_positive_single_square"],"deferred":len(trial["deferred_large_indices"]),
                      "norm_cover":norm_cover}))


if __name__=="__main__":
    main()
