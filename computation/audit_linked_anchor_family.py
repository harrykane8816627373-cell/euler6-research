#!/usr/bin/env python3
"""Periodic local obstructions for the linked cubic anchors on y^2=x^3-81."""

import argparse
import json
import sys
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import islice, product
from math import gcd, isqrt, lcm, prod
from pathlib import Path
from zipfile import ZipFile

from sympy import factorint, primerange, sieve

from construct_dual_cubic_seeds import mod_multiple
from kq_local_points import rational_multiple
from search_elliptic_quadruples import add_mod
from sieve_gaussian_ratio_lattices import split_unit


DATA = Path(__file__).with_name("data")
ANCHOR = (13,46)
PENCIL = 0,0,-81
CLASSES = tuple(product(range(3),repeat=2))
ALL_CLASSES = (1<<len(CLASSES))-1
PROJECTED_MODULI = (2,4,5,6,12,15,18,30)


@cache
def anchor_orbit(p):
    initial = tuple(t%p for t in ANCHOR)
    assert (initial[1]**2-initial[0]**3+81)%p==0
    orbit = [None]
    current = initial
    while current is not None:
        orbit.append(current)
        current = add_mod(current,initial,0,0,p)
        assert len(orbit)<=p+2+2*isqrt(p)
    return orbit


def normalized_anchor(point,p):
    """Return A^2, B^2, R and the D-scale chart, modulo p."""
    if point is None:
        # At O divide A and B by B, which has smallest valuation. R stays
        # in the F=1 normalization and both coordinates of Q reduce to infinity.
        return 0,1,1,True
    x,y = point
    if x==0:
        return None
    t = pow(x,-1,p)
    A,B,R = 27*t*t%p,3*y*t*t%p,(1-243*t**3)%p
    return A*A%p,B*B%p,R,False


@cache
def root_table(p):
    roots = [[] for _ in range(p)]
    for y in range(p):
        roots[y*y%p].append(y)
    return roots


@cache
def finite_curve(D,p):
    points = [None]
    for x in range(p):
        points.extend((x,y) for y in root_table(p)[(x**3-432*D*D)%p])
    return points


def cubic_point(u,v,D,p):
    inverse = pow(u+v,-1,p)
    return 12*D*inverse%p,36*D*(u-v)*inverse%p


def local_square_pair(T,R,D,p):
    if T is None or T[0]==0:
        # When -1 is nonsquare, two sixth powers cannot cancel their
        # lowest valuation. As R,D are units both lifted entries must be integral.
        return p%4==1
    x,y = T
    scale = R*pow(6*x,-1,p)
    roots = root_table(p)
    return bool(roots[(36*D+y)*scale%p] and roots[(36*D-y)*scale%p])


@cache
def three_projection(D,p):
    points = finite_curve(D,p)
    factor = len(points)
    while factor%3==0:
        factor //= 3
    while not all(mod_multiple(T,3*factor,p) is None for T in points):
        factor *= 3
    return factor


@cache
def finite_exponent(D,p):
    points = finite_curve(D,p)
    exponent = len(points)
    for prime in map(int,factorint(exponent)):
        while exponent%prime==0 and all(mod_multiple(T,exponent//prime,p) is None for T in points):
            exponent //= prime
    return exponent


def point_key(value):
    return (-1,-1) if value is None else value


@cache
def square_class_projection(anchor,p):
    normalized = normalized_anchor(anchor,p)
    if normalized is None:
        return None
    a,b,R,infinity = normalized
    D = (a**3+b**3)%p
    if D*R==0:
        return None
    curve = finite_curve(D,p)
    factor = three_projection(D,p)
    allowed = {mod_multiple(T,factor,p) for T in curve if local_square_pair(T,R,D,p)}
    P = cubic_point(a,b,D,p)
    Q = None if infinity else cubic_point(1,-R,D,p)
    assert P in curve and Q in curve
    first,second = [mod_multiple(T,factor,p) for T in (P,Q)]
    mask = sum(1<<k for k,(i,j) in enumerate(CLASSES)
               if add_mod(mod_multiple(first,i,p),mod_multiple(second,j,p),0,0,p) in allowed)
    return {"D":D,"R":R,"curve_order":len(curve),"projection_multiplier":factor,
            "projected_P":first,"projected_Q":second,"admissible_images":sorted(allowed,key=point_key),
            "mask":mask,"allowed_classes":[row for k,row in enumerate(CLASSES) if mask&(1<<k)]}


def period_certificate():
    records = []
    masks = ALL_CLASSES
    for p in (11,61):
        orbit = anchor_orbit(p)
        assert len(orbit)==4
        result = square_class_projection(orbit[2],p)
        masks &= result["mask"]
        records.append({"p":p,"anchor_period":len(orbit),"anchor_reduction":orbit[2],**result})
    assert masks==0
    assert records[0]["allowed_classes"]==[row for row in CLASSES if sum(row)%3!=0]
    assert records[1]["allowed_classes"]==[row for row in CLASSES if sum(row)%3==0]
    independent = set(CLASSES)
    rank_probes = []
    for p in (11,29):
        orbit = anchor_orbit(p)
        row = square_class_projection(orbit[182%len(orbit)],p)
        a,b = row["projected_P"],row["projected_Q"]
        independent = {(i,j) for i,j in independent
                       if add_mod(mod_multiple(a,i,p),mod_multiple(b,j,p),0,0,p) is None}
        rank_probes.append({"p":p,"index_period":len(orbit),"projected_P":a,"projected_Q":b,
                            "remaining":sorted(independent)})
    assert independent=={(0,0)}
    return {"anchor_index_modulus":lcm(*(row["anchor_period"] for row in records)),
            "anchor_index_residue":2,"probes":records,
            "index_182_independence_modulo_3":rank_probes}


def initial_index_certificate():
    x,y = rational_multiple(PENCIL,tuple(map(Fraction,ANCHOR)),2)
    t = -x/y
    assert t.numerator%4==0 and t.denominator%2!=0 and ANCHOR[0]%4==1
    orbit = anchor_orbit(7)
    assert len(orbit)==13
    assert inert_local_rows(7)==[True]+[False]*12
    return {"p2_double_point":[str(x),str(y)],"p2_formal_parameter":str(t),
            "p2_required_modulus":2,"p7_anchor_period":13,"p7_allowed_residues":[0],
            "necessary_anchor_divisor":26}


@cache
def two_sum_mod(p):
    powers = {pow(x,6,p) for x in range(p)}
    return {(a+b)%p for a in powers for b in powers}


def inert_local_rows(p):
    """True and false are decided on the good charts, None keeps deeper charts."""
    result = []
    for point in anchor_orbit(p):
        if point is None:
            result.append(True)
            continue
        row = normalized_anchor(point,p)
        if row is None or row[2]==0:
            result.append(None)
            continue
        a,b,R,_ = row
        D = (a**3+b**3)%p
        assert D
        result.append(pow(R,3,p)*D%p in two_sum_mod(p))
    return result


def index_window(index_bound,prime_bound):
    indices = list(range(26,index_bound+1,26))
    good = set(indices)
    local_stages = []
    ambiguities = set()
    for p in map(int,primerange(7,450)):
        if p%4!=3:
            continue
        tests = inert_local_rows(p)
        kept = {n for n in good if tests[n%len(tests)] is not False}
        ambiguities.update(n for n in good if tests[n%len(tests)] is None)
        if len(kept)!=len(good):
            local_stages.append([p,len(good),len(kept)])
        good = kept
    masks = {i:ALL_CLASSES for i in good}
    quotient_stages = []
    first_failures = {}
    for p in map(int,primerange(5,prime_bound+1)):
        orbit = anchor_orbit(p)
        tested = {n%len(orbit) for n in masks}
        table = {k:square_class_projection(orbit[k],p) for k in tested}
        updated = {}
        for n,mask in masks.items():
            entry = table[n%len(orbit)]
            keep = mask if entry is None else mask&entry["mask"]
            if keep:
                updated[n] = keep
            else:
                first_failures[n] = p
        if len(updated)!=len(masks):
            quotient_stages.append([p,len(masks),len(updated)])
        masks = updated
    return {"index_bound":index_bound,"divisor":26,"initial_indices":len(indices),
            "inert_primes_bound":449,"inert_stages":local_stages,"after_inert":sorted(good),
            "inert_undecided":sorted(ambiguities&good),"quotient_prime_bound":prime_bound,
            "quotient_stages":quotient_stages,"quotient_first_failure":sorted(first_failures.items()),
            "quotient_survivors":sorted(masks.items())}


@cache
def extend_mask(mask,period,modulus):
    assert modulus%period==0
    if modulus==period:
        return mask
    return sum(1<<(i*modulus+j) for i in range(modulus) for j in range(modulus)
               if mask&(1<<((i%period)*period+j%period)))


@cache
def local_mask(p,D,R,P,Q,exponent,period):
    factor = exponent//period
    allowed = {mod_multiple(T,factor,p) for T in finite_curve(D,p) if local_square_pair(T,R,D,p)}
    first,second = (mod_multiple(T,factor,p) for T in (P,Q))
    left,right = ([mod_multiple(T,i,p) for i in range(period)] for T in (first,second))
    return sum(1<<(i*period+j) for i,X in enumerate(left) for j,Y in enumerate(right)
               if add_mod(X,Y,0,0,p) in allowed)


def further_projections(rows,prime_bound,moduli=PROJECTED_MODULI):
    groups = {}
    for n,mask in rows:
        groups[n] = {m: extend_mask(mask,3,m) if m%3==0 else (1<<(m*m))-1 for m in moduli}
    eliminated,stages = {},[]
    for p in map(int,primerange(5,prime_bound+1)):
        orbit = anchor_orbit(p)
        before = len(groups)
        kept = {}
        for n,state in groups.items():
            row = normalized_anchor(orbit[n%len(orbit)],p)
            if row is None:
                kept[n] = state
                continue
            a,b,R,pole = row
            D = (a**3+b**3)%p
            if D*R==0:
                kept[n] = state
                continue
            E = finite_exponent(D,p)
            P = cubic_point(a,b,D,p)
            Q = None if pole else cubic_point(1,-R,D,p)
            for m,mask in state.items():
                period = gcd(E,m)
                projection = local_mask(p,D,R,P,Q,E,period)
                updated = mask&extend_mask(projection,period,m)
                if not updated:
                    eliminated[n] = {"p":p,"m":m,"remaining_before":mask.bit_count(),"effective_period":period}
                    break
                state[m] = updated
            else:
                kept[n] = state
        groups = kept
        if len(kept)!=before:
            stages.append([p,before,len(kept)])
    return {"prime_bound":prime_bound,"moduli":moduli,"stages":stages,
            "eliminated":[{"n":n,**row} for n,row in sorted(eliminated.items())],
            "survivors":[{"n":n,"class_counts":[m.bit_count() for m in state.values()]}
                         for n,state in sorted(groups.items())]}


def large_window(index_bound,prime_bound,extra_bound,combined_bound):
    first = index_window(index_bound,prime_bound)
    extra = further_projections(first["quotient_survivors"],extra_bound)
    live = {row["n"] for row in extra["survivors"]}
    modulus = lcm(*PROJECTED_MODULI)
    combined = further_projections([row for row in first["quotient_survivors"] if row[0] in live],
                                   combined_bound,(modulus,))
    return {"index_bound":index_bound,"initial_multiple_26":first["initial_indices"],
            "after_inert":len(first["after_inert"]),"after_three_classes":len(first["quotient_survivors"]),
            "after_multiple_projections":len(live),"combined_projection":combined}


def isolate_projection_certificate(n,modulus,prime_bound):
    """Reduce the final survivor's obstruction to a short list of local projections."""
    initial = (1<<(modulus*modulus))-1
    local = []
    for p in map(int,primerange(5,prime_bound+1)):
        orbit = anchor_orbit(p)
        row = normalized_anchor(orbit[n%len(orbit)],p)
        if row is None:
            continue
        a,b,R,pole = row
        D = (a**3+b**3)%p
        if D*R==0:
            continue
        exponent = finite_exponent(D,p)
        period = gcd(exponent,modulus)
        P = cubic_point(a,b,D,p)
        Q = None if pole else cubic_point(1,-R,D,p)
        mask = extend_mask(local_mask(p,D,R,P,Q,exponent,period),period,modulus)
        if mask!=initial:
            local.append((p,len(orbit),period,exponent//period,mask))
    intersection = initial
    for *_,mask in local:
        intersection &= mask
    assert not intersection
    for candidate in reversed(tuple(local)):
        mask = initial
        for row in local:
            if row!=candidate:
                mask &= row[-1]
        if not mask:
            local.remove(candidate)
    steps = []
    remaining = initial
    for p,anchor_period,period,multiplier,mask in local:
        remaining &= mask
        steps.append({"p":p,"anchor_period":anchor_period,"effective_period":period,"multiplier":multiplier,
                      "allowed":mask.bit_count(),"remaining":remaining.bit_count()})
    assert not remaining
    return {"index":n,"modulus":modulus,"steps":steps,
            "anchor_period":lcm(*(row["anchor_period"] for row in steps))}

def exact_anchor(n):
    x,y = rational_multiple(PENCIL,tuple(map(Fraction,ANCHOR)),n)
    u,v = x.numerator,isqrt(x.denominator)
    z = abs(y)*v**3
    assert v*v==x.denominator and z.denominator==1
    F,A,B,R = u*u,27*v**4,3*int(z)*v,u*(u**3-243*v**6)
    g = gcd(F,A,B)
    assert R % (g*g)==0
    values = F//g,A//g,B//g,R//(g*g)
    F,A,B,R = values
    assert F**6==A**6+B**6+R**3
    return values


def compact_anchor(n,linked_zip=None):
    values = exact_anchor(n)
    decimals = tuple(map(str,values))
    if linked_zip:
        with ZipFile(linked_zip) as archive:
            if n==182:
                row = json.loads(archive.read("euler6_linked/anchor_182.json"))
            else:
                rows = json.loads(archive.read("euler6_linked/elliptic_anchors.json"))["good"]
                row = next(row for row in rows if row["n"]==n)
        assert decimals==tuple(row[key] for key in ("F","A","B","R"))
    F,A,B,R = values
    D = A**6+B**6
    K = R**3*D
    assert (F*F)**6==(F*A)**6+(F*B)**6+R**6+K
    assert K==(R*A*A)**3+(R*B*B)**3
    three_failures,two_failures = [],[]
    for p in map(int,primerange(2,450)):
        e,unit = split_unit(R,p)
        if p in (2,3,7):
            modulus = {2:8,3:9,7:7}[p]
            three_ok = e%2==0 and pow(unit,3,modulus) in (1,2,3)
        else:
            powers = {pow(x,6,p) for x in range(1,p)}
            target = pow(unit,3,p)
            sums = two_sum_mod(p)
            three_ok = (e>0 and any(-x%p in sums for x in powers)) or (
                e%2==0 and any((target-x)%p in sums for x in powers))
        if not three_ok:
            three_failures.append(p)
        if p not in (2,3) and p%4==1:
            continue
        e,unit = split_unit(K,p)
        if p==2:
            two_ok = (e%6==0 and unit%8==1) or (e%6==1 and unit%4==1)
        elif p==3:
            two_ok = e%6==0 and unit%9 in (1,2)
        else:
            two_ok = e%6==0 and unit%p in two_sum_mod(p)
        if not two_ok:
            two_failures.append(p)
    return {"index":n,"digits":list(map(len,decimals)),
            "hash_sha256":sha256("\n".join(decimals).encode()).hexdigest(),
            "R_mod_5":R%5,"R_positive":R>0,"D_mod_11_61":[D%11,D%61],
            "three_sixths_bad_primes_through_449":three_failures,
            "linked_two_sixths_bad_primes_through_449":two_failures},R


def inert_support(R,bound):
    primes = (p for p in sieve.primerange(5,bound+1)
              if p%8==7 and (p%3!=1 or pow(3,(p-1)//3,p)==1))
    tested = 0
    found = []
    while batch := tuple(islice(primes,1024)):
        tested += len(batch)
        divisor = gcd(prod(batch),R)
        if divisor==1:
            continue
        for p in batch:
            if divisor%p==0:
                exponent,unit = 0,R
                while unit%p==0:
                    exponent += 1
                    unit //= p
                found.append([p,exponent])
    return {"prime_bound":bound,"eligible_primes_tested":tested,"prime_divisors":found}


def controls():
    X,Y,Q = 44,117,5
    D = 164634913
    assert X**6+Y**6==D*Q**6
    assert local_square_pair(None,1,D%5,5)
    for p in (7,11,19,31):
        u,v = X*X*pow(Q,-2,p)%p,Y*Y*pow(Q,-2,p)%p
        assert local_square_pair(cubic_point(u,v,D%p,p),1,D%p,p)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--linked-zip",type=Path)
    parser.add_argument("--index-bound",type=int,default=100000)
    parser.add_argument("--projection-prime-bound",type=int,default=139)
    parser.add_argument("--extra-prime-bound",type=int,default=433)
    parser.add_argument("--large-index-bound",type=int,default=1000000)
    parser.add_argument("--combined-prime-bound",type=int,default=1201)
    parser.add_argument("--support-prime-bound",type=int,default=100000000)
    parser.add_argument("--output",type=Path,default=DATA/"linked_anchor_periodic_descent.json")
    args = parser.parse_args()
    sys.set_int_max_str_digits(0)
    controls()
    cert = period_certificate()
    initial = initial_index_certificate()
    window = index_window(args.index_bound,args.projection_prime_bound)
    if args.linked_zip and args.index_bound==100000:
        with ZipFile(args.linked_zip) as archive:
            before = json.loads(archive.read("euler6_linked/index_filter.json"))["indices"]
        assert window["after_inert"]==before
    window["extra_projections"] = further_projections(window["quotient_survivors"],args.extra_prime_bound)
    large = (large_window(args.large_index_bound,args.projection_prime_bound,args.extra_prime_bound,
                          args.combined_prime_bound) if args.large_index_bound>args.index_bound else None)
    if large and args.large_index_bound>=465660 and args.combined_prime_bound>=1201:
        large["isolated_certificate"] = isolate_projection_certificate(465660,180,1201)
    anchors = []
    for n in (26,182):
        row,R = compact_anchor(n,args.linked_zip)
        anchors.append(row)
        if n==182:
            row["inert_support"] = inert_support(R,args.support_prime_bound)
    result = {"initial_index_certificate":initial,"period_certificate":cert,
              "linked_anchors":anchors,"index_window":window,"large_window":large}
    args.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps({"period":cert,"after_inert":len(window["after_inert"]),
                      "after_quotient":len(window["quotient_survivors"]),
                      "after_extra":len(window["extra_projections"]["survivors"]),
                      "first_remaining":window["extra_projections"]["survivors"][:8],
                      "large_after_extra":large["after_multiple_projections"] if large else None,
                      "large_combined_remaining":len(large["combined_projection"]["survivors"]) if large else None,
                      "supports":anchors[-1]["inert_support"]}))


if __name__=="__main__":
    main()
