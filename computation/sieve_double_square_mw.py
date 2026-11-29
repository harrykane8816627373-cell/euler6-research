#!/usr/bin/env python3
"""Sieve coefficients of cubic Mordell–Weil points before rational group operations."""

import argparse
import json
from fractions import Fraction
from itertools import product
from pathlib import Path
from time import perf_counter

from sympy import isprime

from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import add_mod, certify_candidate, reduce


PRIMES = (5, 7, 11, 13, 17, 19, 23, 31, 37, 43)


def lift_image(D, p):
    """Exact image of the projective sixth-power curve at a good prime."""
    squares = {x*x%p for x in range(p)}
    image = set()
    for A,B in product(squares,repeat=2):
        if (A**3+B**3-D)%p == 0:
            inv = pow(A+B,-1,p)
            image.add((12*D*inv%p,36*D*(A-B)*inv%p))
    # The chart with w=0 must be included. Omitting it would discard valid
    # lifts with denominators at primes such as 5.
    for A in squares:
        if (A**3+1)%p == 0:
            point = None if (A+1)%p == 0 else (0,36*D*(A-1)*pow(A+1,-1,p)%p)
            image.add(point)
    return image


def point_mod(point,p):
    if any(value.denominator%p == 0 for value in point):
        return None
    return tuple(reduce(value,p) for value in point)


def multiples(point,bound,add,negate):
    values = {0:None}
    for k in range(1,bound+1):
        positive = add(values[k-1],point)
        values[k] = positive
        values[-k] = negate(positive) if positive is not None else None
    return values


def combine(tables,coefficients,add):
    result = None
    for table,k in zip(tables,coefficients):
        result = add(result,table[k])
    return result


def sieve(D, generators, bound, primes=PRIMES, *, exact_baseline=False):
    if D<=0 or bound<1 or not generators:
        raise ValueError("positive D, positive coefficient bound and generators required")
    for x,y in generators:
        assert y*y==x**3-432*D**2
    counts, start = [], perf_counter()
    boxes = list(product(range(-bound,bound+1),repeat=len(generators)))
    original = len(boxes)
    for p in primes:
        if p<5 or not isprime(p):
            raise ValueError("sieve primes must be primes at least 5")
        if D%p==0 or not boxes:
            continue
        allowed = lift_image(D,p)
        def add(P,Q):
            return add_mod(P,Q,0,0,p)
        tables = [multiples(point_mod(P,p),bound,add,lambda Q:(Q[0],-Q[1]%p))
                  for P in generators]
        boxes = [k for k in boxes if combine(tables,k,add) in allowed]
        counts.append((p,len(boxes)))
    elapsed_sieve = perf_counter()-start
    if exact_baseline:
        boxes = list(product(range(-bound,bound+1),repeat=len(generators)))
    start_exact = perf_counter()
    hits = {}
    def add_exact(P,Q):
        return add_points((0,0,-432*D**2),P,Q)
    tables = [multiples(P,bound,add_exact,lambda Q:(Q[0],-Q[1])) for P in generators] if boxes else []
    for k in boxes:
        point = combine(tables,k,add_exact)
        if point is None or not point[0]:
            continue
        x,y = point
        u = square_root((36*D+y)/(6*x))
        v = square_root((36*D-y)/(6*x))
        if u and v:
            assert u**6+v**6==D
            hits[k] = u,v
    return original,counts,len(boxes),hits,elapsed_sieve,perf_counter()-start_exact


CONTROLS = {
    "denominator": {
        "D": 164634913,
        "generators": [
            ["1975618956/625","69658348769604/15625"],
            ["292890032312455046926699628476/127118000726696224954809",
             "32765519179714728903760735529171481682052788/45322158023587694247016582788323373"],
        ],
    },
    "rank-four": {
        "D": 1185776072,
        "generators": [
            ["8971824","10712357856"], ["547281264","12803097890016"],
            ["231127536/25","1689935085216/125"], ["2965666768/121","158137565303008/1331"],
        ],
        "coordinates": [45,24,36,41],
    },
}


def run(name,row,bound):
    D = row["D"]
    generators = [tuple(Fraction(v) for v in pair) for pair in row["generators"]]
    before,stages,tested,hits,mod_time,exact_time = sieve(D,generators,bound)
    print(name,D,f"coefficient vectors {before} -> {stages}; exact={tested}")
    print(f"seconds: finite fields={mod_time:.4f}; rational={exact_time:.4f}")
    for k,(u,v) in hits.items():
        if "coordinates" in row:
            print("Verified primitive Euler counterexample:",certify_candidate(row["coordinates"],(u,v)))
        else:
            print("Verified two-term lift:",k,str(u),str(v))
    return hits


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,help="JSON object with D, generators, and optional coordinates")
    parser.add_argument("--bound",type=int,default=2)
    args = parser.parse_args()
    if args.input:
        run(args.input.name,json.loads(args.input.read_text(encoding="utf-8")),args.bound)
    else:
        for name, row in CONTROLS.items():
            hits = run(name,row,args.bound)
            generators = [tuple(Fraction(v) for v in p) for p in row["generators"]]
            baseline = sieve(row["D"],generators,args.bound,exact_baseline=True)
            assert hits == baseline[3]
            print(f"unfiltered exact seconds={baseline[-1]:.4f}")
            if name == "denominator":
                assert (Fraction(44,5),Fraction(117,5)) in {tuple(sorted(v)) for v in hits.values()}
