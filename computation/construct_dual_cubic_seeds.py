#!/usr/bin/env python3
"""Build positive dual cubic representations from exact sums of two sixth powers."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import factorint, integer_nthroot, isprime, primerange

from search_conic_pencil import add_points
from search_elliptic_quadruples import add_mod
from verify_joint_residuals import positive_integer_cube_pairs


def tangent(u, v):
    """The third intersection of the tangent with u^3+v^3=D."""
    u, v = Fraction(u), Fraction(v)
    difference = u**3-v**3
    return u*(u**3+2*v**3)/difference, -v*(2*u**3+v**3)/difference


def to_mordell(D, u, v):
    u, v = Fraction(u), Fraction(v)
    return 12*D/(u+v), 36*D*(u-v)/(u+v)


def from_mordell(D, point):
    x, y = point
    return (36*D+y)/(6*x), (36*D-y)/(6*x)


def square_count(pair):
    return sum(isqrt(x.numerator)**2 == x.numerator and isqrt(x.denominator)**2 == x.denominator
               for x in map(Fraction, pair))


def mod_multiple(P, n, p):
    result = None
    while n:
        if n & 1:
            result = add_mod(result, P, 0, 0, p)
        P = add_mod(P, P, 0, 0, p)
        n >>= 1
    return result


def independent_directions(D, points, prime_bound=400):
    # A rational 3-torsion point needs x=0 or x^3=1728D^2. The
    # first has negative y^2 and the second requires D to be a cube.
    no_three_torsion = not integer_nthroot(D, 3)[1]
    possible = set(product(range(3), repeat=2))
    torsion_bound = 0
    reductions = []
    for p in map(int, primerange(5, prime_bound+1)):
        if D % p == 0 or any(x.denominator % p == 0 for point in points for x in point):
            continue
        b = -432*D*D % p
        squares = Counter(y*y % p for y in range(p))
        order = 1+sum(squares[(x*x*x+b) % p] for x in range(p))
        previous = torsion_bound
        torsion_bound = gcd(torsion_bound, order)
        reduced = [tuple(x.numerator*pow(x.denominator, -1, p) % p for x in point) for point in points]
        assert all((y*y-x**3-b) % p == 0 for x,y in reduced)
        kept = possible
        if order % 3 == 0 and len(possible)>1:
            P, Q = [mod_multiple(point, order//3, p) for point in reduced]
            kept = {(i,j) for i,j in possible
                    if add_mod(mod_multiple(P, i, p), mod_multiple(Q, j, p), 0, 0, p) is None}
        if kept != possible or torsion_bound != previous:
            reductions.append({"p": p, "group_order": order, "torsion_gcd": torsion_bound,
                               "relation_classes_remaining": sorted(kept)})
        possible = kept
        if len(possible)==1 and no_three_torsion and torsion_bound in (1,3):
            break
    return {"rank_lower_bound": 2 if len(possible)==1 and no_three_torsion else None,
            "no_rational_3_torsion": no_three_torsion, "reductions": reductions}


def point_seeds(D, points):
    coefficients = 0, 0, -432*D*D
    first, second = points
    assert all(y*y==x*x*x+coefficients[-1] for x,y in points)
    twice_first = add_points(coefficients, first, first)
    twice_second = add_points(coefficients, second, second)
    results = []
    for m,n,left,right in ((1,1,first,second),(2,1,twice_first,second),(1,2,first,twice_second)):
        if left is None or right is None:
            continue
        for sign in (1,-1):
            point = add_points(coefficients,left,(right[0],sign*right[1]))
            if point is None:
                continue
            pair = from_mordell(D, point)
            assert sum(x**3 for x in pair)==D
            if min(pair)>0:
                results.append({"coefficients": [m,sign*n], "positive_cubes": list(map(str, sorted(pair))),
                                "rational_squares": square_count(pair)})
    return results


def build_seed(r, s, u, v, factors):
    D = r**6+s**6
    assert D == u**3+v**3 and (r*r, s*s)!=(u,v)
    assert prod(p**e for p,e in factors.items())==D and all(p<2**64 and isprime(p) for p in factors)
    secondary = (u,v)
    points = tuple(to_mordell(D, a, b) for a,b in ((r*r,s*s), secondary))
    directions = independent_directions(D, points)
    tangent_results = None
    if 3*r <= 2*s:
        start = Fraction(s*s), Fraction(r*r)
        first = tangent(*start)
        fourth = tangent(*first)
        assert first[1]<0 and min(fourth)>0 and sum(x**3 for x in fourth)==D
        coefficients = 0, 0, -432*D*D
        double = add_points(coefficients, points[0], points[0])
        assert tuple(sorted(from_mordell(D, add_points(coefficients, double, double)))) == tuple(sorted(fourth))
        tangent_results = {"positive_cubes": list(map(str, sorted(fourth))), "rational_squares": square_count(fourth)}
    return {"right": [r,s], "alternate_positive_cubes": [u,v], "D": D,
            "factors": sorted((int(p),int(e)) for p,e in factors.items()),
            "alternate_integer_squares": square_count(secondary),
            "mordell_points": [list(map(str, point)) for point in points], "independence": directions,
            "positive_mixed_points": point_seeds(D, points), "double_tangent": tangent_results}


def search(bound):
    visited, seeds = 0, []
    for s in range(2,bound+1):
        for r in range(1,s):
            if gcd(r,s)!=1:
                continue
            visited += 1
            a, b = r*r, s*s
            D = a**3+b**3
            factors = Counter(factorint(a+b))
            factors.update(factorint(a*a-a*b+b*b))
            for u,v in positive_integer_cube_pairs(D, factors):
                if (u,v)!=(a,b):
                    item = build_seed(r,s,int(u),int(v),factors)
                    seeds.append(item)
                    print(r,s,int(u),int(v),item["independence"]["rank_lower_bound"],flush=True)
    return {"height_bound": bound, "primitive_right_pairs": visited, "seeds": seeds}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bound", type=int, default=1000)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("data")/"dual_cubic_seeds.json")
    args = parser.parse_args()
    if not 88<=args.bound<=2000:
        parser.error("use an integer height bound between 88 and 2000")
    result = search(args.bound)
    known = [row for row in result["seeds"] if row["right"]==[57,88]]
    assert any(row["alternate_positive_cubes"]==[3441,7708] for row in known)
    args.output.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(f"{result['primitive_right_pairs']} primitive right pairs, {len(result['seeds'])} alternate representations")


if __name__ == "__main__":
    main()
