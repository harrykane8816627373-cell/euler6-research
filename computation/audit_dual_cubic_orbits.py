#!/usr/bin/env python3
"""Sieve both rational square coordinates in boxes of two Mordell directions."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from sympy import primerange

from construct_dual_cubic_seeds import from_mordell, mod_multiple
from search_elliptic_quadruples import add_mod


DATA = Path(__file__).with_name("data")


def orbit(point, bound, p):
    reduced = tuple(x.numerator*pow(x.denominator,-1,p)%p for x in point)
    start = mod_multiple(reduced,bound,p)
    result = [(start[0],-start[1]%p) if start else None]
    for _ in range(2*bound):
        result.append(add_mod(result[-1],reduced,0,0,p))
    return result


def square_table(D, p):
    square_roots = defaultdict(list)
    for y in range(p):
        square_roots[y*y%p].append(y)
    b = -432*D*D%p
    result = {None:3}
    for x in range(p):
        candidates = square_roots.get((x*x*x+b)%p,())
        if x==0:
            result.update({(x,y):3 for y in candidates})
        elif candidates:
            inv = pow(6*x,-1,p)
            for y in candidates:
                u,v = (36*D+y)*inv%p, (36*D-y)*inv%p
                result[x,y] = int(u in square_roots)+2*int(v in square_roots)
    return result


def audit(seed, bound, prime_bound):
    D = seed["D"]
    P,Q = [tuple(map(Fraction,point)) for point in seed["mordell_points"]]
    pair = from_mordell(D,P)
    assert pair == tuple(x*x for x in seed["right"])
    width = 2*bound+1
    origin = bound*(width+1)
    candidates = dict.fromkeys((i for i in range(width*width) if i!=origin),3)
    controls = {origin-width:3,origin+width:3}
    steps = []
    for p in map(int,primerange(5,prime_bound+1)):
        if D%p==0 or any(x.denominator%p==0 for point in (P,Q) for x in point):
            continue
        first,second = orbit(P,bound,p),orbit(Q,bound,p)
        conditions = square_table(D,p)
        previous = candidates
        candidates = {}
        for index,bits in previous.items():
            i,j = divmod(index,width)
            flags = bits&conditions[add_mod(first[i],second[j],0,0,p)]
            if flags:
                candidates[index] = flags
        if len(candidates)!=len(previous):
            steps.append([p,len(candidates)])
        assert all(candidates.get(i)==bits for i,bits in controls.items())
        if candidates==controls:
            break
    surviving = [[i//width-bound,i%width-bound,flags] for i,flags in sorted(candidates.items())]
    return {"right":seed["right"],"initial_indices":width*width-1,"steps":steps,
            "surviving_indices":surviving,"new_possible_indices":len(candidates)-len(controls)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds",type=Path,default=DATA/"dual_cubic_seeds.json")
    parser.add_argument("--coefficient-bound",type=int,default=500)
    parser.add_argument("--prime-bound",type=int,default=400)
    parser.add_argument("--output",type=Path,default=DATA/"dual_cubic_orbit_audit.json")
    args = parser.parse_args()
    if not 1<=args.coefficient_bound<=1000 or args.prime_bound<5:
        parser.error("use a coefficient bound in 1..1000 and a prime bound of at least 5")
    cases = []
    for seed in json.loads(args.seeds.read_text(encoding="utf-8"))["seeds"]:
        case = audit(seed,args.coefficient_bound,args.prime_bound)
        cases.append(case)
        print(case["right"],case["steps"][-1] if case["steps"] else None,case["new_possible_indices"],flush=True)
    report = {"coefficient_bound":args.coefficient_bound,"prime_bound":args.prime_bound,"cases":cases}
    args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
