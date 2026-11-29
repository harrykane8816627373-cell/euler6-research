#!/usr/bin/env python3
"""Verify the small constructive residuals and compute the cubic rank intervals."""

import argparse
from collections import Counter
from math import isqrt, prod
from pathlib import Path

from sympy import divisors

from audit_elliptic_residuals import inspect, pari, partial_factors
from search_elliptic_quadruples import Candidate
from search_seven_specializations import local_tables


def positive_cube_pairs(d):
    for total in divisors(d):
        value = 4*d-total**3
        if total**3 <= d or value < 0 or value%(3*total):
            continue
        delta = isqrt(value//(3*total))
        if (total+delta)%2 == 0 and 3*total*delta**2 == value:
            yield (total-delta)//2,(total+delta)//2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path,help="output of find_small_residuals")
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--ranks",action="store_true")
    args = parser.parse_args()
    candidates = []
    raw = args.input.read_bytes()
    encoding = "utf-16" if raw.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig"
    for row in raw.decode(encoding).splitlines():
        f,a,r,s,D = map(int,row.split())
        assert D == f**6-a**6-r**6-s**6 and D > 0
        candidates.append(Candidate((f,a,r,s),1,(f,a,r,s),D))
    factors = partial_factors((c.residual for c in candidates),args.gp,100000,110,2)
    tables = list(local_tables())
    counts = Counter()
    locally_soluble = []
    for c in candidates:
        rows = factors[c.residual]
        assert all(proved for _,_,proved,_ in rows)
        status,_ = inspect(c,tables,[c.residual],factors)
        counts[status] += 1
        if status.startswith("local "):
            continue
        d = prod(p**(e%6) for p,e,_,_ in rows)
        locally_soluble.append(d)
        for pair in positive_cube_pairs(d):
            print("Positive integral cubic seed:",c.coordinates,d,pair)
    print(len(candidates),len(locally_soluble),dict(counts),flush=True)
    if args.ranks:
        program = (
            "default(factor_proven,1);\n"
            "scan()={foreach("+str(sorted(set(locally_soluble)))+",d,"
            "my(E=ellinit([0,-432*d^2]),r=ellrank(E));print([d,r[1],r[2],#r[4]]));};\n"
            "iferr(scan(),E,print(E);quit(1));\nquit(0);\n"
        )
        print(pari(args.gp,program,stack=512000000).strip())


if __name__ == "__main__":
    main()
