#!/usr/bin/env python3
"""Switch the normalization from f=1 to a=1 and search new seeded fibres."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import product
from pathlib import Path

from scan_gaussian_split_valuations import OPPOSITE_WITNESSES
from search_conic_pencil import square_root
from search_gaussian_multisection import CRITICAL_TABLES, Curve, exact_multiple, witness_seed
from search_gaussian_switched_slopes import (
    complete_local_certificate, local_data, point_certificate, scan,
)


def controls():
    old, P = witness_seed()
    for j, k in product((2, 4, 6), (1, 3, 5)):
        Q = exact_multiple(old, P, j)
        w = square_root(old.scale/Q[0])
        F = square_root(old.M+old.A0*w*w)
        Z = square_root(old.M+(old.A0-old.h**2/6)*w*w)
        moved = Curve.plane(-old.sigma, w/F)
        S = exact_multiple(moved, moved.seed(old.h/F, 1/F, Z/F**2), k)
        _, _, D = moved.coordinates(S)
        for p, m, _ in CRITICAL_TABLES:
            v, u, s, t = local_data(old, P, j, k, p, m, opposite=True)
            for ball, exact in ((s, moved.h**2), (t, moved.scale/S[0])):
                assert ball.cutoff >= ball.valuation()+4
                assert not (ball-exact).unit
            normalized = D/Fraction(p)**(6*(v//6))
            assert u == normalized.numerator*pow(normalized.denominator, -1, m) % m


def shard(first, count, max_k):
    old, P = witness_seed()
    return scan(old, P, count, max_k, start=2*first+2, opposite=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--even-count", type=int, default=10_500)
    parser.add_argument("--max-k", type=int, default=37)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    if args.even_count < 0 or args.max_k < 3 or args.workers < 1:
        parser.error("invalid count, maximum odd index, or workers")
    controls()
    rows = []
    if args.even_count:
        with ProcessPoolExecutor(max_workers=min(args.workers,args.even_count)) as pool:
            jobs = [pool.submit(shard, start, min(600,args.even_count-start), args.max_k)
                    for start in range(0,args.even_count,600)]
            rows = [job.result() for job in jobs]
    certified = [pair for row in rows for pair in row["certified"]]
    old, P = witness_seed()
    certificates = []
    witnesses = dict.fromkeys([*OPPOSITE_WITNESSES, *map(tuple,certified)])
    for j, k in witnesses:
        shared, support, local_rows = complete_local_certificate(old, P, j, k, opposite=True)
        certificates.append({"indices": [j,k], "nodal_gcd": shared, "exceptional_support": support,
                             "local_rows": local_rows, "point": point_certificate(old,P,j,k,opposite=True)})
    report = {"even_indices": args.even_count, "maximum_odd_index": args.max_k,
              "tested": sum(row["tested"] for row in rows),
              "passed_7_3_2_and_table_gaps": [sum(row["passed_7_3_2_and_table_gaps"][stage]
                                                for row in rows) for stage in range(4)],
              "certified": certified,
              "rejected_at_extra_prime": [x for row in rows for x in row["rejected_at_extra_prime"]],
              "unresolved": [x for row in rows for x in row["unresolved"]],
              "witnesses":certificates}
    document = json.dumps(report,indent=2)+"\n"
    if args.json:
        args.json.write_text(document,encoding="utf-8")
    print(document,end="")


if __name__ == "__main__":
    main()
