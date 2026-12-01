#!/usr/bin/env python3
"""Join three elliptic quotients on one parameter and recover both sixth roots."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from pathlib import Path

from audit_elliptic_residuals import pari
from search_conic_pencil import add_points


def quotients(n, r, s):
    r, s = Fraction(r), Fraction(s)
    return ((-r*r, s**3), (n/(r*r), n*s**3/r**3), (n*r*r/(s*s), n*n/s**3))


def parameter(n, index, point):
    if point is None:
        return (None, Fraction(0), Fraction(1))[index]
    x, _ = point
    num, den = ((-x**3, n), (n**2, x**3), (x**3, x**3+n**3))[index]
    return Fraction(num, den) if den else None


def recover(n, points):
    if len(points) != 3 or n <= 0:
        raise ValueError("require N > 0 and three quotient points")
    t = parameter(n, 0, points[0])
    if t is None or not 0 < t < 1 or any(parameter(n, i, p) != t for i, p in enumerate(points)):
        return None
    points = [tuple(map(Fraction, point)) for point in points]
    if not all(y*y == x**3+c for c, (x, y) in zip((n, -n*n, n**3), points)):
        raise ValueError("point does not lie on its stated elliptic quotient")
    (x1, y1), (_, y2), (x3, _) = points
    r = x1*x1*abs(y2)/(n*abs(y1))
    s = (n*x1/x3)**2/abs(y1)
    if not (r**6 == n*t and s**6 == n*(1-t)):
        raise ArithmeticError("the common parameter did not reconstruct two sixth powers")
    return r, s


def join_groups(n, points):
    indexes = []
    for i, group in enumerate(points):
        table = {}
        for point in group:
            t = parameter(n, i, point)
            if t is not None and 0 < t < 1:
                table[t] = point
        indexes.append(table)
    return [recover(n, [table[t] for table in indexes])
            for t in sorted(indexes[0].keys() & indexes[1].keys() & indexes[2].keys())]


def control():
    n = 164634913
    r, s = Fraction(44, 5), Fraction(117, 5)
    points = quotients(n, r, s)
    constants = (n, -n*n, n**3)
    assert all(y*y == x**3+c for c, (x, y) in zip(constants, points))
    assert recover(n, points) == (r, s)
    assert recover(n, (points[0], quotients(n, s, r)[1], points[2])) is None
    groups = [[None, q, add_points((0, 0, c), q, q)] for c, q in zip(constants, points)]
    assert (r, s) in join_groups(n, groups)
    # At 5 the same finite rational parameter reduces to infinity. The
    # first point reduces to O; the other maps have denominator zero.
    assert points[0][0].denominator % 5 == 0
    assert points[1][0].numerator % 5 == 0 and points[1][0].denominator % 5 != 0
    assert (points[2][0]**3+n**3).numerator % 5 == 0 and points[2][0].denominator % 5 != 0
    return {"N": n, "pair": [str(r), str(s)], "common_parameter": str(r**6/n),
            "infinite_parameter_reduction_prime": 5}


def rank_rows(gp, inputs):
    code = ("take(c)={my(e=ellinit([0,c]),r=ellrank(e),t=elltors(e));"
            "[c,r[1],r[2],r[3],#r[4],t]};\n")
    code += "for(i=1,3,n=[164634913,5042,451865][i];print([n,apply(take,[n,-n^2,n^3])]));\n"
    for j in range(0, len(inputs), 30):
        code += f"foreach({inputs[j:j+30]},n,print([n,[take(n^3)]]));\n"
    code += "quit(0);\n"
    results = [json.loads(row) for row in pari(gp, code, stack=512000000).splitlines()]
    assert [n for n, _ in results] == [164634913, 5042, 451865, *inputs]
    return results[:3], results[3:]


def rank_zero_excludes(record):
    constant, lower, upper, _, _, torsion = record
    order, structure, points = torsion
    if order == 1:
        assert not points
    for x, y in points:
        assert y*y == x**3+constant
    coordinate_axis_torsion = order == 1 or (order in (2, 3) and structure == [order] and
                                             len(points) == 1 and not prod(points[0]))
    return lower == upper == 0 and coordinate_axis_torsion


def subgroup_probe(gp):
    """Test a finite box on each of the three positive-rank control curves."""
    n = 5042
    constants = (n, -n*n, n**3)
    code = (
        "readpoints(c)={my(e=ellinit([0,c]),r=ellrank(e),t=elltors(e));"
        "my(ps=concat(r[4],t[3]));[#r[4],t[2],apply(P->[Str(P[1]),Str(P[2])],ps)]};\n"
        f"print(apply(readpoints,{list(constants)}));\nquit(0);\n"
    )
    inputs = json.loads(pari(gp, code, stack=128000000))
    groups = []
    for c, (rank, torsion_orders, generators) in zip(constants, inputs):
        assert rank == 3
        generators = [tuple(map(Fraction, p)) for p in generators]
        coeffs = (0, 0, c)
        options = []
        for i, p in enumerate(generators):
            assert p[1]**2 == p[0]**3+c
            double = add_points(coeffs, p, p)
            if i < rank:
                options.append([(double[0], -double[1]), (p[0], -p[1]), None, p, double])
            else:
                orbit = [None]
                for _ in range(1, torsion_orders[i-rank]):
                    orbit.append(add_points(coeffs, orbit[-1], p))
                options.append(orbit)
        group = set()
        for summands in product(*options):
            point = None
            for entry in summands:
                point = add_points(coeffs, point, entry)
            group.add(point)
        groups.append(group)
    parameter_sets = [{t for point in group if (t := parameter(n, i, point)) is not None and 0 < t < 1}
                      for i, group in enumerate(groups)]
    matches = join_groups(n, groups)
    assert not matches
    first, second = ({parameter(n, i, p): p for p in group if p is not None}
                     for i, group in enumerate(groups[:2]))
    partial = []
    for t in sorted(parameter_sets[0] & parameter_sets[1]):
        x1, y1 = first[t]
        _, y2 = second[t]
        r, w = x1*x1*abs(y2)/(n*abs(y1)), abs(y1)
        assert r**6 == n*t and w*w == n*(1-t)
        partial.append([str(t), str(r), str(w)])
    assert partial == [["1/5042", "1", "71"]]
    return {"N": n, "coefficient_box": 2, "known_generators_not_assumed_saturated": inputs,
            "tested_group_points": [len(group) for group in groups],
            "individual_parameter_counts": [len(table) for table in parameter_sets],
            "first_two_partial_lifts": partial,
            "complete_lifts": matches}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("residual_reports", nargs="*", type=Path)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    example = control()
    normalized = {}
    for path in args.residual_reports:
        source = json.loads(path.read_text(encoding="utf-8"))
        for row in source["after_original_prime_sieve"]:
            assert prod(int(p)**e for p, e in row["factors"].items()) == row["row"][-1]
            n = prod(int(p)**(e % 6) for p, e in row["factors"].items())
            if n not in (1, 2):
                normalized.setdefault(n, []).append(row["row"][-1])
    controls, cases = rank_rows(args.gp, sorted(normalized))
    assert not any(rank_zero_excludes(row) for row in controls[0][1])
    assert not any(rank_zero_excludes(row) for row in controls[1][1])
    assert all(rank_zero_excludes(row) for row in controls[2][1])
    counts = Counter("rank_zero_axis_torsion" if rank_zero_excludes(rows[0]) else "rank_gate_survives"
                     for _, rows in cases)
    report = {"denominator_control": example, "three_quotient_control_ranks": controls,
              "positive_rank_control_subgroup_probe": subgroup_probe(args.gp),
              "rank_gate_counts": counts,
              "rank_gate_cases": [{"normalized_N": n, "original_residuals": normalized[n],
                                   "model": rows[0], "full_height_exclusion": rank_zero_excludes(rows[0])}
                                  for n, rows in cases]}
    if args.json:
        args.json.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(f"Exact three-quotient lift and denominator control passed; independent rank gate: {dict(counts)}.")


if __name__ == "__main__":
    main()
