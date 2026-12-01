#!/usr/bin/env python3
"""Bounded algebraic rank screening for the diagonal equal-leg fibers."""

import argparse
import json
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import permutations
from math import prod
from pathlib import Path

from verify_equal_leg_cubic_seeds import factors


def quotient_rows(row):
    coefficients = [row["U"], row["V"], -row["W"]]
    supports = [factors(c) for c in coefficients]
    rows = []
    for i, j, k in permutations(range(3)):
        rows.append(("coordinate", (i, j, k), (2, 3, 1), -1))
    for k in range(3):
        i, j = [r for r in range(3) if r != k]
        rows.append(("reciprocal", (i, j, k), (1, 1, 4), -4))
    out = []
    for kind, order, exponents, factor in rows:
        raw = factor*prod(coefficients[i]**e for i, e in zip(order, exponents))
        degrees = Counter(factors(factor))
        for i, e in zip(order, exponents):
            for p, v in supports[i].items():
                degrees[p] += e*v
        divisor = prod(p**(v//6) for p, v in degrees.items())
        assert raw % divisor**6 == 0
        out.append((kind, order, raw//divisor**6))
    return out


def verify_maps():
    from sympy import cancel, symbols

    U, V, x, y = symbols("U V x y", nonzero=True)
    W = U*x**6+V*y**6
    X, Y = -U*V*x*x, U*V**2*y**3
    assert cancel(Y*Y-X**3-U**2*V**3*W) == 0
    X, Y = W*W/(x*x*y*y), W*W*(U*x**6-V*y**6)/(x**3*y**3)
    assert cancel(Y*Y-X**3+4*U*V*W**4) == 0
    for u, v, r, s in ((7, 5, Fraction(2), Fraction(1)), (1, 1, Fraction(44, 5), Fraction(117, 5))):
        w = u*r**6+v*s**6
        P, Q = (-u*v*r*r, u*v*v*s**3), (-u*v*s*s, v*u*u*r**3)
        assert P[1]**2 == P[0]**3+u*u*v**3*w and Q[1]**2 == Q[0]**3+v*v*u**3*w
        assert -P[0]**3/(u*u*v**3*w)-Q[0]**3/(v*v*u**3*w) == 1
        assert abs(Q[1]/(u*P[0])) == r and abs(P[1]/(v*Q[0])) == s


GP_CODE = """
run(c)={
  my(E=ellinit([0,c]),s=ellrootno(E),r,T,gens,orders,pts,old);
  if(s<0,return(["not_rank_tested",s]));
  iferr(r=ellrank(E),err,return(["computation_error",s,errname(err)]));
  if(r[2],return(["rank_interval",s,r[1],r[2],r[3],#r[4]]));
  T=elltors(E);gens=T[3];orders=T[2];pts=[[0]];
  for(i=1,#gens,
    old=pts;
    pts=concat(vector(orders[i],j,apply(p->elladd(E,p,ellmul(E,gens[i],j-1)),old))));
  if(#Set(pts)!=T[1],error("incomplete torsion list"));
  my(nonaxis=sum(i=1,#pts,#pts[i]>1 && pts[i][1] && pts[i][2]));
  [if(nonaxis,"rank_zero_nonaxis_torsion","closed"),s,r[1],r[2],r[3],pts];
};
"""


def probe(gp, constant, timeout, stack):
    args = [gp, "-q", "-f", "-s", str(stack)]
    code = GP_CODE + f"iferr(print(run({constant})),err,print([\"error\",errname(err)]));\nquit(0);\n"
    try:
        result = subprocess.run(args, input=code, text=True, capture_output=True, check=True, timeout=timeout)
        if result.stderr:
            return ["error", result.stderr.strip()]
        return json.loads(result.stdout)
    except subprocess.TimeoutExpired:
        return ["timeout"]


def screen(row, gp, timeout, stack):
    out = []
    # A +1 sign only orders work. A negative sign proves no exclusion here.
    for kind, order, constant in quotient_rows(row):
        result = probe(gp, constant, timeout, stack)
        out.append({"map": kind, "order": order, "constant": constant, "result": result})
        if result[0] == "closed":
            assert result[2:4] == [0, 0]
            assert all(point == [0] or (point[1]**2 == point[0]**3+constant and not prod(point))
                       for point in result[-1])
            break
    return {"a": row["a"], "b": row["b"], "closed": out[-1]["result"][0] == "closed", "tested": out}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("local_certificate", type=Path)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--timeout", type=int, default=6)
    parser.add_argument("--stack", type=int, default=128000000)
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    verify_maps()
    rows = json.loads(args.local_certificate.read_text(encoding="utf-8"))["everywhere_local"][:args.limit]
    results = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for row in pool.map(lambda r: screen(r, args.gp, args.timeout, args.stack), rows):
            results.append(row)
    closed = sum(r["closed"] for r in results)
    counts = Counter(s["result"][0] for r in results for s in r["tested"])
    output = {"fibers": len(results), "closed": closed, "status_counts": counts,
              "timeout_per_model": args.timeout, "stack": args.stack, "rows": results}
    args.json.write_text(json.dumps(output, indent=2)+"\n", encoding="utf-8")
    print(f"{closed}/{len(results)} fibers closed by rank zero; {dict(counts)}")


if __name__ == "__main__":
    main()
