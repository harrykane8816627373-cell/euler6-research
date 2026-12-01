#!/usr/bin/env python3
"""Search the surviving cube classes for thirds of hypothetical equal-leg lifts."""

import argparse
import json
from fractions import Fraction
from math import gcd, prod
from pathlib import Path

from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import certify_candidate
from search_kq_second_direction import minimize_diagonal_model, scan
from verify_equal_leg_cubic_seeds import cube_root, factors


def test_hit(row, eta, scales, triple):
    U, V, W = (row[k] for k in "UVW")
    B = U*V*W//2
    x, y, z = (Fraction(t, s) for t, s in zip(triple, scales))
    u, v = x/z, y/z
    Q = -u*v, eta*u**3-B
    assert Q[1]**2 == Q[0]**3+B*B and eta*u**3+v**3/eta == 2*B
    coefficients = (0, 0, B*B)
    P = Fraction(U*V), Fraction(-U*V*(U+V), 2)
    S = add_points(coefficients, P, add_points(coefficients, add_points(coefficients, Q, Q), Q))
    result = {"triple": triple, "rational_third": list(map(str, Q))}
    if S is None:
        return result
    U1 = cube_root((B+S[1])/(U*U*V))
    V1 = cube_root((B-S[1])/(U*V*V))
    assert U1 is not None and V1 is not None and U*U1**3+V*V1**3 == W
    result["cubic_scale"] = list(map(str, (U1, V1)))
    x, y = square_root(U1), square_root(V1)
    if x is not None and y is not None:
        a = Fraction(row["a"], row["b"])
        s = Fraction(row["hypotenuse"], row["b"])
        result["euler_counterexample"] = certify_candidate((Fraction(1), a, s*x, a*x), (y, s*y))
    return result


def search_model(row, primes, exponents, height):
    U, V, W = (row[k] for k in "UVW")
    supports = [factors(c) for c in (U, V, W)]
    valuations = [sum(d.get(p, 0) for d in supports) for p in primes]
    assert prod(p**e for p, e in zip(primes, valuations)) == U*V*W
    coefficients, eta, scales = minimize_diagonal_model(primes, valuations, exponents)
    pivots = [i for i, c in enumerate(coefficients) if gcd(c, prod(coefficients[:i]+coefficients[i+1:])) == 1]
    if not pivots:
        return {"class": exponents, "coefficients": coefficients, "status": "no_coprime_pivot"}
    pivot = max(pivots, key=coefficients.__getitem__)
    order = tuple(i for i in range(3) if i != pivot)+(pivot,)
    roots, trials, hits = scan(tuple(coefficients[i] for i in order), height)
    records = []
    signs = (1, 1, -1)
    for solution in hits:
        triple = [0]*3
        for i, j in enumerate(order):
            triple[j] = signs[i]*signs[j]*solution[i]
        records.append(test_hit(row, eta, scales, triple))
    return {"class": exponents, "coefficients": coefficients, "pivot": pivot, "roots": roots,
            "exact_cube_tests": trials, "hits": records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("local_certificate", type=Path)
    parser.add_argument("coset_certificate", type=Path)
    parser.add_argument("--height", type=int, default=10**9)
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    source = json.loads(args.local_certificate.read_text(encoding="utf-8"))
    certificates = json.loads(args.coset_certificate.read_text(encoding="utf-8"))
    fibers = {(r["a"], r["b"]): r for r in source["everywhere_local"]}
    if source["everywhere_local"]:
        control = source["everywhere_local"][0]
        U, V = control["U"], control["V"]
        recovered = test_hit(control, U*U*V, (1, 1, 1), (-1, U*V, 1))
        assert recovered["rational_third"] == [str(t) for t in source["cubic_seeds"][0]["signed_mordell_point"]]
    rows = []
    for state in certificates["rows"]:
        if state["status"] != "unresolved" or state["descent_dimensions"] != [3, 0]:
            continue
        a, b = state["a"], state["b"]
        primes = state["descent_primes"]
        models = [search_model(fibers[a, b], primes, v, args.height)
                  for v in state["small_class_lists_mod_torsion"]]
        rows.append({"a": a, "b": b, "primes": primes, "models": models})
        print(f"{a}/{b}: {len(models)} models, {sum(len(m.get('hits', [])) for m in models)} hits.", flush=True)
    result = {"height": args.height, "rows": rows}
    args.json.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
