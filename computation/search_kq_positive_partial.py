#!/usr/bin/env python3
"""Exhaust positive partial lifts without imposing the eventual 2/3/7 square conditions."""

import argparse
import json
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

from sympy import integer_nthroot, nthroot_mod

from search_conic_pencil import square_root
from search_elliptic_quadruples import certify_candidate
from sieve_gaussian_ratio_lattices import reduce_basis
from verify_equal_leg_cubic_seeds import factors


def roots_modulus(A, B, W):
    support = factors(B)
    assert gcd(A*W, B) == 1 and all(e == 1 for e in support.values())
    modulus, roots = 1, [0]
    for p in support:
        target = W*pow(A, -1, p) % p
        new = tuple(map(int, nthroot_mod(target, 6, p, all_roots=True)))
        assert len(new) == gcd(6, p-1) and all(pow(r, 6, p) == target for r in new)
        inverse = pow(modulus, -1, p)
        roots = [r+modulus*((s-r)*inverse % p) for r in roots for s in new]
        modulus *= p
    assert modulus == B
    return roots


def model(A, B, W, target_visits, max_height):
    roots = roots_modulus(A, B, W)
    height = min(max_height, max(2, isqrt((2*target_visits*B)//len(roots))))
    return A, B, W, height, roots


def perform(executable, models):
    text = []
    for i, (A, B, W, h, roots) in enumerate(models):
        text.append(f"{i} {A} {B} {W} {h} {len(roots)}")
        for root in roots:
            a, b = reduce_basis(B, root)
            text.append(" ".join(map(str, a+b)))
    result = subprocess.run([str(executable.resolve())], input="\n".join(text)+"\n",
                            capture_output=True, text=True, check=True)
    assert not result.stderr
    found = defaultdict(list)
    counts = {}
    for line in result.stdout.splitlines():
        kind, i, *nums = line.split()
        i = int(i)
        if kind == "C":
            found[i].append(tuple(map(int, nums)))
        else:
            assert kind == "S" and i not in counts
            counts[i] = list(map(int, nums))
    results = []
    for i, (A, B, W, h, roots) in enumerate(models):
        visited, primitive, filtered = counts[i]
        assert filtered == len(found[i])
        hits = []
        nonpositive = []
        positive = 0
        for x, z in found[i]:
            assert 1 <= x < z <= h and gcd(x, z) == 1
            value, rem = divmod(W*z**6-A*x**6, B)
            assert rem == 0
            if value <= 0:
                nonpositive.append((x,z,-1 if value else 0))
                continue
            positive += 1
            c, exact = integer_nthroot(value, 3)
            if exact:
                hits.append((x, z, int(c)))
        results.append({"height": h, "roots": len(roots), "visited": visited,
                        "primitive": primitive, "modular_candidates": filtered,
                        "positive_exact_tests": positive, "hits": hits,
                        "nonpositive_modular_candidates": nonpositive})
    return results


def positive_controls(executable):
    # Each x is 1/2; the missing coordinate is 1/4 and 1/2 respectively.
    controls = [model(A, 5, 1, 1000, 20) for A in (59, 24)]
    left, right = perform(executable, controls)
    assert (1, 2, 1) in left["hits"] and (1, 2, 2) in right["hits"]


def certificates(row, direction, hits):
    result = []
    for X, Z, c in hits:
        known, missing = Fraction(X, Z), Fraction(c, Z*Z)
        u, v = (known*known, missing) if direction == 0 else (missing, known*known)
        U, V, W = (row[k] for k in "UVW")
        assert u>0 and v>0 and U*u**3+V*v**3==W
        x, y = square_root(u), square_root(v)
        point = {"u": str(u), "v": str(v), "other_coordinate_square": x is not None and y is not None}
        if x is not None and y is not None:
            a,b = row["a"],row["b"]
            ratio = Fraction(a,b)
            h = Fraction(isqrt(a*a+b*b),b)
            assert h*h==1+ratio*ratio
            point["original_five_powers"] = certify_candidate((Fraction(1),ratio,h*x,ratio*x),(y,h*y))
        result.append(point)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fibres", type=Path)
    parser.add_argument("--kernel", type=Path, required=True)
    parser.add_argument("--visits-per-model", type=int, default=1000000)
    parser.add_argument("--max-height", type=int, default=300000000)
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    if args.visits_per_model < 1 or args.max_height < 2:
        parser.error("search bounds must be positive")
    positive_controls(args.kernel)
    fibres = json.loads(args.fibres.read_text(encoding="utf-8"))
    models, owners = [], []
    for row in fibres:
        U,V,W=(row[k] for k in "UVW")
        assert 0<W<U<V and gcd(U,V)==gcd(U,W)==gcd(V,W)==1
        for direction, (A,B) in enumerate(((U,V),(V,U))):
            models.append(model(A,B,W,args.visits_per_model,args.max_height))
            owners.append((row,direction))
    records=[]
    for (row,direction), data in zip(owners,perform(args.kernel,models)):
        records.append({"a":row["a"],"b":row["b"],"direction":direction,**data,
                        "points":certificates(row,direction,data["hits"])})
    keys=("visited","primitive","modular_candidates","positive_exact_tests")
    totals=[Counter({key:sum(r[key] for r in records if r["direction"]==i) for key in keys})
            for i in (0,1)]
    result={"visits_per_model":args.visits_per_model,"max_height":args.max_height,
            "positive_control_passed":True,"counts":totals,
            "positive_partials":sum(len(r["hits"]) for r in records),"records":records}
    args.json.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result["counts"],"positive partials",result["positive_partials"])


if __name__=="__main__":
    main()
