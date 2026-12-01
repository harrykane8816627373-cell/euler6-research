#!/usr/bin/env python3
"""Sieve the equal-leg sextics with global 3-isogeny and finite-field cosets."""

import argparse
import json
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

from sympy import primerange

from verify_equal_leg_cubic_seeds import factors
from verify_eisenstein_lifts import evaluate, split_factor
from verify_k3_cubic_rank import cubic_rows, inert_cube_log, prime_ratio_mod, rank_mod3


def add(left, right, prime):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    xx, yy = right
    if x == xx and (y+yy) % prime == 0:
        return None
    slope = (3*x*x*pow(2*y, -1, prime) if x == xx
             else (yy-y)*pow(xx-x, -1, prime)) % prime
    u = (slope*slope-x-xx) % prime
    return u, (slope*(x-u)-y) % prime


def opposite(point, prime):
    if point is None:
        return None
    return point[0], -point[1] % prime


def points_on_curve(constant, prime):
    square_roots = defaultdict(list)
    for y in range(prime):
        square_roots[y*y % prime].append(y)
    return [None] + [(x, y) for x in range(prime)
                     for y in square_roots.get((x**3+constant) % prime, ())]


def sextic_image(U, V, W, prime):
    """Image of every projective residue, including the denominator chart."""
    units = U*V*pow(2, -1, prime)
    inverse_v = pow(V, -1, prime)
    by_sixth = defaultdict(list)
    for t in {r*r % prime for r in range(prime)}:
        by_sixth[t**3 % prime].append(t)
    points = {(-U*V*x2*y2 % prime, units*(U*x6-V*y6) % prime)
              for x6, squares in by_sixth.items()
              for y6 in [(W-U*x6)*inverse_v % prime]
              for x2 in squares for y2 in by_sixth.get(y6, ())}
    if (-U*inverse_v) % prime in by_sixth:
        points.add(None)
    return points


def cube_logs(prime):
    power = (prime-1)//3
    root = next(r for x in range(2, prime) if (r := pow(x, power, prime)) != 1)
    return {1: 0, root: 1, root*root % prime: 2}


def cube_log(unit, prime, logs):
    return logs[pow(unit, (prime-1)//3, prime)]


def kummer_log(point, B, prime, logs):
    if point is None:
        return 0
    y = point[1]
    if (y+B) % prime == 0:
        return -cube_log(2*B, prime, logs) % 3
    return cube_log(y+B, prime, logs)


def descent_classes(U, V, W):
    support = {}
    for coefficient in (U, V, W):
        for p, e in factors(coefficient).items():
            assert p not in support
            if e % 3:
                support[p] = e % 3
    primes = sorted(support)
    rows, dual, d, e = cubic_rows(support)
    dimensions = d-rank_mod3(rows, d), e-rank_mod3(dual, e)
    return primes, rows, dual, dimensions


def nullspace(rows, width):
    return [v for v in product(range(3), repeat=width)
            if all(sum(a*b for a, b in zip(row, v)) % 3 == 0 for row in rows)]


def known_cube_classes(U, V, W, primes):
    u, v, w = (factors(c) for c in (U, V, W))
    seed = [(2*u.get(q, 0)+v.get(q, 0)) % 3 for q in primes]
    torsion = [(u.get(q, 0)+v.get(q, 0)+w.get(q, 0)) % 3 for q in primes]
    known = {tuple((i*a+j*b) % 3 for a, b in zip(seed, torsion))
             for i, j in product(range(3), repeat=2)}
    assert len(known) == 9
    return known, torsion


def mod_torsion(classes, torsion):
    return sorted({min(tuple((v+i*t) % 3 for v, t in zip(c, torsion)) for i in range(3))
                   for c in classes})


def prepare_prime(U, V, W, p):
    B = U*V*W*pow(2, -1, p) % p
    seed = U*V % p, -U*V*(U+V)*pow(2, -1, p) % p
    image = sextic_image(U, V, W, p)
    assert image
    negative_seed = opposite(seed, p)
    differences = {add(S, negative_seed, p) for S in image}
    return B, seed, differences, image


def dual_isogeny(point, B, p):
    if point is None or point[0] == 0:
        return None
    x, y = point
    inv = pow(3*x, -1, p)
    return (x**3-108*B*B)*inv**2 % p, y*(x**3+216*B*B)*inv**3 % p


def dual_kummer_log(point, B, prime, omega, logs):
    if point is None:
        return 0
    y = point[1]
    value = (y+3*B, 6*B)
    if omega is None:
        return inert_cube_log(value, prime)
    unit = evaluate(value, omega, prime)
    if not unit:
        return -cube_log(6*B*(1+2*omega), prime, logs) % 3
    return cube_log(unit, prime, logs)


def sieve_dual(U, V, W, primes, dual_rows, dimension, bound, record):
    split = [(q, split_factor(q)[0]) for q in primes if q % 3 == 1]
    classes = nullspace(dual_rows, 1+len(split))
    assert len(classes) == 3**dimension
    steps = []
    for p in map(int, primerange(5, bound+1)):
        if not (U*V*W) % p:
            continue
        B, _, differences, _ = prepare_prime(U, V, W, p)
        logs = cube_logs(p) if p % 3 == 1 else None
        omega = next(r for r, log in logs.items() if log == 1) if logs else None
        admissible = sorted({dual_kummer_log(Q, B, p, omega, logs)
                             for Q in points_on_curve(-27*B*B, p)
                             if dual_isogeny(Q, B, p) in differences})
        if len(admissible) == 3:
            continue
        units = [(0, 1)] + [prime_ratio_mod(pi, q, p) for q, pi in split]
        row = ([cube_log(evaluate(value, omega, p), p, logs) for value in units] if logs
               else [inert_cube_log(value, p) for value in units])
        classes = [v for v in classes if sum(a*b for a, b in zip(row, v)) % 3 in admissible]
        steps.append({"prime": p, "omega": omega, "row": row, "admissible": admissible,
                      "classes_remaining": len(classes)})
        if not classes:
            break
    return record | {"status": "dual_unresolved" if classes else "closed_dual",
                     "dual_split_primes": [q for q, _ in split],
                     "dual_class_candidates": classes, "dual_steps": steps}


def sieve_row(base, first_bound, second_bound):
    a, b = base["a"], base["b"]
    U, V, W = (base[k] for k in "UVW")
    assert a % 84 == 0 and b % 3 and V == U+W and U == b*b+2*a*a and W == b*b-a*a
    primes, rows, dual, dimensions = descent_classes(U, V, W)
    record = {"a": a, "b": b, "descent_dimensions": dimensions}
    if dimensions[1]:
        return sieve_dual(U, V, W, primes, dual, dimensions[1], first_bound, record)

    classes = nullspace(rows, len(primes))
    known, torsion = known_cube_classes(U, V, W, primes)
    assert known <= set(classes)
    before = len(classes)
    if a % 9:
        # If v_3(a)=1 the 9E error cannot change the square character of 2(S-T).
        classes = [v for v in classes if v not in known]
    record["known_span_removed_at_3"] = before-len(classes)
    if not classes:
        return record | {"status": "closed_cross_prime", "descent_primes": primes,
                         "deep_steps": []}
    steps = []
    for p in map(int, primerange(5, max(first_bound, second_bound)+1)):
        if not (U*V*W) % p:
            continue
        # Only here does the rational Kummer character give new classes for a third.
        deep = p <= second_bound and p % 9 == 1 and pow(U*V*W, (p-1)//3, p) == 1
        if not deep and p > first_bound:
            continue
        B, seed, differences, image = prepare_prime(U, V, W, p)
        points = points_on_curve(B*B, p)
        tripled = {Q: add(add(Q, Q, p), Q, p) for Q in points}
        thirds = [Q for Q, triple in tripled.items() if triple in differences]
        if not thirds:
            coset_size = len(set(tripled.values()))
            return record | {"status": "closed_mod3", "prime": p, "elliptic_size": len(points),
                             "sextic_image": sorted(image, key=lambda S: (S is not None, S)),
                             "seed": seed, "coset_size": coset_size, "deep_steps": steps}
        if deep:
            logs = cube_logs(p)
            admissible = sorted({kummer_log(Q, B, p, logs) for Q in thirds})
            if len(admissible) == 3:
                continue
            row = [cube_log(q, p, logs) for q in primes]
            classes = [v for v in classes if sum(a*b for a, b in zip(row, v)) % 3 in admissible]
            steps.append({"prime": p, "log_basis": logs, "row": row, "admissible": admissible,
                          "classes_remaining": len(classes)})
            if not classes:
                return record | {"status": "closed_cross_prime", "descent_primes": primes,
                                 "deep_steps": steps}
    directions = mod_torsion(classes, torsion)
    assert len(classes) == 3*len(directions)
    return record | {"status": "unresolved", "descent_primes": primes,
                     "global_class_count_upper": len(classes), "classes_mod_torsion": len(directions),
                     "small_class_lists_mod_torsion": directions if len(directions) <= 3 else None,
                     "deep_steps": steps}


def verify_controls():
    # Signed integer and nonintegral full-sextic points on controls.
    # At 5 the second control reduces to the denominator chart z=0.
    for x, y, z in ((44, 117, 1), (1068, 1, 5)):
        U = V = 1
        W, remainder = divmod(x**6+y**6, z**6)
        assert not remainder and W
        for p in (5, 7, 11, 13, 19):
            if W % p == 0:
                continue
            if z % p == 0:
                point = None
            else:
                t, u = x*pow(z, -1, p), y*pow(z, -1, p)
                point = -t*t*u*u % p, (t**6-u**6)*pow(2, -1, p) % p
            assert point in sextic_image(U, V, W, p)
            assert point in points_on_curve(pow(W*pow(2, -1, p), 2, p), p)
    assert None in sextic_image(1, 1, (1068**6+1)//5**6, 5)
    # Verify the composition on E and the trivial dual Kummer class of the forward image.
    for p in (5, 7, 11, 13, 151):
        B = 2
        logs = cube_logs(p) if p % 3 == 1 else None
        omega = next(r for r, log in logs.items() if log == 1) if logs else None
        for P in points_on_curve(B*B, p):
            Q = None
            if P is not None and P[0]:
                x, y = P
                inv = pow(x, -1, p)
                Q = (x**3+4*B*B)*inv**2 % p, y*(x**3-8*B*B)*inv**3 % p
                assert (Q[1]**2-Q[0]**3+27*B*B) % p == 0
            assert dual_kummer_log(Q, B, p, omega, logs) == 0
            assert dual_isogeny(Q, B, p) == add(add(P, P, p), P, p)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("local_certificate", type=Path)
    parser.add_argument("--first-bound", type=int, default=800)
    parser.add_argument("--second-bound", type=int, default=4000)
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    verify_controls()
    source = json.loads(args.local_certificate.read_text(encoding="utf-8"))
    assert len(source["everywhere_local"]) == len(source["cubic_seeds"])
    rows = [sieve_row(base, args.first_bound, args.second_bound) for base in source["everywhere_local"]]
    for row, earlier in zip(rows, source["cubic_seeds"]):
        assert (row["a"], row["b"]) == (earlier["a"], earlier["b"])
        assert list(row["descent_dimensions"]) == earlier["three_isogeny_image_upper_dimensions"]
    counts = Counter(row["status"] for row in rows)
    output = {"first_bound": args.first_bound, "second_bound": args.second_bound,
              "status_counts": counts, "rows": rows}
    args.json.write_text(json.dumps(output, indent=2)+"\n", encoding="utf-8")
    print(dict(counts))


if __name__ == "__main__":
    main()
