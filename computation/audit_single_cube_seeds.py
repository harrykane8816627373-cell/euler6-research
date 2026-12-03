#!/usr/bin/env python3
"""Join two Mordell curves through a cube class and audit positive single-cube seeds."""

import argparse
import csv
import json
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from sympy import divisors, integer_nthroot, nthroot_mod, sqrt_mod
from sympy.ntheory.modular import crt

from audit_exact_square_frontiers import integral_triple_obstructions
from search_conic_pencil import multiples, square_root
from search_cube_ratio_lattices import ratio_pairs
from search_elliptic_quadruples import certify_candidate
from verify_eisenstein_lifts import first_extra_obstruction, lifting_classes
from verify_four_residual import integral_local_obstructions
from verify_joint_residuals import local_failure, valuation_unit
from verify_k3_exact import checked_factorization


def cube_root(value):
    value = Fraction(value)
    n, exact_n = integer_nthroot(abs(value.numerator), 3)
    d, exact_d = integer_nthroot(value.denominator, 3)
    if exact_n and exact_d:
        return Fraction(n if value >= 0 else -n, d)
    return None


def on_curve(point, constant):
    x, y = point
    return y**2 == x**3 + constant


def glue(delta, total, left, right):
    """Return (F, d, U), or None for an admissible-curve point pair that fails the join."""
    x, y = map(Fraction, left)
    u, v = map(Fraction, right)
    if delta <= 0 or total <= 0:
        raise ValueError("delta and the fixed sum must be positive")
    if not on_curve((x, y), -delta**3 * total) or not on_curve((u, v), delta**3):
        raise ValueError("a supplied point does not lie on its Mordell curve")
    if not y or not v or u <= 0:
        return None
    f = square_root(x / delta)
    d = cube_root(abs(y / v))
    if f is None or d is None:
        return None
    missing_cube_base = d**2 * u / delta
    if f**6 != total + d**6 + missing_cube_base**3:
        raise ArithmeticError("inexact reconstruction")
    return f, d, missing_cube_base


def decompose(f, d, u, factors):
    """Recover the canonical positive pair of Mordell points from an integer seed."""
    delta = prod(p for p, e in factors.items() if e % 2)
    q = prod(p**(e // 2) for p, e in factors.items())
    y = delta**2 * q
    left = Fraction(delta * f**2), Fraction(y)
    right = Fraction(delta * u, d**2), Fraction(y, d**3)
    return delta, left, right


def primitive(f, fixed, d, u):
    bases = tuple(map(Fraction, (f, *fixed, d)))
    denominator = lcm(*(x.denominator for x in bases))
    integral = [int(x * denominator) for x in bases]
    divisor = gcd(*integral)
    normalized = [x // divisor for x in integral]
    cube_base = Fraction(u) * Fraction(denominator, divisor)**2
    if cube_base.denominator != 1:
        raise ArithmeticError("nonintegral cube base after normalization")
    return (normalized[0], *sorted(normalized[1:]), cube_base.numerator)


def bad_square_places(n):
    bad = []
    for p in (2, 3, 7):
        e, unit = valuation_unit(n, p)
        unit_ok = (unit % 8 == 1) if p == 2 else pow(unit, (p - 1) // 2, p) == 1
        if e % 2 or not unit_ok:
            bad.append(p)
    return bad


def pair_status(residual, factors):
    p = local_failure(residual, factors)
    if p is not None:
        return {"status": "local_obstruction", "prime": p}
    reduced = {p: e % 6 for p, e in factors.items() if e % 6}
    classes = list(lifting_classes(reduced))
    open_classes = sum(first_extra_obstruction(reduced, a, z) is None for a, _, z in classes)
    return {
        "status": "undecided" if open_classes else "eisenstein_obstruction",
        "support_classes": len(classes),
        "classes_after_extra_primes": open_classes,
    }


def seven_term_seeds(path):
    seen = probes = 0
    hits = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            f, *terms = (int(row[key]) for key in ("f", *(f"a{i}" for i in range(1, 8))))
            if sum(a**6 for a in terms) != f**6 or min(terms) <= 0:
                raise ArithmeticError("invalid seven-term seed")
            seen += 1
            for indexes in combinations(range(7), 3):
                probes += 1
                u = cube_root(sum(terms[i]**6 for i in indexes))
                if u is not None:
                    fixed = [a for i, a in enumerate(terms) if i not in indexes]
                    hits.add(primitive(f, fixed[:3], fixed[3], u))
    return {"inputs": seen, "triple_probes": probes, "seeds": sorted(hits)}



@cache
def negative_one_cube_roots(modulus):
    if modulus == 1:
        return (0,)
    return tuple(map(int, nthroot_mod(-1, 3, modulus, all_roots=True)))


def positive_ratio_points(delta, height):
    """Enumerate the entire given numerator/denominator box on the right curve."""
    for kernel in divisors(delta):
        if kernel > height:
            break
        other = delta // kernel
        roots = negative_one_cube_roots(other)
        for s in range(1, isqrt(height // kernel) + 1):
            if gcd(s, other) != 1:
                continue
            n = kernel * s**2
            n_cubed = n**3
            if other > height**3 + n_cubed:
                continue
            for r in roots:
                start = (r * n) % other or other
                for m in range(start, height + 1, other):
                    if gcd(m, n) != 1:
                        continue
                    quotient = (m**3 + n_cubed) // other
                    root = isqrt(quotient)
                    if root * root == quotient:
                        yield Fraction(delta * m, n), Fraction(delta**2 * s * root, n**2)


def sixth_root_classes(delta, total, seed_f):
    if (seed_f**6 - total) % delta:
        raise ValueError("the integer anchor must be a sixth root modulo delta")
    if delta == 1:
        return (0,)
    primes = tuple(checked_factorization(delta))
    classes = []
    for p in primes:
        if seed_f % p == 0:
            classes.append((0,))
            continue
        if p % 3 == 1:
            omega = (-1 + int(sqrt_mod(-3, p))) * pow(2, -1, p) % p
            powers = (1, omega, omega**2)
        else:
            powers = (1,)
        classes.append({sign * seed_f * root % p for sign, root in product((1, -1), powers)})
    return tuple(int(crt(primes, row, check=False)[0]) for row in product(*classes))


def positive_left_points(delta, total, height, seed_f):
    """Find every left point whose square root F lies in the given rational box."""
    bound, _ = integer_nthroot(total, 6)
    roots = sixth_root_classes(delta, total, seed_f)
    for m, n in ratio_pairs(delta, roots, height):
        if m <= bound * n or gcd(n, delta) != 1:
            continue
        difference = m**6 - total * n**6
        if difference <= 0:
            continue
        quotient = difference // delta
        h = isqrt(quotient)
        if h * h == quotient:
            yield Fraction(delta * m**2, n**2), Fraction(delta**2 * h, n**3)


def audit(reports, seven_terms_path, count, height, left_height):
    raw = [json.loads(path.read_text(encoding="utf-8-sig")) for path in reports]
    windows = [{**window, "seed_count": len(window["seeds"])} for window in raw]
    seven = seven_term_seeds(seven_terms_path)
    initial = {tuple(row) for window in raw for row in window["seeds"]} | set(seven["seeds"])
    library = []
    pivot_inputs = []
    right_pool = {}
    counterexamples = set()
    for f, a, b, c, d, u in sorted(initial):
        known = [a, b, c, d]
        if not (0 < a <= b <= c <= d < f and u > 0 and gcd(f, *known) == 1
                and sum(n**6 for n in known) + u**3 == f**6):
            raise ArithmeticError("invalid primitive single-cube seed")
        direct = square_root(u)
        if direct is not None:
            counterexamples.add(certify_candidate((f, a, b, c), (d, direct)))
        pivots = []
        for leg in sorted(set(known)):
            rest = known.copy()
            rest.remove(leg)
            total = sum(x**6 for x in rest)
            residual = leg**6 + u**3
            factors = checked_factorization(residual)
            delta, left, right = decompose(f, leg, u, factors)
            if glue(delta, total, left, right) != (f, leg, u):
                raise ArithmeticError("round-trip failed")
            right_pool.setdefault(delta, set()).add(right)
            pivot_inputs.append((delta, total, tuple(rest), left, f))
            pivots.append({
                "moved_base": leg,
                "fixed_bases": rest,
                "residual": residual,
                "factors": factors,
                "delta": delta,
                "left": [str(x) for x in left],
                "right": [str(x) for x in right],
                **pair_status(residual, factors),
            })
        fixed_two = []
        for anchors in sorted(set(combinations(known, 2))):
            residual = f**6 - sum(a**6 for a in anchors)
            failures = integral_triple_obstructions(residual)
            fixed_two.append({
                "fixed_bases": anchors,
                "residual": residual,
                "integral_local_obstructions": failures,
                "rational_local_obstructions": [p for p in failures if p not in (13, 19)],
            })
        fixed_one = []
        for anchor in sorted(set(known)):
            residual = f**6 - anchor**6
            failures = integral_local_obstructions(residual)
            fixed_one.append({
                "fixed_base": anchor,
                "residual": residual,
                "integral_local_obstructions": failures,
                "rational_local_obstructions": [p for p in failures if p != 13],
            })
        library.append({
            "seed": [f, *known, u],
            "cube_base_factors": checked_factorization(u),
            "direct_square": direct is not None,
            "bad_square_places_2_3_7": bad_square_places(u),
            "fixed_three_projections": pivots,
            "fixed_two_projections": fixed_two,
            "fixed_one_projections": fixed_one,
        })

    right_multiples = {}
    for delta, origins in right_pool.items():
        right_multiples[delta] = {
            (x, abs(y)) for origin in origins
            for _, (x, y) in multiples((0, 0, delta**3), origin, count) if x > 0 and y
        }
    ratio_count = 0
    for delta in right_pool:
        points = set(positive_ratio_points(delta, height))
        ratio_count += len(points)
        right_multiples[delta].update(points)
    joined = set()
    join_probes = viable_left = left_height_points = 0
    for delta, total, fixed, origin, seed_f in pivot_inputs:
        left_points = {
            (x, abs(y)) for _, (x, y) in multiples((0, 0, -delta**3 * total), origin, count)
            if y and square_root(x / delta) is not None
        }
        points = set(positive_left_points(delta, total, left_height, seed_f)) if left_height else set()
        left_height_points += len(points)
        left_points.update(points)
        viable_left += len(left_points)
        for left, right in product(sorted(left_points), sorted(right_multiples[delta])):
            join_probes += 1
            result = glue(delta, total, left, right)
            if result is None:
                continue
            f, d, u = result
            joined.add(primitive(f, fixed, d, u))
            direct = square_root(u)
            if direct is not None:
                counterexamples.add(certify_candidate((f, *fixed), (d, direct)))
    return {
        "windows": windows,
        "seven_term_compression": seven,
        "seed_library": library,
        "mordell_join": {
            "maximum_positive_multiple_per_anchor": count,
            "left_ratio_height": left_height,
            "left_ratio_points_counted_per_pivot": left_height_points,
            "right_ratio_height": height,
            "right_ratio_points": ratio_count,
            "pivots": len(pivot_inputs),
            "distinct_square_classes": len(right_pool),
            "right_points": sum(map(len, right_multiples.values())),
            "viable_left_points_counted_per_pivot": viable_left,
            "pair_probes": join_probes,
            "recovered_input_seeds": len(joined & initial),
            "new_seeds": sorted(joined - initial),
        },
        "counterexamples": sorted(counterexamples),
    }


def controls():
    # The control deliberately uses an arbitrary fixed constant, with positive fractional d and e.
    f, d, e = map(Fraction, ("4/5", "2/5", "3/5"))
    residual = d**6 + e**6
    delta, q = 793, Fraction(1, 125)
    assert residual == delta * q**2
    total = f**6 - residual
    y = delta**2 * q
    left = delta * f**2, y
    right = delta * (e/d)**2, y/d**3
    assert glue(delta, total, left, right) == (f, d, e**2)
    assert glue(delta, total, left, (right[0], -right[1])) == (f, d, e**2)
    for twist in (1, 2, 7, 793):
        candidates = set(positive_ratio_points(twist, 10))
        expected = set()
        for m, n in product(range(1, 11), repeat=2):
            x = Fraction(twist * m, n)
            y0 = square_root(x**3 + twist**3)
            if y0 is not None:
                expected.add((x, y0))
        assert candidates == expected
    for twist, fixed_sum, anchor in ((1, 63, 2), (793, 3303, 4), (7, 7**6 - 28, 7)):
        expected = set()
        for m, n in product(range(1, 13), repeat=2):
            x = twist * Fraction(m, n)**2
            y0 = square_root(x**3 - twist**3 * fixed_sum)
            if y0 is not None:
                expected.add((x, y0))
        assert set(positive_left_points(twist, fixed_sum, 12, anchor)) == expected
    assert cube_root(Fraction(2, 3)) is None and cube_root(Fraction(8, 27)) == Fraction(2, 3)
    assert local_failure(2**6 + 3**6, {13: 1, 61: 1}) is None
    for p in (13, 19):
        power_residues = {pow(a, 6, p) for a in range(p)}
        assert any((1 + b + c) % p == 0 for b, c in product(power_residues, repeat=2))
    assert bad_square_places(1) == [] and bad_square_places(101517) == [2, 3, 7]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    audit_parser = sub.add_parser("audit", help="validate search reports and replay the joined point windows")
    audit_parser.add_argument("reports", nargs="+", type=Path)
    audit_parser.add_argument("--multiples", type=int, default=10)
    audit_parser.add_argument("--ratio-height", type=int, default=4096)
    audit_parser.add_argument("--left-height", type=int, default=4096)
    audit_parser.add_argument("--seven-terms", type=Path,
                              default=Path(__file__).with_name("data") / "seven_term_seeds.csv")
    audit_parser.add_argument("--output", type=Path)
    glue_parser = sub.add_parser("glue", help="try to join two given rational Mordell points")
    glue_parser.add_argument("delta", type=int)
    glue_parser.add_argument("values", metavar="VALUE", type=Fraction, nargs=7,
                             help="A B C X_LEFT Y_LEFT X_RIGHT Y_RIGHT")
    args = parser.parse_args()
    controls()
    if args.mode == "glue":
        a, b, c, x, y, u, v = args.values
        if min(a, b, c) <= 0:
            parser.error("A, B, C must be positive")
        result = glue(args.delta, a**6 + b**6 + c**6, (x, y), (u, v))
        if result is None:
            print("No positive single-cube seed from this pair.")
            return
        f, d, cube_base = result
        print("Primitive (F, A, B, C, D, U):", primitive(f, (a, b, c), d, cube_base))
        e = square_root(cube_base)
        if e is not None:
            print("Primitive counterexample:", certify_candidate((f, a, b, c), (d, e)))
        return
    if args.multiples < 1:
        parser.error("--multiples must be positive")
    if min(args.ratio_height, args.left_height) < 0:
        parser.error("ratio and left heights must be nonnegative")
    result = audit(args.reports, args.seven_terms, args.multiples, args.ratio_height, args.left_height)
    output = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(output, encoding="utf-8", newline="\n")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
