#!/usr/bin/env python3
"""Verify the automatic square lift and search for positive weighted sextic seeds."""

import argparse
import json
from fractions import Fraction as Q
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from sympy import Poly, QQ, expand, symbols

from power_lift_cover import analyze, power_root, specialize, t
from search_conic_pencil import add_points
from search_elliptic_quadruples import certify_candidate
from verify_k3_exact import valuation


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def radicands(mu, k, a, b):
    return ((t*t+2*k*t-1)/(2*mu), (t*t-2*k*t-1)/(2*mu), a*t*t-b, b*t*t-a)


def equations(values):
    return [(name, 2, Poly(g, t, domain=QQ), Poly(1, t, domain=QQ))
            for name, g in zip(("r", "s", "u", "v"), values)]


def standard_coefficients(mu, k, a, b):
    return Q(1, 4*mu**3), 3*k*k/mu**3, a**3+b**3, 3*(a+b)*(a-b)**2


def weights(mu, k, a, b):
    left, left_mid, right, right_mid = standard_coefficients(mu, k, a, b)
    determinant = left*right_mid - left_mid*right
    return (right_mid-3*right)/determinant, (3*left-left_mid)/determinant


def verify_identity(values, w1, w2):
    r, s, u, v = values
    require(expand(t**6-1-w1*(r**3+s**3)-w2*(u**3+v**3)) == 0, "weighted sextic identity failed")


def verify_collision_exclusion():
    p, q, total, k, mu, alpha, kappa, m = symbols("p q total k mu alpha kappa m")
    constraints = {
        alpha: total*(p+q),
        kappa: 3*total*q,
    }
    relation = expand(q*(1-alpha) - p*(1-kappa/3)).subs(constraints).expand()
    require(relation == q-p-total*q**2, "collision elimination failed")
    require(expand((1-alpha)*q**2-p**2).subs(constraints).expand().subs(total, (q-p)/q**2).expand() == 0,
            "collision does not force the stated mu identity")
    require(expand((1/(4*mu**3)-1/(16*k**4)).subs(mu, 2*k*m).subs(k, 2*m**3)) == 0,
            "collision parameter change failed")
    x, y = symbols("x y")
    X = (x**3+64)/x**2
    Y = y*(x**3-128)/x**3
    require(expand(Y**2-X**3+432).subs(y**2, x**3+16).expand() == 0, "3-isogeny identity failed")
    X, Y = symbols("X Y")
    require(expand((36+Y)**3+(36-Y)**3-216*X**3-216*(Y**2-X**3+432)) == 0,
            "Fermat cubic identity failed")


def verify_example():
    mu, k, a, b = Q(1), Q(15, 8), Q(1, 17), Q(16, 17)
    values = radicands(mu, k, a, b)
    w1, w2 = weights(mu, k, a, b)
    require((w1, w2) == (Q(1024, 50625), Q(60401, 50625)), "unexpected specialization weights")
    verify_identity(values, w1, w2)
    support = t**4-Q(257, 16)*t*t+1
    r, s, u, v = values
    require(expand(r*s*u*v-(Q(2, 17)*support)**2) == 0, "component product identity failed")

    profile = analyze(equations(values))
    require((profile["geometric_degree"], profile["genus_per_geometric_component"], profile["constant_obstruction"])
            == (8, 1, False), "weighted branch profile failed")
    point = specialize(equations(values), Q(33, 4))
    require(point["all_lift"] and [r["root"] for r in point["equations"]] == ["7", "17/4", "7/4", "8"],
            "weighted point failed")
    require(50625*(33**6-4**6) == 1024*(28**6+17**6)+60401*(7**6+32**6), "integer specialization failed")
    require(power_root(w1, 6) is None, "the weight unexpectedly has a sixth root")

    # W = (17/4)uv and x = 2040/(t-4), y = 8160 W/(t-4)^2 on the quartic quotient.
    W = Q(17, 4)*Q(7, 4)*8
    delta = Q(33, 4)-4
    P = Q(2040)/delta, 8160*W/delta**2
    shifts = (255, 544, 480)
    quotient_relation = (t-4)*prod(2040+shift*(t-4) for shift in shifts)
    require(expand(quotient_relation-8160**2*(t*t-16)*(t*t-Q(1, 16))) == 0,
            "quotient Weierstrass identity failed")
    require(P == (480, 26880) and P[1]**2 == (P[0]+255)*(P[0]+544)*(P[0]+480), "quotient point failed")
    a2 = sum(shifts)
    a4 = 255*544+255*480+544*480
    coefficients = (a2, a4, 255*544*480)
    D = add_points(coefficients, P, P)
    short_x = 9*D[0]+3*a2
    require(short_x == Q(7040937, 3136) and short_x.denominator > 1, "non-torsion check failed")

    signed = radicands(Q(7, 8), Q(7, 16), -Q(1, 7), Q(6, 7))
    generic = analyze(equations(signed))
    require((generic["geometric_degree"], generic["genus_per_geometric_component"]) == (16, 17),
            "disjoint branch profile failed")
    verify_collision_exclusion()
    return {"weighted_profile": profile, "weighted_seed": point, "weights": [str(w1), str(w2)],
            "quotient_point": list(map(str, P)), "quotient_double_integral_model_x": str(short_x),
            "signed_seed_profile": generic}


def quotient_non_torsion(z, seed, W):
    linear = 2*z, z-1/z, z+1/z
    lead = prod(linear)
    shifts = [lead/r for r in linear]
    scale = lcm(*(shift.denominator for shift in shifts))
    a, b, c = (shift*scale**2 for shift in shifts)
    x = scale**2*lead/(seed-z)
    y = scale**3*lead*W/(seed-z)**2
    require(y*y == (x+a)*(x+b)*(x+c), "generated elliptic point failed")
    coefficients = a+b+c, a*b+a*c+b*c, a*b*c
    point = x, y
    multiple = add_points(coefficients, point, point)
    for index in (2, 3):
        if multiple is not None:
            short_x = 9*multiple[0]+3*(a+b+c)
            if short_x.denominator > 1:
                return {"multiple": index, "integral_model_x": str(short_x)}
        multiple = add_points(coefficients, multiple, point)
    return None


def weighted_seeds(slope_height, parameter_height):
    rows, tested = [], 0
    for b in range(1, slope_height+1):
        for a in range(b+1, slope_height+1):
            if gcd(a, b) != 1 or a*a-a*b-b*b <= 0:
                continue
            z = Q(a, b)
            k = (z-1/z)/2
            seed = None
            for d in range(1, parameter_height+1):
                for c in range(a*d//b+1, parameter_height+1):
                    if gcd(c, d) != 1:
                        continue
                    tested += 1
                    product = ((c*b)**2-(a*d)**2)*((c*a)**2-(b*d)**2)
                    root = isqrt(product)
                    if root**2 == product:
                        seed = Q(c, d)
                        W = Q(root, a*b*d*d)
                        break
                if seed is not None:
                    break
            if seed is None:
                continue

            mu = (seed**2+2*k*seed-1)/2
            first = 1/(seed**2-z*z)
            second = first*z*z
            values = radicands(mu, k, first, second)
            lifts = specialize(equations(values), seed)
            w1, w2 = weights(mu, k, first, second)
            require(lifts["all_lift"] and min(w1, w2) > 0, "search lost the simultaneous square lift")
            verify_identity(values, w1, w2)
            rows.append({"ratio": str(z), "parameter": str(seed), "weights": [str(w1), str(w2)],
                         "mu": str(mu), "A": str(first), "B": str(second),
                         "coordinates": [e["root"] for e in lifts["equations"]],
                         "quotient_non_torsion_certificate": quotient_non_torsion(z, seed, W)})
    return {"slope_height": slope_height, "parameter_height": parameter_height, "pairs_tested": tested,
            "positive_weighted_seeds": rows}


def p_part(value, prime, modulus):
    if not value:
        raise ValueError("the local unit part is only defined for nonzero rationals")
    e = valuation(value.numerator, prime)-valuation(value.denominator, prime)
    unit = value/Q(prime)**e
    return e, unit.numerator*pow(unit.denominator, -1, modulus) % modulus


def locally_square(value, prime):
    if not value:
        return False
    e, residue = p_part(value, prime, 8 if prime == 2 else prime)
    return e % 2 == 0 and (residue == 1 if prime == 2 else pow(residue, (prime-1)//2, prime) == 1)


def seventh_unit_disks(z, mu, a):
    roots, mod = list(range(1, 7)), 7
    for _ in range(5):
        roots = [r + mod*((-(r**6-1)//mod)*pow(6*r**5, -1, 7) % 7) for r in roots]
        mod *= 7
    endpoints = z, -z, 1/z, -1/z
    b = a*z*z
    accepted = []
    for root in sorted(roots):
        distances = [Q(root)-end for end in endpoints]
        if any(not distance or p_part(distance, 7, 7)[0] >= 6 for distance in distances):
            accepted.append({"residue": root, "status": "unresolved_at_branch"})
            continue
        d0, d1, d2, d3 = distances
        if all(locally_square(g, 7) for g in (d2*d1/(2*mu), d0*d3/(2*mu), a*d0*d1, b*d2*d3)):
            accepted.append({"residue": root, "status": "all_square"})
    return accepted


def local_obstructions(z, mu, a):
    obstructions = []
    for prime, threshold in ((2, 6), (3, 5), (7, 6)):
        if p_part(z, prime, prime)[0] == 0:
            if prime == 7:
                if not seventh_unit_disks(z, mu, a):
                    obstructions.append({"prime": 7, "reason": "no_lift_on_six_unit_disks"})
                continue
            difference = z*z-1
            e, _ = p_part(difference, prime, prime)
            if e < threshold:
                obstructions.append({"prime": prime, "reason": "unit_ratio_difference", "valuation": e,
                                     "required_at_least": threshold})
        else:
            modulus = 8 if prime == 2 else prime
            e, residue = p_part(a, prime, modulus)
            if not locally_square(a, prime):
                obstructions.append({"prime": prime, "reason": "nonunit_ratio_requires_square_A", "valuation": e,
                                     "unit_residue": residue, "unit_modulus": modulus})
    return obstructions


def search_unweighted(families, height, replay):
    scales = [(Q(m, n), Q(m, n)**6) for n in range(1, height+1)
              for m in range(1, height+1) if gcd(m, n) == 1]
    rows = []
    base = {"ratio": "4", "mu": "1", "A": "1/17", "B": "16/17"}
    for family in [base, *families]:
        z, mu, a, b = (Q(family[key]) for key in ("ratio", "mu", "A", "B"))
        obstructions = local_obstructions(z, mu, a)
        row = {"ratio": str(z), "mu": str(mu), "A": str(a), "B": str(b), "global_local_obstructions": obstructions,
               "first_square": 0, "two_squares": 0, "counterexamples": [], "scale_pairs_tested": 0}
        if obstructions and not replay:
            rows.append(row)
            continue
        k = (z-1/z)/2
        eqs = equations(radicands(mu, k, a, b))
        c1, d1, c2, d2 = standard_coefficients(mu, k, a, b)
        minimum = (z-1/z)**2
        left = [(m, 1-c1*p, d1*p-3) for m, p in scales]
        right = [(n, c2*p, d2*p) for n, p in scales]
        first_square = two_squares = 0
        hits = []
        for m, coeff, const in left:
            for n, value, shift in right:
                den, num = coeff-value, const+shift
                if not den:
                    require(num != 0, "unweighted collision identity contradicted the exclusion")
                    continue
                q = num/den
                if q <= minimum:
                    continue
                low = power_root(q, 2)
                if low is None:
                    continue
                first_square += 1
                high = power_root(q+4, 2)
                if high is None:
                    continue
                two_squares += 1
                f = (high+low)/2
                point = specialize(eqs, f)
                if point["all_lift"]:
                    r, s, u, v = (Q(obj["root"]) for obj in point["equations"])
                    hits.append(certify_candidate((f, Q(1), m*r, m*s), (n*u, n*v)))
        row.update(first_square=first_square, two_squares=two_squares, counterexamples=hits, scale_pairs_tested=len(scales)**2)
        if hits and obstructions:
            raise ArithmeticError("exact candidate contradicts the recorded local obstruction")
        rows.append(row)
    return {"scale_height": height, "scales": len(scales), "scalings_per_family": len(scales)**2, "families": rows}


def search_target_parameter(height):
    z, mu, a = Q(34, 15), Q(1, 170), Q(1)
    values = radicands(mu, (z-1/z)/2, a, z*z)
    disks = seventh_unit_disks(z, mu, a)
    residues = [disk["residue"] for disk in disks]
    require(residues == [34968, 82681] and all(d["status"] == "all_square" for d in disks), "target disks changed")

    for prime, f in ((2, Q(1, 8)), (3, Q(1, 9))):
        squares = [Q(value.subs(t, f))/f**2 for value in values]
        require(all(locally_square(value, prime) for value in squares), "missing local square at the target")
        r, s, u, v = squares
        dominant, other = sorted((u, v), key=lambda value: p_part(value, prime, prime)[0])
        sixth = (1-f**-6-prime**60*(r**3+s**3))/(1+(other/dominant)**3)
        require(p_part(sixth-1, prime, prime)[0] >= 6, "target local sixth root failed its Hensel bound")
    correction = Poly(7**60*sum(g**3 for g in values), t, domain=QQ)
    require(all(p_part(Q(c), 7, 7)[0] >= 6 for c in correction.all_coeffs() if c), "target 7-adic derivative bound failed")

    candidates = right_squares = 0
    points = []
    modulus = 7**6
    for d in range(72, 15*height//34+1, 72):
        if d % 16 == 0 or d % 7 == 0:
            continue
        minimum = 34*d//15+1
        for residue in residues:
            start = minimum+(residue*d-minimum) % modulus
            for f in range(start, height+1, modulus):
                if gcd(f, d) != 1:
                    continue
                candidates += 1
                n, D = f*f, d*d
                u, v = 225*n-1156*D, 1156*n-225*D
                if isqrt(u)**2 != u or isqrt(v)**2 != v:
                    continue
                right_squares += 1
                r, s = 85*(n-D)+931*f*(d//6), 85*(n-D)-931*f*(d//6)
                if isqrt(r)**2 == r and isqrt(s)**2 == s:
                    points.append(str(Q(f, d)))
    return {"ratio": str(z), "height": height, "seventh_unit_residues": residues,
            "numerator_denominator_pairs": candidates, "with_two_right_squares": right_squares,
            "with_all_four_squares": points, "verified_local_completion_at": [2, 3, 7]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slope-height", type=int, default=20)
    parser.add_argument("--parameter-height", type=int, default=220)
    parser.add_argument("--scale-height", type=int, default=16)
    parser.add_argument("--target-height", type=int, default=0, help="search t for the distinguished 34/15 family")
    parser.add_argument("--replay-scale-search", action="store_true", help="also search bounded scales on locally excluded cases")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    if min(args.slope_height, args.parameter_height, args.scale_height) < 1 or args.target_height < 0:
        parser.error("height bounds must be positive")
    report = {"certificate": verify_example(), "search": weighted_seeds(args.slope_height, args.parameter_height)}
    seeds = report["search"]["positive_weighted_seeds"]
    report["unweighted"] = search_unweighted(seeds, args.scale_height, args.replay_scale_search)
    if args.target_height:
        report["target_parameter"] = search_target_parameter(args.target_height)
    if args.report:
        args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"weighted_genus": report["certificate"]["weighted_profile"]["genus_per_geometric_component"],
                      "signed_genus": report["certificate"]["signed_seed_profile"]["genus_per_geometric_component"],
                      "pairs_tested": report["search"]["pairs_tested"],
                      "positive_weighted_seeds": len(seeds),
                      "non_torsion_seeds": sum(row["quotient_non_torsion_certificate"] is not None for row in seeds),
                      "locally_excluded_normalizations": sum(bool(row["global_local_obstructions"])
                                                             for row in report["unweighted"]["families"]),
                      "scale_pairs_tested": sum(row["scale_pairs_tested"] for row in report["unweighted"]["families"]),
                      "unweighted_two_squares": sum(row["two_squares"] for row in report["unweighted"]["families"]),
                      "counterexamples": sum(len(row["counterexamples"]) for row in report["unweighted"]["families"]),
                      "target_parameter": report.get("target_parameter")}))


if __name__ == "__main__":
    main()
