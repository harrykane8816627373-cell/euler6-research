#!/usr/bin/env python3
"""Build and verify unweighted sixth-power covers of paired cubic charts."""

import argparse
import json
from dataclasses import dataclass
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

from sympy import Poly, QQ, integer_nthroot, symbols

from power_lift_cover import analyze, t as parameter
from search_conic_pencil import add_points, multiples
from search_elliptic_quadruples import certify_candidate


NAMES = ("a", "b", "c", "d", "e")


@dataclass(frozen=True)
class Chart:
    lead: tuple[tuple[int, int], ...]
    numerators: tuple[tuple[int, int], ...]
    denominator: tuple[int, int]

    def radicands(self, q):
        t = q**3
        den = self.denominator[0] + self.denominator[1]*t
        values = [(c + d*t)/den for c, d in self.numerators]
        return (values[0], *(q*v for v in values[1:]))

    def profile(self):
        den = Poly(self.denominator[0] + self.denominator[1]*parameter**3, parameter, domain=QQ)
        equations = []
        for i, (name, (c, d)) in enumerate(zip(NAMES, self.numerators)):
            numerator = (c + d*parameter**3) * (parameter if i else 1)
            equations.append((name, 2, Poly(numerator, parameter, domain=QQ), den))
        return analyze(equations)


def build_chart(roots):
    """Use (1,-1) and two pairs of positive squares on the split cubic."""
    if len(roots) != 4 or any(root <= 0 for root in roots):
        raise ValueError("supply four positive integers")
    labels = [root**2 for root in roots]
    pairs = list(zip(labels[::2], labels[1::2]))
    a = 4*sum(v**3 for v in labels)
    b = sum(3*(r-s)*((r+s)**2 + 3*(r-s)**2) for r, s in pairs)
    forms = [(72, b-3*a)]
    for r, s in pairs:
        forms.extend(((72*r, b*r-a*(r-2*s)), (72*s, b*s-a*(2*r-s))))
    return Chart(((0, a), (72, b)), tuple(forms), (72, b+3*a))


def verify_cubic_action():
    s, d, u, v = symbols("s d u v")
    new_s, new_d = u*s + 3*v*d, u*d - v*s
    gap = new_s**2 + 3*new_d**2 - (u**2 + 3*v**2)*(s**2 + 3*d**2)
    assert Poly(gap, s, d, u, v).is_zero


def verify_chart(chart):
    def linear(coefficients):
        c, d = coefficients
        return Poly(c + d*parameter, parameter, domain=QQ)

    a, *radicands = map(linear, chart.numerators)
    den = linear(chart.denominator)
    assert (a**3 + Poly(parameter, parameter)*sum(p**3 for p in radicands) - den**3).is_zero
    minors = []
    for i in range(1, 4):
        left = radicands[0] + radicands[i]
        right = sum(radicands[j] for j in range(1, 4) if j != i)
        minors.append(int(left.nth(1)*right.nth(0) - left.nth(0)*right.nth(1)))
    return minors


def valuation(integer, prime):
    order = 0
    while integer % prime == 0:
        integer //= prime
        order += 1
    return order, integer


def local_square(value, prime):
    if not value:
        return {"square_nonzero": False}
    num_order, num = valuation(value.numerator, prime)
    den_order, den = valuation(value.denominator, prime)
    order = num_order-den_order
    modulus = 8 if prime == 2 else prime
    unit = num*pow(den, -1, modulus) % modulus
    unit_square = unit == 1 if prime == 2 else pow(unit, (prime-1)//2, prime) == 1
    return {"valuation": order, "unit": unit, "square_nonzero": order % 2 == 0 and unit_square}


def local_witnesses(chart):
    local = {}
    for prime in (2, 3, 7):
        constants = [chart.denominator[0], *(c for c, _ in chart.numerators)]
        m = 1 + max(valuation(c, prime)[0] for c in constants)
        q = prime**(2*m)
        rows = [local_square(v, prime) for v in chart.radicands(Fraction(q))]
        assert all(row["square_nonzero"] for row in rows)
        local[str(prime)] = {"q": q, "square_tests": dict(zip(NAMES, rows))}
    assert all(v > 0 for v in chart.radicands(Fraction(1, 100)))
    return {"real_q": "1/100", "finite_examples": local}


def positive_root(value):
    if value <= 0:
        return None
    a, b = isqrt(value.numerator), isqrt(value.denominator)
    return Fraction(a, b) if (a*a, b*b) == (value.numerator, value.denominator) else None


def height_search(chart, height):
    """Search all reduced positive q of height <= height in the positive chart."""
    limit = min(Fraction(-c, d) for c, d in chart.numerators if d < 0)
    assert chart.denominator[1] > 0 and 0 < limit < 1
    count = 0
    prefix_counts = [0]*len(NAMES)
    solutions = []
    for d in range(1, height+1):
        d3 = d**3
        num_bound = integer_nthroot((limit.numerator*d3-1)//limit.denominator, 3)[0]
        for n in range(1, num_bound+1):
            if gcd(n, d) != 1:
                continue
            count += 1
            n3 = n**3
            den = chart.denominator[0]*d3 + chart.denominator[1]*n3
            roots = []
            for i, (c, a) in enumerate(chart.numerators):
                value = Fraction(c*d3 + a*n3, den)
                if i:
                    value *= Fraction(n, d)
                root = positive_root(value)
                if root is None:
                    break
                prefix_counts[i] += 1
                roots.append(root)
            if len(roots) == len(NAMES):
                solutions.append(certify_candidate((Fraction(1), *roots[:3]), roots[3:]))
    return {"height": height, "positive_t_upper_bound": str(limit), "positive_parameters": count,
            "exact_square_prefix_counts": dict(zip(NAMES, prefix_counts)), "primitive_solutions": solutions}


def generic_elliptic_seed(chart):
    t = parameter
    db = chart.denominator[0] + chart.denominator[1]*t
    bx = chart.lead[1][0] + chart.lead[1][1]*t
    fa, fc, fd = [v[0]+v[1]*t for v in (chart.numerators[i] for i in (0, 2, 3))]
    # X=B/D, Y=a*c*d/(6*q); the scaling to the integral model is (20X, 180Y).
    assert Poly(180**2*fa*fc*fd/36 - (20*bx-10*db)*(20*bx+115*db)*(20*bx+4*db), t).is_zero
    model = (109, -730, -4600)
    point = Fraction(20), Fraction(180)
    assert point[1]**2 == (point[0]-10)*(point[0]+115)*(point[0]+4)
    double = add_points(model, point, point)
    short_x = 9*double[0] + 3*model[0]
    assert short_x.denominator > 1
    x4, _ = add_points(model, double, double)
    t4 = 72*(1-x4/20)/(42000*x4/20+16680)
    assert 0 < t4 < Fraction(3, 3140)
    cube = all(integer_nthroot(v, 3)[1] for v in (t4.numerator, t4.denominator))
    assert not cube
    return {"point": list(map(str, point)), "twice_x_on_short_integral_model": str(short_x),
            "four_times_t": str(t4), "four_times_is_rational_cube": cube}


def mordell_search(chart, count):
    model = (0, 0, 4792203)
    point = Fraction(1117), Fraction(37396)
    assert point[1]**2 == point[0]**3+model[-1]
    assert add_points(model, point, point)[0].denominator > 1
    first_joint = None
    positive = 0
    solutions = []
    for n, (x, y) in multiples(model, point, count):
        if not x or not y:
            continue
        q = 9/x
        vals = chart.radicands(q)
        b = abs(15*x/y)
        assert vals[1] == vals[4] == b*b
        if not all(v > 0 for v in vals):
            continue
        positive += 1
        remaining = [vals[i] for i in (0, 2, 3)]
        rows = {str(p): [local_square(v, p) for v in remaining] for p in (2, 3, 7)}
        if not all(row["square_nonzero"] for triple in rows.values() for row in triple):
            continue
        if first_joint is None:
            first_joint = {"multiple": n, "q_height_bits": max(q.numerator.bit_length(), q.denominator.bit_length()),
                           "remaining_coordinates": ["a", "c", "d"], "square_tests": rows,
                           "additional_prime_11": [local_square(v, 11) for v in remaining]}
        a, c, d = map(positive_root, remaining)
        if all(v is not None for v in (a, c, d)):
            solutions.append(certify_candidate((Fraction(1), a, b, c), (d, b)))
    return {"curve_constant": model[-1], "point": list(map(str, point)),
            "twice_x": str(add_points(model, point, point)[0]),
            "seed_q": str(9/point[0]), "seed_b_and_e": str(15*point[0]/point[1]),
            "multiples_through": count, "positive_multiples": positive,
            "first_joint_2_3_7_and_real": first_joint, "primitive_solutions": solutions}


def collision_ratio_quotients(chart):
    t, h = symbols("t h")

    def linear(coefs):
        return coefs[0] + coefs[1]*t

    a, b, c, d, _ = [linear(coefs) for coefs in chart.numerators]
    den = linear(chart.denominator)
    polys = ((a, den), (c, b), (d, b))
    profile = analyze([(name, 2, Poly(num, t, domain=QQ), Poly(div, t, domain=QQ))
                       for name, (num, div) in zip(("a", "c_over_b", "d_over_b"), polys)])
    assert (profile["geometric_degree"], profile["genus_per_geometric_component"]) == (8, 3)
    t_of_h = (72/h-72)/chart.denominator[1]
    a_h = (a/den).subs(t, t_of_h).cancel()
    c_h = (h*c/b).subs(t, t_of_h).cancel()
    d_h = (h*d/b).subs(t, t_of_h).cancel()
    results = {}
    for name, equation, scale, y0, n in (
        ("a_c_over_b", h*a_h*c_h, 205, Fraction(3, 5), 3),
        ("a_d_over_b", h*a_h*d_h, 205, Fraction(4, 5), 2),
        ("a_c_d_over_b_squared", a_h*c_h*d_h, 42025, Fraction(12, 25), 2),
    ):
        lead, c2, c1, c0 = map(Fraction, Poly(scale**2*equation, h).all_coeffs())
        model = c2, lead*c1, lead**2*c0
        point = lead, lead*scale*y0
        assert all(x.denominator == 1 for x in (*model, *point))
        images = dict(multiples(model, point, n))
        assert n in images
        short_x = 9*images[n][0] + 3*c2
        assert short_x.denominator > 1
        results[name] = {"model": list(map(str, model)), "point": list(map(str, point)),
                         "multiple": n, "short_x_denominator": short_x.denominator}
    return {"cover": profile, "elliptic_factors": results}


def interpolate_inputs(target, labels):
    """Return chart inputs matching square leading terms and a positive cubic seed."""
    if len(target) != 6 or target[1] >= 0 or any(target[i] <= 0 for i in (0, 2, 3, 4, 5)):
        raise ValueError("supply a cubic point in (a, -f, b, c, d, e) order with signed cube bases")
    if sum(r**3 for r in target) != 0 or len(labels) != 4 or any(not positive_root(Fraction(v)) for v in labels):
        raise ValueError("supply a point on the cubic and four positive square leading terms")
    target_pairs = list(zip(target[::2], target[1::2]))
    s0, d0 = target[0]+target[1], target[0]-target[1]
    u, v = 3*d0, -s0
    scale = Fraction(2, u*d0-v*s0)
    inputs = []
    for r, s in target_pairs:
        total, difference = r+s, r-s
        new_total, new_difference = u*total+3*v*difference, u*difference-v*total
        inputs.extend((scale*(new_total+new_difference)/2, scale*(new_total-new_difference)/2))
    assert inputs[:2] == [1, -1]

    q = parameter
    functions = [label*q+(entry-label)*q**2 for label, entry in zip(labels, inputs[2:])]
    return inputs, functions


def interpolated_chart():
    target = (225, -961, 636, 807, 196, 441)
    labels = (1, 4, 9, 16)
    inputs, functions = interpolate_inputs(target, labels)
    q = parameter
    pairs = [(1, -1), *zip(functions[::2], functions[1::2])]
    sums_diffs = [(r+s, r-s) for r, s in pairs]
    a = sum(s*(s*s+3*d*d) for s, d in sums_diffs)
    b = sum(3*d*(s*s+3*d*d) for s, d in sums_diffs)
    den = Poly(b+3*a, q, domain=QQ)
    a_num = Poly(b-3*a, q, domain=QQ)
    nums = [a_num]
    for r, s in pairs[1:]:
        nums.extend(Poly(b*k-a*j, q, domain=QQ) for k, j in ((r, r-2*s), (s, 2*r-s)))
    assert (sum(num**3 for num in nums) - den**3).is_zero
    assert den.eval(0) == a_num.eval(0) == 72
    assert [num.nth(0) for num in nums[1:]] == [0]*4
    assert [num.nth(1)/den.eval(0) for num in nums[1:]] == list(labels)

    sum_minors = []
    for i in range(2, 5):
        left = nums[1]+nums[i]
        right = sum(nums[j] for j in range(2, 5) if j != i)
        # The first two terms already distinguish all three pairings.
        sum_minors.append(left.nth(1)*right.nth(2)-left.nth(2)*right.nth(1))
    assert all(sum_minors)
    profile = analyze([(name, 2, num, den) for name, num in zip(NAMES, nums)])
    assert (profile["geometric_degree"], profile["genus_per_geometric_component"]) == (32, 297)
    assert not profile["constant_obstruction"]

    values = [Fraction(num.eval(1)/den.eval(1)) for num in nums]
    assert values == [Fraction(target[i], 961) for i in (0, 2, 3, 4, 5)]
    roots = [positive_root(value) for value in values]
    assert roots == [Fraction(15, 31), None, None, Fraction(14, 31), Fraction(21, 31)]
    return {"input_pair_at_q_one": list(map(str, inputs)), "boundary_leading_coefficients": labels,
            "pair_sum_minors": list(map(str, sum_minors)), "cover": profile,
            "global_partial_seed": {"q": 1, "radicands": dict(zip(NAMES, map(str, values))),
                                    "rational_square_roots": {n: str(r) for n, r in zip(NAMES, roots) if r},
                                    "remaining_at_2": {n: local_square(values[i], 2)
                                                       for i, n in ((1, "b"), (2, "c"))}}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=4000, help="positive parameter height for both samples")
    parser.add_argument("--multiples", type=int, default=60, help="multiples of the certified Mordell point")
    parser.add_argument("--json", type=Path, help="write the detailed certificate")
    args = parser.parse_args()
    if args.height < 1 or args.multiples < 1:
        parser.error("bounds must be positive")
    verify_cubic_action()
    report = {}
    for name, roots, expected in (("distinct", (1, 2, 3, 4), (32, 129)),
                                  ("collision", (5, 3, 4, 5), (16, 41))):
        chart = build_chart(roots)
        minors = verify_chart(chart)
        profile = chart.profile()
        assert (profile["geometric_degree"], profile["genus_per_geometric_component"]) == expected
        assert not profile["constant_obstruction"]
        assert minors[0] and minors[1] and (bool(minors[2]) == (name == "distinct"))
        report[name] = {"boundary_roots": roots, "numerators": chart.numerators, "denominator": chart.denominator,
                        "pair_sum_minors": minors, "cover": profile, "local": local_witnesses(chart),
                        "height_search": height_search(chart, args.height)}
        if name == "distinct":
            report[name]["elliptic_quotient"] = generic_elliptic_seed(chart)
        else:
            b, c, d, e = chart.numerators[1:]
            assert b == e and c[0]+d[0] == b[0] and c[1]+d[1] == b[1]
            report[name]["mordell_quotient"] = mordell_search(chart, args.multiples)
            report[name]["ratio_quotient"] = collision_ratio_quotients(chart)
    report["interpolated"] = interpolated_chart()
    if args.json:
        args.json.parent.mkdir(parents=True, exist_ok=True)
        args.json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({name: {"genus": row["cover"]["genus_per_geometric_component"],
                             **({"height_search": row["height_search"]} if "height_search" in row else {})}
                      for name, row in report.items()}, indent=2))


if __name__ == "__main__":
    main()
