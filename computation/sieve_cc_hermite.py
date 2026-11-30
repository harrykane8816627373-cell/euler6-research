#!/usr/bin/env python3
"""Exact Hermite interpolation for rational degree-six C/C templates."""

import argparse
import json
from collections import Counter
from itertools import combinations
from math import gcd
from pathlib import Path

from sympy import Matrix, Poly, QQ, symbols


s, u = symbols("s u")
DEGREE = 12


def poly(expression):
    return Poly(expression, s, domain=QQ)


def coefficients(f, degree):
    return [f.nth(i) for i in range(degree)]


def endpoint(k, element):
    """Compute the minimal polynomial of h(alpha) and recover alpha in its power basis."""
    field = poly(s**6 + k)
    powers = [poly(1)]
    for _ in range(6):
        powers.append((powers[-1] * element).rem(field))
    basis = Matrix.hstack(*(Matrix(coefficients(p, 6)) for p in powers[:6]))
    if basis.det() == 0:
        return None
    relations = basis.inv() * Matrix.hstack(Matrix(coefficients(-powers[6], 6)), Matrix([0, 1, 0, 0, 0, 0]))
    minimal = Poly.from_list([1, *reversed(relations[:, 0])], s, domain=QQ)
    root = Poly.from_list(list(reversed(relations[:, 1])), s, domain=QQ)
    error = root**6 + poly(k)
    if not error.rem(minimal).is_zero:
        raise ArithmeticError("root certificate failed modulo the minimal polynomial")
    modulus = minimal**2
    lift = (root - error * (6 * root**5).invert(minimal)).rem(modulus)
    if not (lift**6 + poly(k)).rem(modulus).is_zero:
        raise ArithmeticError("Hermite root did not lift")
    return minimal, modulus, lift


def hermite_block(endpoint_data, sign):
    _, modulus, lift = endpoint_data
    left = [poly(s**i).rem(modulus) for i in range(DEGREE + 1)]
    right = [(-sign * lift * term).rem(modulus) for term in left]
    return Matrix.hstack(*(Matrix(coefficients(f, DEGREE)) for f in left + right))


def interpolants(left, right, sign):
    matrix = hermite_block(left, 1).col_join(hermite_block(right, sign))
    basis = matrix.nullspace()
    pairs = [(Poly.from_list(list(reversed(v[:DEGREE + 1])), s, domain=QQ),
              Poly.from_list(list(reversed(v[DEGREE + 1:])), s, domain=QQ)) for v in basis]
    return pairs


def pencil_test(basis, k, p, q):
    """Test membership in the span of P^10Q^2, P^6Q^6 and P^2Q^10."""
    if len(basis) != 2:
        return {"status": "excluded_kernel_dimension", "dimension": len(basis)}

    def evaluation(value):
        a = Poly.from_list([A.eval(value) for A, _ in reversed(basis)], u, domain=QQ)
        b = Poly.from_list([B.eval(value) for _, B in reversed(basis)], u, domain=QQ)
        pv, qv = p.eval(value), q.eval(value)
        if pv == 0 or qv == 0:
            raise ArithmeticError("irreducible sextic endpoint has a rational zero")
        return (pv/qv)**4, (a**6 + k * b**6).mul_ground(1/(pv**2 * qv**10))

    samples = {}
    delayed = []
    evaluated = []
    common = Poly(0, u, domain=QQ)
    at_infinity = True
    # The norm and each member of the target span have degree at most 72.
    for value in range(73):
        w, norm = evaluation(value)
        evaluated.append(value)
        delayed.append((w, norm))
        if len(samples) < 3:
            samples.setdefault(w, norm)
            if len(samples) < 3:
                continue
        for w, norm in delayed:
            expected = Poly(0, u, domain=QQ)
            for node, node_norm in samples.items():
                weight = 1
                for other in samples:
                    if other != node:
                        weight *= (w-other)/(node-other)
                expected += node_norm.mul_ground(weight)
            condition = norm - expected
            common = common.gcd(condition)
            at_infinity = at_infinity and condition.nth(6) == 0
        delayed.clear()
        if common.degree() == 0 and not at_infinity:
            return {"status": "excluded_hermite_pencil", "evaluations": evaluated, "gcd_degree": 0}
    if len(samples) != 3:
        raise ArithmeticError("fewer than three distinct values of (P/Q)^4")
    if common.is_zero:
        return {"status": "all_norm_directions", "evaluations": evaluated}
    roots = sorted(common.ground_roots())
    status = "norm_span_directions" if roots or at_infinity else "excluded_rational_directions"
    return {"status": status, "evaluations": evaluated, "gcd_degree": int(common.degree()),
            "finite_directions": list(map(str, roots)), "infinity_survives": at_infinity}


def controls(k):
    a, b = endpoint(k, poly(s)), endpoint(k, poly(s + s**2))
    if a is None or b is None or a[0] == b[0] or a[0].gcd(b[0]).degree() != 0:
        raise ArithmeticError("nonlinear primitive element control failed")
    control = (a[0] * b[0], poly(0)) # Its sixth power is the middle term of the target span.
    other = (poly(1), poly(s**3 - 5))
    finite = pencil_test([control, other], k, a[0], b[0])
    infinity = pencil_test([other, control], k, a[0], b[0])
    if "0" not in finite.get("finite_directions", []) or not infinity.get("infinity_survives"):
        raise ArithmeticError("norm-span test lost a control in one of the pencil charts")
    for sign in (1, -1):
        space = interpolants(a, b, sign)
        for numerator, denominator in space:
            if not (numerator - a[2] * denominator).rem(a[1]).is_zero or not (
                    numerator - sign * b[2] * denominator).rem(b[1]).is_zero:
                raise ArithmeticError("linear kernel fails the endpoint congruences")


def run(i, j, radius):
    d = i**6 + j**6
    k = 2 * d**2 + 24 * (i * j)**6
    controls(k)
    box = range(-radius, radius + 1)
    elements = [poly(s)] + [poly(s + a*s**2 + b*s**3) for a in box for b in box
                            if a or b]
    endpoints = []
    for element in elements:
        data = endpoint(k, element)
        if data is not None and all(data[0] != old[0] for _, old in endpoints):
            endpoints.append((element, data))

    rows = []
    for (left_element, left), (right_element, right) in combinations(endpoints, 2):
        p, q = left[0], right[0]
        if p.gcd(q).degree() != 0:
            raise ArithmeticError("distinct irreducible endpoints should be coprime")
        for sign in (1, -1):
            basis = interpolants(left, right, sign)
            result = pencil_test(basis, k, p, q)
            rows.append({"left_element": str(left_element.as_expr()),
                         "right_element": str(right_element.as_expr()), "relative_sign": sign, **result})
    counts = dict(Counter(row["status"] for row in rows))
    return {"ratio": [i, j], "K": k, "coefficient_radius": radius, "distinct_primitive_endpoints": len(endpoints),
            "endpoint_pairs_with_signs": len(rows), "scales": "all nonzero rational scales",
            "counts": counts, "rows": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ratio", type=int, nargs=2, default=(2, 1), metavar=("I", "J"))
    parser.add_argument("--radius", type=int, default=1)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    i, j = args.ratio
    if not (i > j > 0 and gcd(i, j) == 1):
        parser.error("I and J must satisfy I > J > 0 and gcd(I, J) = 1")
    if args.radius < 1:
        parser.error("the coefficient radius must be positive")
    report = run(i, j, args.radius)
    if args.report:
        args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({key: value for key, value in report.items() if key != "rows"}))


if __name__ == "__main__":
    main()
