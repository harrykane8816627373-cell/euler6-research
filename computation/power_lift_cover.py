#!/usr/bin/env python3
"""Exact power-root and genus certificates for rational functions in one variable."""

import argparse
import json
from fractions import Fraction
from math import prod
from pathlib import Path

from sympy import Poly, QQ, integer_nthroot, symbols


t = symbols("t")


def power_root(value, power):
    if value < 0 and power % 2 == 0:
        return None
    num, num_exact = integer_nthroot(abs(value.numerator), power)
    den, den_exact = integer_nthroot(value.denominator, power)
    if num_exact and den_exact:
        return Fraction(-num if value < 0 else num, den)
    return None


def factor_ratio(numerator, denominator):
    constant = Fraction(1)
    orders = {}
    for polynomial, sign in ((numerator, 1), (denominator, -1)):
        if polynomial.is_zero:
            raise ValueError("all rational functions must be nonzero")
        content, factors = polynomial.factor_list()
        constant *= Fraction(content)**sign
        for factor, multiplicity in factors:
            exponent = sign*multiplicity
            constant *= Fraction(factor.LC())**exponent
            monic = factor.monic()
            orders[monic] = orders.get(monic, 0) + exponent
    return constant, {factor: exponent for factor, exponent in orders.items() if exponent}


def coefficients(polynomial):
    return [str(polynomial.nth(i)) for i in range(polynomial.degree()+1)]


def reduce_rows(rows, columns, prime):
    matrix = [[n % prime for n in row] for row in rows]
    pivots = []
    for j in range(columns):
        i = len(pivots)
        pivot = next((k for k in range(i, len(matrix)) if matrix[k][j]), None)
        if pivot is None:
            continue
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        inverse = pow(matrix[i][j], -1, prime)
        matrix[i] = [entry*inverse % prime for entry in matrix[i]]
        for k, row in enumerate(matrix):
            if k != i and row[j]:
                matrix[k] = [(a-row[j]*b) % prime for a, b in zip(row, matrix[i])]
        pivots.append(j)
    kernel = []
    for free in range(columns):
        if free not in pivots:
            relation = [0]*columns
            relation[free] = 1
            for i, pivot in enumerate(pivots):
                relation[pivot] = -matrix[i][free] % prime
            kernel.append(relation)
    return len(pivots), kernel


def analyze(equations):
    names = [name for name, _, _, _ in equations]
    if not names or any(not isinstance(name, str) or not name for name in names) or len(set(names)) != len(names):
        raise ValueError("supply a nonempty list of equations with distinct names")
    if any(power not in (2, 3, 6) for _, power, _, _ in equations):
        raise ValueError("power must be 2, 3 or 6")
    factored = [(name, power, *factor_ratio(num, den)) for name, power, num, den in equations]
    support = sorted({factor for _, _, _, orders in factored for factor in orders},
                     key=lambda factor: (factor.degree(), coefficients(factor)))
    place_orders = [[orders.get(factor, 0) for _, _, _, orders in factored] for factor in support]
    infinity = [-sum(factor.degree()*e for factor, e in orders.items()) for _, _, _, orders in factored]
    all_orders = place_orders + [infinity]
    ranks, relations, degrees = {}, [], [1]*len(all_orders)
    for prime in (2, 3):
        cols = [j for j, (_, power, _, _) in enumerate(factored) if power % prime == 0]
        reduced = [[row[j] % prime for j in cols] for row in all_orders]
        rank, kernel = reduce_rows(reduced, len(cols), prime)
        ranks[str(prime)] = rank
        degrees = [e*prime if any(row) else e for row, e in zip(reduced, degrees)]
        for relation in kernel:
            constant = prod((factored[j][2]**e for j, e in zip(cols, relation)), start=Fraction(1))
            relations.append({"power": prime, "relation": {factored[j][0]: e for j, e in zip(cols, relation) if e},
                              "constant": str(constant), "is_rational_power": power_root(constant, prime) is not None})
    degree = 2**ranks["2"] * 3**ranks["3"]
    places = [{"factor": coefficients(factor), "degree": int(factor.degree()), "inertia": e}
              for factor, e in zip(support, degrees) if e > 1]
    if degrees[-1] > 1:
        places.append({"place": "infinity", "degree": 1, "inertia": degrees[-1]})
    twice_genus = 2 - 2*degree + sum(p["degree"]*(degree-degree//p["inertia"]) for p in places)
    if twice_genus < 0 or twice_genus % 2:
        raise ArithmeticError("invalid Riemann–Hurwitz certificate")

    direct = {}
    for name, power, constant, orders in factored:
        root = power_root(constant, power)
        if root is not None and all(exponent % power == 0 for exponent in orders.values()):
            direct[name] = {"constant": str(root), "factors": [
                {"factor": coefficients(f), "exponent": orders[f]//power} for f in support if f in orders]}
    return {"geometric_degree": degree, "genus_per_geometric_component": twice_genus//2,
            "ranks": ranks, "branches": places, "constant_relations": relations,
            "constant_obstruction": any(not r["is_rational_power"] for r in relations), "roots_over_Q_t": direct}


def specialize(equations, value):
    rows = []
    for name, power, numerator, denominator in equations:
        num, den = Fraction(numerator.eval(value)), Fraction(denominator.eval(value))
        if num == den == 0:
            common = numerator.gcd(denominator)
            num = Fraction(numerator.exquo(common).eval(value))
            den = Fraction(denominator.exquo(common).eval(value))
        if not num or not den:
            rows.append({"name": name, "status": "zero_or_pole"})
            continue
        g = num/den
        root = power_root(g, power)
        rows.append({"name": name, "value": str(g), "root": str(root) if root is not None else None})
    return {"t": str(value), "all_lift": all(row.get("root") is not None for row in rows), "equations": rows}


def read_polynomial(raw):
    if not isinstance(raw, list) or not raw or any(type(v) not in (int, str) for v in raw):
        raise ValueError("supply coefficients constant-first as integers or rational strings")
    return Poly.from_list([Fraction(v) for v in reversed(raw)], t, domain=QQ)


def read_equations(rows):
    return [(row["name"], row["power"], read_polynomial(row["numerator"]),
             read_polynomial(row.get("denominator", [1]))) for row in rows]


def selftest():
    def equation(label, n, expr, den=1):
        return label, n, Poly(expr, t, domain=QQ), Poly(den, t, domain=QQ)

    direct = analyze([equation("z", 6, (t+2)**6, (t-1)**6)])
    if direct["geometric_degree"] != 1 or "z" not in direct["roots_over_Q_t"]:
        raise ArithmeticError("exact rational-function sixth root control failed")
    conic = [equation("z", 2, t**2+1)]
    if analyze(conic)["genus_per_geometric_component"] != 0 or not specialize(conic, Fraction(3, 4))["all_lift"]:
        raise ArithmeticError("Pythagorean conic control failed")
    removable = [equation("z", 2, (t-1)*(t+2)**2, t-1)]
    if specialize(removable, Fraction(1))["equations"][0].get("root") != "3":
        raise ArithmeticError("removable denominator control failed")
    mixed = analyze([equation("z", 6, t*(t-1))])
    if mixed["geometric_degree"] != 6 or mixed["genus_per_geometric_component"] != 2:
        raise ArithmeticError("mixed square and cube control failed")
    twisted = analyze([equation("z", 2, t), equation("w", 2, 2*t)])
    if not twisted["constant_obstruction"] or twisted["genus_per_geometric_component"] != 0:
        raise ArithmeticError("geometrically split arithmetic obstruction control failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?")
    parser.add_argument("--report", type=Path)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
    if args.input is None:
        if args.selftest:
            print("All power-lift controls passed.")
            return
        parser.error("a JSON input or --selftest is required")
    source = json.loads(args.input.read_text(encoding="utf-8-sig"))
    rows = []
    for case in source:
        equations = read_equations(case["equations"])
        rows.append({"name": case["name"], **analyze(equations), "specializations": [
            specialize(equations, Fraction(value)) for value in case.get("specialize", [])]})
    report = json.dumps(rows, indent=2, ensure_ascii=False) + "\n"
    if args.report:
        args.report.write_text(report, encoding="utf-8")
    else:
        print(report, end="")


if __name__ == "__main__":
    main()
