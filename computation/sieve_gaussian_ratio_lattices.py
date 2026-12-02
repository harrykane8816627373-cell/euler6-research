#!/usr/bin/env python3
"""Bound the height of rational two-term lifts without expanding elliptic multiples."""

import argparse
import json
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import primerange

from search_gaussian_multisection import exact_multiple, witness_seed
from verify_gaussian_multisection_modular import residual_status
from verify_gaussian_split_denominators import sixth_sums, verify_orbit


WITNESSES = (71442, 150822, 219618, 237258, 256662, 298998)
SPLIT_GAPS = (13, 37, 61, 73, 109)


def roots_prime_power(p):
    roots = [a for a in range(1, p) if (a**6 + 1) % p == 0]
    if len(roots) != 6:
        raise ArithmeticError("expected six simple roots of -1")
    modulus = p
    for _ in range(5):
        roots = [r - modulus * (((r**6 + 1)//modulus) * pow(6*r**5, -1, p) % p) for r in roots]
        modulus *= p
        roots = [r % modulus for r in roots]
    if any((r**6 + 1) % modulus for r in roots):
        raise ArithmeticError("failed to lift a root of -1")
    return modulus, roots


def crt_roots(primes):
    modulus, roots = 1, [0]
    for p in primes:
        q, more = roots_prime_power(p)
        inverse = pow(modulus, -1, q)
        roots = [r + modulus*((a-r)*inverse % q) for r in roots for a in more]
        modulus *= q
    return modulus, roots


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1]


def determinant(a, b):
    return a[0]*b[1] - a[1]*b[0]


def reduce_basis(modulus, root):
    a, b = gauss_reduce((modulus, 0), (root, 1))
    if any((x - root*y) % modulus for x, y in (a, b)):
        raise ArithmeticError("basis does not certify the expected congruence lattice")
    return a, b


def gauss_reduce(a, b):
    modulus = abs(determinant(a, b))
    if modulus == 0:
        raise ValueError("Gauss reduction requires a rank-two basis")
    while True:
        if dot(a, a) > dot(b, b):
            a, b = b, a
        num, den = dot(a, b), dot(a, a)
        nearest = (2*abs(num) + den - 1)//(2*den)
        if not nearest:
            break
        shift = nearest if num > 0 else -nearest
        b = (b[0] - shift*a[0], b[1] - shift*a[1])
    if determinant(a, b) < 0:
        b = (-b[0], -b[1])
    if determinant(a, b) != modulus:
        raise ArithmeticError("Gauss reduction changed the lattice determinant")
    if dot(a, a) > dot(b, b) or 2*abs(dot(a, b)) > dot(a, a):
        raise ArithmeticError("basis is not Gauss reduced")
    return a, b


def ceil_div(a, b):
    return -((-a)//b)


def interval(offset, step, height):
    if step > 0:
        return ceil_div(1-offset, step), (height-offset)//step
    return ceil_div(offset-height, -step), (offset-1)//(-step)


def lattice_pairs(a, b, height, *, primitive=True):
    """Enumerate positive x > y in [1, height]^2 using a reduced basis."""
    modulus = determinant(a, b)
    m_low = ceil_div(height*(min(0, b[1]) + min(0, -b[0])), modulus)
    m_high = height*(max(0, b[1]) + max(0, -b[0]))//modulus
    for m in range(m_low, m_high+1):
        x0, y0 = m*a[0], m*a[1]
        bounds = []
        for base, step, top in ((x0, b[0], height), (y0, b[1], height), (x0-y0, b[0]-b[1], height-1)):
            if step:
                bounds.append(interval(base, step, top))
            elif not 1 <= base <= top:
                break
        else:
            lo, hi = max(lo for lo, _ in bounds), min(hi for _, hi in bounds)
            for n in range(lo, hi+1):
                x, y = x0+n*b[0], y0+n*b[1]
                if not primitive or gcd(x, y) == 1:
                    yield x, y


def unit_class(unit, p):
    if p == 2:
        return unit % 8
    if p == 3:
        return unit % 9
    return pow(unit, (p-1)//gcd(p-1, 6), p)


def split_unit(value, p):
    exponent = 0
    while value % p == 0:
        value //= p
        exponent += 1
    return exponent, value


def integer_signature(value, p):
    exponent, unit = split_unit(value, p)
    return exponent % 6, unit_class(unit, p)


def controls():
    for p in (13, 37):
        for root in range(1, p):
            if (root**6 + 1) % p:
                continue
            basis = reduce_basis(p, root)
            expected = {(a, b) for a in range(1, 25) for b in range(1, a)
                        if gcd(a, b) == 1 and (a-root*b) % p == 0}
            actual = set(lattice_pairs(*basis, 24))
            if actual != expected:
                raise ArithmeticError("lattice enumeration disagreed with exhaustive control")
    sample = 44**6 + 117**6
    if any(integer_signature(sample, p) != integer_signature(sample*5**6, p) for p in (2, 3, 5, 7, 13, 109)):
        raise ArithmeticError("sixth-power class scaling control failed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=10**12)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    if args.height < 1:
        parser.error("height must be positive")
    controls()
    curve, point = witness_seed()
    verify_orbit(curve, point, 13, [None], [4])
    verify_orbit(curve, point, 109, [(73, 21), (73, 88), None], [96, 96, 52])
    base = exact_multiple(curve, point, 18)
    primes = tuple(dict.fromkeys((7, 2, 3, 13, 109, 19, 31, 37, 43, 73, 61, 67, 79, 139, 223,
                                 *map(int, primerange(5, 400)))))
    signatures, groups, rows = {}, {}, {}
    for n in WITNESSES:
        mod_units = {}
        for p in primes:
            result = residual_status(curve, base, n//18, (p, p**8, None), 128)
            if result is not None:
                exponent, residue, _ = result
                mod_units[p] = exponent, residue//p**exponent
        forced = tuple(p for p in SPLIT_GAPS if p in mod_units and mod_units[p][0] == 0
                       and mod_units[p][1] % p not in sixth_sums(p))
        if not {13, 109} <= set(forced):
            raise ArithmeticError("expected two cancellation primes for every witness")
        groups.setdefault(forced, []).append(n)
        signatures[n] = {p: (e, unit_class(unit, p)) for p, (e, unit) in mod_units.items()}
        rows[n] = {"n": n, "forced_primes": forced, "forced_unit_residues": {p: mod_units[p][1] % p for p in forced},
                   "checked_primes": list(mod_units), "modular_survivors": []}

    lattice_reports = []
    for forced, witnesses in groups.items():
        modulus, roots = crt_roots(forced)
        if modulus != prod(forced)**6 or len(set(roots)) != 6**len(forced):
            raise ArithmeticError("CRT root count mismatch")
        bases = [reduce_basis(modulus, root) for root in roots]
        lower = min(dot(a, a) for a, _ in bases)
        minimum_height = isqrt((lower-1)//2) + 1
        checked = 0
        for a, b in bases:
            if dot(a, a) > 2*args.height**2:
                continue
            for x, y in lattice_pairs(a, b, args.height):
                checked += 1
                value = x**6 + y**6
                possible = witnesses
                for p in primes:
                    readout = integer_signature(value, p)
                    possible = [n for n in possible if p not in signatures[n] or signatures[n][p] == readout]
                    if not possible:
                        break
                for n in possible:
                    rows[n]["modular_survivors"].append([x, y])
        lattice_reports.append({"forced_primes": forced, "modulus": str(modulus), "lattices": len(roots),
                                "minimum_squared_euclidean_norm": str(lower),
                                "necessary_minimum_height": minimum_height, "tested_pairs": checked})

    report = {"height": args.height, "lattice_groups": lattice_reports, "witnesses": list(rows.values())}
    if args.report:
        args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"height": args.height, "lattice_groups": lattice_reports,
                      "survivors": {n: len(row["modular_survivors"]) for n, row in rows.items()}}))


if __name__ == "__main__":
    main()
