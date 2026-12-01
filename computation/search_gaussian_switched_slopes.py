#!/usr/bin/env python3
"""Construct and certify Gaussian multisections with a variable slope."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt, prod
from pathlib import Path

from sympy import factorint, primerange

from kq_local_points import Ball, InsufficientPrecision, rational_multiple
from search_conic_pencil import square_root
from search_gaussian_multisection import (
    CRITICAL_TABLES, TABLES, Curve, exact_multiple, fixed_controls,
    rational_reduction, witness_seed,
)
from sieve_gaussian_ratio_lattices import (
    SPLIT_GAPS, controls as lattice_controls, dot, integer_signature, lattice_pairs,
    reduce_basis, roots_prime_power, unit_class,
)
from verify_gaussian_multisection_modular import residue_w


PRECISIONS = (32, 64, 128, 256, 512)
WITNESSES = ((882, 35), (9702, 13), (11466, 7), (18522, 19), (18522, 37))


class LocalObstruction(ArithmeticError):
    """A certified obstruction to the two-term lift."""


def compact_pair(x, z):
    """Remove a common p-power while retaining projective precision."""
    power = Fraction(x.prime)**min(x.v, z.v)
    return x/power, z/power


def x_multiple(x, a2, a4, n):
    """Montgomery ladder on y^2=x(x^2+a2*x+a4), using only x."""
    if n < 1:
        raise ValueError("positive index required")

    def double(point):
        u, v = point
        r = u*u-a4*v*v
        return compact_pair(r*r, 4*u*v*(u*u+a2*u*v+a4*v*v))

    def sum_with_difference(P, Q):
        u, v = P
        r, s = Q
        numerator = u*r-a4*v*s
        denominator = u*s-v*r
        return compact_pair(numerator*numerator, x*denominator*denominator)

    one = x.coerce(1)
    low = (x, one)
    high = double(low)
    for bit in bin(n)[3:]:
        middle = sum_with_difference(low, high)
        low, high = (double(low), middle) if bit == "0" else (middle, double(high))
    return low[0]/low[1]


def old_width_squared(old, P, j, p, precision):
    def ball(z):
        return Ball.rational(p, z, precision)

    a, b = map(ball, (old.a, old.b))
    x, _ = rational_multiple((a+b, a*b, 0), tuple(map(ball, P)), j)
    return ball(old.scale)/x


def moved_width_squared(A, h2, s, k):
    """Swap old h and w, then take the k-th multiple on the new curve."""
    M = 1+A*s
    # On dividing every x by x(P_new)=M^2/h^2, the seed has x=1.
    a = A*h2/M
    b = (A-s/6)*h2/M
    return h2/x_multiple(a.coerce(1), a+b, a*b, k)


def residual(A, s, t):
    delta = 3*(s+t)/4
    return delta*(25*delta*delta/27+3*(1+A*(s+t))-s*t/2)


def local_data(old, P, j, k, p, modulus, cached=None, *, opposite=False):
    if cached is None:
        cached = {}
    for precision in PRECISIONS:
        try:
            key = p, precision
            if key not in cached:
                cached[key] = old_width_squared(old, P, j, p, precision)
            s = cached[key]
            A, h2 = old.A0, old.h**2
            if opposite:
                F2 = 1+A*(h2+s)
                A, h2, s = -A, h2/F2, s/F2
            t = moved_width_squared(A, h2, s, k)
            D = residual(A, s, t)
            v = D.valuation()
            if p**(D.cutoff-v) >= modulus:
                return v, D.unit*p**(v % 6) % modulus, s, t
        except InsufficientPrecision:
            continue
    raise InsufficientPrecision((j, k, p))


def nodal_polynomial(h, A, k):
    return sum(comb(k, j)*(-A*h*h)**((j-1)//2) for j in range(1, k+1, 2))


def exceptional_support(old, P, j, k, *, opposite=False):
    """Factor only fixed small data and a gcd, even when the new slope is huge."""
    A = -old.A0/old.M if opposite else old.A0
    polynomial = nodal_polynomial(old.h, A, k)
    if not polynomial:
        raise ArithmeticError("the nodal polynomial vanishes")
    numerator = abs(polynomial.numerator)
    shared = gcd(numerator, residue_w(old, P, j, numerator)[0]) if numerator > 1 else 1
    fixed = prod(abs(value) for value in
                 (old.h.numerator, old.h.denominator, old.M.numerator, old.M.denominator))
    # Trial division primality suffices for the factors appearing in the certificate.
    factors = {}
    for z in (fixed, shared):
        fs = factorint(z)
        if prod(p**e for p, e in fs.items()) != z:
            raise ArithmeticError("incomplete factorization")
        for p in fs:
            if p > 10**9 or any(p % q == 0 for q in primerange(2, isqrt(p)+1)):
                raise ArithmeticError(f"factor {p} needs a primality certificate")
        factors.update(fs)
    return shared, sorted(map(int, factors))


def relevant_tables(support):
    for p, m, allowed in TABLES:
        if p in (2, 3, 7) or p in support or len(allowed-{0}) < p-1:
            yield p, m, allowed
    for p in support:
        if p >= 421 and p % 4 == 3:
            yield p, p, None  # handled by valuation alone


def complete_local_certificate(old, P, j, k, *, opposite=False):
    shared, support = exceptional_support(old, P, j, k, opposite=opposite)
    rows = {}
    for p, m, allowed in relevant_tables(support):
        v, u, _, _ = local_data(old, P, j, k, p, m, opposite=opposite)
        rows[p] = [v % 6, u]
        if not (v % 6 == 0 if allowed is None else u in allowed):
            raise LocalObstruction(f"local obstruction at {p}")
    return shared, support, rows


def point_certificate(old, P, j, k, *, opposite=False):
    _, _, s, t = local_data(old, P, j, k, 7, 7, opposite=opposite)
    # At 7, M_new is a unit and the seed width has positive valuation.
    # In the opposite chart F is a unit here because the moved slope is small.
    if not (old.h.numerator % 7 == 0 and s.valuation() > 0):
        raise ArithmeticError("the new seed was not certified non-torsion")
    difference = (s-t).valuation()
    return {"v7_new_slope_squared": s.valuation(), "v7_output_width_squared": t.valuation(),
            "v7_difference": difference}


def refined_cancellation_roots(p, unit):
    """Necessary ratio classes modulo p^7 when a p^6 cancellation is forced."""
    modulus, roots = roots_prime_power(p)
    allowed = {z**6*unit % p for z in range(p)}
    classes = []
    for root in roots:
        constant = (root**6+1)//modulus
        derivative = 6*root**5
        # A zero at this precision leaves the possible v_p >= 12 branch.
        classes.extend(root+modulus*i for i in range(p)
                       if (constant+derivative*i) % p in allowed)
    return modulus*p, classes


def ratio_lattices(forced):
    modulus, roots = 1, [0]
    for p, unit in forced.items():
        q, local_roots = refined_cancellation_roots(p, unit)
        inverse = pow(modulus, -1, q)
        roots = [r+modulus*((a-r)*inverse % q) for r in roots for a in local_roots]
        modulus *= q
    return modulus, [reduce_basis(modulus, root) for root in roots]


def right_ratio_check(old, P, j, k, height, one_prime_height):
    forced = {}
    split_residues = {}
    for p in SPLIT_GAPS:
        v, u, _, _ = local_data(old, P, j, k, p, p)
        split_residues[p] = [v % 6, u]
        powers = {pow(x, 6, p) for x in range(p)}
        if v % 6 == 0 and not any((u-a) % p in powers for a in powers):
            forced[p] = u
    modulus, bases = ratio_lattices(forced)
    shortest = min(dot(a, a) for a, _ in bases)
    report = {"forced_split_primes": forced, "split_residues": split_residues,
              "lattice_count": len(bases), "lattice_modulus": modulus,
              "minimum_squared_length": shortest, "height_floor": isqrt((shortest-1)//2)+1}
    if len(forced) < 2:
        height = one_prime_height
    if not height:
        return report
    primes = dict.fromkeys((7, 3, 2, *forced, *map(int, primerange(5, 400))))
    targets = {}
    for p in primes:
        modulus = p**(8 if p==2 else 7 if p==3 else 6)
        try:
            v, u, _, _ = local_data(old, P, j, k, p, modulus)
        except InsufficientPrecision:
            continue
        e = v % 6
        targets[p] = (e, unit_class(u//p**e, p))
    tested = 0
    survivors = []
    if not forced and all(integer_signature(2, p) == target for p, target in targets.items()):
        survivors.append([1, 1])
    for a, b in bases:
        if dot(a, a) > 2*height**2:
            continue
        for r, s in lattice_pairs(a, b, height):
            tested += 1
            value = r**6+s**6
            if all(integer_signature(value, p) == target for p, target in targets.items()):
                survivors.append([r, s])
    report.update(height=height, tested_ratios=tested, checked_primes=list(targets),
                  modular_survivors=survivors)
    return report


def exact_controls():
    lattice_controls()
    for p, unit in ((13, 4), (73, 42)):
        modulus, roots = refined_cancellation_roots(p, unit)
        coarse, old_roots = roots_prime_power(p)
        allowed = {z**6*unit % p for z in range(p)}
        expected = {i for root in old_roots for i in range(root, modulus, coarse)
                    if (i**6+1)//coarse % p in allowed}
        assert expected == set(roots)
        assert len(roots) == 6*(1+(p-1)//6)
    old, P = witness_seed()
    for j, k in product((2, 4, 6), (1, 3, 5)):
        Q = exact_multiple(old, P, j)
        w = square_root(old.scale/Q[0])
        F = square_root(old.M+old.A0*w*w)
        Z = square_root(old.M+(old.A0-old.h**2/6)*w*w)
        moved = Curve.plane(old.sigma, w)
        S = exact_multiple(moved, moved.seed(old.h, F, Z), k)
        _, _, D = moved.coordinates(S)
        for p, m, allowed in CRITICAL_TABLES:
            v, u, s, t = local_data(old, P, j, k, p, m)
            exact_s = w*w
            exact_t = moved.scale/S[0]
            for ball, exact in ((s, exact_s), (t, exact_t)):
                assert ball.cutoff >= ball.valuation()+4
                assert not (ball-exact).unit
            assert (u in allowed) == bool(rational_reduction(D,p,m,allowed))
            assert v == Ball.rational(p, D, 64).valuation()
            normalized = D / Fraction(p)**(6*(v//6))
            assert u == normalized.numerator*pow(normalized.denominator, -1, m) % m
    for curve, seed in fixed_controls():
        a2, a4 = curve.a+curve.b, curve.a*curve.b
        for k in (1, 3, 5, 7, 9):
            x = exact_multiple(curve, seed, k)[0]
            B = lambda z: Ball.rational(7, z, 96)
            assert not (x_multiple(B(seed[0]), B(a2), B(a4), k)-x).unit


def scan(old, P, count, max_k, *, start=2, opposite=False):
    """Sieve even j and odd k; retain anything unresolved separately."""
    counts = [0]*4
    unresolved = []
    kept = []
    critical_order = {7: 0, 3: 1, 2: 2}
    tables = sorted(relevant_tables(()), key=lambda row: critical_order.get(row[0], row[0]))
    rejected = []
    for j in range(start, start+2*count, 2):
        cached = {}
        for k in range(3, max_k+1, 2):
            try:
                for stage, (p, m, allowed) in enumerate(tables):
                    _, u, _, _ = local_data(old, P, j, k, p, m, cached, opposite=opposite)
                    if u not in allowed:
                        break
                    if stage < 3:
                        counts[stage] += 1
                else:
                    counts[3] += 1
                    try:
                        complete_local_certificate(old, P, j, k, opposite=opposite)
                        point_certificate(old, P, j, k, opposite=opposite)
                    except LocalObstruction as err:
                        rejected.append([j, k, str(err)])
                    except ArithmeticError as err:
                        unresolved.append([j, k, str(err)])
                    else:
                        kept.append([j, k])
            except InsufficientPrecision as err:
                unresolved.append([j, k, str(err)])
    return {"even_indices": count, "maximum_odd_index": max_k,
            "tested": count*((max_k-1)//2), "passed_7_3_2_and_table_gaps": counts,
            "certified": kept, "rejected_at_extra_prime": rejected, "unresolved": unresolved}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", type=int, default=0, help="number of initial even indices")
    parser.add_argument("--max-k", type=int, default=37)
    parser.add_argument("--ratio-height", type=int, default=0, help="height when at least two primes force cancellation")
    parser.add_argument("--other-ratio-height", type=int, default=0, help="height for the other witnesses")
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    old, P = witness_seed()
    exact_controls()
    if min(args.scan, args.ratio_height, args.other_ratio_height) < 0 or args.max_k < 3:
        parser.error("nonnegative heights and scan length, and --max-k at least 3, are required")
    report = {"witnesses": []}
    for j, k in WITNESSES:
        shared, support, rows = complete_local_certificate(old, P, j, k)
        ratios = right_ratio_check(old, P, j, k, args.ratio_height, args.other_ratio_height)
        report["witnesses"].append({"indices": [j, k], "nodal_gcd": shared,
                                    "exceptional_support": support, "local_rows": rows,
                                    "point": point_certificate(old, P, j, k),
                                    "right_ratios": ratios})
    if args.scan:
        report["scan"] = scan(old, P, args.scan, args.max_k)
    result = json.dumps(report, indent=2)
    if args.json:
        args.json.write_text(result+"\n", encoding="utf-8")
    print(result)


if __name__ == "__main__":
    main()
