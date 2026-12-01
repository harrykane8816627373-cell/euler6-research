#!/usr/bin/env python3
"""Apply local reciprocity to moving-base indices before rational expansion."""

import argparse
import csv
import io
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd, lcm, prod
from pathlib import Path
from typing import NamedTuple
from zipfile import ZipFile

from sympy import factorint, isprime, kronecker_symbol, primerange
from sympy.ntheory.modular import crt

from kq_local_points import (
    Ball, InsufficientPrecision, formal_depth, local_root, preserving_depth, rational_multiple,
)
from search_conic_pencil import add_points
from search_kq_moving_base import cyclotomic_jacobi, recover
from verify_eisenstein_lifts import ONE, UNITS, conjugate, multiply, norm, power, split_factor
from verify_equal_leg_cubic_seeds import (
    SMALL_PRIMES, diagonal_local, diagonal_local_from_units, factors, valuation_unit,
)
from verify_k3_cubic_rank import inert_cube_log


class Orbit(NamedTuple):
    tau: Fraction
    lead: int
    curve: tuple
    point: tuple
    roots: tuple
    scale: tuple
    A_factors: dict
    bad: tuple
    discriminant: int
    conductor: dict


def orbit(tau):
    p, q = tau.numerator, tau.denominator
    U, V, K = q*q+2*p*p, 2*q*q+p*p, p**4+p*p*q*q+q**4
    c, d, lead = U*V, -(p*p-q*q)**2, V*(p*p-q*q)
    coords = Fraction(lead*p*p, q*q), Fraction(lead*p*K, q**3)
    assert coords[1]**2 == coords[0]*(coords[0]+c)*(coords[0]+d)
    uf, vf = (Counter(factors(t)) for t in (U, V))
    kf = Counter(factors(p*p+p*q+q*q))+Counter(factors(p*p-p*q+q*q))
    character = uf+vf
    rad = -1
    for ell, e in character.items():
        if e % 2:
            rad *= ell
    discriminant = rad if rad % 4 == 1 else 4*rad
    af = uf+vf+vf
    bad = tuple(sorted({2, 3, *uf, *vf, *kf}))
    return Orbit(tau, lead, (c+d, c*d, 0), coords, (c, d), (K*U, K*V),
                 af, bad, discriminant, factors(discriminant))


def add_mod(A, B, left, right, p):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y+v) % p == 0:
        return None
    m = ((3*x*x+2*A*x+B)*pow(2*y, -1, p) if x == u else (v-y)*pow(u-x, -1, p)) % p
    xx = (m*m-A-x-u) % p
    return xx, (m*(x-xx)-y) % p


def multiply_mod(A, B, seed, n, p):
    point = None
    for bit in bin(n)[2:]:
        point = add_mod(A, B, point, point, p)
        if bit == "1":
            point = add_mod(A, B, point, seed, p)
    return point


@cache
def residue_check(left, right, last, p):
    return diagonal_local((left, right, last), p)


def finite_indices(source, indices, counts, prime_limit, translated=False):
    U, V = source.scale
    c, d = source.roots
    A, B, _ = source.curve
    # Use the most selective small groups first, then all remaining good primes.
    primes = dict.fromkeys((13, 19, 31, 37, 7, 43, *SMALL_PRIMES))
    for ell in primes:
        if not indices:
            break
        if ell < 5 or ell > prime_limit or c*d*(c-d) % ell == 0:
            continue
        seed = (None if source.tau.denominator % ell == 0 else
                tuple(a.numerator*pow(a.denominator, -1, ell) % ell for a in source.point))
        def allowed(point):
            if translated:
                point = add_mod(A, B, point, (-d % ell, 0), ell)
            last = 1 if point is None else (pow(point[0]*pow(source.lead, -1, ell), 3, ell)-1) % ell
            return last == 0 or residue_check(U % ell, V % ell, last, ell)

        if ell <= 2*len(indices) or seed is None:
            point, step = seed, add_mod(A, B, seed, seed, ell)
            classes = [allowed(point)]
            point = add_mod(A, B, point, step, ell)
            while point != seed:
                classes.append(allowed(point))
                point = add_mod(A, B, point, step, ell)
            keep = [n for n in indices if classes[((n-1)//2) % len(classes)]]
        else:
            keep = [n for n in indices if allowed(multiply_mod(A % ell, B % ell, seed, n, ell))]
        counts[ell] += len(indices)-len(keep)
        indices = keep
    return indices


def blocks(pair):
    r, s = pair
    return s*s-r*r, s*s-s*r+r*r, s*s+s*r+r*r


def primitive_unit(value, digits):
    e = value.valuation()
    if value.cutoff-e < digits:
        raise InsufficientPrecision
    return value.unit % value.prime**digits


def quadratic_values(source, local):
    output = []
    for j in range(3):
        moduli, remainders = [], []
        for ell, digits in source.conductor.items():
            modulus = ell**digits
            value = primitive_unit(local[ell][j], digits)
            for q in source.bad:
                if q != ell:
                    value *= pow(q, -local[q][j].valuation(), modulus)
            remainders.append(value % modulus)
            moduli.append(modulus)
        residue = int(crt(moduli, remainders)[0])
        output.append(int(kronecker_symbol(source.discriminant, residue)))
    assert 0 not in output
    return output


def strip_eisenstein(source, pairs, local, sign):
    divisor = ONE
    for ell in source.bad:
        e = local[ell][1 if sign == 1 else 2].valuation()
        if not e:
            continue
        if ell == 3:
            assert e == 1
            divisor = multiply(divisor, (1, -1))
        else:
            assert ell % 3 == 1
            pi, root = split_factor(ell)
            r, s = (v.residue(1) for v in pairs[ell])
            chosen = pi if (s+sign*r*root) % ell == 0 else conjugate(pi)
            assert (s+sign*r*(root if chosen == pi else -1-root)) % ell == 0
            divisor = multiply(divisor, power(chosen, e))
    return divisor


def stripped_residue(pair, sign, divisor):
    r, s = pair
    return tuple((v/norm(divisor)).residue(1)
                 for v in multiply((s, sign*r), conjugate(divisor)))


def cubic_values(source, pairs, local):
    output = []
    for sign in (1, -1):
        divisor = strip_eisenstein(source, pairs, local, sign)
        primary = stripped_residue(pairs[3], sign, divisor)
        rotations = (u for u in UNITS if tuple(v % 3 for v in multiply(primary, u)) == (2, 0))
        unit = next(rotations)
        log = 0
        for ell, e in source.A_factors.items():
            z = multiply(stripped_residue(pairs[ell], sign, divisor), unit)
            if ell % 3 == 2:
                log += e*inert_cube_log(z, ell)
            else:
                _, root = split_factor(ell)
                for t in (root, -1-root):
                    log += e*(1, t % ell, t*t % ell).index(pow((z[0]+z[1]*t) % ell, (ell-1)//3, ell))
        output.append(log % 3)
    return output


@cache
def formal_multiplier(source_tau, ell):
    source = orbit(source_tau)
    if source.tau.denominator % ell == 0:
        middle = 1
    elif ell in (2, 3):
        middle = 24 if ell == 2 else 4
    else:
        c, d = source.roots
        e = valuation_unit(c*d*(c-d), ell)[0]
        tangent = d if c % ell == 0 else c if d % ell == 0 else -c
        split = pow(tangent, (ell-1)//2, ell) == 1
        middle = 2*e*(ell-(1 if split else -1)) if e else ell*(ell-1)*(ell+1)
    depth = formal_depth(source.curve, source.point, middle, ell)
    if not depth:
        # Good reduction need not have the trial order used for bad primes.
        A, B, _ = source.curve
        if ell > 3 and all(z % ell for z in (*source.roots, source.roots[0]-source.roots[1])):
            residue = tuple(v.numerator*pow(v.denominator, -1, ell) % ell for v in source.point)
            step = residue
            middle = 1
            while step is not None:
                step = add_mod(A, B, step, residue, ell)
                middle += 1
            depth = formal_depth(source.curve, source.point, middle, ell)
    if not depth:
        raise InsufficientPrecision
    return middle, depth


def periods(tau, n, depths):
    # For r=(n-1)/2, congruence modulo the listed modulus fixes that local input.
    result = []
    for ell, need in depths.items():
        try:
            middle, depth = formal_multiplier(tau, ell)
        except InsufficientPrecision:
            return None
        exponent = max(0, need-depth)
        result.append([ell, middle, exponent, ((n-1)//2) % (middle*ell**exponent)])
    return result


def reciprocal_profile(source, n, cap, translated, memo):
    k = (n-1)//2
    for modulus, values in memo.items():
        if k % modulus in values:
            return values[k % modulus], True
    report = local_reciprocity(source, n, cap, translated=translated)
    if report and report["periods_in_half_index"]:
        modulus = lcm(*(middle*ell**e for ell, middle, e, _ in report["periods_in_half_index"]))
        memo.setdefault(modulus, {})[k % modulus] = report
    return report, False


def local_reciprocity(source, n, cap=256, compiled=True, translated=False):
    anchor = add_points(source.curve, source.point, (-source.roots[1], 0)) if translated else None
    if anchor is not None:
        assert anchor[0] == source.lead
    for digits in (12, 24, 48, 96, 192, 256, 512):
        if digits > cap:
            break
        try:
            data = {ell: local_root(1 if translated else source.tau, source.curve, source.point,
                                    n, ell, digits, anchor)
                    for ell in source.bad}
            pairs = {ell: pair for ell, (pair, _) in data.items()}
            parts = {ell: blocks(pair) for ell, pair in pairs.items()}
            quadratic = quadratic_values(source, parts)
            cubic = cubic_values(source, pairs, parts)
            failure = next((ell for ell in source.bad if not local_scale(source, parts[ell], ell)), None)
            result = {"quadratic": quadratic, "cubic": cubic, "fixed_prime_failure": failure}
            if compiled:
                depths = {}
                for ell, (pair, state) in data.items():
                    needed = max(3 if ell == 2 else 2 if ell == 3 else 1,
                                 source.conductor.get(ell, 1))
                    digits_needed = needed+max(v.valuation() for v in parts[ell])
                    depths[ell] = preserving_depth(state, pair, digits_needed)
                result["periods_in_half_index"] = periods(source.tau, n, depths)
            return result
        except InsufficientPrecision:
            continue
    return None


def local_scale(source, local_blocks, ell):
    W = -local_blocks[0]*local_blocks[1]*local_blocks[2]
    return scale_from_last(source, W, ell)


def scale_from_last(source, W, ell):
    digits = 3 if ell == 2 else 2 if ell == 3 else 1
    vals = [valuation_unit(c, ell) for c in source.scale]+[(W.valuation(), primitive_unit(W, digits))]
    return diagonal_local_from_units(vals, ell)


def local_failure(source, n, primes, cap, translated=False):
    for ell in primes:
        for digits in (12, 24, 48, 96, 192, 256, 512):
            if digits > cap:
                break
            try:
                lift = lambda x: Ball.rational(ell, x, digits)
                x, _ = rational_multiple(tuple(map(lift, source.curve)), tuple(map(lift, source.point)), n)
                if translated:
                    c, d = source.roots
                    x = -d + (d*(d-c))/(x+d)
                A = x/source.lead
                if A.v >= 0:
                    last = A*A*A-1
                else:
                    inv = 1/A
                    last = 1-inv*inv*inv
                if not scale_from_last(source, last, ell):
                    return ell
                break
            except InsufficientPrecision:
                continue
    return None


def larger_local_primes(source, n, primes, translated=False):
    """At p >= 401 only right-side zeros can add a new good-reduction test."""
    c, d = source.roots
    A, B, _ = source.curve
    u, v = source.scale
    for ell in primes:
        if ell in source.bad:
            continue
        if c*d*(c-d) % ell == 0:
            yield ell
            continue
        ratio = -u*pow(v, -1, ell) % ell
        if pow(ratio, (ell-1)//gcd(6, ell-1), ell) == 1:
            continue
        seed = (None if source.tau.denominator % ell == 0 else
                tuple(z.numerator*pow(z.denominator, -1, ell) % ell for z in source.point))
        point = multiply_mod(A % ell, B % ell, seed, n, ell)
        if translated:
            point = add_mod(A, B, point, (-d % ell, 0), ell)
        if point is not None and (pow(point[0], 3, ell)-pow(source.lead, 3, ell)) % ell == 0:
            yield ell


def finish_exact(source, n, more, factor_bound, max_factor_bits, translated=False):
    R = rational_multiple(source.curve, source.point, n)
    if translated:
        R = add_points(source.curve, R, (-source.roots[1], 0))
    base = recover(source.tau, source.lead, R)
    if base is None:
        return {"status": "outside_positive_chart"}
    a, ratio, circle, coefficients = base
    U, V = source.scale
    r, s = a.numerator, a.denominator
    fixed = next((p for p in dict.fromkeys((*SMALL_PRIMES, *source.bad, *more))
                  if not diagonal_local(coefficients, p)), None)
    if fixed:
        return {"status": "direct_local_failure", "prime": fixed, "a_denominator_bits": s.bit_length()}
    jacobi = cyclotomic_jacobi(a, (U, V, r**6-s**6))
    if -1 in jacobi:
        return {"status": "exact_linear_jacobi_failure", "jacobi": jacobi,
                "a_denominator_bits": s.bit_length()}
    bad, unresolved = set(source.bad), []
    for block in (s-r, s+r, s*s-s*r+r*r, s*s+s*r+r*r):
        for p in source.bad:
            block = valuation_unit(block, p)[1]
        if block.bit_length() > max_factor_bits:
            unresolved.append(block.bit_length())
            continue
        decomposition = factorint(block, limit=factor_bound)
        assert all(e > 0 for e in decomposition.values())
        assert block == prod(int(p)**int(e) for p, e in decomposition.items())
        for prime in decomposition:
            if int(prime) < 2**64 and isprime(prime):
                bad.add(int(prime))
            else:
                unresolved.append(int(prime).bit_length())
    failed = next((p for p in sorted(bad) if not diagonal_local(coefficients, p)), None)
    if failed:
        return {"status": "factor_local_failure", "prime": failed, "a_denominator_bits": s.bit_length()}
    encode = lambda x: [hex(x.numerator), hex(x.denominator)]
    return {"status": "factorization_incomplete" if unresolved else "everywhere_local",
            "unresolved_block_or_cofactor_bits": unresolved, "a": encode(a), "m_over_n": encode(ratio),
            "circle": list(map(str, circle)), "coefficients": [hex(c) for c in coefficients],
            "tested_bad_primes": sorted(bad)}


def initial_ratios(source, height, include_reversed):
    ratios = {Fraction(x["a"], x["b"]) for x in source["everywhere_local"]}
    for i in range(2, height+1):
        for j in range(1, i):
            if (i-j) % 2 and gcd(i, j) == 1:
                p, q = sorted((i*i-j*j, 2*i*j))
                ratios.add(Fraction(p, q))
    if include_reversed:
        ratios.update(1/tau for tau in tuple(ratios))
    return sorted(ratios)


def translated_initial_indices(tau, indices, counts):
    h2 = valuation_unit(tau.numerator*tau.denominator, 2)[0]
    h3 = valuation_unit(tau.numerator*tau.denominator, 3)[0]
    keep = []
    for n in indices:
        last = n*n-1
        e2 = 2*h2+valuation_unit(last, 2)[0]
        e3 = 2+2*h3+valuation_unit(last, 3)[0]
        if e2 % 6 not in (0, 1):
            counts[2] += 1
        elif e3 % 6:
            counts[3] += 1
        else:
            keep.append(n)
    return keep


def difference_bad_primes(tau):
    p, q = tau.numerator, tau.denominator
    support = Counter(factors(p-q))+Counter(factors(p+q))
    return sorted((ell, e) for ell, e in support.items() if ell > 3 and ell % 4 == 3)


def difference_index_failure(n, translated, bad_primes):
    epsilon = 1 if n % 4 == 1 else -1
    index = n-epsilon if translated else n+epsilon
    return next((ell for ell, e in bad_primes
                 if (e+valuation_unit(index, ell)[0]) % 6), None)


def lucas_trace(n, ell):
    """Trace of (-3+2*sqrt(2))**n, using doubling identities."""
    a, b = 2, -6 % ell
    for bit in bin(n)[2:]:
        even = (a*a-2) % ell
        odd = (a*b+6) % ell
        if bit == "0":
            a, b = even, odd
        else:
            a, b = odd, (b*b-2) % ell
    return a


def lucas_projective_a_square(n, ell, divides_U, translated):
    h = (lucas_trace(n, ell)-2) % ell
    a, b = (4, h) if divides_U else (h, 4)
    if translated:
        a, b = (-a, a+b) if divides_U else (-(a+b), b)
    return a % ell, b % ell


def lucas_fixed_test(source, n, ell, translated):
    if ell <= 3 or ell not in source.A_factors:
        return None
    units = [valuation_unit(co, ell) for co in source.scale]
    assert sum(bool(e) for e, _ in units) == 1
    a, b = lucas_projective_a_square(n, ell, bool(units[0][0]), translated)
    last = 1 if b == 0 else (pow(a*pow(b, -1, ell), 3, ell)-1) % ell
    if not last:
        return None
    return diagonal_local_from_units([*units, (0, last)], ell)


def translated_k_a_square(tau, n, ell):
    t = pow(tau.numerator*pow(tau.denominator, -1, ell), 2, ell)
    z = (1+2*t)*pow(3, -1, ell) % ell
    h = pow(z, n, ell)
    return t*(h-1)**2 % ell, (h+1)**2 % ell


def translated_k_fixed_test(source, n, ell, translated):
    if not translated or ell <= 3 or ell not in source.bad or ell in source.A_factors:
        return None
    units = [valuation_unit(co, ell) for co in source.scale]
    assert units[0][0] == units[1][0] > 0
    a, b = translated_k_a_square(source.tau, n, ell)
    last = 1 if b == 0 else (pow(a*pow(b, -1, ell), 3, ell)-1) % ell
    if not last:
        return None
    return diagonal_local_from_units([*units, (0, last)], ell)


def check_archive(path, source):
    prefix = "euler6_kq_cubic_reciprocity/"
    with ZipFile(path) as archive:
        text = io.TextIOWrapper(archive.open(prefix+"input_62.csv"), encoding="utf-8")
        pairs = [(int(row[1]), int(row[2])) for row in csv.reader(text) if row[0] == "FIBRE"]
        attachment = json.loads(archive.read(prefix+"norm19_extra18.json"))
    assert pairs == [(x["a"], x["b"]) for x in source["everywhere_local"]]
    sources = {}
    for row in attachment["rows"]:
        tau = Fraction(row["p"], row["q"])
        if tau not in sources:
            sources[tau] = orbit(tau)
        report = local_reciprocity(sources[tau], row["n"], compiled=False)
        assert report is not None, row
        j0, j1, j2, j3 = row["jacobi"]
        cubic = row["cubic_logs"]
        assert (report["quadratic"], report["cubic"]) in (
            ([j0*j1, j2, j3], cubic), ([j0*j1, j3, j2], cubic[::-1])), (row, report)
    return len(attachment["rows"])


def run(source, args):
    ratios = initial_ratios(source, args.height, args.include_reversed)
    expanded_primes = tuple(map(int, primerange(401, args.extra_prime+1)))
    early_failures, status, fixed_failures = Counter(), Counter(), Counter()
    initial_failures, translated_failures = Counter(), Counter()
    difference_failures, lucas_failures, translated_k_failures = Counter(), Counter(), Counter()
    rows = []
    profile_reuses = 0
    branches = (False, True) if args.include_translated else (False,)
    for tau in ratios:
        window = range(3, args.multiple+1, 2)
        if tau.numerator % 12:
            initial_failures[2 if tau.numerator % 2 else 3] += len(window)
            if not args.include_translated:
                continue
        basis = None
        difference_support = difference_bad_primes(tau) if args.difference_sieve else ()
        for translated in branches:
            if tau.numerator % 12 and not translated:
                continue
            subset = translated_initial_indices(tau, window, translated_failures) if translated else list(window)
            if difference_support:
                kept = []
                for n in subset:
                    failure = difference_index_failure(n, translated, difference_support)
                    if failure:
                        difference_failures[failure] += 1
                    else:
                        kept.append(n)
                subset = kept
            if not subset:
                continue
            if basis is None:
                basis = orbit(tau)
            indices = finite_indices(basis, subset, early_failures, 400, translated)
            memo = {}
            for n in indices:
                primes = [p for p in basis.bad if p > 3 or translated]
                if args.lucas_sieve:
                    tests = [(p, lucas_fixed_test(basis, n, p, translated)) for p in primes]
                    failure = next((p for p, test in tests if test is False), None)
                    if failure:
                        lucas_failures[failure] += 1
                        continue
                    primes = [p for p, test in tests if test is None]
                    tests = [(p, translated_k_fixed_test(basis, n, p, translated)) for p in primes]
                    failure = next((p for p, test in tests if test is False), None)
                    if failure:
                        translated_k_failures[failure] += 1
                        continue
                    primes = [p for p, test in tests if test is None]
                failure = local_failure(basis, n, primes, args.precision, translated)
                if failure:
                    fixed_failures[failure] += 1
                    continue
                r, used = reciprocal_profile(basis, n, args.precision, translated, memo)
                profile_reuses += used
                if r and (r["fixed_prime_failure"] or -1 in r["quadratic"] or any(r["cubic"])):
                    kind = "fixed_prime_failure" if r["fixed_prime_failure"] else "reciprocity_failure"
                    rows.append({"tau": str(tau), "n": n, "translated": translated,
                                 "reciprocity": r, "status": kind})
                    status[kind] += 1
                    continue
                remaining_small = (p for p in SMALL_PRIMES if p not in basis.bad)
                failure = local_failure(basis, n, remaining_small, args.precision, translated)
                if not failure:
                    larger = larger_local_primes(basis, n, expanded_primes, translated)
                    failure = local_failure(basis, n, larger, args.precision, translated)
                outcome = ({"status": "local_before_expansion", "prime": failure} if failure
                           else finish_exact(basis, n, expanded_primes, args.factor_bound, args.max_factor_bits,
                                             translated))
                rows.append({"tau": str(tau), "n": n, "translated": translated,
                             "reciprocity": r} | outcome)
                status[outcome["status"]] += 1
    result = {"initial_ratio_count": len(ratios), "generator_height": args.height,
            "includes_reversed_ratios": args.include_reversed, "includes_torsion_translate": args.include_translated,
            "odd_multiple_bound": args.multiple,
            "extra_prime_bound": args.extra_prime, "precision_digit_cap": args.precision,
            "factor_bound": args.factor_bound, "max_factor_bits": args.max_factor_bits,
            "compiled_profile_reuses": profile_reuses,
            "index_count": len(ratios)*len(branches)*len(range(3, args.multiple+1, 2)),
            "initial_ratio_failures": dict(sorted(initial_failures.items())),
            "translated_valuation_failures": dict(sorted(translated_failures.items())),
            "first_finite_field_failures": dict(sorted(early_failures.items())),
            "first_fixed_prime_failures": dict(sorted(fixed_failures.items())),
            "after_finite_fields": dict(status), "rows": rows}
    if args.difference_sieve:
        result["difference_index_failures"] = dict(sorted(difference_failures.items()))
    if args.lucas_sieve:
        result["lucas_index_failures"] = dict(sorted(lucas_failures.items()))
        result["translated_k_index_failures"] = dict(sorted(translated_k_failures.items()))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("local_certificate", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--height", type=int, default=18)
    parser.add_argument("--include-reversed", action="store_true")
    parser.add_argument("--include-translated", action="store_true")
    parser.add_argument("--difference-sieve", action="store_true")
    parser.add_argument("--lucas-sieve", action="store_true")
    parser.add_argument("--multiple", type=int, default=19)
    parser.add_argument("--precision", type=int, default=256)
    parser.add_argument("--extra-prime", type=int, default=10000)
    parser.add_argument("--factor-bound", type=int, default=100000)
    parser.add_argument("--max-factor-bits", type=int, default=256)
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    source = json.loads(args.local_certificate.read_text(encoding="utf-8"))
    archive_matches = check_archive(args.archive, source) if args.archive else None
    output = run(source, args)
    output["attachment_symbol_matches"] = archive_matches
    args.json.write_text(json.dumps(output, indent=2)+"\n", encoding="utf-8")
    print({key: output[key] for key in ("initial_ratio_count", "index_count", "after_finite_fields",
                                         "attachment_symbol_matches")})


if __name__ == "__main__":
    main()
