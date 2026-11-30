#!/usr/bin/env python3
"""Search right-hand ratios using mixed projective congruence lattices."""

import argparse
import json
import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from math import gcd, isqrt
from pathlib import Path

from sympy import primerange
from sympy.ntheory.residue_ntheory import nthroot_mod

from audit_elliptic_residuals import cached_candidates
from join_residual_sixth_classes import PRIMES, select_residuals
from search_elliptic_quadruples import certify_candidate, sixth_pair
from sieve_gaussian_ratio_lattices import (
    ceil_div, determinant, dot, gauss_reduce, integer_signature, lattice_pairs, split_unit, unit_class,
)


PROJECTIVE_PRIMES = (5, 7, 13, 19, 31, 37, 43, 61, 73, 109)
ALL_HEIGHT_STATUSES = {"inert_valuation", "empty_projective_cover"}


@cache
def roots(p, depth):
    if p % 4 == 3:
        return ()
    found = tuple(map(int, nthroot_mod(-1, 6, p, all_roots=True)))
    if len(found) != gcd(p-1, 6):
        raise ArithmeticError("root enumeration disagrees with the cyclic group count")
    modulus = p
    for _ in range(1, depth):
        found = tuple(r + modulus*((-(r**6 + 1)//modulus)*pow(6*r**5, -1, p) % p) for r in found)
        modulus *= p
    if any((r**6 + 1) % modulus for r in found):
        raise ArithmeticError("incorrect Hensel lift")
    return found


@cache
def cover(p, exponent, character):
    """Return (modulus, slope) branches, with None denoting s = 0 mod p."""
    depth = exponent or 6
    branches = [(p**depth, rho) for rho in roots(p, depth)]
    if exponent == 0:
        branches.extend((p, rho) for rho in range(p) if (value := (pow(rho, 6, p)+1) % p)
                        and unit_class(value, p) == character)
        if character == 1:
            branches.append((p, None))
    return tuple(branches)


def build_row(value, trial_primes):
    signatures = {p: integer_signature(value, p) for p in dict.fromkeys((*PRIMES, *PROJECTIVE_PRIMES))}
    covers = {p: cover(p, *signatures[p]) for p in PROJECTIVE_PRIMES}
    if any(not branches for branches in covers.values()):
        p = next(p for p, branches in covers.items() if not branches)
        return {"status": "empty_projective_cover", "prime": p, "signature": signatures[p]}, None, None
    for p in trial_primes:
        if value % p:
            continue
        exponent, _ = split_unit(value, p)
        e = exponent % 6
        if not e:
            continue
        if p % 4 == 3:
            return {"status": "inert_valuation", "prime": p, "valuation": exponent}, None, None
        if p not in covers:
            covers[p] = cover(p, e, 0)
    return None, covers, signatures


def build_lattices(covers, cap):
    # A state represents r = rho*s mod finite and s = 0 mod infinity.
    states = [(1, 0, 1)]
    used = []
    ordered = sorted(covers.items(), key=lambda item: sum(Fraction(1, m) for m, _ in item[1]))
    for p, choices in ordered:
        if len(states) * len(choices) > cap:
            continue
        updated = []
        for finite, rho, infinity in states:
            for modulus, slope in choices:
                if slope is None:
                    updated.append((finite, rho, infinity*modulus))
                else:
                    lifted = rho + finite*((slope-rho)*pow(finite, -1, modulus) % modulus)
                    updated.append((finite*modulus, lifted, infinity))
        states = updated
        used.append(p)
    bases = [gauss_reduce((finite, 0), (rho*infinity % finite, infinity)) for finite, rho, infinity in states]
    return bases, used


def coefficient_count(x, y, modulus, h):
    hi = h*(max(0, x) + max(0, y))//modulus
    lo = ceil_div(h*(min(0, x) + min(0, y)), modulus)
    return hi-lo+1


def work_bound(bases, height, stop):
    total = 0
    for a, b in bases:
        if dot(a, a) > 2*height*height:
            continue
        modulus = determinant(a, b)
        total += coefficient_count(b[1], -b[0], modulus, height)*coefficient_count(-a[1], a[0], modulus, height)
        if total > stop:
            break
    return total


def affordable_height(bases, height, budget):
    lo, hi = 0, height
    while lo < hi:
        mid = (lo+hi+1)//2
        if work_bound(bases, mid, budget) <= budget:
            lo = mid
        else:
            hi = mid-1
    return lo


def search_row(value, trial_primes, height, cap, budget, floor):
    obstruction, covers, signatures = build_row(value, trial_primes)
    if obstruction is not None:
        return obstruction, None
    bases, used = build_lattices(covers, cap)
    minimum = min(dot(a, a) for a, _ in bases)
    lower = isqrt((minimum-1)//2)+1
    reached = affordable_height(bases, height, budget)
    row = {"lattices": len(bases), "lattice_primes": used, "necessary_minimum_height": lower,
           "tested_through": 0, "tested_pairs": 0, "exact_checks": 0}
    if reached < floor:
        return {**row, "status": "budget_below_search_floor"}, None
    if reached < lower:
        return {**row, "status": "empty_lattice_box", "tested_through": reached}, None
    row["tested_through"] = reached
    for a, b in bases:
        if dot(a, a) > 2*reached*reached:
            continue
        for r, s in lattice_pairs(a, b, reached):
            if r < floor:
                continue
            row["tested_pairs"] += 1
            total = r**6+s**6
            if all(integer_signature(total, p) == signatures[p] for p in signatures):
                row["exact_checks"] += 1
                pair = sixth_pair(value, [(Fraction(r, s), total)])
                if pair is not None:
                    return {**row, "status": "exact_match", "ratio": [r, s], "tested_through": 0}, pair
    return {**row, "status": "no_match_in_box"}, None


def selftest():
    for p in (5, 7, 13, 19):
        for r in range(2, 30):
            for s in range(1, r):
                if gcd(r, s) != 1:
                    continue
                value = r**6+s**6
                e, c = integer_signature(value, p)
                branches = cover(p, e, c)
                if not any((s if rho is None else r-rho*s) % q == 0 for q, rho in branches):
                    raise ArithmeticError("local cover lost a primitive control")
    mixed = {5: ((5, None),), 7: ((7, 2), (7, 3))}
    bases, _ = build_lattices(mixed, 2)
    actual = {pair for basis in bases for pair in lattice_pairs(*basis, 50)}
    expected = {(r, s) for r in range(2, 51) for s in range(5, r, 5)
                if gcd(r, s) == 1 and ((r-2*s) % 7 == 0 or (r-3*s) % 7 == 0)}
    if actual != expected or len(actual) > work_bound(bases, 50, 10000):
        raise ArithmeticError("projective CRT intersection disagrees with direct enumeration")
    known = 164634913
    row, pair = search_row(known, tuple(map(int, primerange(5, 1000))), 117, 216, 20000, 2)
    if row["status"] != "exact_match" or pair != (Fraction(117, 5), Fraction(44, 5)):
        raise ArithmeticError("mixed lattice search lost the denominator control")
    obstruction, _, _ = build_row(407, (11,))
    if obstruction != {"status": "inert_valuation", "prime": 11, "valuation": 1}:
        raise ArithmeticError("inert valuation control failed")


def completed_keys(report, floor, height):
    covers_floor = int(report["summary"]["scanned_from"]) <= floor
    return {(*row["seed"], row["multiple"]) for row in report["rows"]
            if row["status"] in ALL_HEIGHT_STATUSES or row["status"] == "exact_match"
            or (covers_floor and row.get("tested_through", 0) >= height)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=10**6)
    parser.add_argument("--floor", type=int, default=4001)
    parser.add_argument("--max-lattices", type=int, default=216)
    parser.add_argument("--row-budget", type=int, default=20000)
    parser.add_argument("--trial-bound", type=int, default=100000)
    parser.add_argument("--candidates", type=Path, help="optional exact residual cache from select_residuals(11)")
    parser.add_argument("--retry-from", type=Path, action="append", default=[],
                        help="skip confirmed rows of earlier reports for the same seed source; repeatable")
    parser.add_argument("--report", type=Path)
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    selftest()
    if args.selftest:
        print("Projective cover, denominator and inert-valuation controls passed.")
        return
    if not 2 <= args.floor <= args.height or min(args.max_lattices, args.row_budget, args.trial_bound) < 1:
        parser.error("require 2 <= floor <= height and positive budgets")
    sys.set_int_max_str_digits(0)
    if args.candidates:
        candidates = cached_candidates(args.candidates)
    else:
        candidates = select_residuals(11)[0].values()
    skip = set()
    for earlier in args.retry_from:
        previous = json.loads(earlier.read_text(encoding="utf-8"))
        skip.update(completed_keys(previous, args.floor, args.height))
    trial_primes = tuple(map(int, primerange(5, args.trial_bound+1)))
    rows = []
    for candidate in candidates:
        if (*candidate.seed, candidate.multiple) in skip:
            continue
        result, pair = search_row(candidate.residual, trial_primes, args.height, args.max_lattices, args.row_budget, args.floor)
        result.update(seed=candidate.seed, multiple=candidate.multiple)
        if pair is not None:
            result["primitive_solution"] = certify_candidate(candidate.coordinates, pair)
        rows.append(result)
    summary = {"inputs": len(rows), "scanned_from": args.floor, "height_cap": args.height, "trial_bound": args.trial_bound,
               "max_lattices": args.max_lattices, "row_budget": args.row_budget,
               "counts": dict(Counter(row["status"] for row in rows)),
               "tested_pairs": sum(row.get("tested_pairs", 0) for row in rows),
               "exact_checks": sum(row.get("exact_checks", 0) for row in rows)}
    if args.report:
        args.report.write_text(json.dumps({"summary": summary, "rows": rows}, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
