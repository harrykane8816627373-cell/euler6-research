#!/usr/bin/env python3
"""Generate actual first-layer seeds and join independently varying right ratios."""

import argparse
import json
import sys
from collections import defaultdict
from math import isqrt
from pathlib import Path

from sympy import primerange

from search_gaussian_multisection import (
    CRITICAL_TABLES, auxiliary_tables, exact_multiple, gp_rows, parameter_factors, witness_seed,
)
from search_projective_ratio_cover import build_lattices, roots
from sieve_gaussian_ratio_lattices import controls, dot, integer_signature, lattice_pairs, unit_class
from verify_gaussian_multisection_modular import residual_status
from verify_gaussian_split_denominators import sixth_sums


def generate(gp, first, last):
    curve, point = witness_seed()
    step_point = exact_multiple(curve, point, 18)
    factors = parameter_factors(curve.h, gp)
    critical = [(p, m, sorted(v)) for p, m, v in CRITICAL_TABLES]
    tables = [critical[2], critical[1], *auxiliary_tables(factors), critical[0]]
    base = (curve.h, curve.M, curve.A0, curve.scale, (curve.a, curve.b), step_point)
    stats, survivors = gp_rows(gp, [(*base, first, 1, last-first+1, 64, tables)], "progressive")[0]
    known = {}
    pending = []
    for m in survivors:
        checks = {row[0]: residual_status(curve, step_point, m, row, 128) for row in tables}
        if all(result is not None and result[2] == 1 for result in checks.values()):
            known[18*m] = checks
        elif not any(result is not None and result[2] == 0 for result in checks.values()):
            pending.append(18*m)
    return curve, step_point, stats, known, pending


def signatures_and_constraints(curve, step_point, n, primes):
    signatures, forced = {}, {}
    for p in primes:
        result = residual_status(curve, step_point, n//18, (p, p**8, None), 128)
        if result is None:
            continue
        exponent, residue, _ = result
        unit = residue//p**exponent
        signatures[p] = (exponent, unit_class(unit, p))
        if p < 5 or p % 4 != 1:
            continue
        if exponent:
            forced[p] = exponent
        elif p <= 421 and unit % p not in sixth_sums(p):
            # With exponent zero in the sixth-power class, the first
            # permissible cancellation has valuation at least six.
            forced[p] = 6
    assert {13, 109} <= forced.keys()
    return signatures, tuple(sorted(forced.items()))


def match_ratios(curve, step_point, seed_ids, height, prime_bound):
    primes = tuple(dict.fromkeys((2, 3, 7, 13, 109, 19, 31, 37, 43, 61, 73, 139, 223,
                                  *map(int, primerange(5, prime_bound+1)))))
    groups = defaultdict(list)
    signatures = {}
    for n in seed_ids:
        signatures[n], forced = signatures_and_constraints(curve, step_point, n, primes)
        groups[forced].append(n)

    ranked = []
    lattice_reports = []
    for forced, indices in sorted(groups.items()):
        covers = {p: tuple((p**depth, r) for r in roots(p, depth)) for p, depth in forced}
        bases, used = build_lattices(covers, 20000)
        minimum = min(dot(a, a) for a, _ in bases)
        lower = isqrt((minimum-1)//2)+1

        tested = 0
        matches = {n: [] for n in indices}
        for a, b in bases:
            if dot(a, a) > 2*height*height:
                continue
            for r, s in lattice_pairs(a, b, height):
                tested += 1
                total = r**6+s**6
                possible = indices
                for p in primes:
                    value = integer_signature(total, p)
                    possible = [n for n in possible if p not in signatures[n] or signatures[n][p] == value]
                    if not possible:
                        break
                for n in possible:
                    matches[n].append((r, s))

        lattice_reports.append({"indices": indices, "required_prime_depths": forced,
                                "lattice_primes": used, "lattices": len(bases), "tested_ratios": tested})
        for n in indices:
            ranked.append({"n": n, "necessary_ratio_height": lower, "tested_through": height,
                           "global_status": "unresolved; bounded right ratios only",
                           "remaining_ratios_in_box": matches[n], "checked_primes": len(signatures[n])})
    return sorted(ranked, key=lambda row: (row["necessary_ratio_height"], row["n"])), lattice_reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--first", type=int, default=16612)
    parser.add_argument("--last", type=int, default=100000)
    parser.add_argument("--ratio-height", type=int, default=300000000000)
    parser.add_argument("--prime-bound", type=int, default=2000)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    if not 1 <= args.first <= args.last or args.ratio_height < 1 or args.prime_bound < 421:
        parser.error("require positive ordered bounds")
    sys.set_int_max_str_digits(0)
    controls()
    curve, point, stats, seeds, pending = generate(args.gp, args.first, args.last)
    ranked, lattices = match_ratios(curve, point, seeds, args.ratio_height, args.prime_bound)
    report = {"m_interval_for_n_equal_18m": (args.first, args.last), "local_scan": stats,
              "local_certificates": seeds, "local_precision_unresolved": pending,
              "ranked_seeds": ranked, "lattice_groups": lattices,
              "ratio_height": args.ratio_height, "ratio_prime_bound": args.prime_bound,
              "complete_factorization_for_symbolic_residuals": False}
    if args.json:
        args.json.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(f"{len(seeds)} exact first-layer seeds; "
          f"{sum(len(row['remaining_ratios_in_box']) for row in ranked)} modular ratio survivors.")


if __name__ == "__main__":
    main()
