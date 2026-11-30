#!/usr/bin/env python3
"""Independently check a small CRT-search window or certify a reported hit."""

import argparse
import json
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path


def audit(first, last):
    powers = [n**6 for n in range(last + 1)]
    scale = 42**6
    mask = (1 << 14) - 1
    ordinary = (last - 1) // 42
    pair_cap = 2 * ordinary**6
    ordinary_residues = {powers[n] & mask for n in range(1, ordinary + 1)}
    pair_residues = {(a + b) & mask for a, b in combinations_with_replacement(ordinary_residues, 2)}
    rhs_tested = unit_pairs = before = 0
    cases = [0] * 5
    probes = [0] * 5
    for f in range(first, last + 1):
        if gcd(f, 42) != 1:
            continue
        rhs_tested += 1
        target = powers[f]
        eligible = [[], [], []]
        for x in range(7, f, 7):
            at2, at3 = x % 2 != 0, x % 3 != 0
            if at2 and (target - powers[x]) % 64:
                continue
            if at3 and (target - powers[x]) % 729:
                continue
            if at2 or at3:
                eligible[int(at2) + 2 * int(at3) - 1].append(powers[x])

        for a in range(1, f):
            remaining = target - powers[a]
            if remaining % 7**6:
                continue
            unit_pairs += 1
            at2, at3 = a % 2 != 0, a % 3 != 0
            if (at2 and remaining % 64) or (at3 and remaining % 729):
                continue
            case = {(True, True): 0, (False, False): 1, (True, False): 2, (False, True): 3}[at2, at3]
            cases[case] += 1
            if case == 0:
                probes[case] += 1
                continue
            probes[case] += sum(b < remaining for b in eligible[{1: 2, 2: 1, 3: 0}[case]])
            if case != 1:
                continue
            cases[4] += 1
            for b in eligible[1]:
                for c in eligible[0]:
                    residual = remaining - b - c
                    if not 2 * scale <= residual <= pair_cap * scale:
                        continue
                    quotient, remainder = divmod(residual, scale)
                    if remainder:
                        raise ArithmeticError("independent CRT check failed")
                    before += 1
                    probes[4] += int((quotient & mask) in pair_residues)
    return {"rhs_tested": rhs_tested, "unit_pairs_mod_7_6": unit_pairs, "branch_pairs": cases,
            "ordinary_sum_probes": probes, "branch5_before_pair_residue": before}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("--audit-window", action="store_true", help="run a slow independent check of the counters")
    args = parser.parse_args()
    report = json.loads(args.report.read_text(encoding="utf-8-sig"))
    candidate = report["candidate"]
    if candidate is not None:
        from search_elliptic_quadruples import certify_candidate

        a, b, c, d, e, f = candidate
        print("Primitive counterexample:", certify_candidate((f, a, b, c), (d, e)))
        return
    if args.audit_window:
        expected = audit(report["first_f"], report["last_f"])
        differences = {key: (report[key], value) for key, value in expected.items() if report[key] != value}
        if differences:
            raise ArithmeticError(f"independent counters disagree: {differences}")
        print("Independent window counters agree.")
    else:
        print("No candidate recorded in the searched interval.")


if __name__ == "__main__":
    main()
