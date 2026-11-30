#!/usr/bin/env python3
"""Match archived first-layer residuals to independently enumerated right-hand ratios."""

import argparse
import csv
import json
from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path

from search_elliptic_quadruples import certify_candidate, residual_candidates, sixth_pair
from sieve_gaussian_ratio_lattices import integer_signature


DATA = Path(__file__).with_name("data")
PRIMES = (7, 2, 3, 13, 19, 31, 43, 61, 73, 79, 109, 139, 151, 157, 181, 223, 241, 271, 283, 307)


def candidate_ids():
    with (DATA/"elliptic_residual_ecm.csv").open(encoding="utf-8", newline="") as source:
        return {tuple(int(row[key]) for key in ("seed_f", "seed_a", "seed_r", "seed_s", "multiple"))
                for row in csv.DictReader(source) if row["status"] == "unresolved factorization"}


def insert(root, identifier, value):
    for prime in PRIMES:
        root = root.setdefault(integer_signature(value, prime), {})
    root.setdefault("items", []).append(identifier)


def lookup(root, value):
    for prime in PRIMES:
        root = root.get(integer_signature(value, prime))
        if root is None:
            return ()
    return root["items"]


def select_residuals(index_count):
    marked = candidate_ids()
    left = {}
    seed_source = DATA/"seven_term_seeds.csv"
    for candidate in residual_candidates(seed_source, index_count, Counter()):
        identifier = (*candidate.seed, candidate.multiple)
        if identifier in marked or candidate.multiple > 15:
            left[identifier] = candidate
    missing = marked - left.keys()
    if missing:
        for candidate in residual_candidates(seed_source, 7, Counter()):
            identifier = (*candidate.seed, candidate.multiple)
            if identifier in missing:
                left[identifier] = candidate
    if not marked <= left.keys():
        raise ArithmeticError("regeneration did not cover all marked input rows")
    return left, marked


def run(height, index_count):
    left, marked = select_residuals(index_count)
    root = {}
    for identifier, candidate in left.items():
        insert(root, identifier, candidate.residual)

    positive = 164634913
    sample = 44**6 + 117**6
    control = {}
    insert(control, "control", positive)
    result = sixth_pair(positive, [(Fraction(44, 117), sample)])
    if lookup(control, sample) != ["control"] or result != (Fraction(44, 5), Fraction(117, 5)):
        raise ArithmeticError("exact join lost the denominator control")

    powers = [i**6 for i in range(height+1)]
    hits = []
    pairs = matched = 0
    for a in range(1, height+1):
        for b in range(1, a+1):
            if gcd(a, b) != 1:
                continue
            pairs += 1
            value = powers[a] + powers[b]
            for identifier in lookup(root, value):
                matched += 1
                candidate = left[identifier]
                pair = sixth_pair(candidate.residual, [(Fraction(a, b), value)])
                if pair is not None:
                    hits.append(certify_candidate(candidate.coordinates, pair))
    return {"height": height, "latest_odd_multiple": 2*index_count + 1, "archived_residuals": len(marked),
            "new_residuals": len(left) - len(marked), "distinct_residuals": len({c.residual for c in left.values()}),
            "local_primes": PRIMES, "primitive_right_ratios": pairs, "pairs_passing_local_keys": matched,
            "primitive_counterexamples": hits}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=4000)
    parser.add_argument("--index-count", type=int, default=11)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    if args.height < 1:
        parser.error("height must be positive")
    if args.index_count < 7:
        parser.error("index count must be at least seven to cover the archived multiples")
    report = run(args.height, args.index_count)
    data = json.dumps(report, indent=2) + "\n"
    if args.report:
        args.report.write_text(data, encoding="utf-8")
    print(data, end="")


if __name__ == "__main__":
    main()
