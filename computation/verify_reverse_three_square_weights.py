"""Verify exact signed/positive sixth-power comparisons from the native direction scan."""

import argparse
import csv
import json
from fractions import Fraction
from math import gcd, isqrt
from pathlib import Path

from search_elliptic_quadruples import certify_candidate
from sympy import integer_nthroot


def check(counts, records):
    squares, comparisons, solutions = [], [], []
    for kind, F, A, B, *tail in records:
        assert 0 < A < F <= counts["height"] and 0 < B < F and gcd(A, B, F) == 1
        assert gcd(F, 42) == 1 and A % 7 and B % 7 == 0
        R = F**6 - A**6 - B**6
        assert R > 0 and R % (3 * 42**6) == 0
        if kind == "square":
            (W,) = tail
            assert W > 0 and 3 * W * W == R and isqrt(R // 3) == W
            squares.append([F, A, B, W, F**2 == A**2 + B**2])
            continue
        assert kind in ("miss", "join")
        c, d, e, *scale = tail
        assert 0 < c <= d <= e <= counts["triple_bound"] and gcd(c, d, e) == 1 and gcd(c * d * e, 42) == 1
        t = Fraction(R, c**6 + d**6 + e**6)
        h, ok_h = integer_nthroot(t.numerator, 6)
        k, ok_k = integer_nthroot(t.denominator, 6)
        comparisons.append([F, A, B, c, d, e, str(t), bool(ok_h), bool(ok_k)])
        assert (ok_h and ok_k) == (kind == "join")
        if ok_h and ok_k:
            z = Fraction(h, k)
            assert z == Fraction(*scale)
            solutions.append(
                certify_candidate((Fraction(F), Fraction(A), Fraction(B), c * z), (d * z, e * z))
            )
    assert len(squares) == counts["exact_weights"]
    assert len(comparisons) == counts["bucket_hits"] and len(solutions) == counts["solutions"]
    assert len(set(tuple(row) for row in records)) == len(records)
    assert sum(row[-1] for row in squares) == counts["pythagorean"]
    assert len(squares) - counts["pythagorean"] == counts["nonpythagorean"]
    return {
        "counts": counts,
        "signed_squares_F_A_B_W_pythagorean": squares,
        "matches_F_A_B_c_d_e_ratio_numerator_sixth_denominator_sixth": comparisons,
        "counterexamples": solutions,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("counts", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    counts = json.loads(args.counts.read_text(encoding="utf-8-sig"))
    with args.csv.open(encoding="utf-8-sig", newline="") as f:
        data = [[kind, *map(int, row)] for kind, *row in csv.reader(f)]
    report = check(counts, data)
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(counts, report["counterexamples"])
