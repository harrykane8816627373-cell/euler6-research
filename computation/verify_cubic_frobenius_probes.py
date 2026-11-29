#!/usr/bin/env python3
"""Check finite trace-cubic tables for sixth-power sums and differences."""

import argparse
from collections import defaultdict
from math import gcd


PROBES = (43, 79, 127, 163, 211)


def cubic_roots(m, z, p):
    return tuple(t for t in range(p) if (t**3 - 3 * m * t - 2 * z) % p == 0)


def sixth_power_roots(p):
    roots = defaultdict(list)
    for x in range(p):
        roots[pow(x, 6, p)].append(x)
    return dict(roots)


def sum_root_counts(D, p, sixths):
    """Return every trace-cubic root count for ordered integral residues."""
    counts = set()
    for first, r_values in sixths.items():
        for r in r_values:
            for s in sixths.get((D - first) % p, ()):
                counts.add(len(cubic_roots(-r * r, s**3, p)))
    return counts


def compare_probe(F, A, p):
    """Compare at a prime p = 3 mod 4 after removing the forced common p-power."""
    if p <= 3 or p % 4 != 3:
        raise ValueError("expected a prime p > 3 congruent to 3 modulo 4")
    if not F > A > 0 or gcd(F, A) != 1:
        raise ValueError("expected coprime integers with F > A > 0")
    D = F**6 - A**6
    exponent = 0
    while D % p == 0:
        D //= p
        exponent += 1
    if exponent % 6:
        return "no local pair"
    if pow(-3 * D, (p - 1) // 2, p) != 1:
        return "quadratic mirror does not split"
    counts = sum_root_counts(D % p, p, sixth_power_roots(p))
    if not counts:
        return "no local pair"
    expected = 3 if exponent else len(cubic_roots(A * A, F**3, p))
    return expected, counts


def verify_43_table():
    p = 43
    sixths = sixth_power_roots(p)
    assert set(sixths) == {0, 1, 4, 11, 16, 21, 35, 41}
    rows = {}
    for D in {x * x % p for x in range(1, p)}:
        if counts := sum_root_counts(D, p, sixths):
            rows[D] = counts
    assert rows == {
        **{D: {3} for D in sixths if D},
        **{D: {0} for D in (9, 13, 14, 15, 17, 25, 36)},
    }
    assert set(sixths[16]) == {5, 8, 13, 30, 35, 38}
    assert all(len(cubic_roots(1, F**3, p)) == 3 for F in sixths[16])
    assert {pair for pair in ((a, (15 - a) % p) for a in sixths) if pair[1] in sixths} == {
        (4, 11), (11, 4),
    }
    assert compare_probe(1 + 24 * 43**6, 1, p) == (3, {0})
    for F in (6, 12):
        assert compare_probe(F, 1, 79) == (0, {3})
    print("Verified the complete square-residue table at 43 and opposite probes at 79.")


def verify_local_witness():
    F, A = 11577313, 11569537
    R = F**6 - A**6
    assert gcd(F, A) == 1 and A % 7 == 0 and F % 7 != 0
    assert R % 2**6 == R % 3**6 == 0 and R % 2**7 != 0 and R // 3**6 % 9 == 1
    rows = (
        (127, 124, (34, 100, 120), {(2, 122), (122, 2)}),
        (163, 88, (91, 110, 125), {(115, 136), (136, 115)}),
        (211, 4, (131, 139, 152), {(64, 151), (71, 144), (144, 71), (151, 64)}),
    )
    for p, residue, roots, pairs in rows:
        assert R % p == residue and cubic_roots(A * A, F**3, p) == roots
        sixths = sixth_power_roots(p)
        assert pairs == {(x, (residue - x) % p) for x in sixths if (residue - x) % p in sixths}
        assert compare_probe(F, A, p) == (3, {0})
    print("Verified three independent prime checks of the Frobenius split types on the sample ray.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ray", type=int, nargs=2, metavar=("F", "A"))
    args = parser.parse_args()
    if args.ray is None:
        verify_43_table()
        verify_local_witness()
        return
    F, A = args.ray
    if not F > A > 0 or gcd(F, A) != 1:
        parser.error("expected coprime integers with F > A > 0")
    for p in PROBES:
        print(f"p={p}: {compare_probe(F, A, p)}")


if __name__ == "__main__":
    main()
