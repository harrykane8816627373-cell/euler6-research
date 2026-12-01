#!/usr/bin/env python3
"""Generate exact non-equal common bases by moving the main-term ratio."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path

from sympy import jacobi_symbol, primerange

from search_conic_pencil import add_points, square_root
from verify_equal_leg_cubic_seeds import SMALL_PRIMES, diagonal_local, valuation_unit


def elliptic_seed(tau):
    T = tau*tau
    lead = (T+2)*(T-1)
    c1, c2 = (T+2)*(2*T+1), (T-1)*(1-T)
    coeffs = (c1+c2, c1*c2, 0)
    point = (lead*T, lead*tau*(T*T+T+1))
    x, y = point
    assert y*y == x*(x+c1)*(x+c2)
    double_x = add_points(coeffs, point, point)[0]
    assert double_x == (T*T-1)**2/(4*T)
    size = tau.denominator
    assert (9*size**4*double_x+3*size**4*coeffs[0]).denominator > 1
    return lead, coeffs, point


def recover(tau, lead, point):
    A = point[0]/lead
    T = tau*tau
    if not 0 < A < 1 or A == T:
        return None
    a = square_root(A)
    m_over_n = square_root(((T-1)*A+2*T+1)/((T+2)*A+1-T))
    S = square_root(1+T)
    assert a and m_over_n and S
    C, S = tau/S, 1/S
    M = m_over_n*m_over_n
    H = (M+2)*A+2*M+1
    J = (2*M+1)*A+M-1
    I = (1-M)*A+M+2
    assert m_over_n != 1 and J/H == C*C and I/H == S*S and C*C+S*S == 1
    p, q = tau.numerator, tau.denominator
    fixed = p**4+p*p*q*q+q**4
    r, d = a.numerator, a.denominator
    coefficients = (fixed*(q*q+2*p*p), fixed*(2*q*q+p*p), r**6-d**6)
    common = gcd(*coefficients)
    return a, m_over_n, (C, S), tuple(x//common for x in coefficients)


def cyclotomic_jacobi(a, coefficients):
    r, s = a.numerator, a.denominator
    left, right, _ = coefficients
    rows = []
    # Outside 2 and 3 these four pieces are pairwise coprime. Strip
    # all coefficient primes before applying the unit character.
    for part in (s-r, s+r, s*s-r*s+r*r, s*s+r*s+r*r):
        while (g := gcd(part, 6*left*right)) != 1:
            part //= g
        rows.append(int(jacobi_symbol(-left*right, part)))
    return rows


def run(source, multiples, prime_bound):
    ratios = [Fraction(r["a"], r["b"]) for r in source["everywhere_local"]]
    ratios = tuple(dict.fromkeys((*ratios, Fraction(3, 4), Fraction(5, 12), Fraction(7, 24),
                                 Fraction(9, 40), Fraction(20, 21))))
    counts = Counter()
    survivors = []
    example = None
    for tau in ratios:
        lead, coeffs, P = elliptic_seed(tau)
        Q = None
        for n in range(1, multiples+1):
            Q = add_points(coeffs, Q, P)
            if n == 1 or n % 2 == 0:
                continue
            base = recover(tau, lead, Q)
            if base is None:
                continue
            a, ratio, circle, diagonal = base
            bad = next((p for p in SMALL_PRIMES if not diagonal_local(diagonal, p)), None)
            counts[str(bad) if bad else "passes_small_primes"] += 1
            if tau == Fraction(7, 24) and n == 3:
                example = {"tau": str(tau), "multiple": n, "a": str(a), "m_over_n": str(ratio),
                           "circle": list(map(str, circle)), "first_small_failure": bad}
            if bad:
                continue
            jacobi = cyclotomic_jacobi(a, diagonal)
            bad = next((p for p in map(int, primerange(401, prime_bound+1))
                        if not diagonal_local(diagonal, p)), None)
            survivors.append({"tau": str(tau), "multiple": n, "a": str(a), "m_over_n": str(ratio),
                              "circle": list(map(str, circle)), "diagonal": diagonal,
                              "cyclotomic_jacobi": jacobi, "first_additional_failure": bad,
                              "valuations_at_failure": [valuation_unit(c, bad)[0] for c in diagonal] if bad else None,
                              "status": "excluded" if bad or -1 in jacobi else "unresolved outside probe primes"})
    return {"fixed_circle_ratios": len(ratios), "max_odd_multiple": multiples,
            "first_failed_small_prime_counts": counts, "non_equal_bases_in_box": sum(counts.values()),
            "example": example, "expanded_prime_bound": prime_bound, "after_small_prime_sieve": survivors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("local_certificate", type=Path)
    parser.add_argument("--multiples", type=int, default=13)
    parser.add_argument("--prime-bound", type=int, default=100000)
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    result = run(json.loads(args.local_certificate.read_text(encoding="utf-8")), args.multiples, args.prime_bound)
    args.json.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(f"{result['non_equal_bases_in_box']} exact non-equal bases; "
          f"{len(result['after_small_prime_sieve'])} pass small-prime tests.")


if __name__ == "__main__":
    main()
