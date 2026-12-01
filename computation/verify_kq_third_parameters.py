#!/usr/bin/env python3
"""Certify surviving third-multiple scales from the finite-field parameter search."""

import argparse
import csv
import json
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import factorint, isprime, jacobi_symbol, primerange

from search_kq_reciprocal_indices import orbit, local_reciprocity
from verify_eisenstein_lifts import UNITS, conjugate, multiply, norm, split_factor
from verify_equal_leg_cubic_seeds import SMALL_PRIMES, diagonal_local, factors
from verify_k3_cubic_rank import inert_cube_log
from verify_kq_rank_queue import screen


F = ((1, 0, 3, -4, 3, 0, 1), (1, 0, 3, 4, 3, 0, 1))
G = ((1, -4, 11, -4, 11, -4, 1), (1, 4, 11, 4, 11, 4, 1))
H = ((1, -2, -1, -8, -1, -2, 1), (1, 2, -1, 8, -1, 2, 1))


def form(p, q, coeff):
    value = coeff[0]
    q_power = 1
    for c in coeff[1:]:
        q_power *= q
        value = p*value+c*q_power
    return value


def right_blocks(p, q, translated):
    t, u = p*p, q*q
    K, U, V = t*t+t*u+u*u, u+2*t, 2*u+t
    named = {label: form(p, q, values)
             for label, values in zip(("F-", "F+", "G-", "G+"), F+G)}
    if translated:
        num = form(t, u, (1, 9, 3, -1))
        den = form(t, u, (-1, 3, 9, 1))
        named.update({"q-p": q-p, "q+p": q+p, "L": t*t+4*t*u+u*u,
                      "p^2": t, "q^2": u, "hypotenuse^2": t+u, "72": 72})
        assert den**6-num**6 == prod(named.values())
        co = (K*U, K*V, -prod(named.values()))
    else:
        num = p*form(t, u, (1, 1, 7, 3))
        den = q*form(t, u, (3, 7, 1, 1))
        named.update({"q-p": q-p, "q+p": q+p,
                      "H-": form(p, q, H[0]), "H+": form(p, q, H[1])})
        assert den**6-num**6 == K*prod(named.values())
        co = (U, V, -prod(named.values()))
    assert gcd(num, den) == 1
    return Fraction(abs(num), abs(den)), co, named, (U, V, K)


def strip_integer(value, fixed):
    value = abs(value)
    while (g := gcd(value, fixed)) > 1:
        value //= g
    return value


def eisenstein_forms(p, q):
    return {
        "F-": (p**3+q**3, p*q*(p-q)),
        "F+": (p**3-q**3, p*q*(p+q)),
        "G-": (p**3-2*p*p*q+2*p*q*q-q**3, p*q*(p+q)),
        "G+": (p**3+2*p*p*q+2*p*q*q+q**3, p*q*(p-q)),
    }


def remove_eisenstein(value, support):
    for q in sorted(support):
        if q == 3:
            divisors = ((1, -1),)
        elif q % 3 == 1:
            pi, _ = split_factor(q)
            divisors = (pi, conjugate(pi))
        else:
            divisors = ((q, 0),)
        for divisor in divisors:
            d = norm(divisor)
            while True:
                a, b = multiply(value, conjugate(divisor))
                if a % d or b % d:
                    break
                value = a//d, b//d
    return value


def exact_cubic_log(value, support, a_support):
    z = remove_eisenstein(value, support)
    unit = next(u for u in UNITS if tuple(i % 3 for i in multiply(z, u)) == (2, 0))
    z = multiply(z, unit)
    total = 0
    for q, e in a_support.items():
        if q % 3 == 2:
            total += e*inert_cube_log(z, q)
        else:
            _, t = split_factor(q)
            for r in (t, -1-t):
                result = pow((z[0]+z[1]*r) % q, (q-1)//3, q)
                total += e*(1, r % q, r*r % q).index(result)
    return total % 3


def certified_blocks(named, bound):
    support = set()
    inconclusive = []
    for name, value in named.items():
        factors_found = factorint(abs(value), limit=bound)
        assert prod(int(p)**int(e) for p, e in factors_found.items()) == abs(value)
        for p in factors_found:
            if p < 2**64 and isprime(p):
                support.add(int(p))
            else:
                inconclusive.append([name, int(p).bit_length()])
    return support, inconclusive


def verify_row(case, raw, extra_primes, factor_bound, gp):
    translated, i, j, p, q = case
    a, co, named, (U, V, K) = raw
    row = {"i": i, "j": j, "tau": [p, q], "translated": bool(translated)}
    if not 0 < a < 1:
        return row | {"status": "outside_positive_chart"}
    bad = next((l for l in SMALL_PRIMES if not diagonal_local(co, l)), None)
    if bad:
        return row | {"status": "small_local_failure", "prime": bad}
    fixed = set(factors(U)) | set(factors(V))
    if translated:
        fixed.update(factors(p*p+p*q+q*q))
        fixed.update(factors(p*p-p*q+q*q))
    bad = next((l for l in sorted(fixed) if not diagonal_local(co, l)), None)
    if bad:
        return row | {"status": "fixed_prime_failure", "prime": bad}
    whole_symbols = local_reciprocity(orbit(Fraction(p, q)), 3, compiled=False, translated=bool(translated))
    assert whole_symbols is not None and whole_symbols["fixed_prime_failure"] is None
    row["whole_norm_symbols"] = whole_symbols

    residue = 6*co[0]*co[1]
    quadratic = {label: int(jacobi_symbol(-U*V, strip_integer(value, residue)))
                 for label, value in named.items()}
    values = eisenstein_forms(p, q)
    exp = Counter(factors(U))+Counter(factors(V))+Counter(factors(V))
    cubic = {}
    for label, (r, t) in values.items():
        assert r*r+3*t*t == named[label]
        cubic[label] = exact_cubic_log((r+t, 2*t), fixed|{2,3}, exp)
    row.update({"split_quadratic": quadratic, "split_cubic": cubic})
    if (-1 in quadratic.values() or any(cubic.values()) or
            -1 in whole_symbols["quadratic"] or any(whole_symbols["cubic"])):
        return row | {"status": "reciprocity_failure"}
    bad = next((l for l in extra_primes if not diagonal_local(co, l)), None)
    if bad:
        return row | {"status": "additional_prime_failure", "prime": bad}

    support, unknown = certified_blocks(named, factor_bound)
    bad = next((l for l in sorted(support) if not diagonal_local(co, l)), None)
    if bad:
        return row | {"status": "factor_local_failure", "prime": bad}
    row.update({"a": [a.numerator, a.denominator], "coefficients": co, "unresolved_block_factors": unknown})
    if unknown:
        return row | {"status": "factorization_incomplete"}

    row["status"] = "everywhere_local"
    if gp:
        row["global_elliptic_screen"] = screen({"a": a.numerator, "b": a.denominator,
            "U": co[0], "V": co[1], "W": -co[2]}, gp, 12, 128000000)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidates", type=Path)
    parser.add_argument("--extra-prime", type=int, default=100000)
    parser.add_argument("--factor-bound", type=int, default=100000)
    parser.add_argument("--gp")
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    extra = tuple(map(int, primerange(401, args.extra_prime+1)))
    text = args.candidates.read_bytes()
    decoded = text.decode("utf-16" if text.startswith(b"\xff\xfe") else "utf-8-sig")
    results = []
    for columns in csv.reader(decoded.splitlines()):
        case = tuple(map(int, columns))
        branch, i, j, p, q = case
        assert branch in (0,1) and i>j>0 and i%2==1 and j%2==0 and gcd(i,j)==1
        assert p==2*i*j and q==i*i-j*j and p<q and isqrt(p*p+q*q)==i*i+j*j
        results.append(verify_row(case, right_blocks(p,q,bool(branch)), extra, args.factor_bound, args.gp))
    counts = dict(Counter(row["status"] for row in results))
    out = {"extra_prime_bound": args.extra_prime, "trial_factor_bound": args.factor_bound,
           "counts": counts, "rows": results}
    args.json.write_text(json.dumps(out, indent=2)+"\n", encoding="utf-8")
    print(counts)


if __name__ == "__main__":
    main()
