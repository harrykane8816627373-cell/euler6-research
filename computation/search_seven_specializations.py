#!/usr/bin/env python3
"""Test five-term specializations obtained by retaining three of seven terms."""

import argparse
import csv
import subprocess
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path
from time import perf_counter

from sympy import primerange

from verify_eisenstein_lifts import lifting_classes
from verify_k3_exact import checked_factorization, valuation
from verify_primitive_rows import equations, lift_system, solve_affine


def source_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = {tuple(map(int, row)) for row in list(csv.reader(stream))[1:]}
    for f, *terms in sorted(rows):
        if len(terms) != 7 or min(terms) <= 0 or f <= 0 or sum(a**6 for a in terms) != f**6:
            raise ValueError(f"invalid seven-term identity for f={f}")
        yield f, terms


def local_tables():
    moduli = [(2, 8), (3, 27)]
    moduli.extend((int(p), int(p)) for p in primerange(5, 421) if p % 4 == 3)
    for p, modulus in moduli:
        all_powers = {pow(x, 6, modulus) for x in range(modulus)}
        unit_powers = {pow(x, 6, modulus) for x in range(modulus) if x % p}
        yield p, modulus, {(a+b) % modulus for a, b in product(unit_powers, all_powers)}


def passes_small_primes(value, tables):
    for p, modulus, allowed in tables:
        exponent = valuation(value, p)
        if value//p**(exponent-exponent % 6) % modulus not in allowed:
            return False
    return True


def has_two_isogeny_class(D, *, factorization=None):
    _, primes, matrix, extra = lift_system(D,factorization=factorization)
    rows, targets = equations(matrix, extra)
    solution = solve_affine(rows, targets, len(primes))
    return solution is not None and (any(solution[0]) or bool(solution[1]))


def certify_primes(primes, gp):
    vector = ",".join(map(str, sorted(primes)))
    program = f"v=[{vector}]; if(!vecprod(apply(isprime,v)),quit(1)); print(\"PRIMES CERTIFIED\"); quit(0);\n"
    result = subprocess.run([gp, "-fq"], input=program, text=True, capture_output=True, check=True)
    if result.stdout.strip() != "PRIMES CERTIFIED" or result.stderr.strip():
        raise ArithmeticError("PARI/GP did not certify the prime factors")


def search(path, gp):
    start = perf_counter()
    rows = list(source_rows(path))
    tables = list(local_tables())
    small_survivors = []
    trials = 0
    for f, terms in rows:
        for kept in sorted(set(combinations(sorted(terms), 3))):
            trials += 1
            value = f**6 - sum(a**6 for a in kept)
            if passes_small_primes(value, tables):
                small_survivors.append((f, kept, value))
    after_small = perf_counter()

    all_primes = set()
    local_survivors = []
    for f, kept, value in small_survivors:
        factors = checked_factorization(value)
        all_primes.update(factors)
        sixth_free = {p: e % 6 for p, e in factors.items() if e % 6}
        if not any(p % 4 == 3 for p in sixth_free):
            local_survivors.append((f, kept, sixth_free, prod(p**e for p, e in sixth_free.items()), value))
    certify_primes(all_primes, gp)
    after_factor = perf_counter()

    surviving_matrix = 0
    remaining = []
    for f, kept, factors, D, value in local_survivors:
        if D == 2:
            lo = 1
            hi = f
            while lo < hi:
                mid = (lo+hi)//2
                if 2*mid**6 < value:
                    lo = mid+1
                else:
                    hi = mid
            if sum(a**6 for a in (*kept, lo, lo)) != f**6:
                raise ArithmeticError("the equal-term lift did not satisfy the original equation")
            divisor = gcd(f, *kept, lo)
            print("Verified primitive counterexample:", tuple(a//divisor for a in (*kept, lo, lo, f)))
            continue
        surviving_matrix += has_two_isogeny_class(D)
        if any(lifting_classes(factors)):
            remaining.append((f, kept, D))
    elapsed = perf_counter()
    print(f"source identities={len(rows)}; choices={trials}; small-prime survivors={len(small_survivors)}")
    print(f"everywhere local={len(local_survivors)}; two-isogeny survivors={surviving_matrix}; Eisenstein survivors={len(remaining)}")
    print(f"seconds: small={after_small-start:.3f}; exact factor stage={after_factor-after_small:.3f}; global sieves={elapsed-after_factor:.3f}")
    for row in remaining:
        print("Requires a rational two-summand lift:", row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp", help="PARI/GP executable for rigorous primality certification")
    parser.add_argument("--seeds", type=Path, default=Path(__file__).with_name("data")/"seven_term_seeds.csv")
    args = parser.parse_args()
    search(args.seeds, args.gp)


if __name__ == "__main__":
    main()
