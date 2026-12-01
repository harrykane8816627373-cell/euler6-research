#!/usr/bin/env python3
"""Discover valuation constraints in parallel by evaluating modulo prime products."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from math import gcd, isqrt, prod
from pathlib import Path

from kq_local_points import InsufficientPrecision
from search_gaussian_multisection import exact_multiple, witness_seed
from search_gaussian_switched_slopes import WITNESSES, local_data
from verify_gaussian_multisection_modular import residue_w


OPPOSITE_WITNESSES = ((882, 21), (16758, 3))


def split_primes(limit):
    """Sieve the odd numbers up to limit, then emit p = 1 mod 4."""
    size = (limit+1)//2
    marks = bytearray(b"\1")*size
    for p in range(3, isqrt(limit)+1, 2):
        if marks[p//2]:
            start = p*p//2
            marks[start::p] = b"\0"*((size-1-start)//p+1)
    for i in range(2, size, 2):
        if marks[i]:
            yield 2*i+1


def x_multiple_mod(x, a2, a4, k, modulus):
    """Pass common factors through the projective formulas without division."""
    def double(point):
        u, v = point
        r = u*u % modulus-a4*v*v % modulus
        return r*r % modulus, 4*u*v*(u*u+a2*u*v+a4*v*v) % modulus

    def add(low, high):
        u, v = low
        r, s = high
        numerator = (u*r-a4*v*s) % modulus
        denominator = (u*s-v*r) % modulus
        return numerator*numerator % modulus, x*denominator*denominator % modulus

    low = (x, 1)
    if k == 1:
        return low
    high = double(low)
    for bit in bin(k)[3:]:
        middle = add(low, high)
        low, high = (double(low), middle) if bit == "0" else (middle, double(high))
    return low


def residual_mod(old, anchor, j, k, modulus, *, opposite=False):
    """Return raw residues of a rational numerator and denominator for D."""
    def reduce(value):
        return value.numerator*pow(value.denominator, -1, modulus) % modulus

    A = reduce(old.A0)
    h2 = reduce(old.h**2)
    inv2, inv3 = (pow(n, -1, modulus) for n in (2, 3))
    N, J = residue_w(old, anchor, j, modulus)
    h_num, h_den = h2, 1
    if opposite:
        F2_num = ((1+A*h2)*J+A*N) % modulus
        A, J, h_num, h_den = -A, F2_num, h2*J % modulus, F2_num
    C = (J+A*N)*h_den % modulus
    a = A*h_num*J % modulus
    b = (A*J-inv2*inv3*N)*h_num % modulus
    X, Z = x_multiple_mod(C, (a+b) % modulus, a*b % modulus, k, modulus)
    tn = h_num*C*Z % modulus
    td = h_den*X % modulus
    den = J*td % modulus
    mixed = (N*td+tn*J) % modulus
    delta = 3*inv2*inv2*mixed % modulus
    bracket = 25*inv3**3*delta*delta+3*(den+A*mixed)*den-inv2*N*tn*den
    return delta*bracket % modulus, pow(den, 3, modulus)


def scan_split_primes(indices, limit, batch_size, opposite=False):
    j, k = indices
    old, P = witness_seed()
    anchor = exact_multiple(old, P, 18) if j % 18 == 0 else P
    index = j//18 if j % 18 == 0 else j
    primes = split_primes(limit)
    tested = flagged = 0
    valuations, unresolved = [], []
    while batch := list(islice(primes, batch_size)):
        tested += len(batch)
        regular = [p for p in batch if old.h.denominator % p]
        modulus = prod(regular)
        n, d = residual_mod(old, anchor, index, k, modulus, opposite=opposite) if regular else (0, 0)
        suspect = gcd(n*d, modulus)
        for p in batch:
            if suspect % p and old.h.denominator % p:
                continue
            flagged += 1
            try:
                v, u, _, _ = local_data(old, P, j, k, p, p**6, opposite=opposite)
            except InsufficientPrecision:
                unresolved.append(p)
                continue
            if v % 6:
                valuations.append([p, v, u//p**(v % 6) % p])
    return {"indices": [j, k], "opposite": opposite, "tested_split_primes": tested,
            "flagged_for_padic_readout": flagged, "nonzero_valuation_mod_6": valuations,
            "unresolved_primes": unresolved}


def exact_controls():
    old, P = witness_seed()
    for opposite in (False, True):
        for j in (2, 4, 6, 18):
            for k in (1, 3, 5):
                for p in (5, 7, 13, 19, 31, 89, 109):
                    modulus = p**10
                    n, d = residual_mod(old, P, j, k, modulus, opposite=opposite)
                    if d % p:
                        v, u, _, _ = local_data(old, P, j, k, p, p**6, opposite=opposite)
                        exact_mod = n*pow(d, -1, modulus) % modulus
                        assert 0 <= v < 10
                        assert exact_mod % (p**v) == 0
                        assert exact_mod//p**v % p == u//p**(v % 6) % p
    for (j, k), opposite in witness_jobs():
        found = scan_split_primes((j, k), 350, 32, opposite)
        assert not found["unresolved_primes"]
        expected = []
        for p in split_primes(350):
            v, u, _, _ = local_data(old, P, j, k, p, p**6, opposite=opposite)
            if v % 6:
                expected.append([p, v, u//p**(v % 6) % p])
        assert expected == found["nonzero_valuation_mod_6"]


def witness_jobs():
    return [(pair, False) for pair in WITNESSES]+[(pair, True) for pair in OPPOSITE_WITNESSES]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime-bound", type=int, default=10_000_000)
    parser.add_argument("--batch-size", type=int, default=48)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    if args.prime_bound < 5 or args.batch_size < 1 or args.workers < 1:
        parser.error("prime bound at least 5 and positive batch size and worker count required")
    exact_controls()
    entries = witness_jobs()
    workers = min(args.workers, len(entries))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(scan_split_primes, pair, args.prime_bound, args.batch_size, opposite)
                for pair, opposite in entries]
        results = [job.result() for job in jobs]
    report = {"prime_bound": args.prime_bound, "batch_size": args.batch_size, "witnesses": results}
    document = json.dumps(report, indent=2)+"\n"
    if args.json:
        args.json.write_text(document, encoding="utf-8")
    print(document, end="")


if __name__ == "__main__":
    main()
