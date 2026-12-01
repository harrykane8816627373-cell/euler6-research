#!/usr/bin/env python3
"""Audit a three-coordinate residual box and descend its everywhere-local fibers."""

import argparse
import csv
import hashlib
import json
import subprocess
from collections import Counter
from functools import cache
from math import gcd, isqrt, prod
from pathlib import Path
from zipfile import ZipFile

from sympy import factorint, isprime, primerange

from verify_eisenstein_lifts import first_extra_obstruction, good_prime_test, lifting_classes


LOCAL_PRIMES = tuple(int(p) for p in primerange(7, 401) if p % 4 == 3)
EXTRA_PRIMES = tuple(int(p) for p in primerange(23, 200))


def valuation_unit(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e, n


@cache
def residue_sums(p):
    powers = {pow(x, 6, p) for x in range(p)}
    return {(x+y) % p for x in powers for y in powers}


def local_failure(n, factors):
    e, u = valuation_unit(n, 2)
    if not ((e % 6 == 0 and u % 8 == 1) or (e % 6 == 1 and u % 4 == 1)):
        return 2
    e, u = valuation_unit(n, 3)
    if e % 6 or u % 9 not in (1, 2):
        return 3
    for p, e in sorted(factors.items()):
        if p % 4 == 3 and e % 6:
            return p
    return next((p for p in LOCAL_PRIMES if valuation_unit(n, p)[1] % p not in residue_sums(p)), None)


def positive_integer_cube_pairs(n, factors):
    divisors = [1]
    for p, e in factors.items():
        divisors = [d*p**i for d in divisors for i in range(e+1)]
    for s in divisors:
        if not n < s**3 <= 4*n:
            continue
        d2, remainder = divmod(4*(n//s)-s*s, 3)
        if remainder:
            continue
        d = isqrt(d2)
        if d*d == d2 and (s-d) % 2 == 0 and s > d:
            pair = (s-d)//2, (s+d)//2
            assert sum(x**3 for x in pair) == n
            yield pair


def factor_in_gp(values, executable):
    code = []
    for start in range(0, len(values), 500):
        batch = values[start:start+500]
        code.append(f"ns={batch};for(i=1,#ns,f=factor(ns[i]);"
                    "for(j=1,matsize(f)[1],if(f[j,1]>=2^64 && !isprime(f[j,1]),error(\"uncertified factor\")));"
                    "print([ns[i],vector(matsize(f)[1],j,[f[j,1],f[j,2]])]));")
    code.append("quit")
    result = subprocess.run([executable, "-q", "-f", "-s", "128000000"], check=True,
                            input="\n".join(code)+"\n", text=True, capture_output=True)
    if result.stderr:
        raise ArithmeticError(result.stderr)
    factors = {}
    for line in result.stdout.splitlines():
        n, f = json.loads(line)
        factors[n] = dict(f)
    if sorted(factors) != values:
        raise ArithmeticError("GP did not return complete factorizations")
    return factors


def read_zip(path, rows):
    archive_stem = "euler6_unweighted_joint_followup"
    with ZipFile(path) as archive:
        csv_data = archive.read(archive_stem+"/results/local_three_1000.csv").decode("ascii")
        audit = json.loads(archive.read(archive_stem+"/results/local_three_1000_audit.json"))
    assert [tuple(map(int, r)) for r in csv.reader(csv_data.splitlines())] == rows
    by_row = {tuple(r["row"]): r for r in audit["survivors"]+audit["excluded"]}
    assert set(by_row) == set(rows)
    factors = {row[-1]: {int(p): e for p, e in obj["factors"].items()} for row, obj in by_row.items()}
    return factors, {tuple(r["row"]) for r in audit["survivors"]}


def checked_rows(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = [tuple(map(int, row)) for row in csv.reader(stream)]
    assert rows and len(rows) == len(set(rows))
    for f, a, b, c, n in rows:
        assert 1 <= a <= b <= c < f <= 4000 and n == f**6-a**6-b**6-c**6 > 0
        assert gcd(f, 42) == 1
        assert all(sum(x % p != 0 for x in (a, b, c)) <= 1 for p in (2, 3, 7))
    return rows


def descend(factors):
    reduced = {p: e % 6 for p, e in factors.items() if e % 6}
    d = prod(p**e for p, e in reduced.items())
    count = 0
    old_survivors = []
    for linear, support, seed in lifting_classes(reduced):
        count += 1
        if first_extra_obstruction(reduced, linear, seed) is not None:
            continue
        failure = next((p for p in EXTRA_PRIMES if d % p and not good_prime_test(linear, seed, p)), None)
        old_survivors.append({"linear": linear, "oriented_support": support, "seed": seed,
                              "extra_prime": failure})
    if not count:
        return "support", []
    if not old_survivors:
        return "original_extra_primes", []
    if all(row["extra_prime"] for row in old_survivors):
        return "additional_primes", old_survivors
    return "unresolved", old_survivors


def report(path, zip_path, gp):
    rows = checked_rows(path)
    values = sorted({r[-1] for r in rows})
    expected = None
    if zip_path:
        all_factors, expected = read_zip(zip_path, rows)
    elif gp:
        all_factors = factor_in_gp(values, gp)
    else:
        all_factors = {n: {int(p): int(e) for p, e in factorint(n).items()} for n in values}
    for n, factors in all_factors.items():
        if not gp and any(p >= 2**64 for p in factors):
            raise ValueError("use --gp for a proven factorization above the 64-bit primality range")
        assert all(1 < p and e > 0 and isprime(p) for p, e in factors.items())
        assert prod(p**e for p, e in factors.items()) == n

    failures = {n: local_failure(n, all_factors[n]) for n in values}
    adelic_rows = [row for row in rows if failures[row[-1]] is None]
    if expected is not None:
        assert set(adelic_rows) == expected
    local_counts = Counter(failures[row[-1]] for row in rows if failures[row[-1]] is not None)
    representative = {row[-1]: row for row in adelic_rows}

    descent_counts = Counter()
    extra = []
    cube_sums = []
    for n, row in sorted(representative.items()):
        factors = all_factors[n]
        stage, classes = descend(factors)
        descent_counts[stage] += 1
        if classes:
            extra.append({"row": row, "factors": factors, "stage": stage, "classes": classes})
        pairs = list(positive_integer_cube_pairs(n, factors))
        if pairs:
            cube_sums.append({"row": row, "pairs": pairs})
    totals = {"csv_rows": len(rows), "distinct_residuals": len(values), "all_local_rows": len(adelic_rows),
              "all_local_residuals": len(representative),
              "local_first_failure_counts_through_400": {p: count for p, count in sorted(local_counts.items()) if p <= 400},
              "local_first_failures_at_larger_primes": sum(count for p, count in local_counts.items() if p > 400),
              "descent": dict(sorted(descent_counts.items())), "after_original_prime_sieve": extra,
              "positive_integer_cube_sums": cube_sums}
    serialized = "\n".join(",".join(map(str, row)) for row in rows)+"\n"
    totals["canonical_csv_sha256"] = hashlib.sha256(serialized.encode("ascii")).hexdigest()
    return totals


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="output of search_joint_residuals")
    parser.add_argument("--archive", type=Path, help="compare against the attachment's f <= 1000 data")
    parser.add_argument("--gp", help="PARI/GP executable for factorization without an attachment")
    parser.add_argument("--json", type=Path, help="write the certificate")
    args = parser.parse_args()
    cert = report(args.csv, args.archive, args.gp)
    rendered = json.dumps(cert, indent=2) + "\n"
    if args.json:
        args.json.write_text(rendered, encoding="utf-8")
    print(f"{cert['csv_rows']} rows, {cert['all_local_rows']} everywhere local, {cert['descent']}")


if __name__ == "__main__":
    main()
