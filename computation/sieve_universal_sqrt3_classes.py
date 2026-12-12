"""Certify obstructions independent of the right cube class, in Z[sqrt(3)]."""

import argparse
import json
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path

from certify_sqrt3_weighted_joins import (
    DYADIC_RAMIFIED,
    EPS,
    mul3,
    mul3_mod,
    pow3,
    pow3_mod,
    sqrt3_split,
)
from exclude_weighted_families import verify as verify_families
from reverse_projective_blocks import certified_prime
from search_compact_sqrt3_joins import DATA, collect_compact_seeds
from sympy import factorint


@cache
def real_residues(p):
    cubes = {pow(x, 3, p) for x in range(p)}
    powers = {pow3_mod(v, 6, p) for v in [(t, 1) for t in range(p)] + [(1, 0)]}
    return {
        g
        for g in product(range(p), repeat=2)
        if any(mul3_mod(g, z, p)[0] in cubes and mul3_mod(g, z, p) != (0, 0) for z in powers)
    }


@cache
def split(q):
    return sqrt3_split(q)


def candidates(M, primes):
    assert M == 2 * prod(primes) and len(set(primes)) == len(primes)
    assert M % 9 == 2 and M % 7 == 2 and all(p % 12 == 1 for p in primes)
    factors = [split(p) for p in primes]
    bad = Counter()
    keep = []
    for signs in product((1, -1), repeat=len(primes)):
        base = DYADIC_RAMIFIED
        tests = []
        for p, (a, b), sgn in zip(primes, factors, signs, strict=True):
            base = mul3(base, (a, sgn * b))
            tests.append((p, a * pow(sgn * b, -1, p) % p))
        for k in range(6):
            g = mul3(base, pow3(EPS, k))
            assert g[0] ** 2 - 3 * g[1] ** 2 == -M
            if g[0] % 9 not in (1, 8):
                bad["real_mod9"] += 1
                continue
            fail = next(
                (p for p, r in tests if pow((g[0] + r * g[1]) * pow(2, -1, p), (p - 1) // 3, p) != 1),
                None,
            )
            if fail is not None:
                bad["conjugate"] += 1
                continue
            if (g[0] % 7, g[1] % 7) not in real_residues(7):
                bad["real_mod7"] += 1
                continue
            keep.append((k, signs, g))
    assert sum(bad.values()) + len(keep) == 6 * (2 ** len(primes))
    return keep, bad


def verify(data, blocked):
    seen = set()
    for u, v, d, M, ps in data["excluded"]:
        assert M not in seen and M not in blocked
        assert 0 < u < v and d > 0 and gcd(u, v) == 1 and u**6 + v**6 == M * d**6
        assert all(certified_prime(p) for p in ps)
        assert not candidates(M, ps)[0]
        seen.add(M)
    assert len(seen) == data["count"]
    assert 5**6 + 17**6 + 43**6 == 3 * 45991**2
    keep, _ = candidates(24153194, [13, 61, 97, 157])
    assert keep and 24153194 not in seen
    positive = 0
    for t in json.loads((DATA / "pythagorean_cube_classes_60000.json").read_text(encoding="utf-8"))[
        "triples"
    ]:
        assert sum(x**6 for x in t["three_terms"]) == 3 * t["W"] ** 2
        for u, v in combinations(t["three_terms"], 2):
            M = u**6 + v**6
            fac = factorint(M // 2)
            if M == 2 or any(e != 1 or p % 12 != 1 for p, e in fac.items()):
                continue
            assert candidates(M, sorted(fac))[0] and M not in seen and M not in blocked
            positive += 1
    assert positive == 66
    print("verified additional families", len(seen), "positive pair controls", positive, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    dst = ap.add_mutually_exclusive_group(required=True)
    dst.add_argument("--out", type=Path)
    dst.add_argument("--verify", type=Path)
    args = ap.parse_args()
    prior = json.loads((DATA / "weighted_family_witnesses.json").read_text(encoding="utf-8"))
    verify_families(prior)
    blocked = {r[3] for r in prior["witnesses"]}
    if args.verify:
        verify(json.loads(args.verify.read_text(encoding="utf-8")), blocked)
        return
    seeds = [
        r
        for r in collect_compact_seeds(900, 26)
        if r["M"] <= 10**19 and all(e == 1 for e in r["fac"].values())
    ]
    assert len(seeds) == prior["sample_size"] and blocked <= {r["M"] for r in seeds}
    excluded = []
    histogram = Counter()
    for s in seeds:
        M = s["M"]
        if M in blocked:
            continue
        ps = sorted(s["fac"])
        keep, _ = candidates(M, ps)
        histogram[len(keep)] += 1
        if not keep:
            excluded.append([s["u0"], s["v0"], s["d"], M, ps])
    out = {
        "bounds": prior["bounds"],
        "input": len(seeds) - len(blocked),
        "counts_by_surviving_classes": dict(sorted(histogram.items())),
        "count": len(excluded),
        "columns": ["u0", "v0", "d", "M", "odd_prime_factors"],
        "excluded": excluded,
    }
    verify(out, blocked)
    print(histogram)
    rows = ",\n".join("    " + json.dumps(row) for row in out.pop("excluded"))
    args.out.write_text(
        json.dumps(out, indent=2)[:-2] + ',\n  "excluded": [\n' + rows + "\n  ]\n}\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
