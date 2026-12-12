"""Discard entire sixth-pair weights via one nonprimary imaginary virtual unit."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from math import gcd, prod
from pathlib import Path

from audit_imaginary_weighted_joins import ANCHOR_PROGRAM
from certify_open_weighted_joins import gp_lines
from search_compact_sqrt3_joins import collect_compact_seeds
from sympy import isprime

FIND = (
    ANCHOR_PROGRAM
    + r"""
nonprimary(M)={
  my(B=bnfinit(x^2+M,1),d=B.cyc);
  if(B.zk!=[1,x],error("unexpected integral basis"));
  for(i=1,#d,if(d[i]%3==0,
    my(T=redpow(B,B.gen[i],d[i]/3),P=bnfisprincipal(B,idealpow(B,T,3),3),
       n=idealnorm(B,T),a=P[2][1],b=P[2][2]);
    if(M%gcd(a,b)==0 && a^2+M*b^2==n^3,
      for(j=4,5,if((a+j*b)%3 && (a+j*b)%9!=1 && (a+j*b)%9!=8,
        return([a,b,n,j]))));
  ));
  []
};
"""
)


def verify(report):
    seen = set()
    for u, v, d, M, factors, a, b, n, j in report["witnesses"]:
        assert M not in seen and M % 8 == 2 and M % 9 == 2
        seen.add(M)
        assert 0 < u < v and d > 0 and gcd(u, v) == 1 and u**6 + v**6 == M * d**6
        assert 2 * prod(factors) == M and len(set(factors)) == len(factors)
        assert all(2 < p < 2**64 and isprime(p) for p in factors)
        # Common prime divisors are allowed at ramified primes only.
        assert n > 0 and M % gcd(a, b) == 0 and a * a + M * b * b == n**3
        assert (j * j + M) % 9 == 0 and (a + j * b) % 9 in (2, 4, 5, 7)
    assert len(seen) == report["all_weights_excluded"] <= report["sample_size"]
    print("verified nonprimary witnesses", len(seen), flush=True)


def generate(args):
    seeds = [
        row
        for row in collect_compact_seeds(args.v0_bound, 26)
        if row["M"] <= args.max_m and all(e == 1 for e in row["fac"].values())
    ]
    print("sample", len(seeds), flush=True)
    groups = [seeds[i : i + 40] for i in range(0, len(seeds), 40)]

    def batch(rows):
        values = [r["M"] for r in rows]
        results = gp_lines(args.gp, FIND + f"\nforeach({values},M,print(nonprimary(M)));")
        return [
            [r["u0"], r["v0"], r["d"], r["M"], sorted(r["fac"]), *hit]
            for r, hit in zip(rows, results, strict=True)
            if hit
        ]

    hits = []
    with ThreadPoolExecutor(args.workers) as pool:
        for i, group in enumerate(pool.map(batch, groups), 1):
            hits.extend(group)
            if i % 25 == 0:
                print("batches", i, "witnesses", len(hits), flush=True)
    return {
        "bounds": {"v0": args.v0_bound, "r": 26, "max_M": args.max_m},
        "sample_size": len(seeds),
        "all_weights_excluded": len(hits),
        "columns": ["u0", "v0", "d", "M", "odd_primes", "a", "b", "n", "root_mod_9"],
        "witnesses": hits,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gp")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--v0-bound", type=int, default=900)
    ap.add_argument("--max-m", type=int, default=10**19)
    dst = ap.add_mutually_exclusive_group(required=True)
    dst.add_argument("--out", type=Path)
    dst.add_argument("--verify", type=Path)
    args = ap.parse_args()
    if args.verify:
        verify(json.loads(args.verify.read_text(encoding="utf-8")))
    else:
        if not args.gp or args.max_m > 2**64:
            ap.error("generation requires GP and M <= 2^64")
        result = generate(args)
        verify(result)
        rows = ",\n".join("    " + json.dumps(row) for row in result.pop("witnesses"))
        text = json.dumps(result, indent=2)[:-2] + ',\n  "witnesses": [\n' + rows + "\n  ]\n}\n"
        args.out.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
