"""Construct double sixths with a prescribed Gaussian norm square or cube."""

import argparse
import json
from math import gcd, prod
from pathlib import Path

from search_triangle_gaussian_single_square import power
from sympy import factorint


def generate(square_bound, cube_bound, max_radicand):
    seeds = {}
    for exponent, limit in ((2, square_bound), (3, cube_bound)):
        for r in range(2, limit + 1):
            for s in range(1, r):
                if gcd(r, s) != 1 or (r + s) % 2 == 0:
                    continue
                h = r * r + s * s
                hfac = factorint(h)
                if any(p % 12 != 1 for p in hfac):
                    continue
                x, y = power((r, s), exponent)
                u, v = sorted((abs(x - y), abs(x + y)))
                if not u or gcd(u, v) != 1 or gcd(42, u * v) != 1:
                    continue
                assert u * u + v * v == 2 * h**exponent
                V = u**4 - u * u * v * v + v**4
                factors = {int(p): int(e) for p, e in factorint(V).items()}
                for p, e in hfac.items():
                    factors[int(p)] = factors.get(int(p), 0) + exponent * int(e)
                if any(p % 12 != 1 or e >= 6 for p, e in factors.items()):
                    continue
                M = u**6 + v**6
                d = 2 * prod(p for p, e in factors.items() if e % 2)
                if d > max_radicand:
                    continue
                assert M == 2 * prod(p**e for p, e in factors.items())
                seeds[M] = {
                    "u0": u,
                    "v0": v,
                    "d": 1,
                    "M": M,
                    "fac": factors,
                    "pool": f"gaussian_norm_power_{exponent}",
                    "gaussian_parameters": [r, s],
                    "norm_base": h,
                    "squarefree_radicand": d,
                }
    return sorted(seeds.values(), key=lambda r: r["M"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--square-bound", type=int, default=90)
    parser.add_argument("--cube-bound", type=int, default=34)
    parser.add_argument("--max-radicand", type=int, default=5 * 10**17)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    seeds = generate(args.square_bound, args.cube_bound, args.max_radicand)
    print("Gaussian norm seeds", len(seeds), flush=True)
    result = {
        "bounds": {
            "square": args.square_bound,
            "cube": args.cube_bound,
            "max_radicand": args.max_radicand,
        },
        "seeds": seeds,
    }
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
