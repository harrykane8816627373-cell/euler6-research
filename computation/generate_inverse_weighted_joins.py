"""Join exact sixth-pair seeds to Pythagorean targets by inverse local signature masks."""

import argparse
import json
from collections import Counter
from math import gcd
from pathlib import Path

from construct_unobstructed_sqrt3_joins import GOOD_DESCENT_PRIMES, PLACES_SMALL, generate_pythagorean_pool
from search_compact_sqrt3_joins import DATA, collect_compact_seeds, sieve_sqrt3_multiprime_join
from sieve_gaussian_ratio_lattices import integer_signature
from weighted_sixth_local_join import allowed_scales


def signature_masks(rows, p):
    """Group target indices by the sixth-power class of R in Q_p."""
    groups = {}
    for i, row in enumerate(rows):
        sig = integer_signature(3 * row["K"] ** 2, p)
        if sig not in groups:
            groups[sig] = bytearray((len(rows) + 7) // 8)
        groups[sig][i // 8] |= 1 << (i % 8)
    return {sig: int.from_bytes(bits, "little") for sig, bits in groups.items()}


def inverse_signature_mask(groups, p, msig):
    mask = 0
    for rsig, bits in groups.items():
        if allowed_scales(p, rsig, msig):
            mask |= bits
    return mask


def index_bits(bits):
    while bits:
        bit = bits & -bits
        yield bit.bit_length() - 1
        bits ^= bit


def old_keys(extra_banks=()):
    banks = (
        ("compact_sqrt3_joins.json", "unobstructed_joins"),
        ("unobstructed_sqrt3_joins.json", "unobstructed_joins"),
    )
    banks += tuple((path, "new_joins") for path in extra_banks)
    return {
        (int(row["seed"]["M"]), int(row["target"]["K"]))
        for path, key in banks
        for row in json.loads((DATA / path).read_text(encoding="utf-8"))[key]
        if "target" in row
    }


def mask_control():
    rows = [{"K": k} for k in range(1, 24)]
    for p in (2, 3, 5, 7, 13, 19, 37):
        groups = signature_masks(rows, p)
        for m in range(1, 28):
            sig = integer_signature(m, p)
            observed = list(index_bits(inverse_signature_mask(groups, p, sig)))
            assert observed == [
                i for i, row in enumerate(rows) if
                allowed_scales(p, integer_signature(3 * row["K"] ** 2, p), sig)
            ]


def generate(v0_bound, r_bound, n_bound, max_m=None, exclude_banks=(), seed_bank=None, family_witnesses=None):
    if seed_bank is None:
        seeds = [row for row in collect_compact_seeds(v0_bound, r_bound)
                 if all(e == 1 for e in row["fac"].values())]
    else:
        seeds = json.loads(seed_bank.read_text(encoding="utf-8"))["seeds"]
        for row in seeds:
            row["fac"] = {int(p): e for p, e in row["fac"].items()}
    if max_m is not None:
        seeds = [row for row in seeds if row["M"] <= max_m]
    excluded = 0
    if family_witnesses:
        from exclude_weighted_families import verify
        bank = json.loads(family_witnesses.read_text(encoding="utf-8"))
        verify(bank)
        closed = {row[3] for row in bank["witnesses"]}
        excluded = sum(s["M"] in closed for s in seeds)
        seeds = [s for s in seeds if s["M"] not in closed]
    targets = generate_pythagorean_pool(n_bound)
    print(f"{len(seeds)} even-weight seeds and {len(targets)} targets", flush=True)
    previous = old_keys(exclude_banks)
    small_places = set(PLACES_SMALL)
    by_prime = {p: signature_masks(targets, p) for p in PLACES_SMALL}
    inverse = {(p, sig): inverse_signature_mask(by_prime[p], p, sig)
               for p in PLACES_SMALL for sig in {integer_signature(row["M"], p) for row in seeds}}
    counts = Counter()
    survivors = []
    for s in seeds:
        M = s["M"]
        masks = [inverse[p, integer_signature(M, p)] for p in PLACES_SMALL]
        bits = min(masks, key=int.bit_count)
        for mask in masks:
            bits &= mask
            if not bits:
                break
        counts["small_place_pairs"] += bits.bit_count()
        for i in index_bits(bits):
            t = targets[i]
            K = t["K"]
            if gcd(M, K) != 1:
                counts["outside_coprime_family"] += 1
                continue
            if (M, K) in previous:
                counts["previously_closed_pairs"] += 1
                continue
            R = 3 * K * K
            bad = (s["fac"].keys() | t["kfac"].keys()) - small_places
            if any(not allowed_scales(p, integer_signature(R, p), integer_signature(M, p)) for p in bad):
                counts["support_prime_exclusions"] += 1
                continue
            counts["new_pairs_entering_sqrt3"] += 1
            result = sieve_sqrt3_multiprime_join(M, s["fac"], K, t["kfac"], GOOD_DESCENT_PRIMES)
            if not result["survivors"]:
                counts["sqrt3_exclusions"] += 1
                continue
            u, v, d = (s[k] for k in ("u0", "v0", "d"))
            A, B, F, G = (t[k] for k in ("A", "B", "F", "G"))
            assert u**6 + v**6 == M * d**6
            assert A*A + B*B == F*F and A*B*F == G**3*K
            survivors.append({"seed": s, "target": t, "sqrt3": result})
            print(f"new join ({t['m']},{t['n']}) with M={M}, K={K}", flush=True)
    return {**({"excluded_before_generation": excluded} if family_witnesses else {}),
            "bounds": {"v0": v0_bound, "r": r_bound, "n": n_bound, "max_M": max_m},
            "seed_count": len(seeds), "target_count": len(targets),
            "candidate_pairs": len(seeds) * len(targets), "counts": dict(counts),
            "new_joins": survivors}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v0-bound", type=int, default=760)
    parser.add_argument("--r-bound", type=int, default=26)
    parser.add_argument("--n-bound", type=int, default=55000)
    parser.add_argument("--max-m", type=int)
    parser.add_argument("--seed-bank", type=Path)
    parser.add_argument("--family-witnesses", type=Path)
    parser.add_argument("--exclude-bank", type=Path, action="append", default=[])
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if min(args.v0_bound, args.r_bound, args.n_bound) < 2 or (args.max_m is not None and args.max_m < 2):
        parser.error("bounds must be at least 2")
    mask_control()
    result = generate(args.v0_bound, args.r_bound, args.n_bound, args.max_m,
                      tuple(p.resolve() for p in args.exclude_bank), args.seed_bank, args.family_witnesses)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(result["counts"], flush=True)


if __name__ == "__main__":
    main()
