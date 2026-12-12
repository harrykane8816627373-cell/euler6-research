"""Precompute simultaneous mirror and first two-cover images before factoring ABF."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from audit_inverse_weighted_joins import label_of, projection_label, weighted_points
from construct_unobstructed_sqrt3_joins import PLACES_SMALL
from screen_weighted_join_batch import cover_description, first_cover, mirror_field
from screen_weighted_mirror import (
    all_readouts,
    image_character,
    mask_products,
    mirror_mod27,
)
from sieve_gaussian_ratio_lattices import integer_signature
from sieve_large_join_two_cover_labels import local_cover_samples
from sieve_rank_three_two_covers import finite_labels
from weighted_sixth_local_join import allowed_scales


def joint_tables(row, products, basis, places=PLACES_SMALL):
    """Return a bit for every possible (cubic class up to conjugation, cover class)."""
    M = row["seed"]["M"]
    assert all(e == 1 for e in row["seed"]["fac"].values())
    D = 3 * M
    cover = cover_description(row)
    assert cover["B"] == 27 * M
    residues = [set(mirror_mod27(M, k, products)["remaining"]) if k % 3 else set() for k in range(27)]
    exponents = set.union(*residues)
    # The involution s -> -s inverts the cubic label, leaving the binary label fixed.
    representatives = sorted(e for e in exponents if e <= tuple(-x % 3 for x in e))
    pairs = [(e, b) for e in representatives for b in range(1 << len(basis))]
    mod27 = [sum(1 << i for i, (e, b) in enumerate(pairs) if e in r) for r in residues]
    tables = []
    full = (1 << len(pairs)) - 1
    for p in places:
        if p < 5:
            continue
        m_sig = integer_signature(M, p)
        reads = all_readouts(products, D, p)
        roots, label = finite_labels(cover["B"], p)
        samples = local_cover_samples(basis, p, label) if roots and M % p else None
        if reads:
            root, chars = reads
            values = mask_products(chars, D, p)
        lookup = {}
        for i, (e, b) in enumerate(pairs):
            key = (values[e] if reads else None, label_of(b, samples) if samples is not None else None)
            lookup[key] = lookup.get(key, 0) | (1 << i)

        def allowed(k):
            if not allowed_scales(p, integer_signature(3 * k * k, p), m_sig):
                return 0
            if not reads and samples is None:
                return full
            if k == p:
                if M % p == 0:
                    return 0
                # Both c and s must be units at p | K, so normalize s=1.
                points = ((t, 1, 0) for t in range(1, p) if (pow(t, 6, p) + M) % p == 0)
            else:
                points = weighted_points(M, k, p)
            mask = 0
            for t in points:
                cubic = image_character(t, M, k, p, root) if reads else None
                binary = projection_label(t, cover, label, M, k, p) if samples is not None else None
                mask |= lookup.get((cubic, binary), 0)
                if mask == full:
                    break
            return mask

        # Replacing k by k times a cube merely changes the projective z coordinate.
        cache = {}
        units = [0]
        for k in range(1, p):
            sig = integer_signature(3 * k * k, p)
            if sig not in cache:
                cache[sig] = allowed(k)
            units.append(cache[sig])
        bad = allowed(p) if M % p else 0
        if bad != full or min(units[1:]) != full:
            tables.append((p, tuple(units), bad))
    tables.sort(key=lambda rec: sum(v.bit_count() for v in rec[1]) / rec[0])
    return pairs, mod27, tables


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seeds", type=Path, required=True)
    ap.add_argument("--gp", required=True)
    ap.add_argument("--euler-exe", type=Path, help="Also generate mirror certificates")
    ap.add_argument("--window-index", type=int, help="Replay a zero-based window of a stored joint scan")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--seconds", type=int, default=40)
    args = ap.parse_args()
    bank = json.loads(args.seeds.read_text(encoding="utf-8"))
    seeds = {r["seed"]["M"]: r["seed"] for r in bank["new_joins"]}
    if args.window_index is not None:
        seeds = {M: seeds[M] for M in bank["windows"][args.window_index]["fixed_M"]}

    def build(seed):
        row = {"seed": seed, "target": {"K": 1, "kfac": {}}}
        result = first_cover(args.gp, row, 750_000_000, args.seconds)
        print(seed["M"], result["status"], len(result.get("basis", [])), flush=True)
        space = mirror_field(args.gp, args.euler_exe, seed["M"]) if args.euler_exe else None
        return seed["M"], result, space

    with ThreadPoolExecutor(args.workers) as pool:
        results = list(pool.map(build, seeds.values()))
    output = {
        "new_joins": [{"seed": s} for s in seeds.values()],
        "cover_bases": {M: covers for M, covers, _ in results},
    }
    if args.euler_exe:
        output["mirror_fields"] = {M: space for M, _, space in results}
    args.out.write_text(json.dumps(output, default=str, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
