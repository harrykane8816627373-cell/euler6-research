"""Rank fresh two-prime weights by small projective direction counts."""

import argparse
import json
from pathlib import Path

from certify_sqrt3_weighted_joins import pass_k_prime
from construct_kernel_blocks import read
from prepare_joint_weight_tables import joint_tables
from search_compact_sqrt3_joins import DATA, collect_compact_seeds
from sieve_large_join_two_cover_labels import verify_basis
from sieve_universal_sqrt3_classes import candidates
from sympy import primerange


def fresh():
    excluded = read(DATA / "weighted_family_witnesses.json")["witnesses"]
    closed = read(DATA / "weighted_sqrt3_family_witnesses.json")["excluded"]
    prior = read(DATA / "joint_weighted_windows.json")["new_joins"]
    blocked = {v[3] for v in excluded + closed} | {r["seed"]["M"] for r in prior}
    out = []
    for r in collect_compact_seeds(900, 26):
        M = r["M"]
        if M > 10**19 or M in blocked or len(r["fac"]) != 2 or any(e != 1 for e in r["fac"].values()):
            continue
        if pow(-M, 2, 5) != 1:
            continue
        gs, _ = candidates(M, sorted(r["fac"]))
        if any(pass_k_prime(g, 5) for k, sg, g in gs):
            out.append({"seed": r})
    return {"new_joins": out}


def rank(seed, field, cover):
    M = seed["M"]
    ps = list(primerange(5, 80))
    row = {"seed": seed, "target": {"K": 1, "kfac": {}}}
    basis = verify_basis(cover["basis"], 27 * M)
    pairs, mod, tables = joint_tables(row, field["virtual_units"], basis, ps)
    # Direction scores are only for prioritization. Zeros of the product
    # use the support chart; the actual search includes full cube factors.
    scores = [sum((t >> i) & 1 for t in mod) for i in range(len(pairs))]
    for p in ps:
        table = next((r for r in tables if r[0] == p), None)
        if table is None:
            scores = [s * (p + 1) for s in scores]
            continue
        _, units, support = table
        masks = [support]
        for t in range(p):
            z = 2 * t * (1 - t**4) % p
            masks.append(units[z] if z else support)
        if p == 7:
            masks = [units[1]] * (p + 1)
        for i in range(len(pairs)):
            scores[i] *= sum((bits >> i) & 1 for bits in masks)
    if not scores:
        return 0, None
    value = max(scores)
    return value, pairs[scores.index(value)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--prepared", type=Path)
    ap.add_argument("--keep", type=int, default=16)
    args = ap.parse_args()
    if args.prepared:
        d = read(args.prepared)
        selected = []
        for row in d["new_joins"]:
            seed = row["seed"]
            key = str(seed["M"])
            field = d["mirror_fields"][key]
            cover = d["cover_bases"][key]
            if field["status"] != "certified" or cover["status"] != "computed":
                continue
            score, pair = rank(seed, field, cover)
            if score:
                selected.append({"seed": seed, "direction_score": score, "preferred_pair": pair})
        selected.sort(key=lambda r: (-r["direction_score"], r["seed"]["M"]))
        out = {
            "pool_size": len(d["new_joins"]),
            "positive_score": len(selected),
            "new_joins": selected[: args.keep],
        }
    else:
        out = fresh()
    print("selected", len(out["new_joins"]), out.get("positive_score"), flush=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
