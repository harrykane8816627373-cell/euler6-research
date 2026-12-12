"""Couple a real sixth-power class to one mirror exponent without fixing K."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path

from audit_imaginary_weighted_joins import DATA, multiply, rays
from construct_kernel_blocks import read
from screen_weighted_mirror import (
    all_readouts,
    image_character,
    mask_products,
    mirror_mod27,
)
from search_compact_sqrt3_joins import collect_compact_seeds
from sieve_universal_sqrt3_classes import candidates
from sympy import primerange
from verify_frontloaded_joins import check_field, seed_check


def direction_images(g, M, p, root, real_sign, norm_sign, alternate=False):
    images = set()
    cubes = {pow(t, 3, p): t for t in range(p)}
    if alternate:
        # Second check: compute powers by repeated multiplication in the opposite chart.
        inputs = []
        for t in [(j, 1) for j in range(p)] + [(1, 0)]:
            beta = (1, 0)
            for _ in range(6):
                beta = multiply(beta, t, 3, p)
            inputs.append((beta, pow(t[0] * t[0] - 3 * t[1] * t[1], 3, p)))
    else:
        inputs = rays(3 % p, p, p)
    for beta, n in inputs:
        c, w = multiply(g, beta, 3, p)
        assert (c * c + M * n * n - 3 * w * w) % p == 0
        if c not in cubes:
            continue
        assert c or w
        # n = Norm(beta0)^3. For a real point s^3 = norm_sign*n.
        images.add(
            image_character((real_sign * cubes[c], norm_sign * cubes[n], 1), M, real_sign * w, p, root)
        )
    return images


def test(seed, field, alternate=False):
    M = seed["M"]
    mf = seed_check(seed)
    real, _ = candidates(M, sorted(mf))
    assert real
    P = field["virtual_units"]
    units = {k for k in range(27) if k % 3}
    reps = (1, 2, 4)
    assert {k * z**3 % 27 for k in reps for z in units} == units
    exps = set.union(*(set(mirror_mod27(M, k, P)["remaining"]) for k in reps))
    possible = set(product(range(len(real)), (1, -1), (1, -1), exps))
    assert possible
    changes = []
    for p in primerange(5, 54):
        reads = all_readouts(P, 3 * M, p)
        if reads is None:
            continue
        root, chars = reads
        values = mask_products(chars, 3 * M, p)
        images = {}
        keep = set()
        for i, u, v, e in sorted(possible):
            if (i, u, v) not in images:
                images[i, u, v] = direction_images(real[i][2], M, p, root, u, v, alternate)
            if values[e] in images[i, u, v]:
                keep.add((i, u, v, e))
        if keep != possible:
            changes.append([p, len(possible), len(keep)])
        possible = keep
        if not possible:
            break
    return {
        "real_classes": len(real),
        "exponents": sorted(exps),
        "changes": changes,
        "left": len(possible),
    }


def verify(data, gp, exe):
    bad = {r[3] for r in read(DATA / "weighted_family_witnesses.json")["witnesses"]}
    bad.update(r[3] for r in read(DATA / "weighted_sqrt3_family_witnesses.json")["excluded"])
    seen = set()
    for row in data["excluded"]:
        M = row["seed"]["M"]
        assert M not in seen and M not in bad
        seen.add(M)
    assert len(seen) == data["count"]
    sample = {
        row["M"]
        for row in collect_compact_seeds(900, 26)
        if row["M"] <= 10**19 and all(e == 1 for e in row["fac"].values())
    }
    assert len(sample) == 9954 and (seen | bad) <= sample

    def proof(row):
        seed, field = row["seed"], row["field"]
        check_field(gp, exe, seed["M"], field)
        result = test(seed, field, True)
        assert not result["left"] and json.loads(json.dumps(result)) == row["trace"]

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(proof, data["excluded"]))
    library = read(DATA / "joint_weighted_windows.json")
    seed = next(r["seed"] for r in library["new_joins"] if r["seed"]["M"] == 24153194)
    assert test(seed, library["mirror_fields"]["24153194"], True)["left"]
    print("certified disjoint families", len(seen), "positive control retained", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gp", required=True)
    ap.add_argument("--euler-exe", required=True, type=Path)
    ap.add_argument("--bank", type=Path, action="append", default=[])
    dst = ap.add_mutually_exclusive_group(required=True)
    dst.add_argument("--out", type=Path)
    dst.add_argument("--verify", type=Path)
    args = ap.parse_args()
    if args.verify:
        verify(read(args.verify), args.gp, args.euler_exe)
        return
    pool = {}
    for path in args.bank:
        data = read(path)
        for row in data["new_joins"]:
            seed = row["seed"]
            M = seed["M"]
            space = data["mirror_fields"][str(M)]
            if space["status"] == "certified" and candidates(M, sorted(map(int, seed["fac"])))[0]:
                pool[M] = (seed, space)
    if not pool:
        ap.error("provide one or more prepared tables with --bank")
    excluded = []
    for M, (seed, field) in sorted(pool.items()):
        result = test(seed, field)
        if not result["left"]:
            excluded.append({"seed": seed, "trace": result, "field": field})
    result = {"tested": len(pool), "count": len(excluded), "excluded": excluded}
    verify(json.loads(json.dumps(result)), args.gp, args.euler_exe)
    rows = ",\n".join("    " + json.dumps(row, separators=(",", ":")) for row in excluded)
    args.out.write_text(
        '{\n  "tested": '
        + str(len(pool))
        + ',\n  "count": '
        + str(len(excluded))
        + ',\n  "excluded": [\n'
        + rows
        + "\n  ]\n}\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
