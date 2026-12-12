"""Generate Pythagorean parameters after imposing one shared mirror exponent."""

import argparse
import json
import subprocess
from collections import Counter
from itertools import product
from math import gcd
from pathlib import Path

from audit_inverse_weighted_joins import weighted_points
from construct_triangle_crt_pool import core, crt_rows, small_factors, valuation
from construct_unobstructed_sqrt3_joins import GOOD_DESCENT_PRIMES, PLACES_SMALL
from generate_inverse_weighted_joins import old_keys
from screen_weighted_mirror import (
    all_readouts,
    image_character,
    mask_products,
    mirror_mod27,
    mirror_sieve,
    support_character,
)
from search_compact_sqrt3_joins import sieve_sqrt3_multiprime_join
from sieve_gaussian_ratio_lattices import integer_signature
from weighted_sixth_local_join import allowed_scales


def exponent_bits(exponents, index):
    return sum(1 << index[tuple(e)] for e in exponents)


def direction_tables(M, products, all_small=False):
    D = 3 * M
    index = {row: i for i, row in enumerate(product(range(3), repeat=len(products)))}
    full = (1 << len(index)) - 1
    mod27 = tuple(
        exponent_bits(mirror_mod27(M, k, products)["remaining"], index) if k % 3 else 0 for k in range(27)
    )
    tables = []
    # These moduli are used before factoring the Pythagorean product.
    mirror_primes = (5, 7, 13, 19, 31, 37, 43, 61, 67, 73, 79, 97)
    selected = (p for p in PLACES_SMALL if p >= 5) if all_small else mirror_primes
    for p in selected:
        readouts = all_readouts(products, D, p) if p in mirror_primes else None
        m_sig = integer_signature(M, p)
        unit_table = [0]
        for k in range(1, p):
            if not allowed_scales(p, integer_signature(3 * k * k, p), m_sig):
                unit_table.append(0)
            elif readouts is None:
                unit_table.append(full)
            else:
                root, chars = readouts
                labels = {image_character(t, M, k, p, root) for t in weighted_points(M, k, p)}
                unit_table.append(
                    exponent_bits(
                        (e for e, v in mask_products(chars, D, p).items() if v in labels), index
                    )
                )
        if readouts is None:
            support_table = full
        else:
            root, chars = readouts
            required = support_character(1, D, p, root)
            support_table = exponent_bits(
                (e for e, v in mask_products(chars, D, p).items() if v == required), index
            )
        if M % p == 0 or not allowed_scales(p, integer_signature(3 * p * p, p), m_sig):
            support_table = 0
        if support_table != full or min(unit_table[1:]) != full:
            tables.append((p, tuple(unit_table), support_table))
    tables.sort(key=lambda row: sum(bool(m) for m in row[1]) / row[0])
    return mod27, tables


def earlier_match(product_value, mod27, tables):
    x = product_value
    while x % 3 == 0:
        x //= 3
    mask = mod27[x % 27]
    if mask:
        for p, units, support in tables:
            r = product_value % p
            if r:
                mask &= units[r]
            else:
                exponent = valuation(product_value, p)
                if exponent % 3:
                    mask &= support
                else:
                    mask &= units[product_value // p**exponent % p]
            if not mask:
                break
    return mask


def prepare(row):
    M = int(row["seed"]["M"])
    mfac = {int(p): v for p, v in row["seed"]["fac"].items()}
    if "basis" in row:
        from prepare_joint_weight_tables import joint_tables

        dummy = {"seed": row["seed"], "target": {"K": 1, "kfac": {}}}
        pairs, mod27, tables = joint_tables(dummy, row["virtual_units"], row["basis"])
        row["pairs"] = pairs
    else:
        mod27, tables = direction_tables(M, row["virtual_units"], all_small=True)
    return M, mfac, mod27, tables


def raw_rows(lower, upper):
    for n in range(lower, upper + 1):
        if n % 2 == 0 and (n & -n).bit_length() % 3:
            continue
        m0, slopes = crt_rows(n)
        for a in slopes:
            if (a + n) % 2 == 0:
                a += m0
            for m in range(a or 2 * m0, n, 2 * m0):
                if gcd(m, n) != 1 or (m % 2 == 0 and (m & -m).bit_length() % 3):
                    continue
                A, B, F = 2 * m * n, n * n - m * m, n * n + m * m
                raw = A * B * F
                if valuation(raw, 3) % 3 or valuation(raw, 7) % 3:
                    continue
                if raw // 7 ** valuation(raw, 7) % 7 not in (1, 6):
                    continue
                yield m, n, raw


def python_directions(lower, upper, stages, counts):
    for m, n, raw in raw_rows(lower, upper):
        counts["crt_pairs_7_class"] += 1
        masks = [earlier_match(raw, mod27, tables) for _, _, mod27, tables in stages]
        if any(masks):
            counts["early_matches"] += 1
        for i, mask in enumerate(masks):
            if mask:
                counts["matched_rows"] += 1
                yield m, n, i, mask


def native_directions(exe, lower, upper, stages, counts):
    payload = []
    layout = []
    for i, (_, _, mod27, _) in enumerate(stages):
        for shift in range(0, max(mod27).bit_length(), 64):
            if not any(v >> shift & (2**64 - 1) for v in mod27):
                continue
            layout.append((i, shift))
    payload.append(f"{lower} {upper} {len(layout)}")
    for i, shift in layout:
        _, _, mod27, tables = stages[i]

        def block(v):
            return (v >> shift) & (2**64 - 1)

        mod27 = [block(v) for v in mod27]
        payload.append(" ".join(map(str, mod27)))
        payload.append(str(len(tables)))
        for p, units, support in tables:
            units = list(map(block, units))
            support = block(support)
            payload.append(" ".join(map(str, (p, support, *units[1:]))))
    outcome = subprocess.run(
        [str(exe.resolve())],
        input="\n".join(payload) + "\n",
        text=True,
        capture_output=True,
        check=True,
        timeout=600,
    )
    counts.update(json.loads(outcome.stderr))
    if all(shift == 0 for _, shift in layout) and len(layout) == len(stages):
        return [tuple(map(int, line.split())) for line in outcome.stdout.splitlines()]
    merged = {}
    for line in outcome.stdout.splitlines():
        m, n, j, mask = map(int, line.split())
        i, shift = layout[j]
        merged[m, n, i] = merged.get((m, n, i), 0) | (mask << shift)
    counts["matched_rows"] = len(merged)
    return [(*key, mask) for key, mask in merged.items()]


def generate(seeds, lower, upper, previous, exe=None):
    stages = [prepare(seed) for seed in seeds]
    counts = Counter()
    if exe:
        control = Counter()
        expected = sorted(python_directions(2, 8000, stages, control))
        native_counts = Counter()
        actual = sorted(native_directions(exe, 2, 8000, stages, native_counts))
        assert actual == expected and native_counts == control
        candidates = native_directions(exe, lower, upper, stages, counts)
    else:
        candidates = python_directions(lower, upper, stages, counts)
    found = []
    joint_rows = []
    small = set(PLACES_SMALL)
    for m, n, i, mask in candidates:
        A, B, F = 2 * m * n, n * n - m * m, n * n + m * m
        G, K = core(A, B, F, m, n)
        assert A * A + B * B == F * F and A * B * F == K * G**3
        assert K % 7 in (1, 6)
        M, mf, mod27, tables = stages[i]
        assert mask == earlier_match(K, mod27, tables)
        R = 3 * K * K
        if (M, K) in previous or gcd(M, K) != 1:
            continue
        # The six small factors have already been factored by core().
        factored = Counter()
        for piece in (2, m, n, n - m, n + m, F):
            factored.update(small_factors(piece))
        kf = {int(q): int(e % 3) for q, e in factored.items() if e % 3}
        if any(
            not allowed_scales(p, integer_signature(R, p), integer_signature(M, p))
            for p in (set(kf) | set(mf)) - small
        ):
            continue
        target = {"m": m, "n": n, "A": A, "B": B, "F": F, "G": G, "K": K, "kfac": kf}
        if "pairs" in seeds[i]:
            counts["post_support_input"] += 1
            possible = [pair for j, pair in enumerate(seeds[i]["pairs"]) if (mask >> j) & 1]
            # At q|K, -M is a sixth power; hence 3*r=r^3/M is a cube.
            # Include every such q even when it exceeds the small-prime range.
            audit = mirror_sieve(M, K, kf, seeds[i]["virtual_units"], 1600)
            allowed = set(audit["surviving_exponents"])
            remaining = [pair for pair in possible if pair[0] in allowed]
            joint_rows.append(
                {
                    "M": M,
                    "K": K,
                    "tag": [m, n],
                    "class_pairs": possible,
                    "target": target,
                    "mirror": audit,
                    "after_mirror": remaining,
                }
            )
            if not remaining:
                continue
        counts["sqrt3_input"] += 1
        descent = sieve_sqrt3_multiprime_join(M, mf, K, kf, GOOD_DESCENT_PRIMES)
        if "pairs" in seeds[i]:
            joint_rows[-1]["sqrt3"] = descent
        if not descent["survivors"]:
            continue
        counts["sqrt3_survivors"] += 1
        previous.add((M, K))
        found.append(
            {"seed": seeds[i]["seed"], "target": target, "sqrt3": descent, "early_mirror_mask_bits": mask}
        )
        print((m, n), M, K, mask, flush=True)
    return {
        **({"early_joint_rows": joint_rows} if "basis" in seeds[0] else {}),
        "bounds": {"n_min": lower, "n_max": upper},
        "fixed_M": [s[0] for s in stages],
        "counts": dict(counts),
        "new_joins": found,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds", type=Path, required=True)
    parser.add_argument("--mirror-audit", type=Path, required=True)
    parser.add_argument("--exclude-bank", type=Path, action="append", default=[])
    parser.add_argument("--native-exe", type=Path)
    parser.add_argument("--cover-bank", type=Path)
    parser.add_argument("--n-min", type=int, default=1)
    parser.add_argument("--n-max", type=int, default=230000)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(args.mirror_audit.read_text(encoding="utf-8"))["mirror_fields"]
    seeds = {
        r["seed"]["M"]: r["seed"] for r in json.loads(args.seeds.read_text(encoding="utf-8"))["new_joins"]
    }
    covers = {}
    if args.cover_bank:
        from sieve_large_join_two_cover_labels import verify_basis

        covers = json.loads(args.cover_bank.read_text(encoding="utf-8"))["cover_bases"]
    selected = []
    for M, seed in sorted(seeds.items()):
        field = data.get(str(M), {})
        if field.get("status") == "certified" and any(
            mirror_mod27(M, k, field["virtual_units"])["remaining"] for k in range(1, 27) if k % 3
        ):
            if any(e != 1 for e in seed["fac"].values()):
                raise ValueError("raw direction tables require a squarefree M")
            item = {"seed": seed, "virtual_units": field["virtual_units"]}
            if args.cover_bank:
                cover = covers.get(str(M), {})
                if cover.get("status") != "computed":
                    continue
                item["basis"] = verify_basis(cover["basis"], 27 * M)
            selected.append(item)
    if not selected or args.n_min < 1 or args.n_min > args.n_max:
        parser.error("provide a certified seed and valid bounds")
    all_previous = old_keys(tuple(p.resolve() for p in [args.seeds, *args.exclude_bank]))
    result = generate(selected, max(2, args.n_min), args.n_max, all_previous, args.native_exe)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(result["fixed_M"], result["counts"], flush=True)


if __name__ == "__main__":
    main()
