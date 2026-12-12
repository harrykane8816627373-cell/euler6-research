"""Synthesize five Pythagorean blocks with shared cubic and binary classes."""

import argparse
import json
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from functools import cache
from math import gcd, lcm, prod
from pathlib import Path

from audit_imaginary_weighted_joins import DATA
from audit_inverse_weighted_joins import label_of
from construct_mirror_steered_joins import earlier_match, raw_rows
from construct_triangle_crt_pool import small_factors
from construct_unobstructed_sqrt3_joins import GOOD_DESCENT_PRIMES
from exclude_weighted_families import verify as check_families
from generate_inverse_weighted_joins import old_keys
from prepare_joint_weight_tables import joint_tables
from reverse_projective_blocks import certified_prime
from screen_weighted_mirror import all_readouts, mask_products, mirror_sieve
from search_compact_sqrt3_joins import sieve_sqrt3_multiprime_join
from sieve_gaussian_ratio_lattices import integer_signature
from sieve_large_join_two_cover_labels import evaluate, verify_basis
from sieve_universal_sqrt3_classes import candidates
from sympy import factorint, integer_nthroot, nthroot_mod, prevprime, primerange
from weighted_sixth_local_join import allowed_scales


def expand(factors, M, primes):
    """Clear denominators by cubes and divide out rational cubes in the content."""
    D = 3 * M
    a, b = Fraction(1), Fraction(0)
    for x, y, e in factors:
        u, v = Fraction(x), Fraction(y)
        for _ in range(e):
            a, b = a * u + D * b * v, a * v + b * u
    t = lcm(a.denominator, b.denominator) ** 3
    a, b = int(t * a), int(t * b)
    content = gcd(a, b)
    divide = 1
    for q in [2, 3, *primes]:
        e = 0
        while content % q == 0:
            content //= q
            e += 1
        divide *= q ** (e // 3)
    g, ok = integer_nthroot(content, 3)
    assert ok
    a, b = a // (divide * g) ** 3, b // (divide * g) ** 3
    assert integer_nthroot(abs(a * a - D * b * b), 3)[1]
    return a, b


def prime_bits(q, M, products, exponents):
    if q in (2, 3, 7) or M % q == 0 or pow(-M, (q - 1) // gcd(6, q - 1), q) != 1:
        return 0
    _, chars = all_readouts(products, 3 * M, q)
    values = mask_products(chars, 3 * M, q)
    return sum(1 << i for i, e in enumerate(exponents) if values[e] == (1, 0))


def four_blocks(o, v):
    return o, 2 * v, o + v, abs(o - v)


def literal(lower, upper, mask):
    result = []
    for m, n, _ in raw_rows(lower, upper):
        o, v = (m, n) if m % 2 else (n, m)
        bits = -1
        for a in four_blocks(o, v):
            for q, e in factorint(a).items():
                if e % 3:
                    bits &= mask(int(q))
        if bits:
            result.append((o, v, bits))
    return sorted(result)


def native(exe, low, high, M, expanded, exponents, check):
    lines = [f"{low} {high} {M} {len(expanded)} {len(exponents)} {len(check)}"]
    for row in [*expanded, *exponents, *check]:
        lines.append(" ".join(map(str, row)))
    job = subprocess.run(
        [str(exe.resolve())], input="\n".join(lines) + "\n", text=True, capture_output=True, timeout=900
    )
    if job.returncode:
        raise ArithmeticError(job.stderr)
    counts = json.loads(job.stderr)
    rows = [tuple(map(int, line.split())) for line in job.stdout.splitlines()]
    assert len(rows) == counts["four_and_seven"]
    return counts, rows


def binary_at_support(q, M, basis, options):
    """At q|K read the allowed 2-torsion points, in time independent of enumerating F_q."""
    if q % 3 == 2:
        roots = [3 * pow(-M, pow(3, -1, q - 1), q) % q]
    else:
        roots = sorted(int(3 * t % q) for t in nthroot_mod(-M, 3, q, all_roots=True))
    assert len(roots) == gcd(3, q - 1) and all((r**3 + 27 * M) % q == 0 for r in roots)
    half = (q - 1) // 2

    def label(x):
        return sum(
            1 << j for j, r in enumerate(roots) if pow((x - r) % q or 3 * r * r % q, half, q) == q - 1
        )

    available = {label(r) for r in roots if pow(3 * r, half, q) == 1}
    assert available
    samples = []
    for f, h, g in basis:
        if any(x.denominator % q == 0 for poly in (f, h, g) for x in poly):
            return options
        for t in range(min(q, 64)):
            y2 = evaluate(f, t, q)
            if not y2 or pow(y2, half, q) != 1:
                continue
            x = evaluate(h, t, q) * pow(y2, -1, q) % q
            assert (evaluate(g, t, q) ** 2 - (x**3 + 27 * M) * y2**3) % q == 0
            samples.append((t, label(x)))
            break
        else:
            return options
    return [(e, b) for e, b in options if label_of(b, samples) in available]


def process(seed, field, cover, exe, low, high, previous, joint_first=False):
    M = seed["M"]
    mf = {int(q): int(e) for q, e in seed["fac"].items()}
    assert M == 2 * prod(mf) and all(e == 1 and certified_prime(p) for p, e in mf.items())
    assert seed["u0"] ** 6 + seed["v0"] ** 6 == M * seed["d"] ** 6
    assert field["status"] == "certified" and field["M"] == M
    products = field["virtual_units"]
    expanded = [expand(f, M, mf) for f in products]
    basis = verify_basis(cover["basis"], 27 * M)
    row = {"seed": seed, "target": {"K": 1, "kfac": {}}}
    pairs, mod, tables = joint_tables(row, products, basis)
    exponents = sorted(set(e for e, _ in pairs))
    idx = {e: i for i, e in enumerate(exponents)}

    @cache
    def mask(q):
        return prime_bits(q, M, products, exponents)

    probes = set(primerange(2, 433))
    probes.update(int(prevprime(x)) for x in (10000, 100000, 1000000, 200000000))
    check = [(p, mask(p)) for p in sorted(probes)]
    _, control = native(exe, 2, 6000, M, expanded, exponents, check)
    assert sorted(control) == literal(2, 6000, mask)
    stats, raw = native(exe, low, high, M, expanded, exponents, check)
    count = Counter(stats)
    hits = []
    joins = []
    for o, v, bits in raw:
        m, n = sorted((o, v))
        assert low <= n <= high and gcd(m, n) == 1 and o % 2 and not v % 2
        F = o * o + v * v
        P = 2 * o * v * abs(o * o - v * v) * F
        assert P == prod(four_blocks(o, v)) * F
        active = earlier_match(P, mod, tables if joint_first else [])
        if not active:
            continue
        choices = [(e, b) for j, (e, b) in enumerate(pairs) if active >> j & 1 and bits >> idx[e] & 1]
        if not choices:
            continue
        count["four_joint" if joint_first else "mod27"] += 1
        # The quadratic block is generated by the two linear parameters.
        ff = small_factors(F)
        for q, e in ff.items():
            if e % 3:
                bits &= mask(int(q))
                if not bits:
                    break
        choices = [(e, b) for e, b in choices if bits >> idx[e] & 1]
        if not choices:
            continue
        if not joint_first:
            count["five_kernel"] += 1
            active = earlier_match(P, mod, tables)
        options = [pair for j, pair in enumerate(pairs) if active >> j & 1 and pair in choices]
        hits.append({"tag": [m, n], "exponents": sorted({e for e, _ in choices}), "small_joint": options})
        if not options:
            continue
        count["small_joint"] += 1
        fac = Counter(ff)
        for x in four_blocks(o, v):
            fac.update(small_factors(x))
        G = prod(int(q) ** (e // 3) for q, e in fac.items())
        kf = {int(q): int(e % 3) for q, e in fac.items() if e % 3}
        K = prod(q**e for q, e in kf.items())
        assert K * G**3 == P and gcd(42 * M, K) == 1 and K % 7 in (1, 6)
        assert all(certified_prime(q) and all(mask(q) >> idx[e] & 1 for e, _ in options) for q in kf)
        assert active == earlier_match(K, mod, tables)
        if any(
            not allowed_scales(q, integer_signature(3 * K * K, q), integer_signature(M, q)) for q in mf
        ):
            continue
        count["m_support"] += 1
        hits[-1].update(K=K)
        for q in sorted(kf):
            if q > 421:
                options = binary_at_support(q, M, basis, options)
            if not options:
                break
        if not options:
            continue
        count["large_binary"] += 1
        mirror = mirror_sieve(M, K, kf, products, 1600)
        options = [pair for pair in options if pair[0] in mirror["surviving_exponents"]]
        if not options:
            continue
        count["mirror_1600"] += 1
        if (M, K) in previous:
            count["already_seen"] += 1
            continue
        descent = sieve_sqrt3_multiprime_join(M, mf, K, kf, GOOD_DESCENT_PRIMES)
        hits[-1].update(K=K, remaining=options, sqrt3=descent)
        if not descent["survivors"]:
            continue
        count["new_joins"] += 1
        target = {"m": m, "n": n, "A": 2 * m * n, "B": n * n - m * m, "F": F, "G": G, "K": K, "kfac": kf}
        joins.append({"seed": seed, "target": target, "sqrt3": descent, "class_pairs": options})
    return {"M": M, "counts": dict(count), "exponents": exponents, "kernel_rows": hits}, joins


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--seeds", required=True, type=Path)
    ap.add_argument("--fields", type=Path)
    ap.add_argument("--covers", type=Path)
    ap.add_argument("--exe", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--n-min", type=int, default=2)
    ap.add_argument("--n-max", type=int, default=2000000)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--take", type=int)
    ap.add_argument("--joint-first", action="store_true")
    ap.add_argument(
        "--family-stage",
        type=int,
        choices=(1, 2, 3),
        default=3,
        help="3 uses all certified family exclusions. 1 and 2 replay earlier windows.",
    )
    args = ap.parse_args()
    if not 2 <= args.n_min <= args.n_max <= 100000000:
        ap.error("require 2 <= n-min <= n-max <= 100000000")
    closed = read(DATA / "weighted_family_witnesses.json")
    check_families(closed)
    blocked = {x[3] for x in closed["witnesses"]}
    previous = old_keys(
        tuple(
            DATA / p
            for p in [
                "inverse_weighted_seeds.json",
                "inverse_weighted_seeds_low_m.json",
                "frontloaded_weighted_joins.json",
            ]
        )
    )
    previous.update((r["M"], r["K"]) for r in read(DATA / "joint_weighted_windows.json")["covered_rows"])
    fields = read(args.fields or args.seeds)["mirror_fields"]
    covers = read(args.covers or args.seeds)["cover_bases"]
    seeds = {r["seed"]["M"]: r["seed"] for r in read(args.seeds)["new_joins"]}
    selected = [
        m
        for m in seeds
        if m not in blocked
        and fields.get(str(m), {}).get("status") == "certified"
        and covers.get(str(m), {}).get("status") == "computed"
    ][: args.take]
    if args.family_stage >= 2:
        selected = [M for M in selected if candidates(M, sorted(map(int, seeds[M]["fac"])))[0]]
    if args.family_stage >= 3:
        closed_joint = read(DATA / "weighted_joint_family_witnesses.json")
        excluded = {r["seed"]["M"] for r in closed_joint["excluded"]}
        selected = [M for M in selected if M not in excluded]
    if not selected:
        ap.error("no compatible seed")
    out = {
        "family_stage": args.family_stage,
        "bounds": [args.n_min, args.n_max],
        "joint_first": args.joint_first,
        "weights": len(selected),
        "fields": [],
        "new_joins": [],
    }

    def run(M):
        return process(
            seeds[M],
            fields[str(M)],
            covers[str(M)],
            args.exe,
            args.n_min,
            args.n_max,
            previous,
            args.joint_first,
        )

    totals = Counter()
    with ThreadPoolExecutor(args.workers) as pool:
        for i, (record, joins) in enumerate(pool.map(run, selected), 1):
            out["fields"].append(record)
            out["new_joins"].extend(joins)
            totals.update(record["counts"])
            out["totals"] = dict(totals)
            args.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
            print(i, record["M"], record["counts"], flush=True)
    print("total", totals, flush=True)


if __name__ == "__main__":
    main()
