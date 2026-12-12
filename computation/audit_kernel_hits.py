"""Rebuild triangle targets, record large-prime tests and cross-check the old eleven."""

import argparse
import json
from collections import Counter
from math import prod
from pathlib import Path

from audit_imaginary_weighted_joins import DATA
from construct_kernel_blocks import binary_at_support, four_blocks, prime_bits, read
from construct_mirror_steered_joins import earlier_match
from construct_triangle_crt_pool import small_factors
from construct_unobstructed_sqrt3_joins import GOOD_DESCENT_PRIMES
from generate_inverse_weighted_joins import old_keys
from prepare_joint_weight_tables import joint_tables
from reverse_projective_blocks import certified_prime
from screen_weighted_mirror import mirror_sieve
from search_compact_sqrt3_joins import sieve_sqrt3_multiprime_join
from sieve_gaussian_ratio_lattices import integer_signature
from sieve_large_join_two_cover_labels import verify_basis
from verify_frontloaded_joins import check_field, seed_check
from weighted_sixth_local_join import allowed_scales


def blocks(m, n):
    o, v = (m, n) if m % 2 else (n, m)
    return (*four_blocks(o, v), o * o + v * v)


def target_from(m, n):
    F = m * m + n * n
    A, B = 2 * m * n, n * n - m * m
    pieces = blocks(m, n)
    fac = Counter()
    for x in pieces:
        fac.update(small_factors(x))
    G = prod(int(p) ** (e // 3) for p, e in fac.items())
    kf = {int(p): int(e % 3) for p, e in fac.items() if e % 3}
    K = prod(q**e for q, e in kf.items())
    assert all(certified_prime(q) for q in kf)
    assert K * G**3 == A * B * F == prod(pieces) and A * A + B * B == F * F
    return {"m": m, "n": n, "A": A, "B": B, "F": F, "G": G, "K": K, "kfac": kf}


def controls():
    library = read(DATA / "joint_weighted_windows.json")
    replay = []
    for r in library["covered_rows"]:
        M = r["M"]
        q = r["mirror"]["changes"][-1]["p"]
        items = blocks(*r["tag"])
        (index,) = [j for j, v in enumerate(items) if v % q == 0]
        E = [tuple(e) for e, b in r["class_pairs"]]
        prods = library["mirror_fields"][str(M)]["virtual_units"]
        assert r["K"] % q == 0 and index < 4 and prime_bits(q, M, prods, E) == 0
        replay.append([r["tag"], q, index])
    c = library["control"]
    M, K = c["M"], c["K"]
    x, s, z = c["point"]
    assert x**6 + M * s**6 == 3 * K * K * z**6
    basis = verify_basis(library["cover_bases"][str(M)]["basis"], 27 * M)
    P = library["mirror_fields"][str(M)]["virtual_units"]
    options = [(tuple(e), b) for e, b in c["pairs_up_to_sign"]]
    for q in (11, 37, 113):
        assert K % q == 0 and all(prime_bits(q, M, P, [e]) for e, b in options)
        options = binary_at_support(q, M, basis, options)
        assert options
    return {"old_tag_prime_block": replay, "positive_triple": [5, 17, 43], "K": K, "remaining": options}


def audit(rows, seed, field, basis):
    M = seed["M"]
    mf = seed_check(seed)
    assert field["M"] == M
    products = field["virtual_units"]
    dummy = {"seed": seed, "target": {"K": 1, "kfac": {}}}
    pairs, mod, tables = joint_tables(dummy, products, basis)
    output = []
    for t in rows:
        target = target_from(*t["tag"])
        K, kf = target["K"], target["kfac"]
        assert t["K"] == K and K % 7 in (1, 6)
        active = earlier_match(K, mod, tables)
        options = [
            pair
            for j, pair in enumerate(pairs)
            if active >> j & 1 and all(prime_bits(q, M, products, [pair[0]]) for q in kf)
        ]
        assert json.loads(json.dumps(options)) == t["small_joint"]
        assert all(
            allowed_scales(p, integer_signature(3 * K * K, p), integer_signature(M, p)) for p in mf
        )
        trace = []
        for q in sorted(kf):
            new = binary_at_support(q, M, basis, options)
            if new != options:
                trace.append([q, new])
            options = new
            if not options:
                break
        real = sieve_sqrt3_multiprime_join(M, mf, K, kf, GOOD_DESCENT_PRIMES)
        mirror = mirror_sieve(M, K, kf, products, 1600)
        remaining = [pair for pair in options if pair[0] in mirror["surviving_exponents"]]
        record = {
            "M": M,
            "target": target,
            "binary_trace": trace,
            "mirror": mirror,
            "remaining": remaining,
            "sqrt3": real,
        }
        output.append(record)
        print(t["tag"], len(remaining), len(real["survivors"]), flush=True)
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bank", type=Path, default=DATA / "kernel_block_search.json")
    parser.add_argument("--gp", help="Also recheck the archived mirror field bases")
    parser.add_argument("--euler-exe", type=Path)
    dst = parser.add_mutually_exclusive_group(required=True)
    dst.add_argument("--out", type=Path)
    dst.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if bool(args.gp) != bool(args.euler_exe):
        parser.error("pass --gp and --euler-exe together")
    d = read(args.bank)
    result = {"controls": controls(), "rows": []}
    for M, v in d["audit_inputs"].items():
        seed = v["seed"]
        field = v["field"]
        if args.gp:
            check_field(args.gp, args.euler_exe, int(M), field)
        basis = verify_basis(v["basis"], 27 * int(M))
        rows = [
            r
            for w in d["windows"]
            for f in w["fields"]
            if f["M"] == int(M)
            for r in f["kernel_rows"]
            if "K" in r
        ]
        result["rows"].extend(audit(rows, seed, field, basis))
    assert len(result["rows"]) == sum(w["totals"].get("m_support", 0) for w in d["windows"])
    keys = {(r["M"], r["target"]["K"]) for r in result["rows"]}
    assert len(keys) == len(result["rows"])
    previous = old_keys(
        tuple(
            DATA / name
            for name in (
                "inverse_weighted_seeds.json",
                "inverse_weighted_seeds_low_m.json",
                "frontloaded_weighted_joins.json",
            )
        )
    )
    previous.update((v["M"], v["K"]) for v in read(DATA / "joint_weighted_windows.json")["covered_rows"])
    assert keys.isdisjoint(previous)
    assert all(r["mirror"]["surviving_exponents"] for r in result["rows"])
    for r in result["rows"]:
        if not r["remaining"]:
            assert r["binary_trace"][-1][0] > 421 and not r["binary_trace"][-1][1]
    assert all(not r["sqrt3"]["survivors"] or r["remaining"] for r in result["rows"])
    kept = {
        (r["M"], r["target"]["K"]) for r in result["rows"] if r["remaining"] and r["sqrt3"]["survivors"]
    }
    assert kept == {(r["seed"]["M"], r["target"]["K"]) for r in d["new_joins"]}
    if args.verify:
        assert json.loads(json.dumps(result)) == read(args.verify)
    else:
        args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
