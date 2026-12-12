"""Replay exact mirror obstructions from stored HNF generators and compact products."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import gcd, prod
from pathlib import Path

from audit_imaginary_weighted_joins import ANCHOR_PROGRAM, DATA
from certify_open_weighted_joins import (
    MIRROR_VERIFY,
    gp_lines,
    quadratic_index_bound,
    split_unit_residue,
)
from construct_mirror_steered_joins import earlier_match
from construct_unobstructed_sqrt3_joins import GOOD_DESCENT_PRIMES, PLACES_SMALL
from exclude_weighted_families import verify as check_families
from prepare_joint_weight_tables import joint_tables
from reverse_projective_blocks import certified_prime
from screen_weighted_join_batch import controls
from screen_weighted_mirror import (
    all_readouts,
    factor_text,
    mask_products,
    mirror_sieve,
)
from search_compact_sqrt3_joins import sieve_sqrt3_multiprime_join
from sieve_gaussian_ratio_lattices import integer_signature
from sieve_large_join_two_cover_labels import verify_basis
from weighted_sixth_local_join import allowed_scales


def read(name):
    return json.loads((DATA / (name + ".json")).read_text(encoding="utf-8"))


def canonical(value):
    return json.loads(json.dumps(value))


def check_field(gp, exe, M, field):
    assert field["M"] == M and field["status"] == "certified" and M % 8 == M % 9 == 2
    group = field["imaginary_subgroup"]
    # Supply the stored subgroup directly to the exact order tests, without bnfinit.
    program = (
        ANCHOR_PROGRAM
        + f"""
B=nfinit(x^2+{M});d={group["invariants"]};G={group["generators"]};
F=apply(v->[v[1],v[2];0,v[3]],G);
for(i=1,#F,if(F[i]!=idealhnf(B,F[i]),error("bad HNF")));
print(subgroup_orders(B,{M},d,F));
"""
    )
    (witnesses,) = gp_lines(gp, program)
    assert witnesses == group["reduced_order_witnesses"]
    assert all(a > 0 and c == 1 and (b * b + M) % a == 0 for a, b, c in group["generators"])
    assert len(group["generators"]) == len(group["invariants"])
    bound = group["bound"]
    result = quadratic_index_bound(
        exe, M, prod(group["invariants"]), bound["prime_bound"], bound["log_discriminant_upper"]
    )
    assert result == bound and 1 < Fraction(bound["class_group_index_upper"]) < 3
    upper = sum(e % 3 == 0 for e in group["invariants"])
    assert upper == group["rank"]
    if "nonprimary_imaginary_witness" in field:
        w = field["nonprimary_imaginary_witness"]
        factors = w["factors"]
        assert gp_lines(gp, MIRROR_VERIFY + f"\nmirrorcheck({-M},{factor_text([factors])});") == [[]]
        j = w["root_mod_9"]
        assert (j * j + M) % 9 == 0
        assert split_unit_residue(factors, -M, j, 3, 2) == w["unit_mod_9"] in (2, 4, 5, 7)
        upper -= 1
    products = field["virtual_units"]
    assert len(products) == upper + 1 == field["dimension_upper"]
    assert gp_lines(gp, MIRROR_VERIFY + f"\nmirrorcheck({3 * M},{factor_text(products)});") == [
        [] for _ in products
    ]
    remaining = set(product(range(3), repeat=len(products)))
    for rec in field["independence_witnesses"]:
        p = rec["p"]
        assert certified_prime(p)
        _, chars = all_readouts(products, 3 * M, p)
        assert canonical(chars) == rec["characters"]
        values = mask_products(chars, 3 * M, p)
        remaining = {e for e in remaining if values[e] == (1, 0)}
    assert remaining == {(0,) * len(products)}


def seed_check(seed):
    M = seed["M"]
    u, v, d = (seed[k] for k in ("u0", "v0", "d"))
    assert 0 < u < v and gcd(u, v) == 1 and d > 0 and u**6 + v**6 == M * d**6
    mf = {int(p): e for p, e in seed["fac"].items()}
    assert all(e == 1 and p % 12 == 1 and certified_prime(p) for p, e in mf.items())
    assert M == 2 * prod(mf)
    return mf


def check_row(seed, target, field, report):
    mf = seed_check(seed)
    M = seed["M"]
    m, n, A, B, F, G, K = (target[k] for k in ("m", "n", "A", "B", "F", "G", "K"))
    assert 0 < m < n and gcd(m, n) == 1 and (m + n) % 2 and G > 0
    assert (A, B, F) == (2 * m * n, n * n - m * m, n * n + m * m) and A * B * F == G**3 * K
    assert gcd(42 * M, K) == 1 and K % 7 in (1, 6)
    kf = {int(q): e for q, e in target["kfac"].items()}
    assert all(e in (1, 2) and certified_prime(q) for q, e in kf.items())
    assert K == prod(q**e for q, e in kf.items())
    for p in set(PLACES_SMALL) | set(kf) | set(mf):
        assert allowed_scales(p, integer_signature(3 * K * K, p), integer_signature(M, p))
    assert report["tag"] == [m, n] and (report["M"], report["K"]) == (M, K)
    audit = mirror_sieve(M, K, kf, field["virtual_units"], 1600)
    assert canonical(audit) == report["mirror"] and not audit["surviving_exponents"]
    if audit["changes"][-1].get("support"):
        assert audit["changes"][-1]["alpha_characters"] == [(1, 0)]
    return sieve_sqrt3_multiprime_join(M, mf, K, kf, GOOD_DESCENT_PRIMES)


def verify(gp, exe):
    check_families(read("weighted_family_witnesses"))
    seeds = read("frontloaded_weighted_joins")["new_joins"]
    audit = read("frontloaded_weighted_certificates")
    joint = read("joint_weighted_windows")
    assert canonical(controls(gp, exe, 1_400_000_000)) == audit["control"]
    fields = audit["mirror_fields"].copy()
    for M, field in joint["mirror_fields"].items():
        assert fields.setdefault(M, field) == field
    for M, field in fields.items():
        check_field(gp, exe, int(M), field)
    print("verified mirror spaces", len(fields), flush=True)
    by_key = {(r["M"], r["K"]): r for r in audit["rows"]}
    seen = set()
    for row in seeds:
        M, K = row["seed"]["M"], row["target"]["K"]
        report = by_key[M, K]
        assert report["status"] == "excluded_by_mirror"
        desc = check_row(row["seed"], row["target"], fields[str(M)], report)
        assert canonical(desc) == row["sqrt3"] and desc["survivors"]
        seen.add((M, K))
    assert len(seen) == len(seeds) == len(audit["rows"]) == 28
    source = {r["seed"]["M"]: r["seed"] for r in joint["new_joins"]}
    for seed in source.values():
        seed_check(seed)
    tables = {}
    for M, cover in joint["cover_bases"].items():
        basis = verify_basis(cover["basis"], 27 * int(M))
        row = {"seed": source[int(M)], "target": {"K": 1, "kfac": {}}}
        tables[int(M)] = joint_tables(row, fields[M]["virtual_units"], basis)
    control = joint["control"]
    c, s, z = control["point"]
    assert c**6 + control["M"] * s**6 == 3 * control["K"] ** 2 * z**6
    for r in [control, *joint["covered_rows"]]:
        M, K = r["M"], r["K"]
        pairs, mod, t = tables[M]
        bits = earlier_match(K, mod, t)
        active = [v for j, v in enumerate(pairs) if bits >> j & 1]
        assert active and canonical(active) == r.get("class_pairs", r.get("pairs_up_to_sign"))
        if r is control:
            continue
        assert (M, K) not in seen and not r["after_mirror"]
        check_row(source[M], r["target"], fields[str(M)], r)
        assert r["mirror"]["changes"][-1]["support"]
        seen.add((M, K))
    assert len(seen) == 39
    print("verified 28 real-descent survivors, 11 additional joint rows, and both positive controls")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gp", required=True)
    ap.add_argument("--euler-exe", required=True, type=Path)
    args = ap.parse_args()
    verify(args.gp, args.euler_exe)
