"""Certify the common-kernel branch by coupling both norm descents to the mirror class."""

import argparse
import json
from hashlib import sha256
from math import gcd, prod
from pathlib import Path

from audit_imaginary_weighted_joins import (
    DATA,
    count_certificate,
    imaginary_anchors,
    remove_ideal_support,
)
from audit_inverse_weighted_joins import weighted_points
from audit_weighted_join_support import SIGNS, refine, residue, signed_images
from construct_unobstructed_sqrt3_joins import GOOD_DESCENT_PRIMES
from reverse_projective_blocks import certified_prime
from screen_weighted_mirror import (
    all_readouts,
    image_character,
    mask_products,
    mirror_sieve,
)
from search_compact_sqrt3_joins import sieve_sqrt3_multiprime_join
from sieve_universal_sqrt3_classes import candidates
from verify_frontloaded_joins import check_field, seed_check


def digest(rows):
    return sha256(json.dumps(sorted(rows), separators=(",", ":")).encode()).hexdigest()


def alternate_points(M, K, p):
    """Use s=1 and the s=0 chart, instead of c=1 and the c=0 chart."""
    sixth = {}
    for t in range(p):
        sixth.setdefault(pow(t, 6, p), []).append(t)
    for z in range(p):
        for c in sixth.get((3 * K * K * pow(z, 6, p) - M) % p, ()):
            yield c, 1, z
    for c in sixth.get(3 * K * K % p, ()):
        yield c, 0, 1


def images(points, M, K, p, root):
    classes = {}
    projective = set()
    for point in points:
        c, s, z = point
        assert (c**6 + M * s**6 - 3 * K * K * z**6) % p == 0
        inv = pow(next(x for x in point if x), -1, p)
        t = tuple(x * inv % p for x in point)
        assert t not in projective
        projective.add(t)
        label = image_character(point, M, K, p, root)
        # The actual cube coordinates may share either square class of scale.
        triple = tuple(pow(x, 3, p) for x in t)
        classes.setdefault(label, set()).update([(*triple, 1), (*triple, p - 1)])
    return projective, classes


def intersection(M, K, real, kf, mf, products, exponents, anchors, places):
    records = [
        (
            anchor,
            {
                "orientation": anchor[0][0],
                "ideal_root": anchor[0][1],
                "surviving_real_classes": list(range(len(real))),
            },
        )
        for anchor in anchors
    ]
    refined, excluded, checks = refine(records, real, M, K, sorted(set(mf) | set(kf)), [])
    live = {(i, j, k) for i, r in enumerate(refined) for j, k in r["survivors"]}
    total = len(anchors) * len(real) * len(SIGNS)
    assert len(live) + sum(excluded.values()) == total
    current = {(i, j, k, tuple(e)) for i, j, k in live for e in exponents}
    report = {
        "signed_total": total,
        "support_exclusions": excluded,
        "support_survivors": len(live),
        "cross_checks": checks,
        "joint_start": len(current),
        "changes": [],
    }
    for p in places:
        assert certified_prime(p) and M * K % p
        reads = all_readouts(products, 3 * M, p)
        if not reads or not current:
            continue
        root, chars = reads
        vals = mask_products(chars, 3 * M, p)
        pts, classes = images(weighted_points(M, K, p), M, K, p, root)
        assert (pts, classes) == images(alternate_points(M, K, p), M, K, p, root)
        imag, re = {}, {}
        keep = set()
        for i, j, k, e in sorted(current):
            if i not in imag:
                g, n = remove_ideal_support(anchors[i][1], anchors[i][2], M, p)
                imag[i] = signed_images(g, -M, pow(residue(n, p), 3, p), 1, p, p, False)
            if j not in re:
                re[j] = signed_images(real[j]["g"], 3, 1, pow(K, -1, p), p, p, True)
            if re[j][k // 2] & imag[i][k % 2] & classes.get(vals[e], set()):
                keep.add((i, j, k, e))
        if keep != current:
            report["changes"].append(
                {
                    "p": p,
                    "projective_points": len(pts),
                    "characters": chars,
                    "image_sizes": [[v, len(z)] for v, z in sorted(classes.items())],
                    "before": len(current),
                    "after": len(keep),
                    "remaining_sha256": digest(keep),
                }
            )
        current = keep
    report["survivors"] = sorted(current)
    return report


def run(gp, euler, counter, seed, field, places):
    M = seed["seed"]["M"]
    mf = seed_check(seed["seed"])
    t = seed["target"]
    m, n, A, B, F, G, K = [t[k] for k in ("m", "n", "A", "B", "F", "G", "K")]
    assert 0 < m < n and gcd(m, n) == 1 and (m + n) % 2
    assert (A, B, F) == (2 * m * n, n * n - m * m, n * n + m * m) and A * B * F == G**3 * K
    kf = {int(q): e for q, e in t["kfac"].items()}
    assert all(certified_prime(q) and e in (1, 2) for q, e in kf.items())
    assert gcd(42 * M, K) == 1 and prod(q**e for q, e in kf.items()) == K
    check_field(gp, euler, M, field)
    products = field["virtual_units"]
    mirror = mirror_sieve(M, K, kf, products, 1600)
    exponents = mirror["surviving_exponents"]
    assert exponents
    descent = sieve_sqrt3_multiprime_join(M, mf, K, kf, GOOD_DESCENT_PRIMES)
    assert json.loads(json.dumps(descent)) == seed["sqrt3"] and descent["survivors"]
    # In the focal case the weaker K-independent tests already leave exactly these four.
    preliminary, _ = candidates(M, sorted(mf))
    if M == 160740818430194 and m == 17480516 and n == 79556999:
        assert {r[2] for r in preliminary} == {tuple(r["g"]) for r in descent["survivors"]}
    inv, witnesses, primes, orientations, anchors = imaginary_anchors(gp, M, kf, mf)
    certificate = count_certificate(counter, M, inv, 4)
    assert inv == field["imaginary_subgroup"]["invariants"]
    joint = intersection(M, K, descent["survivors"], kf, mf, products, exponents, anchors, places)
    return {
        "tag": [m, n],
        "mirror": mirror,
        "class_number_check": certificate,
        "invariants": inv,
        "prime_order": primes,
        "orders_checked": witnesses,
        "orientations": orientations,
        "sixth_roots": len(anchors),
        "coupled": joint,
        "status": "excluded_all_heights" if not joint["survivors"] else "open",
    }


def control(gp):
    M, K = 2550042074, 85
    assert 1 + M == 3 * K * K * 7**6
    mf, kf = {1275021037: 1}, {5: 1, 17: 1}
    real = sieve_sqrt3_multiprime_join(M, mf, K, kf, GOOD_DESCENT_PRIMES)["survivors"]
    _, _, _, _, anchors = imaginary_anchors(gp, M, kf, mf)
    # The exact alpha itself supplies a genuine cubic class. No rank bound is used here.
    products = [[(9 * K * 7**3, 3, 1)]]
    report = intersection(
        M,
        K,
        real,
        kf,
        mf,
        products,
        [(1,)],
        anchors,
        [7, 11, 13, 19, 31, 37, 43, 61, 73, 79, 97, 103, 109],
    )
    assert report["survivors"]
    return {"M": M, "K": K, "point": [1, 1, 7], "remaining": len(report["survivors"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", required=True)
    parser.add_argument("--euler-exe", required=True, type=Path)
    parser.add_argument("--counter", required=True, type=Path)
    parser.add_argument("--seeds", type=Path, default=DATA / "kernel_block_search.json")
    parser.add_argument("--fields", type=Path, default=DATA / "frontloaded_weighted_certificates.json")
    parser.add_argument("--places", type=int, nargs="+", default=[37, 349, 661, 877, 1171])
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("--out", type=Path)
    output.add_argument("--verify", type=Path)
    args = parser.parse_args()
    fields = json.loads(args.fields.read_text(encoding="utf-8"))["mirror_fields"]
    rows = json.loads(args.seeds.read_text(encoding="utf-8"))["new_joins"]
    assert rows
    result = {"control": control(args.gp), "rows": []}
    for seed in rows:
        field = fields[str(seed["seed"]["M"])]
        report = run(args.gp, args.euler_exe, args.counter, seed, field, args.places)
        result["rows"].append(report)
        print(
            report["tag"],
            report["status"],
            report["orientations"],
            report["sixth_roots"],
            [(r["p"], r["after"]) for r in report["coupled"]["changes"]],
            flush=True,
        )
    if args.verify:
        assert json.loads(json.dumps(result)) == json.loads(args.verify.read_text(encoding="utf-8"))
    else:
        args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
