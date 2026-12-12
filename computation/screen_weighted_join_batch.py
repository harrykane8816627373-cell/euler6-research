"""Prioritize exact construction by joining mirror cube classes to the first two-cover."""

import argparse
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import product
from math import gcd, prod
from pathlib import Path

from audit_elliptic_residuals import pari
from audit_inverse_weighted_joins import label_of, projection_label, weighted_points
from audit_large_join_elliptic_quotients import model
from construct_inverse_kummer_pencil import construct
from probe_weighted_join_conics import genuine_solution, point_window, projections
from reverse_projective_blocks import certified_prime
from screen_weighted_mirror import (
    all_readouts,
    class_space,
    image_character,
    mask_products,
    mirror_sieve,
)
from sieve_large_join_two_cover_labels import cover_basis, local_cover_samples, sieve
from sieve_rank_three_two_covers import finite_labels
from sympy import factorint, primerange


def error_status(error):
    if isinstance(error, subprocess.TimeoutExpired):
        return {"status": "timeout"}
    return {"status": "pari_error", "message": " ".join(str(error).split())[:400]}


def mirror_field(gp, exe, M):
    try:
        return class_space(gp, exe, M)
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ArithmeticError) as error:
        return error_status(error)


def support(row):
    seed, target = row["seed"], row["target"]
    M, K = int(seed["M"]), int(target["K"])
    kf = {int(p): e for p, e in target["kfac"].items()}
    primes = sorted({2, 3, *kf, *map(int, seed["fac"])})
    return M, K, kf, primes


def validate_input(row):
    M, K, kf, _ = support(row)
    mf = {int(p): e for p, e in row["seed"]["fac"].items()}
    if not (
        M % 8 == M % 9 == 2
        and K > 0
        and gcd(6 * M, K) == 1
        and M == 2 * prod(p**e for p, e in mf.items())
        and K == prod(p**e for p, e in kf.items())
        and all(p > 3 and 1 <= e < 6 and certified_prime(p) for p, e in mf.items())
        and all(e in (1, 2) and certified_prime(p) for p, e in kf.items())
    ):
        raise ValueError("expected factored, coprime sixth-free M and cube-free K in the unit charts")


def squarefree_radicand(row):
    d = 2
    for p, e in row["seed"]["fac"].items():
        if e % 2:
            d *= int(p)
    return d


def cover_description(row):
    M, K, kf, _ = support(row)
    a, b, d, B = model(M, K, kf, 0, "direct")
    return {"a": a, "b": b, "scale": d, "B": B, "chart": 1, "direction": "direct"}


def certify_cover_field(gp, M, stack, timeout):
    """Certify the actual cubic class and unit data used to produce this basis."""
    primes = [2, 3, *sorted(p for p in factorint(M) if p > 3)]
    code = (
        f"default(factor_proven,1);addprimes({primes});setrand(1);"
        f"R=ellrankinit(ellinit([0,{27 * M}])); B=R[3][1];"
        "print([B.disc,B.cyc,bnfcertify(B)]); quit(0);\n"
    )
    try:
        disc, inv, flag = json.loads(pari(gp, code, stack=stack, timeout=timeout))
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ArithmeticError) as error:
        return error_status(error)
    return {
        "status": "certified" if flag == 1 else "uncertified",
        "discriminant": disc,
        "candidate_invariants": inv,
    }


def first_cover(gp, row, stack, timeout):
    M, _, _, _ = support(row)
    try:
        # This quotient depends only on M. K's support is not needed for its computation.
        primes = sorted({2, 3, *map(int, row["seed"]["fac"])})
        return {"status": "computed", "basis": cover_basis(gp, 27 * M, primes, stack, timeout)}
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ArithmeticError) as error:
        return error_status(error)


def joint_cubic_quadratic(row, cover, basis, products, cubic_masks, binary_masks, limit):
    M, K, _, _ = support(row)
    d = squarefree_radicand(row)
    D = 3 * d
    pairs = {(tuple(c), b) for c, b in product(cubic_masks, binary_masks)}
    changes = []
    checked = 0
    for p in primerange(5, limit + 1):
        if M * K % p == 0:
            continue
        roots, label = finite_labels(cover["B"], p)
        if not roots:
            continue
        readouts = all_readouts(products, D, p)
        if readouts is None:
            continue
        root, chars = readouts
        samples = local_cover_samples(basis, p, label)
        if samples is None:
            continue
        checked += 1
        possible = {
            (image_character(t, M, K, p, root, d), projection_label(t, cover, label, M, K, p))
            for t in weighted_points(M, K, p)
        }
        values = mask_products(chars, D, p)
        keep = {(c, b) for c, b in pairs if (values[c], label_of(b, samples)) in possible}
        if keep != pairs:
            changes.append(
                {
                    "p": p,
                    "mirror_root": root,
                    "mirror_basis_characters": chars,
                    "cover_samples": samples,
                    "joint_image": sorted(possible),
                    "remaining": sorted(keep),
                }
            )
        pairs = keep
        if not pairs:
            break
    return {"places": checked, "changes": changes, "surviving_pairs": sorted(pairs)}


def first_chart_window(gp, row, height):
    M, K, _, _ = support(row)
    out = point_window(gp, projections(M, K)[0], height)
    out.update(height=height, derived_weights=[], counterexamples=[])
    for u, v in out.get("affine_points", []):
        c, y = Fraction(u), Fraction(v)
        if not (c > 0 and y > 0):
            continue
        q = y / 3
        valuations = factorint(q.numerator)
        for p, e in factorint(q.denominator).items():
            valuations[p] = valuations.get(p, 0) - e
        wanted = 1
        for p, e in valuations.items():
            wanted *= int(p) ** (e % 3)
        out["derived_weights"].append({"c_over_s": u, "y": v, "required_K": str(wanted)})
        if K == wanted:
            from audit_single_cube_seeds import cube_root

            z = cube_root(q / K)
            assert z and z > 0 and c**6 + M == 3 * K * K * z**6
            out["counterexamples"].append(genuine_solution(row, c / z, 1 / z))
    return out


def controls(gp, exe, stack):
    M, K = 2550042074, 85
    row = {"seed": {"M": M, "fac": {1275021037: 1}}, "target": {"K": K, "kfac": {5: 1, 17: 1}}}
    space = class_space(gp, exe, M)
    assert space["status"] == "certified"
    mirror = mirror_sieve(M, K, {5: 1, 17: 1}, space["virtual_units"], 300)
    assert 1 + M == 3 * K * K * 7**6 and mirror["surviving_exponents"]
    cover = cover_description(row)
    basis = first_cover(gp, row, stack, 40)["basis"]
    _, masks = sieve({"M": M, "K": K}, cover, basis, 300)
    joined = joint_cubic_quadratic(
        row, cover, basis, space["virtual_units"], mirror["surviving_exponents"], masks, 300
    )
    assert joined["surviving_pairs"]
    return {
        "M": M,
        "K": K,
        "point": [1, 1, 7],
        "remaining_mirror": mirror["surviving_exponents"],
        "remaining_joint": joined["surviving_pairs"],
    }


def screen(row, field, cover_result, gp, args):
    M, K, kf, _ = support(row)
    result = {"tag": [row["target"]["m"], row["target"]["n"]], "M": M, "K": K}
    complete_mirror = field["status"] == "certified"
    d = squarefree_radicand(row)
    if "virtual_units" in field:
        report = mirror_sieve(M, K, kf, field["virtual_units"], args.prime_limit, d)
        result["mirror"] = report
        if not report["surviving_exponents"] and complete_mirror:
            return {**result, "status": "excluded_by_mirror"}
    if cover_result["status"] != "computed":
        return {**result, "cover": cover_result, "status": "unfinished_cover"}
    cover = cover_description(row)
    basis = cover_result["basis"]
    changes, masks = sieve({"M": M, "K": K}, cover, basis, args.prime_limit)
    result["cover"] = {"description": cover, "changes": changes, "surviving_classes": masks}
    if not masks:
        return {**result, "status": "empty_cover_sieve"}

    if complete_mirror:
        joint = joint_cubic_quadratic(
            row,
            cover,
            basis,
            field["virtual_units"],
            report["surviving_exponents"],
            masks,
            args.prime_limit,
        )
        result["joint"] = joint
        masks = sorted({b for _, b in joint["surviving_pairs"]})
        if not masks:
            return {**result, "status": "empty_joint_sieve"}

    result["status"] = "survives_joint" if complete_mirror else "unfinished_mirror"
    if not complete_mirror:
        return result
    if len(masks) > 16:
        result["pencils"] = {"status": "mask_budget", "count": len(masks)}
    else:
        expanded = {**cover, "basis": [[[str(v) for v in poly] for poly in t] for t in basis]}
        result["pencils"] = [
            construct(gp, row, expanded, mask, args.pencil_prime_limit, args.height, args.budget)
            for mask in masks
        ]
        if any(r["status"] == "counterexample" for r in result["pencils"]):
            result["status"] = "counterexample"
        elif all(r["status"].startswith("excluded_") for r in result["pencils"]):
            result["status"] = "empty_pencil_sieve"
    if result["status"] == "survives_joint":
        result["first_chart"] = first_chart_window(gp, row, args.genus_height)
        if result["first_chart"]["counterexamples"]:
            result["status"] = "counterexample"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", required=True)
    parser.add_argument("--euler-exe", required=True, type=Path)
    parser.add_argument("--seeds", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--prime-limit", type=int, default=1600)
    parser.add_argument("--pencil-prime-limit", type=int, default=800)
    parser.add_argument("--height", type=int, default=1_000_000_000)
    parser.add_argument("--budget", type=int, default=1_000_000)
    parser.add_argument("--genus-height", type=int, default=5_000_000)
    parser.add_argument("--cover-seconds", type=int, default=50)
    parser.add_argument("--class-seconds", type=int, default=35)
    parser.add_argument("--stack-mb", type=int, default=1400)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if (
        min(args.workers, args.cover_seconds, args.class_seconds, args.height, args.budget) < 1
        or args.stack_mb < 400
    ):
        parser.error("use positive bounds and a stack of at least 400 MB")
    stack = args.stack_mb * 1_000_000
    rows = json.loads(args.seeds.read_text(encoding="utf-8"))["new_joins"]
    out = {
        "parameters": {k: v for k, v in vars(args).items() if isinstance(v, int)},
        "control": controls(args.gp, args.euler_exe, stack),
        "mirror_fields": {},
        "cover_bases": {},
        "rows": [],
    }

    def save():
        args.out.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    save()
    with ThreadPoolExecutor(args.workers) as pool:
        groups = {}
        for row in rows:
            validate_input(row)
            M = int(row["seed"]["M"])
            groups.setdefault(M, []).append(row)
        fields = {M: squarefree_radicand(group[0]) for M, group in groups.items()}
        jobs = {
            d: pool.submit(mirror_field, args.gp, args.euler_exe, d) for d in sorted(set(fields.values()))
        }
        for M, group in groups.items():
            d = fields[M]
            field = jobs[d].result()
            out["mirror_fields"][M] = field
            admitted = []
            for row in group:
                if field["status"] == "certified":
                    _, K, kf, _ = support(row)
                    report = mirror_sieve(M, K, kf, field["virtual_units"], args.prime_limit, d)
                    if not report["surviving_exponents"]:
                        tag = [row["target"]["m"], row["target"]["n"]]
                        out["rows"].append(
                            {"tag": tag, "M": M, "K": K, "mirror": report, "status": "excluded_by_mirror"}
                        )
                        print(tag, "excluded_by_mirror", flush=True)
                        continue
                admitted.append(row)
            groups[M] = admitted
            save()

        cover_jobs = {
            M: pool.submit(first_cover, args.gp, group[0], stack, args.cover_seconds)
            for M, group in groups.items()
            if group
        }
        for M, group in groups.items():
            if not group:
                continue
            first = cover_jobs[M].result()
            out["cover_bases"][M] = (
                {
                    "status": "computed",
                    "basis": [[[str(v) for v in poly] for poly in t] for t in first["basis"]],
                }
                if first["status"] == "computed"
                else first
            )
            reports = [
                pool.submit(screen, row, out["mirror_fields"][M], first, args.gp, args) for row in group
            ]
            done = [j.result() for j in reports]
            if any(x["status"].startswith("empty_") for x in done):
                cert = certify_cover_field(args.gp, M, stack, args.class_seconds)
                out["cover_bases"][M]["field_certificate"] = cert
                for x in done:
                    if x["status"].startswith("empty_"):
                        prefix = "excluded_" if cert["status"] == "certified" else "conditional_"
                        x["status"] = x["status"].replace("empty_", prefix, 1)
            for x in done:
                print(x["tag"], x["status"], flush=True)
            out["rows"].extend(done)
            save()


if __name__ == "__main__":
    main()
