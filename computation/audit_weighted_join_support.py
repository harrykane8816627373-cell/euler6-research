"""Track common sixth-power scaling and signs at good and support primes."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
from math import gcd
from pathlib import Path

from sympy import primerange, sqrt_mod

from audit_imaginary_weighted_joins import (
    DATA,
    compact_rows,
    imaginary_anchors,
    joint_sieve,
    multiply,
    rays,
    remove_ideal_support,
)
from search_compact_sqrt3_joins import sieve_sqrt3_multiprime_join


# Signs of the real generator, the real norm, and the imaginary generator.
SIGNS = tuple(product((1, -1), repeat=3))
REAL_SIGNS = tuple(product((1, -1), repeat=2))


def residue(value, modulus):
    value = Fraction(value)
    return value.numerator * pow(value.denominator, -1, modulus) % modulus


def in_power_group(x, exponent, p):
    return x % p != 0 and pow(x % p, (p - 1) // gcd(exponent, p - 1), p) == 1


@cache
def cube_classes(p):
    """Two cube representatives modulo sixth powers of units."""
    non_square = 2
    while pow(non_square, (p - 1) // 2, p) == 1:
        non_square += 1
    return 1, pow(non_square, 3, p)


def ring_power(value, exponent, radical, p):
    result = (1, 0)
    while exponent:
        if exponent & 1:
            result = multiply(result, value, radical, p)
        value = multiply(value, value, radical, p)
        exponent >>= 1
    return result


@cache
def real_root(p):
    return sqrt_mod(3, p)


def real_at_k(g_real, c, s, real_sign, norm_sign, p):
    """Test the two unit coordinates c^3 and s^3 at p | K."""
    a, b = (x % p for x in g_real)
    root = real_root(p)
    if root is not None:
        return all(in_power_group(real_sign * c * pow((a + b * r) % p, -1, p), 6, p)
                   for r in (root, -root))
    inv_norm = pow((a * a - 3 * b * b) % p, -1, p)
    quotient = (real_sign * c * inv_norm * a % p, -real_sign * c * inv_norm * b % p)
    if ring_power(quotient, (p * p - 1) // 6, 3, p) != (1, 0):
        return False
    return ring_power(quotient, (p + 1) // 2, 3, p) == (norm_sign * s % p, 0)


def nonzero_embedding(a, b, root, p):
    """At split support primes exactly one embedding is a unit."""
    if (a + b * root) % p == 0:
        root = -root
    unit = (a + b * root) % p
    assert unit and (a - b * root) % p == 0
    return root, unit


def at_support(g_real, g_imag, ideal_norm, M, K, p, signs, imaginary_degree=6):
    """Check the common scale on the forced unit coordinates at p | MK."""
    real_sign, norm_sign, imag_sign = signs
    g0, g1 = (residue(x, p) for x in g_imag)
    if M % p == 0:
        r, unit = nonzero_embedding(g_real[0], g_real[1], real_root(p), p)
        z_ratio = pow(K * r % p, -1, p)
        imag_unit = imag_sign * g0 % p
        if z_ratio * imag_unit % p != pow(residue(ideal_norm, p), imaginary_degree // 2, p):
            return False
        return in_power_group(z_ratio, 3, p) and any(
            in_power_group(2 * c * real_sign * pow(unit, -1, p), 6, p)
            and in_power_group(c * pow(imag_unit, -1, p), imaginary_degree, p)
            for c in cube_classes(p)
        )

    assert K % p == 0
    r, unit = nonzero_embedding(g0, g1, sqrt_mod(-M, p), p)
    s_ratio = pow(r % p, -1, p)
    return in_power_group(s_ratio, 3, p) and any(
        in_power_group(2 * c * imag_sign * pow(unit, -1, p), imaginary_degree, p)
        and real_at_k(g_real, c, c * s_ratio % p, real_sign, norm_sign, p)
        for c in cube_classes(p)
    )


def direct_support(g_real, g_imag, ideal_norm, M, K, p, signs):
    """Enumerate the two forced unit coordinates for the small-prime cross-check."""
    real_sign, norm_sign, imag_sign = signs
    a, b = (residue(x, p) for x in g_imag)
    imag_norm = pow(residue(ideal_norm, p), 3, p)
    divides_m = M % p == 0
    inv_k = pow(K, -1, p) if divides_m else None
    real, imag = set(), set()
    for value, norm in rays(3 % p, p, p):
        c, w = multiply(g_real, value, 3, p)
        if divides_m:
            other = real_sign * w * inv_k % p
        elif w:
            continue
        else:
            other = norm_sign * norm % p
        add_unit_pair(real, real_sign * c % p, other, p)
    for value, norm in rays(-M % p, p, p):
        c, w = multiply((a, b), value, -M, p)
        other = imag_norm * norm % p if divides_m else imag_sign * w % p
        add_unit_pair(imag, imag_sign * c % p, other, p)
    return bool(real & imag)


def add_unit_pair(image, c, other, p):
    if c in cubes(p) and other in cubes(p) and c and other:
        image.add((other * pow(c, -1, p) % p, six_coset(c, p)))


@cache
def cubes(modulus):
    return frozenset(pow(x, 3, modulus) for x in range(modulus))


@cache
def six_coset(pivot, p):
    if p == 2:
        return pivot % 8
    return pow(pivot % p, (p - 1) // 2, p)


def signed_images(generator, radical, norm_scale, coord_scale, p, modulus, real):
    """Reduce the three cube coordinates modulo common sixth powers of units."""
    a, b = (residue(x, modulus) for x in generator)
    unit_cubes = cubes(modulus)
    patterns = [(u, s, u) for u, s in REAL_SIGNS] if real else [(e, e, 1) for e in (1, -1)]
    images = tuple(set() for _ in patterns)
    for value, norm in rays(radical % modulus, p, modulus):
        c, w = multiply((a, b), value, radical, modulus)
        w = w * coord_scale % modulus
        if c not in unit_cubes or w not in unit_cubes:
            continue
        n = norm * norm_scale % modulus
        coords = (c, n, w) if real else (c, w, n)
        if p <= 3 and any(x % p == 0 for x in coords):
            continue
        pivot = next((i for i, x in enumerate(coords) if x % p), None)
        if pivot is None:
            continue
        inv = pow(coords[pivot], -1, modulus)
        reduced = tuple(x * inv % modulus for x in coords)
        for pattern, image in zip(patterns, images):
            d = pattern[pivot]
            normalized = tuple(d * sign * x % modulus for sign, x in zip(pattern, reduced))
            image.add((*normalized, six_coset(d * coords[pivot] % modulus, p)))
    return images


def refine(rows, real, M, K, support, good):
    exclusions = Counter()
    result = []
    real_images = {}
    cross_checks = 0
    for (label, generator, ideal_norm), record in rows:
        assert (label[0], label[1]) == (tuple(record["orientation"]), tuple(record["ideal_root"]))
        possible = {(i, j) for i in record["surviving_real_classes"] for j in range(len(SIGNS))}
        rejected = []
        for p in support:
            if not possible:
                break
            local = remove_ideal_support(generator, ideal_norm, M, p)
            assert local is not None
            keep = set()
            for i, j in possible:
                inputs = (real[i]["g"], *local, M, K, p, SIGNS[j])
                passes = at_support(*inputs)
                if p <= 71:
                    assert passes == direct_support(*inputs)
                    cross_checks += 1
                if passes:
                    keep.add((i, j))
            if keep != possible:
                rejected.append([p, sorted(possible - keep)])
                exclusions[p] += len(possible - keep)
            possible = keep
        for p, modulus in good:
            if not possible:
                break
            local = remove_ideal_support(generator, ideal_norm, M, p)
            assert local is not None
            g, n = local
            imag = signed_images(g, -M, pow(residue(n, modulus), 3, modulus), 1, p, modulus, False)
            keep = set()
            for i, j in possible:
                key = i, modulus
                if key not in real_images:
                    real_images[key] = signed_images(real[i]["g"], 3, 1, pow(K, -1, modulus), p, modulus, True)
                if real_images[key][j // 2] & imag[j % 2]:
                    keep.add((i, j))
            if keep != possible:
                rejected.append([modulus, sorted(possible - keep)])
                exclusions[modulus] += len(possible - keep)
            possible = keep
        result.append({"orientation": list(label[0]), "ideal_root": list(label[1]),
                       "obstructions": rejected, "survivors": sorted(possible)})
    return result, dict(sorted(exclusions.items())), cross_checks


def controls(gp):
    # Exercise ramified normalization and both results of the M-support test.
    p, M = 37, 74
    from_root = pow(real_root(p), -1, p)
    local = remove_ideal_support((Fraction(-M**3), Fraction(0)), Fraction(M), M, p)
    assert local == ((1, 0), 1)
    check = ((1, from_root), *local, M, from_root, p)
    assert at_support(*check, (1, 1, 1)) and direct_support(*check, (1, 1, 1))
    check = ((1, from_root), (Fraction(2), Fraction(0)), Fraction(1), M, from_root, p)
    assert not at_support(*check, (1, 1, 1)) and not direct_support(*check, (1, 1, 1))

    P, K, z = 1275021037, 85, 7
    M = 2 * P
    assert 1 + M == 3 * K**2 * z**6
    mf, kf = {P: 1}, {5: 1, 17: 1}
    real = sieve_sqrt3_multiprime_join(M, mf, K, kf)["survivors"]
    _, _, _, _, imag = imaginary_anchors(gp, M, kf, mf)
    good = [(2, 32), (3, 81), (7, 343), (13, 169), *((p, p) for p in primerange(7, 100) if M * K % p)]
    _, _, records = joint_sieve(imag, real, M, K, good)
    live = [(g, r) for g, r in zip(imag, records, strict=True) if r["surviving_real_classes"]]
    result, _, checked = refine(live, real, M, K, sorted(mf.keys() | kf.keys()), good)
    survivors = sum(len(r["survivors"]) for r in result)
    assert survivors
    return {"M": str(M), "K": K, "point": [1, 1, z], "signed_survivors": survivors,
            "direct_small_prime_checks": checked}


def audit(gp, row, baseline, prime_limit):
    seed, target = row["seed"], row["target"]
    M, K = int(seed["M"]), int(target["K"])
    mf = {int(p): e for p, e in seed["M_odd_factors"].items()}
    kf = {int(p): e for p, e in target["kfac"].items()}
    support = sorted(mf.keys() | kf.keys())
    real = baseline["real_classes"]
    inv, witnesses, _, _, imag = imaginary_anchors(gp, M, kf, mf)
    assert inv == baseline["class_group_invariants"]
    assert witnesses == baseline["reduced_ideal_witnesses"]
    # Recreate every record omitted by the compact certificate.
    primes = tuple(p for p in primerange(5, 998) if M * K % p)
    old_places = [(2, 32), (3, 81), *((p, p) for p in primes)]
    old_places.extend((p, p**(3 if p < 10 else 2)) for p in (5, 7, 13, 19, 31, 37) if p in primes)
    _, old_total, records = joint_sieve(imag, real, M, K, old_places)
    digest = sha256(json.dumps(records, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    assert digest == baseline["imaginary_certificates_sha256"]
    assert old_total == baseline["surviving_joint_classes"]
    good = [place for place in old_places if place[0] <= prime_limit]
    good.extend((p, p) for p in primerange(998, prime_limit + 1) if M * K % p)
    live = [(g, r) for g, r in zip(imag, records, strict=True) if r["surviving_real_classes"]]
    result, excluded, checked = refine(live, real, M, K, support, good)
    total = sum(len(r["survivors"]) for r in result)
    assert total + sum(excluded.values()) == old_total * len(SIGNS)
    return {"tag": baseline["tag"], "M": str(M), "K": str(K), "support_primes": support,
            "input_class_pairs": old_total, "signed_input_pairs": old_total * len(SIGNS),
            "excluded": excluded, "signed_survivors": total,
            "direct_small_prime_checks": checked,
            "unsigned_survivors": sum(len({i for i, _ in r["survivors"]}) for r in result),
            "excluded_all_heights": total == 0,
            "refined_classes": result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", required=True)
    parser.add_argument("--prime-limit", type=int, default=997)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.prime_limit < 5:
        parser.error("use a prime bound of at least 5")
    baseline = json.loads((DATA / "imaginary_weighted_join_descent.json").read_text(encoding="utf-8"))
    assert baseline["prime_limit"] == 997
    positive_control = controls(args.gp)
    results = []
    for source, known in zip(compact_rows(), baseline["rows"], strict=True):
        assert [source["target"][k] for k in ("m", "n")] == known["tag"]
        assert known["class_group_check"]["status"] == "certified_by_reduced_forms"
        if not known["excluded_all_heights"]:
            row = audit(args.gp, source, known, args.prime_limit)
            results.append(row)
            print(row["tag"], row["unsigned_survivors"], row["signed_survivors"], row["excluded"], flush=True)
    args.out.write_text(json.dumps({"prime_limit": args.prime_limit, "sign_order": SIGNS,
                                    "positive_control": positive_control, "rows": results},
                                   indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
