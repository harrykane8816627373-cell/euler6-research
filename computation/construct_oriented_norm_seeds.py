"""Construct representatives for imaginary quadratic square descent on M = 2P."""

import argparse
import json
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, prod
from pathlib import Path

from sympy import sqrt_mod
from sympy.ntheory.modular import crt

from audit_elliptic_residuals import pari
from audit_imaginary_weighted_joins import DATA
from probe_weighted_join_conics import conic


def second_intersection(base, direction, M):
    c, s, z = base
    x, y = direction
    q = x * x + M * y * y
    cross = 2 * (c * x + M * s * y)
    return q * c - cross * x, q * s - cross * y, q * z


def primitive(point):
    content = gcd(*point)
    return tuple(x // content for x in point)


def oriented_units(point, root, p):
    c, s, z = point
    return c * s * z % p != 0 and (c + root * s) % p == 0


def local_direction(base, M, K, p, root):
    """Choose a line through base whose other point has the requested orientation."""
    c0, s0, z0 = base
    modulus = p**2
    while True:
        for s in (1, 2):
            c = sqrt_mod(3 * K * K - M * s * s, modulus)
            assert c is not None
            if (c + root * s) % p != 0:
                c = -c
            direction = c * z0 - c0, s * z0 - s0
            if not any(direction):
                continue
            raw = second_intersection(base, direction, M)
            if oriented_units(primitive(raw), root, p):
                precision = p
                content = gcd(*raw)
                while content % p == 0:
                    content //= p
                    precision *= p
                # The integer quadratic map preserves the raw point modulo precision.
                return precision, tuple(x % precision for x in direction)
        modulus *= p


def construct(base, M, K, primes):
    assert gcd(*base) == 1
    assert base[0]**2 + M * base[1]**2 == 3 * K * K * base[2]**2
    roots = [sqrt_mod(-M, p) for p in primes]
    assert all(roots)
    directions = [[local_direction(base, M, K, p, sign * r)
                   for sign in (1, -1)] for p, r in zip(primes, roots, strict=True)]
    rows = []
    for bits in product((0, 1), repeat=len(primes)):
        conditions = [pair[bit] for pair, bit in zip(directions, bits, strict=True)]
        moduli = [modulus for modulus, _ in conditions]
        vectors = [vec for _, vec in conditions]
        direction = tuple(int(crt(moduli, values, symmetric=True)[0]) for values in zip(*vectors, strict=True))
        assert any(direction)
        c, s, z = primitive(second_intersection(base, direction, M))
        assert z > 0 and c * s and gcd(c, s) == 1 and gcd(c, 2 * M) == 1
        assert c * c + M * s * s == 3 * K * K * z * z
        assert all(oriented_units((c, s, z), (1 - 2 * bit) * root, p)
                   for p, root, bit in zip(primes, roots, bits, strict=True))
        rows.append({"orientation": bits, "conic_point": list(map(str, (c, s, z)))})
    return roots, rows


def covers_point(M, seed, point, multiplier):
    """Evaluate either norm map at supplied rational parameters."""
    c, s, z = seed
    x, y = point
    a, b = x * x - M * y * y, 2 * x * y
    return (multiplier * (c * a - M * s * b),
            multiplier * (c * b + s * a),
            multiplier * z * (x * x + M * y * y))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", required=True)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--source", type=Path, help="alternative M=2P weighted seed library")
    parser.add_argument("--tag", type=int, nargs=2, action="append")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    control = {"M": 2550042074, "K": 85, "point": [1, 1, 343]}
    M = control["M"]
    roots, control_rows = construct(control["point"], M, control["K"], [3, 5, 17])
    expected_signs = tuple(int((1 + root) % p != 0) for p, root in zip((3, 5, 17), roots, strict=True))
    record = next(row for row in control_rows if row["orientation"] == expected_signs)
    a, b, h = map(int, record["conic_point"])
    norm = a * a + M * b * b
    parameter = (Fraction(a + M * b, norm) + Fraction(343, h), Fraction(a - b, norm))
    if not any(parameter):
        parameter = (0, 1)
    C, S, Z = covers_point(M, (a, b, h), parameter, 1)
    assert 343 * C == 343 * S == Z
    if args.source:
        source = json.loads(args.source.read_text(encoding="utf-8"))["new_joins"]
        bases = {}
    else:
        conics = json.loads((DATA / "weighted_join_conic_probes.json").read_text(encoding="utf-8"))
        bases = {tuple(r["tag"]): tuple(map(int, r["conic_anchor"])) for r in conics["rows"]}
        source = json.loads((DATA / "unobstructed_sqrt3_joins.json").read_text(encoding="utf-8"))["unobstructed_joins"]
    results = []
    for row in source:
        target = row["target"]
        tag = (target["m"], target["n"])
        if args.tag and list(tag) not in args.tag:
            continue
        M, K = int(row["seed"]["M"]), int(target["K"])
        factors = {int(p): e for p, e in target["kfac"].items()}
        P = M // 2
        assert M == 2 * P and P % 12 == 1 and gcd(6 * M, K) == 1
        assert K == prod(p**e for p, e in factors.items()) and all(e in (1, 2) for e in factors.values())
        support = [3, *sorted(factors)]
        tests = json.loads(pari(args.gp, f"print(apply(isprime,{[P, *support]}));quit(0);\n"))
        assert all(tests)
        base = bases[tag] if tag in bases else conic(args.gp, M, K)
        roots, representatives = construct(base, M, K, support)
        for record in representatives:
            seed = tuple(map(int, record["conic_point"]))
            for multiplier in (1, 2):
                c, s, z = covers_point(M, seed, (2, 1), multiplier)
                assert c * c + M * s * s == 3 * K * K * z * z
        digest = sha256(json.dumps(representatives, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        results.append({"tag": tag, "M": str(M), "K": str(K), "support_primes": support, "roots": roots, "conic_anchor": list(map(str, base)),
                        "orientations": len(representatives), "square_norm_representatives": 2 * len(representatives),
                        "representatives_sha256": digest,
                        "representatives": representatives if args.full else representatives[:2]})
        print(tag, len(representatives), flush=True)
    if not results:
        parser.error("no matching seed")
    report = {"positive_control": control, "rows": results}
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
