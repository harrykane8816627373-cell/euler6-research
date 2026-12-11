"""Compare Kummer pencil directions with the same real and imaginary norm image."""

import argparse
import json
from itertools import product
from pathlib import Path

from sympy import primerange

from audit_imaginary_weighted_joins import imaginary_anchors, remove_ideal_support
from audit_weighted_join_support import refine, residue, signed_images
from construct_inverse_kummer_pencil import padded_forms
from search_joint_reciprocal_cover import homogeneous


def pencil_images(forms, p):
    """Return the projective cube triple, allowing both possible common unit classes."""
    if any(den % p == 0 for _, den, _ in forms):
        return None
    polynomials = [[c * pow(den, -1, p) % p for c in coeff] for coeff, den, _ in forms]
    squares, cubes = {}, {}
    for x in range(p):
        squares.setdefault(x*x % p, []).append(pow(x, 3, p))
        cubes.setdefault(pow(x, 3, p), []).append(x)
    result = set()
    for t in range(p + 1):
        u, v = (1, 0) if t == p else (t, 1)
        a, b, c = (homogeneous(poly, u, v) % p for poly in polynomials)
        if a == b == c == 0:
            return None  # A common zero may cancel on lifting.
        if a not in squares or b not in squares or c not in cubes:
            continue
        for coords in product(squares[a], squares[b], (c, -c)):
            pivot = next(x for x in coords if x % p)
            ratios = tuple(x * pow(pivot, -1, p) % p for x in coords)
            for sign in (1, p - 1):
                result.add((*ratios, sign))
    return result


def couple(gp, row, certified, pencils, limit):
    M, K = int(row["seed"]["M"]), int(row["target"]["K"])
    real = row["sqrt3"]["survivors"]
    mf, kf = ({int(p): e for p, e in factors.items()}
              for factors in (row["seed"]["fac"], row["target"]["kfac"]))
    inv, _, _, _, anchors = imaginary_anchors(gp, M, kf, mf)
    assert inv == certified["imaginary"]["candidate_invariants"]
    records = [(anchor, {"orientation": anchor[0][0], "ideal_root": anchor[0][1],
                         "surviving_real_classes": list(range(len(real)))}) for anchor in anchors]
    assert M % 8 == M % 9 == 2
    good = [(2, 32), (3, 81), *((p, m) for p, m in ((7, 343), (13, 169)) if M * K % p),
            *((p, p) for p in primerange(5, 997) if M * K % p)]
    refined, _, _ = refine(records, real, M, K, sorted(mf.keys() | kf.keys()), good)
    out = []
    for pencil in pencils:
        if pencil["status"] != "bounded_no_hit":
            continue
        current = {(i, j, k) for i, r in enumerate(refined) for j, k in r["survivors"]}
        initial = len(current)
        forms = padded_forms(pencil["forms"])
        tested = []
        changes = []
        for p in primerange(5, limit + 1):
            if M * K % p == 0:
                continue
            image = pencil_images(forms, p)
            if image is None:
                continue
            imag, re = {}, {}
            keep = set()
            for i, j, k in sorted(current):
                if i not in imag:
                    n = remove_ideal_support(anchors[i][1], anchors[i][2], M, p)
                    assert n is not None
                    g, norm = n
                    imag[i] = signed_images(g, -M, pow(residue(norm, p), 3, p), 1, p, p, False)
                if j not in re:
                    re[j] = signed_images(real[j]["g"], 3, 1, pow(K, -1, p), p, p, True)
                if image & re[j][k // 2] & imag[i][k % 2]:
                    keep.add((i, j, k))
            tested.append(p)
            if keep != current:
                changes.append({"p": p, "pencil_labels": len(image), "excluded_pairs": sorted(current - keep)})
            current = keep
            if not current:
                break
        out.append({"mask": pencil["mask"], "initial_signed_pairs": initial,
                    "primes_checked": tested, "changes": changes, "surviving_signed_pairs": sorted(current)})
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", required=True)
    parser.add_argument("--seeds", type=Path, required=True)
    parser.add_argument("--audit", type=Path, required=True)
    parser.add_argument("--pencils", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--prime-limit", type=int, default=2500)
    args = parser.parse_args()
    pencil = json.loads(args.pencils.read_text(encoding="utf-8"))
    tag = pencil["tag"]
    row = next(r for r in json.loads(args.seeds.read_text(encoding="utf-8"))["new_joins"]
               if [r["target"][k] for k in ("m", "n")] == tag)
    certified = next(r for r in json.loads(args.audit.read_text(encoding="utf-8"))["rows"] if r["tag"] == tag)
    if certified["imaginary"]["status"] not in ("certified", "certified_by_reduced_forms"):
        parser.error("the imaginary class group must be certified first")
    report = couple(args.gp, row, certified, pencil["rows"], args.prime_limit)
    args.out.write_text(json.dumps({"tag": tag, "prime_limit": args.prime_limit, "rows": report},
                                   indent=2) + "\n", encoding="utf-8")
    print([(r["mask"], len(r["primes_checked"]), len(r["surviving_signed_pairs"])) for r in report])


if __name__ == "__main__":
    main()
