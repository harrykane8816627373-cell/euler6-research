#!/usr/bin/env python3
"""Check equal-norm collisions and exact seeds from the two follow-up attachments."""

import argparse
import json
import subprocess
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path
from zipfile import ZipFile

from sympy import Poly, cancel, factorint, symbols

from search_conic_pencil import add_points


SQUARE_WEIGHT_SEEDS = ((1, 9, 24, 50, 19, 31, Fraction(911, 210)),
                       (7, 21, 27, 34, 29, 37, Fraction(85, 84)))
CUBE_SEEDS = (((491, 84, 168, 238), Fraction(-137102), Fraction(253985)),
              ((661, 252, 294, 504), Fraction(-3504158, 9), Fraction(4501673, 9)))


def squarefree(n):
    return prod(int(p) for p, e in factorint(n).items() if e % 2)


def valuation(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def norm(a, b):
    return a**4-a*a*b*b+b**4


def find_collisions(height):
    seen = defaultdict(list)
    for b in range(1, height+1):
        for a in range(1, b+1):
            if gcd(a, b) != 1:
                continue
            m = norm(a, b)
            for c, d in seen[m]:
                length = a*a+b*b+c*c+d*d
                assert m*length == a**6+b**6+c**6+d**6
                yield (a, b, c, d, m, length)
            seen[m].append((a, b))


def untwisted_failure(m, length):
    if valuation(length, 3) % 2:
        return "3-odd-L", 3
    if valuation(length, 2) % 2 and m % 8 in (1, 5):
        return "2-odd-L", 2
    h = squarefree(length)
    for p, e in factorint(m).items():
        p = int(p)
        if p <= 3 or e % 2 == 0 or h % p == 0:
            continue
        targets = (-h*h*pow(3, -1, p), -3*h*h)
        if all(pow(z % p, (p-1)//gcd(4, p-1), p) != 1 for z in targets):
            return "quartic", p
    for p in factorint(h):
        p = int(p)
        if p > 3 and m % p and pow(3*m % p, (p-1)//2, p) != 1:
            return "quadratic", p
    return None


def verify_twists():
    for p in (2, 3, 7):
        assert all(norm(a, b) % p for a in range(p) for b in range(p) if a or b)
    assert {norm(a, b) % 8 for a in range(8) for b in range(8) if (a | b) & 1} == {1, 5}
    assert {(a**4+a*a*b*b+b**4) % 9 for a in range(9) for b in range(9) if a % 3 and b % 3} == {3}
    assert {((3+4*z)*(1+12*z)) % 8 for z in (1, 3, 5, 7)} == {3}
    u, h, m, length, kappa = symbols("u h m length kappa", nonzero=True)
    t = (u*u-h)/(u*u+h)
    f = (h*h+3*u**4)*(3*h*h+u**4)
    assert cancel((1+t*t+t**4)*(u*u+h)**4-f) == 0
    for sign in (1, -1):
        w = u+sign*h/u
        assert cancel(f/u**4-(3*w**4-12*sign*h*w*w+16*h*h)) == 0
    target = (m*(u*u+h)**3)**2/(4*u*u*kappa*m*f)
    assert cancel((m*length/(1-t**6)-target).subs(h, kappa*length)) == 0


def verify_difference_maps():
    r, s = symbols("r s", nonzero=True)
    t, n = s/r, r**6-s**6
    maps = [(n, s*s, r**3), (-n, r*r, s**3), (n*n, -n/r**2, n*t**3),
            (n**3, -n*t*t, n*n/r**3), (-n**3, n/(t*t), n*n/s**3),
            (4*n, s**4/r**2, (2*r**6-s**6)/r**3), (-4*n, r**4/s**2, (r**6-2*s**6)/s**3),
            (16*n*n, 4*r*r*s*s, 4*(r**6+s**6)),
            (4*n**4, n*n/(r*r*s*s), n*n*(r**6+s**6)/(r**3*s**3))]
    assert all(cancel(y*y-x**3-constant) == 0 for constant, x, y in maps)


def elliptic_witness(constant, x, y):
    x, y = Fraction(x), Fraction(y)
    assert y*y == x**3+constant
    denominator = add_points((0, 0, constant), (x, y), (x, y))[0].denominator
    assert denominator > 1
    return {"constant": constant, "point": [str(x), str(y)], "double_x_denominator": denominator}


def verify_weighted_seeds():
    x = symbols("x")
    rows = []
    for index, (a, b, c, d, e, f, weight) in enumerate(SQUARE_WEIGHT_SEEDS):
        aa, bb = a**6+b**6, c**6+d**6
        n, diff = aa+bb, f**6-e**6
        assert Fraction(n, diff) == weight*weight
        v2 = valuation(weight.numerator, 2)-valuation(weight.denominator, 2)
        assert v2 % 3
        sf = squarefree(n)
        t = Fraction(e, f)
        y = Fraction(isqrt(sf*n), weight*f**3)
        assert y*y == sf*(1-t**6)
        w = weight*diff
        evidence = [elliptic_witness(sf**3, -sf*t*t, -sf*y),
                    elliptic_witness(-sf**3, sf/(t*t), sf*y/t**3),
                    elliptic_witness(diff**3*bb*bb*aa, diff*bb, diff*bb*w),
                    elliptic_witness(diff**3*aa*aa*bb, diff*aa, diff*aa*w)]
        p = (41, 2)[index]
        assert valuation(aa, p) == 1 and bb % p
        assert Poly(aa+bb*x**6, x).is_irreducible
        assert (valuation(aa, 3)-valuation(bb, 3)) % 6 == 0
        rows.append({"tuple": [a, b, c, d, e, f], "weight_sqrt": str(weight), "A": aa, "B": bb,
                     "eisenstein_irreducibility_prime": p, "weight_sqrt_v2": v2, "elliptic": evidence})
    return rows


def verify_cube_seeds():
    rows = []
    for (f, a, b, c), u, v in CUBE_SEEDS:
        n = f**6-a**6-b**6-c**6
        assert u**3+v**3 == n and u < 0 < v
        m = valuation(n, 3)//6
        n0 = n//3**(6*m)
        assert n0 % 3 and valuation(n, 3) == 6*m
        u /= 3**(2*m)
        v /= 3**(2*m)
        x, y = 12*n0/(u+v), 36*n0*(u-v)/(u+v)
        witness = elliptic_witness(-432*n0*n0, x, y)
        assert [valuation(z.numerator, 3)-valuation(z.denominator, 3) for z in (x, y)] == [-2, -3]
        x2, y2 = add_points((0, 0, -432*n0*n0), (x, y), (x, y))
        u2, v2 = (36*n0+y2)/(6*x2), (36*n0-y2)/(6*x2)
        assert min(u2, v2) > 0 and u2**3+v2**3 == n0
        rows.append({"row": [f, a, b, c, n], "normalized_N": n0, "cube_curve": witness,
                     "positive_cube_pair": [str(u2*3**(2*m)), str(v2*3**(2*m))]})
    return rows


def ranks(gp, cube_rows, collision_rows, max_n, cube_ranks):
    fixed = [r["normalized_N"] for r in cube_rows]
    ns = sorted({r[4]*r[5] for r in collision_rows if r[4]*r[5] <= max_n})
    code = """rankrow(c)={my(e=ellinit([0,c]),r=ellrank(e),t=if(r[2]==0,elltors(e),[]));[c,r[1],r[2],r[3],t]};
closes(row)={my(t=row[5]);#t && (t[1]==1 || ((t[1]==2 || t[1]==3) && #t[3]==1 && !prod(j=1,2,t[3][1][j])))};
"""
    code += f"print(apply(rankrow,{fixed}));\nns={ns};\n"
    if cube_ranks:
        code += "setrand(1);\n"
        for row in cube_rows:
            curve = row["cube_curve"]
            point = ",".join(curve["point"])
            code += f"r=ellrank(ellinit([0,{curve['constant']}]),1,[[{point}]]);print([r[1],r[2],r[3],#r[4]]);\n"
    code += ("{for(i=1,#ns,n=ns[i];cs=[n,-n,n^2,n^3,-n^3,4*n,-4*n,16*n^2,4*n^4];zs=List();"
             "for(j=1,#cs,row=rankrow(cs[j]);listput(zs,row);if(closes(row),break));print([n,Vec(zs)]))}\nquit\n")
    result = subprocess.run([gp, "-q", "-f", "-s", "512000000"], input=code,
                            text=True, capture_output=True, check=True)
    if result.stderr:
        raise ArithmeticError(result.stderr)
    fixed_rows, *norm_rows = map(json.loads, result.stdout.splitlines())
    signed_ranks = []
    if cube_ranks:
        signed_ranks, norm_rows = norm_rows[:len(fixed)], norm_rows[len(fixed):]
        assert all(row[:2] == [2, 2] and row[3] for row in signed_ranks)
    assert fixed_rows == [[n, 0, 0, 0, [1, [], []]] for n in fixed]
    assert [r[0] for r in norm_rows] == ns
    closed = []
    for n, rows in norm_rows:
        c, lo, hi, _, torsion = rows[-1]
        if lo == hi == 0:
            order, structure, points = torsion
            if order == 1 or (structure in ([2], [3]) and points[0][0]*points[0][1] == 0):
                closed.append(n)
    return {"fixed_positive_mordell_models": fixed_rows, "signed_cube_curve_ranks": signed_ranks,
            "norm_difference_max_n": max_n,
            "norm_difference_tested": len(norm_rows), "norm_difference_closed": closed,
            "norm_difference_rank_rows": norm_rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="compare all 184 equal-norm collision records")
    parser.add_argument("--gp", help="PARI/GP executable")
    parser.add_argument("--rank-max-n", type=int, default=0, help="additional norm differences up to this size")
    parser.add_argument("--cube-ranks", action="store_true", help="also compute ranks of both signed cube curves")
    parser.add_argument("--json", type=Path, help="write the certificate")
    args = parser.parse_args()
    if not args.gp and (args.rank_max_n or args.cube_ranks):
        parser.error("--rank-max-n and --cube-ranks require --gp")
    verify_twists()
    verify_difference_maps()
    collisions = list(find_collisions(1000))
    classified = {r: untwisted_failure(r[4], r[5]) for r in collisions}
    assert Counter(v[0] for v in classified.values()) == {"3-odd-L": 171, "2-odd-L": 12, "quartic": 1}
    if args.archive:
        with ZipFile(args.archive) as archive:
            doc = json.loads(archive.read("euler6_norm_absorption_followup/audit.json"))
        assert {tuple(r[k] for k in ("a", "b", "c", "d", "M", "L")): tuple(r["obstruction"])
                for r in doc["rows"]} == classified
    cube_rows = verify_cube_seeds()
    output = {"collisions": len(collisions), "untwisted_counts": dict(Counter(v[0] for v in classified.values())),
              "untwisted_nonparity_exception": [
                  [r, obstruction] for r, obstruction in classified.items() if obstruction[0] == "quartic"],
              "square_weight_seeds": verify_weighted_seeds(), "signed_cube_seeds": cube_rows}
    if args.gp:
        output["ranks"] = ranks(args.gp, cube_rows, collisions, args.rank_max_n, args.cube_ranks)
    if args.json:
        args.json.write_text(json.dumps(output, indent=2)+"\n", encoding="utf-8")
    print(f"Verified {len(collisions)} norm collisions, two square-weight seeds and two signed cube seeds.")


if __name__ == "__main__":
    main()
