#!/usr/bin/env python3
"""Search smaller diagonal cubics for a second free direction on the first equal-leg fiber."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import gcd, prod
from pathlib import Path

from sympy import integer_nthroot, nthroot_mod

from audit_elliptic_residuals import pari
from sieve_gaussian_ratio_lattices import ceil_div, determinant, reduce_basis
from verify_equal_leg_cubic_seeds import factors
from verify_k3_cubic_rank import cubic_rows, rank_mod3


def minimize_diagonal_model(primes, norm_exponents, exponents):
    """Clear cubes in eta^2*u^3+v^3=eta*N*z^3, retaining the variable scales."""
    eta = prod(p**k for p, k in zip(primes, exponents))
    norm = prod(p**k for p, k in zip(primes, norm_exponents))
    exponent_rows = (tuple(2*r for r in exponents), (0,)*len(primes),
                     tuple(a+b for a, b in zip(exponents, norm_exponents)))
    powers = tuple((1, p, p*p) for p in primes)
    choice = None
    for common in product(range(3), repeat=len(primes)):
        coefficients = tuple(prod(table[(k+a) % 3] for table, k, a in zip(powers, row, common))
                             for row in exponent_rows)
        key = max(coefficients), sum(coefficients), coefficients
        if choice is None or key < choice[0]:
            choice = key, common
    coefficients, common = choice[0][2], choice[1]
    multiplier = prod(p**k for p, k in zip(primes, common))
    scales = []
    for coefficient, raw in zip(coefficients, (eta*eta, 1, eta*norm)):
        quotient, remainder = divmod(multiplier*raw, coefficient)
        cubert, exact = integer_nthroot(quotient, 3)
        assert not remainder and exact
        scales.append(int(cubert))
    return coefficients, eta, scales


def class_models(U, V, W):
    N = U*V*W
    support = factors(N)
    assert all(e == 1 for e in support.values())
    primes = sorted(support)
    rows, dual, d, e = cubic_rows(support)
    dimensions = d-rank_mod3(rows, d), e-rank_mod3(dual, e)
    torsion = [support[p] for p in primes]
    signed = [(factors(U).get(p, 0)-factors(W).get(p, 0)) % 3 for p in primes]
    known = {tuple((a*t+b*s) % 3 for t, s in zip(torsion, signed))
             for a, b in product(range(3), repeat=2)}
    assert len(known) == 9
    solutions = {}
    for exponents in product(range(3), repeat=len(primes)):
        if exponents in known or any(sum(a*b for a, b in zip(row, exponents)) % 3 for row in rows):
            continue
        solutions[exponents] = minimize_diagonal_model(primes, (1,)*len(primes), exponents)
    assert len(solutions)+len(known) == 3**dimensions[0]
    return N, dimensions, primes, solutions


def component_interval(base, step, low, high):
    if step < 0:
        return component_interval(-base, -step, -high, -low)
    if not step:
        return None if low <= base <= high else ()
    return ceil_div(low-base, step), (high-base)//step


def scan(coefficients, height):
    a, b, c = coefficients
    assert gcd(a*b, c) == 1 and all(e < 3 for e in factors(c).values())
    target = -b*pow(a, -1, c) % c
    roots = tuple(map(int, nthroot_mod(target, 3, c, all_roots=True)))
    assert len(roots) == prod(gcd(3, p-1) for p in factors(c))
    checked, hits = 0, []
    for root in roots:
        l, h = reduce_basis(c, root)
        det = determinant(l, h)
        assert det == c
        corners = [x*h[1]-y*h[0] for x in (-height, height) for y in (1, height)]
        for m in range(ceil_div(min(corners), det), max(corners)//det+1):
            options = [component_interval(m*l[0], h[0], -height, height),
                       component_interval(m*l[1], h[1], 1, height)]
            if () in options:
                continue
            bounds = [pair for pair in options if pair is not None]
            for n in range(max(lo for lo, _ in bounds), min(hi for _, hi in bounds)+1):
                x, y = m*l[0]+n*h[0], m*l[1]+n*h[1]
                rhs, remainder = divmod(a*x**3+b*y**3, c)
                assert remainder == 0
                if not x or not rhs or abs(rhs) > height**3:
                    continue
                checked += 1
                z, exact = integer_nthroot(abs(rhs), 3)
                if exact and gcd(gcd(x, y), z) == 1:
                    hits.append((x, y, int(z if rhs > 0 else -z)))
    return len(roots), checked, hits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("local_certificate", type=Path)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--height", type=int, default=10000000)
    parser.add_argument("--json", type=Path, required=True)
    args = parser.parse_args()
    source = json.loads(args.local_certificate.read_text(encoding="utf-8"))
    base = source["everywhere_local"][0]
    U, V, W = (base[key] for key in "UVW")
    N, dims, primes, models = class_models(U, V, W)
    assert dims == (3, 0)
    P = source["cubic_seeds"][0]["signed_mordell_point"]
    code = f"e=ellinit([0,{(N//2)**2}]);r=ellrank(e,1,[{P}]);print([r[1],r[2],r[3],#r[4]]);quit(0);\n"
    pari_ranks = json.loads(pari(args.gp, code, stack=512000000))
    assert pari_ranks[0] == sum(dims)-1 == 2

    checked = []
    points = []
    for exponents, (coefficients, eta, scales) in sorted(models.items(), key=lambda r: r[1][0]):
        a, b, c = coefficients
        if gcd(a*b, c) != 1 or c < max(a, b):
            continue
        roots, tested, hits = scan(coefficients, args.height)
        checked.append({"class_exponents": exponents, "coefficients": coefficients, "roots": roots,
                        "coprime_or_noncoprime_exact_cube_tests": tested, "hits": hits})
        for x, y, z in hits:
            v = Fraction(y*scales[2], scales[1]*z)
            u = Fraction(x*scales[2], scales[0]*z)
            X, Y = -u*v, eta*u**3-N//2
            assert Y*Y == X**3+(N//2)**2 and eta*u**3+v**3/eta == N
            points.append([str(X), str(Y)])
    output = {"a": base["a"], "b": base["b"], "pari_rank_readout": pari_ranks,
              "exact_rank": 2, "three_isogeny_image_upper_dimensions": dims,
              "class_prime_order": primes, "classes_outside_known_span": len(models),
              "coordinate_height": args.height, "tested_models": checked, "independent_points": points}
    args.json.write_text(json.dumps(output, indent=2)+"\n", encoding="utf-8")
    print(f"Rank two; {sum(r['coprime_or_noncoprime_exact_cube_tests'] for r in checked)} cube tests; "
          f"{len(points)} independent points.")


if __name__ == "__main__":
    main()
