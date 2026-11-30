#!/usr/bin/env python3
"""Sieve lifts on the returned Mordell subgroups for the variable lambda family."""

import argparse
from fractions import Fraction
from itertools import product
from time import perf_counter

from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import add_mod, certify_candidate, reduce
from sieve_double_square_mw import combine, multiples, point_mod
from verify_gaussian_right_formal import ec_multiple
from verify_lambda_multisections import constants, gp_rows


PRIMES = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71)
MORDELL_MAPS = ((0, False), (1, False), (0, True), (1, True))


def recover(x, lam, k, C, Ct, reciprocal_constant):
    if x == 0:
        return None
    z = square_root(x if reciprocal_constant is None else -reciprocal_constant/x)
    if z is None:
        return None
    U = square_root(z**6-Ct)
    if U is None:
        return None
    f = square_root(U/(3*lam)+k/2)
    a = square_root(U/(3*lam)-k/2)
    if f is None or a is None:
        return None
    assert z**6-C == (3*lam*f*a)**2 and f*f-a*a == k
    return f, a, z


def allowed_x(p, lam, k, C, Ct, reciprocal_constant):
    lam, k, C, Ct = (reduce(v, p) for v in (lam, k, C, Ct))
    squares = {x*x % p for x in range(p)}
    scale = pow(3*lam, -1, p)
    half_k = k*pow(2, -1, p)
    sixths = {pow(z, 6, p) for z in range(p)}
    admissible = set()
    for U in range(p):
        z6 = (U*U + Ct) % p
        if (z6 in sixths and (z6-C) % p in squares and
                (U*scale+half_k) % p in squares and (U*scale-half_k) % p in squares):
            admissible.add(z6)
    z_squares = {z2 for z2 in squares if pow(z2, 3, p) in admissible}
    if reciprocal_constant is None:
        return z_squares
    numerator = -reduce(reciprocal_constant, p)
    return {0} | {numerator*pow(z2, -1, p) % p for z2 in z_squares if z2}


def seed_rows(gp, inputs, effort):
    body = """
  searchrow(b,effort)={
    my(data=shortmodel(b),E=data[1],R=ellrank(E,effort));
    [E.a6,pack(data[2]),R[1..2],apply(P->apply(pack,P),R[4]),
     apply(P->apply(pack,P),torsion_points(E))]
  };
"""
    for C, Ct in inputs:
        body += f"print(apply(b->searchrow(b,{effort}),[{-C},{-Ct},{C*C},{Ct*Ct}]));\n"
    return gp_rows(gp, body)


def search(i, j, lam, bound, rows):
    _, _, k, C, Ct = constants(i, j, lam)
    for (use_ct, reciprocal), (b, scale, ranks, gen_data, tor_data) in zip(MORDELL_MAPS, rows):
        label = f"{'Ct' if use_ct else 'C'} {'reciprocal' if reciprocal else 'forward'}"
        if not gen_data:
            print(f"lambda={lam} {label}: rank={ranks}, no non-torsion seed returned")
            continue
        scale = Fraction(*scale)
        generators = [tuple(Fraction(*v) for v in P) for P in gen_data]
        torsion = [None if len(P) == 1 else tuple(Fraction(*v) for v in P) for P in tor_data]
        for x, y in generators + [P for P in torsion if P is not None]:
            assert y*y == x**3+b
        constant = (C, Ct)[use_ct] if reciprocal else None
        vectors = [(v, m) for v in product(range(-bound, bound+1), repeat=len(generators))
                   if next((x for x in v if x), 0) >= 0 for m in range(len(torsion))
                   if any(v) or torsion[m] is not None]
        total = len(vectors)
        mods = 0
        for p in PRIMES:
            values = (lam, C, Ct, scale)
            if not vectors:
                break
            if any(v.numerator % p == 0 or v.denominator % p == 0 for v in values):
                continue
            mods += 1
            allowed = allowed_x(p, lam, k, C, Ct, constant)
            scaling = reduce(scale, p)**2

            def add(P, Q):
                return add_mod(P, Q, 0, 0, p)

            tables = [multiples(point_mod(P, p), bound, add, lambda P: (P[0], -P[1] % p))
                      for P in generators]
            translations = [point_mod(P, p) if P is not None else None for P in torsion]
            keep = []
            for v, m in vectors:
                P = add(combine(tables, v, add), translations[m])
                if P is None or P[0]*scaling % p in allowed:
                    keep.append((v, m))
            vectors = keep
        hits = 0
        coeffs = (0, 0, b)
        for v, m in vectors:
            P = torsion[m]
            for G, n in zip(generators, v):
                P = add_points(coeffs, P, ec_multiple(G, n, coeffs))
            if P is None:
                continue
            result = recover(P[0]*scale**2, lam, k, C, Ct, constant)
            if result is not None:
                f, a, z = result
                coords = (f, a, Fraction(i**3+j**3), Fraction(i**3-j**3))
                print(f"EXACT INTEGER COUNTEREXAMPLE: {certify_candidate(coords, (i*z, j*z))}")
                hits += 1
        print(f"lambda={lam} {label}: rank={ranks}, seeds={len(generators)}, "
              f"{total} -> {len(vectors)} over {mods} primes, exact hits={hits}")


def control():
    f, a, z, lam = map(Fraction, (5, 2, 3, Fraction(2, 3)))
    k = f*f-a*a
    C = z**6-(3*lam*f*a)**2
    Ct = z**6-(3*lam*(f*f+a*a)/2)**2
    for constant in (None, C, Ct):
        x = z*z if constant is None else -constant/(z*z)
        assert recover(x, lam, k, C, Ct, constant) == (f, a, z)
        for p in PRIMES:
            if constant is not None and z.numerator % p == 0:
                continue
            assert reduce(x, p) in allowed_x(p, lam, k, C, Ct, constant)
    # Force a denominator at a good prime. Forward then reduces to infinity,
    # and neither reciprocal chart may discard its x=0 reduction.
    p = 5
    lam, t, z = Fraction(4, 3), Fraction(1, p**3), Fraction(1, p**2)
    k = Fraction(1, (p**6+1)**2)
    f, a = (t+k/t)/2, (t-k/t)/2
    C = z**6-(3*lam*f*a)**2
    Ct = z**6-(3*lam*(f*f+a*a)/2)**2
    assert recover(z*z, lam, k, C, Ct, None) == (f, a, z)
    assert all(reduce(v, p) for v in (lam, C, Ct))
    Y = 3*lam*f*a
    assert point_mod((z*z, Y), p) is None
    for constant, ordinate in ((C, Y), (Ct, 3*lam*(f*f+a*a)/2)):
        x, y = -constant/z**2, constant*ordinate/z**3
        assert y*y == x**3+constant**2
        assert point_mod((x, y), p)[0] == 0
        assert 0 in allowed_x(p, lam, k, C, Ct, constant)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--effort", type=int, default=2)
    parser.add_argument("--bound", type=int, default=6)
    parser.add_argument("lambda_values", type=Fraction, nargs="*", default=[])
    args = parser.parse_args()
    if args.bound < 1:
        parser.error("--bound must be positive")
    values = args.lambda_values or [Fraction(7, 8), Fraction(7, 2), Fraction(7)]
    start = perf_counter()
    control()
    rows = seed_rows(args.gp, [constants(2, 1, lam)[-2:] for lam in values], args.effort)
    assert len(rows) == len(values)
    print(f"Rank and seed probes: {perf_counter()-start:.3f} s")
    start = perf_counter()
    for lam, row in zip(values, rows):
        search(2, 1, lam, args.bound, row)
    print(f"Sieve and exact lifting: {perf_counter()-start:.3f} s")


if __name__ == "__main__":
    main()
