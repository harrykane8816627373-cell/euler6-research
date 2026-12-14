"""Replay the 34 remaining reflection fibres. Run with --gp for Selmer dimensions.

All coefficient lists use increasing powers. A row of reflection_selmer.json
gives a,b and a list of (R,M,N) for w^2=R, U=M/w^2, V=N/w^3.
A row of reflection_quartics.json gives a,b, coefficient vector, R,M,N,
and a common denominator and three quadratics for the conic isomorphism.
"""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import chain, product
import json
from math import gcd, prod
from pathlib import Path
import subprocess

from sympy import Matrix, Poly, QQ, factorint, primerange, symbols

from verify_reflection_fibres import (
    POINTS, TARGET, constants, forward, marked, pair, reduction, reduce_point, wanted_three,
)
from verify_reflection_images import window

HERE = Path(__file__).resolve().parent
T, Z = symbols("T Z")
PLACES = (2, 3, "real", 5, 11, 17, 23, 37, 43, 47, 53, 59)
MODULI = ((2, 11), (3, 6), (5, 1), (7, 1), (11, 2), (23, 1), (43, 1))
PARTNERS = {(7, 24), (20, 21)}
LEFT = {(6, 49), (7, 12), (9, 14), (11, 42), (12, 49), (16, 21)}


def ev(coeff, m, n=1):
    return sum(c*m**i*n**(len(coeff)-1-i) for i, c in enumerate(coeff))


def disc(c, A, B):
    return c*c*A*A-4*A**3-4*c**3*B-27*B**2+18*c*A*B


@lru_cache(None)
def primes(d):
    d = abs(int(d))
    fac = factorint(d)
    assert d > 0 and prod(p**e for p, e in fac.items()) == d
    for p in fac:
        if p == 2:
            continue
        # Lucas criterion with the entire factorization of p-1, also above 2^64.
        divisors = primes(p-1)
        assert any(pow(g, p-1, p) == 1 and
                   all(gcd(pow(g, (p-1)//q, p)-1, p) == 1 for q in divisors)
                   for g in range(2, min(p, 1000)))
    return fac


def check_curve(a, b, cover, degree=4):
    R, M, N = cover
    assert list(map(len, cover)) == [5, 5, 7]
    assert all(type(i) is int for poly in cover for i in poly)
    _, c, _, A, B = constants(a, b)
    r, m, n = (Poly(ev(v, T), T) for v in cover)
    assert r.degree() == degree and r.discriminant()
    assert m.gcd(r).degree() == 0
    assert n*n == m**3+c*m*m*r+A*m*r*r+B*r**3
    return r, m


def field(a, b):
    _, c, _, A, B = constants(a, b)
    f = Poly(Z**3+c*Z**2+A*Z+B, Z, domain=QQ)
    assert f.is_irreducible
    return f


def check_class(f, cover):
    # In Q[theta], M-theta*R = alpha*(1+l*T+k*T^2)^2.
    R, M, _ = cover
    v = [Poly(j-Z*i, Z, domain=QQ) for i, j in zip(R, M)]
    alpha = v[0]
    inv = alpha.invert(f)
    l = (v[1]*inv).rem(f)/2
    l = Poly(l, Z, domain=QQ)
    k = Poly(((v[2]*inv).rem(f)-l*l).rem(f).as_expr()/2, Z, domain=QQ)
    assert ((alpha*(l*l+2*k))-v[2]).rem(f).is_zero
    assert (alpha*2*l-v[1]).rem(f).is_zero
    assert (alpha*2*l*k-v[3]).rem(f).is_zero
    assert (alpha*k*k-v[4]).rem(f).is_zero
    return alpha


def check_parametrization(a, b, f, alphas, row):
    idx, R, M, N, den, L = row
    assert den > 0 and Matrix(L).shape == (3, 3) and Matrix(L).det()
    assert len(idx) == len(alphas) and set(idx) <= {0, 1}
    alpha = Poly(1, Z, domain=QQ)
    for bit, factor in zip(idx, alphas):
        if bit:
            alpha = (alpha*factor).rem(f)
    ell = [Poly(sum(L[i][j]*Z**i for i in range(3)), Z, domain=QQ) for j in range(3)]
    for j in range(5):
        s = sum(ell[t]*ell[j-t] for t in range(3) if 0 <= j-t <= 2)
        assert (alpha*s-Poly(den**2*(M[j]-Z*R[j]), Z, domain=QQ)).rem(f).is_zero
    r, m = check_curve(a, b, (R, M, N))
    for rr, mm in ((r, m), (Poly(ev(R[::-1], T), T), Poly(ev(M[::-1], T), T))):
        # The quotient must be integral, including on the reciprocal chart.
        assert rr.degree() == 4
        (mm-4*rr.diff()**2).exquo(rr, auto=False)
    return primes(r.discriminant())


def is_local_square(v, p):
    if p == "real":
        return v > 0
    assert v
    while v % (p*p) == 0:
        v //= p*p
    return v % 8 == 1 if p == 2 else pow(v, (p-1)//2, p) == 1


def sample(cover, p):
    # A nonzero square value in Q_p (or positive real value), not a mod-p guess.
    R, M, _ = cover
    for j in range(20001):
        for x, y in ((j, 1), (-j, 1), (1, j), (1, -j)):
            r = ev(R, x, y)
            if r and is_local_square(r, p):
                return Q(ev(M, x, y), r)
    raise ArithmeticError(f"No local sample found at {p}")


def eta(a, b, u):
    v = (Q(u)+constants(a, b)[1]//3)/16
    if v.denominator % 2 == 0:
        return 0
    if v.numerator % 2:
        return 1
    assert v.numerator % 4 == 0
    return int(v.numerator % 8 == 4)


def bounded(a, b, u):
    _, c, _, A, _ = constants(a, b)
    return int(3*u+c <= 0 or 3*u*u+2*c*u+A < 0)


def real_target(a, b):
    # The positive-quadrant arc is connected. Bracket its endpoint X=0.
    l, r = Q(0), Q(10000)
    assert a**6 < TARGET-b**6 and a**6+pair(b, r) > TARGET
    for _ in range(25):
        t = (l+r)/2
        if a**6+pair(b, t) < TARGET:
            l = t
        else:
            r = t
    _, c, _, A, _ = constants(a, b)
    assert 2*(l+5*b*b) > 5*a*a
    for y in (l, r):
        u = forward(a, b, 0, y)[0]
        assert 3*u*u+2*c*u+A < 0
    return 1


def sum_class(add, images, row):
    v = None
    for g, bit in zip(images, row):
        if bit:
            v = add(v, g)
    return v


def finite_images(a, b, C, p):
    add, mul, group, allowed = reduction(a, b, p)
    doubles = {mul(g, 2) for g in group}
    table = {g[0]: g for g in group if g}
    images = []
    for cover in C:
        u = sample(cover, p)
        images.append(None if u.denominator % p == 0 else
                      table[u.numerator*pow(u.denominator, -1, p) % p])
    return add, doubles, allowed, images


def first_sieve(a, b, C):
    _, c, _, A, B = constants(a, b)
    delta = disc(c, A, B)
    all_rows = list(product(range(2), repeat=len(C)))
    marked_rows, kernel, rows = all_rows, all_rows, all_rows
    point = marked(a, b)
    frames = {}
    for p in primerange(5, 90):
        if delta % p == 0:
            continue
        add, doubles, allowed, images = frames[p] = finite_images(a, b, C, p)
        kernel = [r for r in kernel if sum_class(add, images, r) in doubles]
        coset = {add(reduce_point(point, p), v) for v in doubles}
        marked_rows = [r for r in marked_rows if sum_class(add, images, r) in coset]
    assert kernel == [(0,)*len(C)] and len(marked_rows) == 1
    assert any(marked_rows[0])
    counts = []
    for p in PLACES:
        if p in (2, 3, "real"):
            if p == 2:
                char = lambda u: eta(a, b, u)
                want = int((b if a % 2 else a) % 4 == 0)
            elif p == 3:
                char = lambda u: int(u.numerator % 3 == 0)
                want = 1
            else:
                if delta < 0:
                    continue
                char = lambda u: bounded(a, b, u)
                want = real_target(a, b)
            bits = [char(sample(curve, p)) for curve in C]
            def read(r):
                return sum(i*j for i, j in zip(r, bits)) % 2
            assert read(marked_rows[0]) == char(point[0])
            rows = [r for r in rows if read(r) == want]
        elif p in frames:
            add, doubles, allowed, images = frames[p]
            good = {add(g, h) for g in allowed for h in doubles}
            rows = [r for r in rows if sum_class(add, images, r) in good]
        else:
            continue
        counts.append((p, len(rows)))
        if not rows:
            break
    return set(rows), counts, marked_rows[0]


@lru_cache(None)
def squares(m):
    sq = defaultdict(list)
    for j in range(m):
        sq[j*j % m].append(j)
    return dict(sq)


@lru_cache(None)
def affine_targets(a, b, m):
    lookup = defaultdict(list)
    for y in squares(m):
        lookup[(TARGET-pair(b, y)) % m].append(y)
    return {(u % m, v % m) for x in squares(m)
            for y in lookup[pair(a, x) % m]
            for u, v in [forward(a, b, x, y)]}


def lift_at(a, b, cover, classes, p, k):
    # No choice of a p-adic square-root sign and no inversion at a pole.
    R, M, N = cover
    _, c, _, A, B = constants(a, b)
    m = p**k
    sq = squares(m)
    if p % 4 == 1:
        assert k == 1
        if disc(c, A, B) % p == 0:
            return classes
        targets = reduction(a, b, p)[3]
    elif p > 3:
        targets = affine_targets(a, b, m)
    out = set()
    for s, t in chain(((s, 1) for s in range(m)), ((1, t) for t in range(0, m, p))):
        r = ev(R, s, t) % m
        if r not in sq:
            continue
        x, y = ev(M, s, t) % m, ev(N, s, t) % m
        for w in sq[r]:
            if p == 2:
                u0 = -c//3+64*int((b if a % 2 else a) % 4 == 0)
                if (x-u0*r) % gcd(m, 128*r) or (y-128*w**3) % gcd(m, 256*w**3):
                    continue
            elif p == 3:
                if (x+c*r) % gcd(m, 27*r) or (y-27*wanted_three(a, b)*w**3) % gcd(m, 81*w**3):
                    continue
            elif w % p:
                if (x*pow(w, -2, m) % m, y*pow(w, -3, m) % m) not in targets:
                    continue
            elif p % 4 == 3:
                if not any((x-r*u) % m == (y-w**3*v) % m == 0 for u, v in targets):
                    continue
            # At a possible pole with p=1 mod 4 keep the reduction.
            out.update(d for d in classes if d*w % m in sq)
            if out == classes:
                return classes
    return out


def lift_sieve(a, b, f, alphas, row):
    bad = check_parametrization(a, b, f, alphas, row)
    classes = {1, -1}
    for p, exponent in bad.items():
        if p in (2, 3) or exponent > 1:
            classes |= {p*d for d in classes}
    assert 2 in bad and 3 in bad
    counts = []
    for p, k in MODULI:
        classes = lift_at(a, b, row[1:4], classes, p, k)
        counts.append((p**k, sorted(classes)))
        if not classes:
            break
    return classes, counts


def double_cover(a, b):
    # The zero Kummer class, using the integral short equation in Section 2.
    _, c, _, A, B = constants(a, b)
    u = 16*T-c//3
    g = Poly(((u**3+c*u*u+A*u+B)/4096).expand(), T, domain="ZZ")
    x = Poly(T, T)
    m = g.diff()**2-8*x*g
    n = g.diff()*(4*x*g-m)-8*g**2
    forms = (4*g, 16*m-4*(c//3)*g, 64*n)
    cover = [[int(poly.nth(i)) for i in range(d)] for poly, d in zip(forms, [5, 5, 7])]
    r, m = check_curve(a, b, cover, degree=3)
    assert cover[1][4] == 16  # the root at infinity is simple in R
    (m-r.diff()**2).exquo(r, auto=False)
    return cover, primes(r.discriminant())


def partner_two(a, b):
    # Odd original summand = +/-43 mod 32. The other pair has two even terms.
    def diffs(i):
        return {(2*z-i)**2 % 512 for z in range(512)
                if (i % 2 == 0 and z % 2 == 0)
                or (i % 2 == 1 and z % 32 in (43 % 32, -43 % 32))}
    q = constants(a, b)[0]
    targets = set()
    for x, y in product(diffs(a), diffs(b)):
        r, s = x+5*a*a, y+5*b*b
        half = (r+s)//2
        assert (r+s) % 4 == 2
        shift = (q//2)*pow(3*half, -1, 512)
        u, v = forward(a, b, s+shift-5*a*a, r-shift-5*b*b)
        targets.add((half % 8, u % 512, v % 512))
    return targets


def partner_targets(a, b, p):
    q, c, h, A, B = constants(a, b)
    if p == 2:
        return partner_two(a, b)
    if p == 3:
        third = (1 if a % 3 else -1)*wanted_three(a, b) % 3
        assert third
        return {(third, 1, (2*(q//3)*third) % 3)}
    assert p in (7, 23) and disc(c, A, B) % p and q % p
    targets = set()
    for x, y in product(squares(p), repeat=2):
        if (pair(a, x)+pair(b, y)-TARGET) % p:
            continue
        r, s = x+5*a*a, y+5*b*b
        t = (r+s) % p
        if t == 0:
            targets.add((0, None, None))
        else:
            shift = q*pow(3*t, -1, p)
            u, v = forward(a, b, s+shift-5*a*a, r-shift-5*b*b)
            targets.add((t, u % p, v % p))
    return targets


def partner_at(a, b, cover, classes, p, k):
    q = constants(a, b)[0]
    targets = partner_targets(a, b, p)
    R, M, N = cover
    m = p**k
    sq = squares(m)
    out = set()
    for i, j in chain(((i, 1) for i in range(m)), ((1, j) for j in range(0, m, p))):
        r = ev(R, i, j) % m
        if r not in sq:
            continue
        x, y = ev(M, i, j) % m, ev(N, i, j) % m
        for w in sq[r]:
            for t, u, v in targets:
                if p in (2, 3):
                    h = 512 if p == 2 else 3
                    if (x-u*r) % gcd(m, h*r) or (y-v*w**3) % gcd(m, h*w**3):
                        continue
                    # t is the unit part of the sum here, known mod 8 or mod 3.
                    z = p*t*w
                elif t == 0:
                    if w:
                        continue
                    assert x % p
                    z = 2*q*y  # t/w at the pole, up to a square
                else:
                    if not w or (x-u*r) % p or (y-v*w**3) % p:
                        continue
                    z = t*w
                out.update(d for d in classes if d*z % m in sq)
    return out


def partner_sieve(a, b, f, alphas, idx, marked_idx):
    partner = [i ^ j for i, j in zip(idx, marked_idx)]
    if (a, b) == (7, 24):
        row = json.loads((HERE/"data/reflection_partner.json").read_text(encoding="utf8"))
        assert row[0] == partner == [0, 0, 1, 1]
        bad = check_parametrization(a, b, f, alphas, row)
        cover = row[1:4]
        steps = [(2, 13), (3, 7), (7, 1)]
    else:
        assert (a, b) == (20, 21) and not any(partner)
        cover, bad = double_cover(a, b)
        steps = [(2, 15), (7, 1), (23, 1)]
    q, _, h, _, _ = constants(a, b)
    support = {2, 3} | set(primes(gcd(q, h))) | {p for p, e in bad.items() if e > 1}
    classes = {-1, 1}
    for p in support:
        classes |= {p*d for d in classes}
    print("  partner", partner, "support", sorted(support))
    for p, k in steps:
        classes = partner_at(a, b, cover, classes, p, k)
        print("  partner modulus", p**k, "remaining", sorted(classes))
    assert not classes


def gp_dimension(gp, a, b):
    cmd = 'read("reflection_selmer.gp");\n'
    cmd += f'iferr(print(#ell2cover(reflection_curve({a},{b}))),err,print(err);quit(1))\nquit;\n'
    r = subprocess.run([gp, "-q", "-f", "-s", "2000000000"], cwd=HERE,
                       input=cmd, capture_output=True, text=True, check=True)
    if r.stderr or not r.stdout.strip().isdigit():
        raise ArithmeticError((r.stdout, r.stderr))
    return int(r.stdout.strip())


def controls():
    # Check the new 2-adic map on exact sums, including nonintegral U.
    for (a, b), points in POINTS.items():
        c = constants(a, b)[1]
        for (u, v), (x, y) in product(points, repeat=2):
            if u != x:
                z = Q(y-v, x-u)**2-c-u-x
                assert eta(a, b, z) == eta(a, b, u) ^ eta(a, b, x)
    # The old generator P is not a square lift, but the companion of P
    # at t=0 is a pole. Check both projective charts and the t/w rule.
    cover, _ = double_cover(20, 21)
    assert (0, None, None) in partner_targets(20, 21, 23)
    q = constants(20, 21)[0]
    r, m, n = (ev(v, 1, 0) for v in cover)
    assert r == 0 and m % 23 and n % 23
    assert (2*q*n*pow(m, -2, 23)) % 23 in partner_at(20, 21, cover, set(range(1, 23)), 23, 1)
    # The opposite sign must survive when the numerator of V is negated.
    changed = [cover[0], cover[1], [-x for x in cover[2]]]
    signed = {-6, -2, 2, 6}
    assert partner_at(20, 21, changed, signed, 2, 15) == {2, 6}


def verify(gp=None):
    controls()
    data = json.loads((HERE/"data/reflection_selmer.json").read_text(encoding="utf8"))
    lifts = json.loads((HERE/"data/reflection_quartics.json").read_text(encoding="utf8"))
    cases = window()
    assert len(data) == len(cases) == 34 and {(a, b) for a, b, _ in data} == cases
    assert {(a, b) for a, b, *_ in lifts} <= cases
    first, second, partners, left = set(), set(), set(), set()
    for a, b, C in data:
        if gp:
            assert gp_dimension(gp, a, b) == len(C)
        f = field(a, b)
        alphas = []
        for cover in C:
            r, _ = check_curve(a, b, cover)
            for p in {2, "real", *primes(r.discriminant())}:
                sample(cover, p)
            alphas.append(check_class(f, cover))
        rows, log, marked_idx = first_sieve(a, b, C)
        print((a, b), "dimension", len(C), "local classes", log, flush=True)
        tests = [row[2:] for row in lifts if row[:2] == [a, b]]
        assert len(tests) == len(rows) and {tuple(r[0]) for r in tests} == rows
        if not rows:
            first.add((a, b))
            continue
        for row in tests:
            d, steps = lift_sieve(a, b, f, alphas, row)
            if (a, b) == (8, 21):
                assert row[0] == [0, 1, 1]
                assert steps[-3:] == [(7, [-3, 15]), (121, [-3]), (23, [])]
            print(" ", row[0], "remaining", steps if (a, b) == (8, 21) else sorted(d))
            if d and (a, b) in PARTNERS:
                assert len(rows) == 1
                partner_sieve(a, b, f, alphas, row[0], marked_idx)
                partners.add((a, b))
            elif d:
                left.add((a, b))
        if (a, b) not in left | partners:
            second.add((a, b))
    assert len(first) == 20 and len(second) == 6 and partners == PARTNERS and left == LEFT
    print("First descent:", sorted(first))
    print("Additional quartic exclusions:", sorted(second))
    print("Partner exclusions:", sorted(partners))
    print("Not excluded:", sorted(left))
    print("Selmer dimensions:", "verified by GP" if gp else "taken from the supplied bases")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", help="Recompute all 34 Selmer dimensions with this PARI/GP executable")
    verify(parser.parse_args().gp)
