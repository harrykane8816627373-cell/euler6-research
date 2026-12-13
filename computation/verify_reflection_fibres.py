"""Two locally soluble double-square fibres of ranks 2 and 3.

Run verify_reflection_ranks.gp as well: it supplies the rank upper bounds
and trivial torsion. This script checks the lower bounds, saturation at
the primes used, and the entire coefficient sieve, including poles.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt

from sympy import expand, factorint, primerange, symbols

from search_elliptic_quadruples import certify_candidate


F, E = 43, 42
TARGET = 32*(F**6-E**6)
POINTS = {
    (6, 35): [(568508616, 20691322134912),
              (Q(-637903715832, 1849), Q(163205892907371648, 79507))],
    (7, 36): [(2614040280, 149453378596800),
              (Q(-27753681651380, 100489), Q(101938515540371502200, 31855013)),
              (Q(24765637069069637080, 2535223201),
               Q(127086130461907797781044161600, 127651023393551))]
}

# Large primes dividing a critical value difference and congruent to 3 mod 4.
BAD = {
    (6, 35): {1907406883: (1820131448, 0), 129251154597796691: (101001288623929767, 0),
              14491339: (13417325, 0), 93131: (73396, 0)},
    (7, 36): {2301404759: (2075187468, 1), 64674191: (33112048, 2),
              431: (301, 1), 100411: (66588, 1)}
}
SAT = {
    (6, 35): {2: [17, 61], 3: [19, 53], 5: [23, 43], 7: [7, 19]},
    (7, 36): {2: [17, 53], 3: [11, 23, 67], 5: [11, 17, 23],
              7: [7, 47, 107], 11: [53, 61, 127]}
}

# (new modulus, primes, expected survivors)
STEPS = {
    (6, 35): [
        (30, [23, 89, 277, 463, 653], 353),
        (60, [79, 239, 277, 281, 467], 717),
        (120, [17, 67, 79, 101, 103, 137, 281, 401], 234),
        (360, [79, 89, 137, 157, 211, 239, 281, 463, 491], 37),
        (720, [17, 101, 137, 401, 661], 24),
        (5040, [7, 19, 67, 71, 103, 389], 0)],
    (7, 36): [
        (6, [17, 11, 23], 60),
        (30, [11, 17, 23, 73, 199, 271], 112),
        (60, [59, 73, 191], 385),
        (120, [59, 89, 131, 487, 523, 587, 701], 876),
        (360, [67, 137, 191, 239, 271, 547, 587, 701, 769], 1415),
        (720, [59, 89, 173, 373, 487, 547, 587, 701], 1178),
        (5040, [7, 47, 107, 137, 139, 149, 193, 199, 257, 509, 521, 557, 773], 273),
        (10080, [59, 89, 487, 503, 547, 587], 117),
        (110880, [53, 61, 127, 149, 173, 373, 389, 523, 733], 0)]
}


def pair(a, x):
    return a**6 + 15*a**4*x + 15*a*a*x*x + x**3


def slope(a, x):
    return 6*x*(x**4+10*a*a*x*x+5*a**4)


def check_local(a, b):
    # Work in the original summands at 2, 3 and 7.
    for p, power in ((2, 3), (3, 2), (7, 1)):
        r, s = (a, b) if a % p else (b, a)
        assert r % p and s % p == 0
        assert (r**6+s**6+E**6-F**6) % (p**power) == 0
    n = TARGET
    assert n > a**6 + b**6
    k = n-176*(a**6+b**6)
    critical = [n-a**6-b**6, (n-a**6-176*b**6)**2-32000*b**12,
                (n-b**6-176*a**6)**2-32000*a**12,
                k*k-32000*(a**6+b**6)**2, k*k-32000*(a**6-b**6)**2]
    assert all(critical)
    large = {p for d in critical for p in factorint(abs(d)) if p > 400 and p % 4 == 3}
    assert large == set(BAD[a, b])
    for p, (x, y) in BAD[a, b].items():
        assert (pair(a, x*x)+pair(b, y*y)-n) % p == 0
        assert slope(a, x) % p or slope(b, y) % p
    for p in primerange(5, 401):
        if p % 4 == 1:
            continue  # smooth infinity
        all_x = {pair(a, x*x) % p for x in range(p)}
        good_x = {pair(a, x*x) % p for x in range(p) if slope(a, x) % p}
        assert any((n-pair(b, y*y)) % p in (all_x if slope(b, y) % p else good_x)
                   for y in range(p)), p


def constants(a, b, target=TARGET):
    q = 60*(a**4-b**4)
    c = 360*(a**4+b**4)
    h = 12*(target-176*(a**6+b**6))
    return q, c, h, 12*q*q, 12*q*q*c-3*h*h


def check_maps():
    a, b, x, y, n, u, t = symbols("a b x y n u t")
    q, c, h, A, B = constants(a, b, n)
    r, s = x+5*a*a, y+5*b*b
    w = 3*(r+s)*(r-s)-q
    assert expand(w*w+3*(r+s)**4-c*(r+s)**2-h*(r+s)-q*q
                  - 12*(r+s)*(pair(a, x)+pair(b, y)-n)) == 0
    # Eliminate w by 2q*w = u*t^2 - h*t - 2q^2.
    eq = (u*t*t-h*t-2*q*q)**2-4*q*q*(-3*t**4+c*t*t+h*t+q*q)
    assert expand((u*u+A)*eq-t*t*(((u*u+A)*t-u*h)**2
                  - 4*q*q*(u**3+c*u*u+A*u+B))) == 0


def inverse(a, b, u, v, target=TARGET):
    q, c, h, A, B = constants(a, b, target)
    assert v*v == u**3+c*u*u+A*u+B
    t = Q(2*q*v+u*h, u*u+A)
    r = (6*q*t+u*t-h)/(12*q)
    x, y = r-5*a*a, t-r-5*b*b
    assert pair(a, x)+pair(b, y) == target
    return x, y


def exact_seed(a, b):
    q, _, h, _, _ = constants(a, b)
    r = Q(-h, 12*q)
    j, k = 3*r*r-60*b**4, 60*a**4-3*r*r
    lam = -3*r*(j*j-k*k)/(j**3+k**3)
    x, y = r+lam*j-5*a*a, -r+lam*k-5*b*b
    assert min(x, y) > 0 and pair(a, x)+pair(b, y) == TARGET
    print("positive cubic point:", x, y)
    if all(isqrt(z.numerator*z.denominator)**2 == z.numerator*z.denominator for z in (x, y)):
        u, v = [Q(isqrt(z.numerator), isqrt(z.denominator)) for z in (x, y)]
        if u != a and v != b:
            print(certify_candidate((F, E, (a+u)/2, abs(a-u)/2), ((b+v)/2, abs(b-v)/2)))


@lru_cache(None)
def reduction(a, b, p, target=TARGET):
    assert p > 3 and p in set(primerange(5, 1000))
    q, c, h, A, B = (r.numerator*pow(r.denominator, -1, p) % p
                     for r in constants(a, b, target))
    assert (q*(c*c*A*A-4*A**3-4*c**3*B-27*B**2+18*c*A*B)) % p

    def add(left, right):
        if left is None:
            return right
        if right is None:
            return left
        x, y = left
        u, v = right
        if x == u and (y+v) % p == 0:
            return None
        m = ((3*x*x+2*c*x+A)*pow(2*y, -1, p) if x == u
             else (v-y)*pow(u-x, -1, p)) % p
        z = (m*m-c-u-x) % p
        return z, (m*(x-z)-y) % p

    def mul(point, n):
        if n == 0:
            return None
        v = mul(point, n//2)
        v = add(v, v)
        return add(v, point) if n % 2 else v

    roots = {}
    for i in range(p):
        roots.setdefault(i*i % p, []).append(i)
    group = {None}
    allowed = {None} if p % 4 == 1 else set()
    for u in range(p):
        for v in roots.get((u**3+c*u*u+A*u+B) % p, []):
            group.add((u, v))
            d = (u*u+A) % p
            if not d:
                allowed.add((u, v))  # keep every exceptional reduction
                continue
            t = (2*q*v+u*h)*pow(d, -1, p) % p
            r = (6*q*t+u*t-h)*pow(12*q, -1, p) % p
            if (r-5*a*a) % p in roots and (t-r-5*b*b) % p in roots:
                allowed.add((u, v))
    return add, mul, group, allowed


def reduce_point(point, p):
    if point[0].denominator % p == 0:
        return None
    return tuple(v.numerator*pow(v.denominator, -1, p) % p for v in point)


def keep(a, b, p, modulus, candidates, saturation=False):
    add, mul, group, allowed = reduction(a, b, p)
    multiples = {mul(v, modulus) for v in group}
    wanted = multiples if saturation else {add(v, w) for v in allowed for w in multiples}
    tables = []
    for point in POINTS[a, b]:
        g = reduce_point(point, p)
        assert g in group
        table = [None]
        while (v := add(table[-1], g)) is not None:
            table.append(v)
            assert len(table) <= len(group)
        tables.append(table)
    out = []
    for row in candidates:
        v = None
        for k, table in zip(row, tables):
            v = add(v, table[k % len(table)])
        if v in wanted:
            out.append(row)
    return out


def verify(a, b):
    check_local(a, b)
    exact_seed(a, b)
    dim = len(POINTS[a, b])
    for u, v in POINTS[a, b]:
        inverse(a, b, u, v)
    zero = (0,)*dim
    for l, primes in SAT[a, b].items():
        rows = list(product(range(l), repeat=dim))
        for p in primes:
            rows = keep(a, b, p, l, rows, saturation=True)
        assert rows == [zero]
    rows, m = [zero], 1
    for n, primes, expected in STEPS[a, b]:
        assert n % m == 0 and set(factorint(n)) <= SAT[a, b].keys()
        lifts = list(product(range(n//m), repeat=dim))
        rows = [tuple(x+m*y for x, y in zip(row, lift)) for row in rows for lift in lifts]
        for p in primes:
            rows = keep(a, b, p, n, rows)
        print((a, b), "modulus", n, "survivors", len(rows))
        assert len(rows) == expected
        m = n
    assert not rows


def control():
    # A prescribed pair of squares, including a denominator and pole reductions.
    a, b, x, y = 6, 35, Q(3, 13), Q(5, 13)
    n = pair(a, x*x)+pair(b, y*y)
    q, _, h, _, _ = constants(a, b, n)
    r, s = x*x+5*a*a, y*y+5*b*b
    t = r+s
    w = 3*t*(r-s)-q
    u = (2*q*(w+q)+h*t)/(t*t)
    v = ((u*u+12*q*q)*t-u*h)/(2*q)
    assert inverse(a, b, u, v, n) == (x*x, y*y)
    for p in (17, 23, 31, 43):
        assert reduce_point((u, v), p) in reduction(a, b, p, n)[3]
    assert None in reduction(a, b, 17)[3] and None not in reduction(a, b, 23)[3]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_maps()
    control()
    for data in POINTS:
        verify(*data)
