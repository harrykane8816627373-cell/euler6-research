"""Locally soluble double-square fibres and local images of the full group.

Run verify_reflection_ranks.gp as well: it supplies the rank upper bounds
and trivial torsion. This script checks the lower bounds, saturation at
the primes used, and the entire coefficient sieve, including poles.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt

from sympy import expand, factorint, isprime, primerange, symbols

from search_elliptic_quadruples import certify_candidate


F, E = 43, 42
TARGET = 32*(F**6-E**6)
POINTS = {
    (2, 21): [(Q(-6641121080, 169), Q(439975536387200, 2197)),
              (Q(730358280, 121), Q(350870916585600, 1331))],
    (4, 21): [(Q(-32827807559895082344, 943083765625),
               Q(189400750837774562338181781696, 915852221892578125)),
              (Q(3120978880683111568849, 150755521288516),
               Q(665805743901150801734173994033129, 1851014582282806731064))],
    (6, 35): [(568508616, 20691322134912),
              (Q(-637903715832, 1849), Q(163205892907371648, 79507))],
    (7, 36): [(2614040280, 149453378596800),
              (Q(-27753681651380, 100489), Q(101938515540371502200, 31855013)),
              (Q(24765637069069637080, 2535223201),
               Q(127086130461907797781044161600, 127651023393551))],
    (9, 28): [(Q(-74489364873395535663907833464, 636227253089303180881),
               Q(20899212270563088650745645471260984686126976, 16047907135986824932980680301529)),
              (Q(-4262262857784, 22801), Q(2183139044901419904, 3442951)),
              (Q(2699711299603347016, 2109656761), Q(4829811810832972388925599104, 96898644689491))],
    (21, 50): [(Q(2006450936681049, 13924), Q(90599828698262238543981, 1643032)),
               (Q(-872114012605796126184, 3172085671225),
                Q(70242633658079839200842147555136, 5649595603450217875))],
}

# Large primes dividing a critical value difference and congruent to 3 mod 4.
BAD = {
    (1, 42): {686879: (672327, 3), 20759: (10650, 0), 1601711: (858061, 6),
              16251451: (8993208, 3), 5892223039324199: (3695302938700711, 3),
              9348072248766079: (8788416695769817, 2)},
    (2, 21): {25901303: (17574014, 2), 46262771: (31330102, 2), 571: (493, 0),
              1075619: (887213, 2), 127591: (98349, 2)},
    (4, 21): {947: (479, 0), 6007: (5579, 1), 99824620130379899: (54522039685082364, 3),
              1871: (1096, 0), 590903739315971: (588407468013967, 4),
              5839: (4360, 2), 53589940139: (33937610435, 0)},
    (7, 30): {2848962639426047219: (2836063761681913513, 1),
              4391433606782471: (3667524830334476, 0), 38546621491112459: (23062629862947608, 1),
              17519: (17294, 3), 11975308405939: (11671929337030, 3)},
    (10, 21): {10366199: (8883826, 4), 479: (317, 3), 32939: (29095, 3),
               24179: (21535, 0), 5471: (3749, 3), 645873990587459: (469127522538723, 0)},
    (6, 35): {1907406883: (1820131448, 0), 129251154597796691: (101001288623929767, 0),
              14491339: (13417325, 0), 93131: (73396, 0)},
    (7, 36): {2301404759: (2075187468, 1), 64674191: (33112048, 2),
              431: (301, 1), 100411: (66588, 1)},
    (9, 28): {1663: (1355, 2), 3686411: (2601357, 5), 55041439: (47176097, 0),
              25951: (25528, 1), 300739: (193556, 7), 5592247691: (4250966662, 2)}
}
RANK_ONE = {(1, 42): 17, (7, 30): 11, (10, 21): 19}
SEED = {(1, 42): -1, (2, 21): -5, (4, 21): -5, (6, 35): -1, (7, 30): 2,
        (7, 36): -1, (9, 28): 2, (10, 21): -5}
SAT = {
    (2, 21): {2: [13, 19], 3: [17, 37], 7: [7, 29]},
    (4, 21): {2: [5, 23], 3: [5, 19]},
    (6, 35): {2: [17, 61], 3: [19, 53], 7: [7, 19]},
    (7, 36): {2: [17, 53], 3: [11, 23, 67]},
    (9, 28): {2: [17, 29, 31], 3: [31, 67, 83], 5: [17, 23, 61], 7: [7, 31, 131]},
    (21, 50): {2: [5, 13], 3: [5, 41]}
}

# (new modulus, primes, expected survivors)
STEPS = {
    (2, 21): [(6, [17], 4), (42, [7, 37, 29, 83, 31], 0)],
    (4, 21): [(6, [], 0)],
    (6, 35): [(6, [5], 3), (42, [7, 19, 41], 0)],
    (7, 36): [(6, [], 0)],
    (9, 28): [(6, [], 36), (42, [7, 19, 31, 139, 79], 6),
              (210, [79, 17, 131, 307, 587, 599, 23], 0)],
    (21, 50): [(6, [], 0)]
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
    U, V = forward(a, b, x, y, n)
    N = n-176*(a**6+b**6)
    D = c*c*A*A-4*A**3-4*c**3*B-27*B**2+18*c*A*B
    assert expand(D+5038848*(N*N-32000*(a**6+b**6)**2)*(N*N-32000*(a**6-b**6)**2)) == 0
    err = pair(a, x)+pair(b, y)-n
    assert expand(V**2-U**3-c*U**2-A*U-B+432*err*(err+2*N)) == 0
    assert expand(U*(r+s)-6*q*(r-s)-h-12*err) == 0
    assert expand((U*U+A)*(r+s)-2*q*V-U*h-12*U*err) == 0
    assert expand(3*(U*U+A)*(r-s)-U*V+6*q*h+72*q*err) == 0
    # Reverse direction. With t=r+s and z=r-s we need U+c=3*t^2+9*z^2.
    v = symbols("v")
    D = u*u+A
    assert expand(3*(2*q*v+u*h)**2+(u*v-6*q*h)**2-(u+c)*D**2
                  - D*(v*v-u**3-c*u*u-A*u-B)) == 0
    w = 3*(r+s)*(r-s)-q
    assert expand(w*w+3*(r+s)**4-c*(r+s)**2-h*(r+s)-q*q
                  - 12*(r+s)*(pair(a, x)+pair(b, y)-n)) == 0
    # Eliminate w by 2q*w = u*t^2 - h*t - 2q^2.
    eq = (u*t*t-h*t-2*q*q)**2-4*q*q*(-3*t**4+c*t*t+h*t+q*q)
    assert expand((u*u+A)*eq-t*t*(((u*u+A)*t-u*h)**2
                  - 4*q*q*(u**3+c*u*u+A*u+B))) == 0


def forward(a, b, x, y, target=TARGET):
    q, c, *_ = constants(a, b, target)
    r, s = x+5*a*a, y+5*b*b
    u = 12*(r*r-r*s+s*s)-c
    return u, 3*u*(r-s)+6*q*(r+s)


def inverse(a, b, u, v, target=TARGET):
    q, c, h, A, B = constants(a, b, target)
    assert v*v == u**3+c*u*u+A*u+B
    t = Q(2*q*v+u*h, u*u+A)
    r = (t+Q(u*v-6*q*h, 3*(u*u+A)))/2
    x, y = r-5*a*a, t-r-5*b*b
    assert pair(a, x)+pair(b, y) == target
    assert forward(a, b, x, y, target) == (u, v)
    return x, y


def marked(a, b):
    q, _, h, _, _ = constants(a, b)
    r = Q(-h, 12*q)
    return forward(a, b, r-5*a*a, -r-5*b*b)


def exact_seed(a, b):
    _, c, _, A, _ = constants(a, b)
    k = SEED[a, b]
    x0, y0 = marked(a, b)
    u, v = x0, y0
    for j in range(1, abs(k)):
        m = (3*u*u+2*c*u+A)/(2*v) if j == 1 else (v-y0)/(u-x0)
        w = m*m-c-x0-u
        u, v = w, m*(u-w)-v
    x, y = inverse(a, b, u, v if k > 0 else -v)
    assert min(x, y) > 0 and pair(a, x)+pair(b, y) == TARGET
    print((a, b), "positive cubic point at multiple", k)
    if all(isqrt(z.numerator*z.denominator)**2 == z.numerator*z.denominator for z in (x, y)):
        u, v = [Q(isqrt(z.numerator), isqrt(z.denominator)) for z in (x, y)]
        if u != a and v != b:
            print(certify_candidate((F, E, (a+u)/2, abs(a-u)/2), ((b+v)/2, abs(b-v)/2)))


@lru_cache(None)
def reduction(a, b, p, target=TARGET):
    assert p > 3 and isprime(p)
    q, c, h, A, B = (r.numerator*pow(r.denominator, -1, p) % p
                     for r in constants(a, b, target))
    assert (c*c*A*A-4*A**3-4*c**3*B-27*B**2+18*c*A*B) % p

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
    # Polynomial forward map, even at t=0, q=0 or U^2+A=0 modulo p.
    allowed = set()
    n = target.numerator*pow(target.denominator, -1, p) % p
    lookup = defaultdict(list)
    for y in roots:
        lookup[(n-pair(b, y)) % p].append(y)
    for x in roots:
        for y in lookup[pair(a, x) % p]:
            u, v = forward(a, b, x, y, target)
            allowed.add((u % p, v % p))
    if p % 4 == 1:
        allowed.add(None)
    for u in range(p):
        for v in roots.get((u**3+c*u*u+A*u+B) % p, []):
            group.add((u, v))
            if p % 4 == 1 and (u*u+A) % p == 0:
                allowed.add((u, v))
    assert allowed <= group
    return add, mul, group, allowed


def reduce_point(point, p):
    if point[0].denominator % p == 0:
        return None
    return tuple(v.numerator*pow(v.denominator, -1, p) % p for v in point)


def local_images(a, b, point, target=TARGET):
    """Images in C2 at 3, C3 at 2, and C3 at 3 (after doubling)."""
    u, v = map(Q, point)
    _, c, _, A, B = constants(a, b, target)
    assert v*v == u**3+c*u*u+A*u+B

    def residue(z, m):
        return z.numerator*pow(z.denominator, -1, m) % m

    parity = int(u.denominator % 3 != 0 and u.numerator % 3 == 0)
    X, Y = (u+c//3)/16, v/64
    two = three = 0
    if X.denominator % 2 and X.numerator % 2 == 0:
        assert residue(X, 4) == 0 and residue(Y, 4) == 2
        two = 1+residue((Y-2)/4, 2)
    if v:
        slope = (3*u*u+2*c*u+A)/(2*v)
        xx = slope*slope-c-2*u
        yy = slope*(u-xx)-v
        if xx.denominator % 3:
            assert residue(xx, 3) == 1
            three = residue(yy, 3)
    return parity, two, three


def difference_mod9(a):
    if not a % 3:
        return a  # only the square is used
    z = F if (F-a) % 3 == 0 else -F
    return 2*z-a


def wanted_three(a, b):
    t = difference_mod9(a)**2+5*a*a+difference_mod9(b)**2+5*b*b
    assert t % 3 == 0
    return (t//3 * (1 if a % 3 else -1)) % 3


def local_rows(a, b, rows):
    images = [local_images(a, b, point) for point in POINTS[a, b]]
    want = wanted_three(a, b)
    for row in rows:
        i, j, k = [sum(x*y for x, y in zip(row, col)) for col in zip(*images)]
        if i % 2 == 1 and j % 3 and k % 3 == want:
            yield row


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
    if (a, b) in SEED:
        check_local(a, b)
        exact_seed(a, b)
    point = marked(a, b)
    assert local_images(a, b, point) == (1, 0, 0)
    if (a, b) in RANK_ONE:
        p = RANK_ONE[a, b]
        _, mul, group, _ = reduction(a, b, p)
        assert reduce_point(point, p) not in {mul(g, 3) for g in group}
        print((a, b), "rank one, no rational flex by reduction at", p)
        return
    dim = len(POINTS[a, b])
    for u, v in POINTS[a, b]:
        inverse(a, b, u, v)
    # On these rational points, compare the local maps with exact addition.
    _, c, _, _, _ = constants(a, b)
    for (u, v), (x, y) in product(POINTS[a, b], repeat=2):
        if u == x:
            continue
        slope = Q(v-y, u-x)
        z = slope*slope-c-u-x
        image = local_images(a, b, (z, slope*(u-z)-v))
        lhs, rhs = local_images(a, b, (u, v)), local_images(a, b, (x, y))
        assert image == tuple((i+j) % m for i, j, m in zip(lhs, rhs, (2, 3, 3)))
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
        if m == 1:
            assert n % 6 == 0
            rows = list(local_rows(a, b, rows))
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
    # Genuine poles for the square roots. The targets are 13-integral.
    for numerator, expected in [(57766815, (0, 5)), (37437119, None)]:
        X, Y = Q(1, 13)**2, Q(numerator, 13)**2
        n = pair(a, X)+pair(b, Y)
        assert n.denominator == 1
        pt = forward(a, b, X, Y)
        assert inverse(a, b, *pt, n) == (X, Y)
        assert reduce_point(pt, 13) == expected
        assert expected in reduction(a, b, 13, n)[3]
    # Equal sums, including the locus q=0 over Q.
    n = pair(a, x*x)+pair(a, y*y)
    pt = forward(a, a, x*x, y*y)
    assert inverse(a, a, *pt, n) == (x*x, y*y)
    # A double square in the prescribed 2,3,7 residue classes.
    for a, b in SEED:
        def sample(d):
            return next(d+Q(84*j, 13) for j in (1, 2, 3)
                        if (13*(d-difference_mod9(d))+84*j) % 9 == 0)
        x, y = sample(a), sample(b)
        n = pair(a, x*x)+pair(b, y*y)
        pt = forward(a, b, x*x, y*y)
        i, j, k = local_images(a, b, pt, n)
        assert i == 1 and j and k == wanted_three(a, b)
        assert reduce_point(pt, 7) in reduction(a, b, 7, n)[3]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_maps()
    control()
    assert POINTS.keys() == SAT.keys() == STEPS.keys()
    assert BAD.keys() == SEED.keys() == (POINTS.keys() | RANK_ONE.keys()) - {(21, 50)}
    for data in sorted(POINTS.keys() | RANK_ONE.keys()):
        verify(*data)
