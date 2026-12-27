"""Reproduce the denominator-five screen, auxiliary rank checks and integer scan.

Python without arguments replays the arithmetic with the stored sign string.
Use --gp PATH to recompute signs and rank bounds and --search PATH to run the
compiled search, including a denominator-five control and a small direct oracle.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path
import subprocess

from sympy import factorint, isprime, primerange
from verify_reflection_fibres import (
    TARGET, constants, forward, inverse, local_images, pair, reduce_point, reduction, slope,
)
from verify_reflection_selmer import disc
from search_elliptic_quadruples import certify_candidate

HERE = Path(__file__).resolve().parent
N5 = TARGET*5**6
K = 43**6-42**6
RANK_CASES = [(67, 42, 19, 2), (79, 42, 13, 1), (395, 210, 143, 1)]
COLLISIONS = {(3, 182, 33679): (1, 24919), (63, 146, 739): (1, 534),
              (147, 256, 739): (0, 478), (191, 210, 120691): (3, 118563)}


def basepoint(a, b, n):
    q, _, h, _, _ = constants(a, b, n)
    r = Q(-h, 12*q)
    point = forward(a, b, r-5*a*a, -r-5*b*b, n)
    assert inverse(a, b, *point, n) == (r-5*a*a, -r-5*b*b)
    return point


def nonflex(a, b, n):
    _, c, _, A, B = constants(a, b, n)
    delta = disc(c, A, B)
    point = basepoint(a, b, n)
    for p in primerange(5, 138):
        if delta % p:
            _, mul, group, _ = reduction(a, b, p, n)
            if reduce_point(point, p) not in {mul(g, 3) for g in group}:
                return p
    raise AssertionError((a, b, n))


@lru_cache(None)
def values(a, m):
    return {pair(a, i*i) % m for i in range(m)}


def window():
    assert 273**6 < N5 < 274**6
    rows = [(a, b) for b in range(1, 274) for a in range(b)
            if a**6+b**6 < N5 and gcd(a, b, 5) == 1
            and all((a % p == 0) != (b % p == 0) for p in (2, 3, 7))]
    assert len(rows) == 1920
    for m, expected in [(11, 1672), (19, 1665), (31, 1526), (121, 1405)]:
        rows = [(a, b) for a, b in rows
                if any((N5-u) % m in values(b % m, m) for u in values(a % m, m))]
        assert len(rows) == expected
    return rows


@lru_cache(None)
def smooth(a, p):
    return {pair(a, i*i) % p for i in range(p) if slope(a, i) % p}


def simple_point(a, b, n, p):
    return any((n-u) % p in values(b % p, p) for u in smooth(a % p, p)) or any(
        (n-u) % p in values(a % p, p) for u in smooth(b % p, p))


def lift_at_11(a, b):
    # Once both derivatives vanish mod 11, solve the rescaled equation
    # modulo 11. A derivative of valuation one suffices at precision three.
    def error(x, y):
        return pair(a, x*x)+pair(b, y*y)-N5
    seeds = [(x, y) for x, y in product(range(11), repeat=2) if error(x, y) % 121 == 0]
    assert seeds
    for x, y in seeds:
        for i, j in product(range(11), repeat=2):
            u, v = x+11*i, y+11*j
            if error(u, v) % 1331:
                continue
            if slope(a, u) % 121 or slope(b, v) % 121:
                return True
            # If the gradient vanishes mod 121, changing either variable
            # by 121 cannot change the error mod 11^4.
            if error(u, v) % 14641 == 0:
                raise AssertionError(("needs a deeper lift", a, b, u, v))
    return False


def large_collisions(a, b):
    # Only repeated critical-value sums could cause more than four nodes.
    assert 0 < a < b < 400
    r, s = a**6, b**6
    k = N5-176*(r+s)
    terms = [N5-r-s, (N5-r-176*s)**2-32000*s*s, (N5-s-176*r)**2-32000*r*r,
             k*k-32000*(r+s)**2, k*k-32000*(r-s)**2]
    assert all(terms)
    common = [gcd(i, j) for i, j in combinations(terms, 2)]
    common.extend([gcd(k, r+s), gcd(k, r-s)])
    for d in common:
        for p in factorint(d):
            assert isprime(p)
            if p > 400 and p % 4 == 3:
                yield a, b, int(p)


def local_check(rows):
    extra = 32*(79**6-42**6)
    assert 0 < 13**6 < extra
    for a, b, n in [(a, b, N5) for a, b in rows]+[(0, 13, extra)]:
        for p, modulus in [(2, 8), (3, 9), (7, 7)]:
            assert (a % p == 0) != (b % p == 0)
            assert (a**6+b**6-n//32) % modulus == 0
    for p in primerange(11, 401):
        if p % 4 == 1:
            continue
        assert simple_point(0, 13, extra, p)
        singular = [(a, b) for a, b in rows if not simple_point(a, b, N5, p)]
        if p == 11:
            assert len(singular) == 52
            excluded = {r for r in singular if not lift_at_11(*r)}
            assert excluded == {(24, 119)}
        else:
            assert not singular
        smooth.cache_clear()
        values.cache_clear()
    assert {item for a, b in rows for item in large_collisions(a, b)} == COLLISIONS.keys()
    for (a, b, p), (x, y) in COLLISIONS.items():
        assert (pair(a, x*x)+pair(b, y*y)-N5) % p == 0 and slope(b, y) % p
    print("everywhere locally soluble", len(rows)-len(excluded), "excluded at 11", excluded)
    return excluded


def components(a, b):
    # Return 0 for connected real locus, 1 for an unbounded component
    # containing the arc, 2 for a bounded arc. Check P's component too.
    _, c, _, A, B = constants(a, b, N5)
    delta = disc(c, A, B)
    assert delta
    if delta < 0:
        return 0
    def bounded(u):
        return 3*u+c < 0 or 3*u*u+2*c*u+A < 0
    left, right = Q(0), Q(100000)
    assert a**6+pair(b, left) < N5 < a**6+pair(b, right)
    for _ in range(32):
        mid = (left+right)/2
        if a**6+pair(b, mid) < N5:
            left = mid
        else:
            right = mid
    # U increases along this short Y interval. If 3U+c>0 so does f'(U).
    assert 2*(left+5*b*b) > 5*a*a
    lo, hi = (forward(a, b, 0, y, N5)[0] for y in (left, right))
    assert lo < hi
    if 3*hi+c < 0:
        arc = True
    else:
        assert 3*lo+c > 0 and bounded(lo) == bounded(hi)
        arc = bounded(lo)
    assert not bounded(basepoint(a, b, N5)[0])
    return 2 if arc else 1


def seven_seed(a, b):
    # Evaluate kP modulo 7^20 using only unit slopes. The inverse map can
    # have a denominator divisible by 7. Test its square class by multiplying
    # numerator and denominator, without dividing either of them modulo 7.
    m = 7**20
    q, c, h, A, _ = constants(a, b, N5)
    P = tuple(t.numerator*pow(t.denominator, -1, m) % m for t in basepoint(a, b, N5))

    @lru_cache(None)
    def multiple(k):
        if k < 0:
            x, y = multiple(-k)
            return x, -y % m
        if k == 1:
            return P
        assert k % 7
        i = k//2
        if i % 7 == 0 or (k-i) % 7 == 0:
            i -= 1
        x, y = multiple(i)
        u, v = multiple(k-i)
        if i == k-i:
            s = (3*x*x+2*c*x+A)*pow(2*y, -1, m) % m
        else:
            s = (v-y)*pow(u-x, -1, m) % m
        z = (s*s-c-x-u) % m
        return z, (s*(x-z)-y) % m

    def square(num, den, base):
        t = num*den % m
        if not t or (num-base*base*den) % m == 0:
            return False
        while t % 49 == 0:
            t //= 49
        return t % 7 in (1, 2, 4)

    for j in range(30):
        k = 5+14*(j//2 if j % 2 == 0 else -(j+1)//2)
        u, v = multiple(k)
        D = 6*(u*u+A)
        t, z = 3*(2*q*v+u*h), u*v-6*q*h
        if square(t+z-5*a*a*D, D, a) and square(t-z-5*b*b*D, D, b):
            return k
    raise AssertionError(("no 7-adic seed in range", a, b))


@lru_cache(None)
def root_counts(p):
    roots = [0]*p
    for x in range(p):
        roots[x*x % p] += 1
    return roots


def group_order(c, A, B, p):
    roots = root_counts(p)
    return 1+sum(roots[((x+c)*x*x+A*x+B) % p] for x in range(p))


def nonsplit_primes(a, b):
    # Distinct prime group orders allow independent congruences on k.
    q, c, h, A, B = constants(a, b, N5)
    delta = disc(c, A, B)
    P = basepoint(a, b, N5)
    primes = []
    for p in primerange(11, 5000):
        if p % 4 != 3 or delta % p == 0 or P[0].denominator % p == 0:
            continue
        order = group_order(c, A, B, p)
        if order <= 7 or not isprime(order) or any(t[1] == order for t in primes):
            continue
        roots = root_counts(p)
        x, y = reduce_point(P, p)
        u, v = x, y
        for j in range(1, order):
            D = 6*(u*u+A) % p
            t, z = 3*(2*q*v+u*h), u*v-6*q*h
            nums = [(t+z-5*a*a*D, a), (t-z-5*b*b*D, b)]
            if D and all(roots[num*D % p] and (num-base*base*D) % p for num, base in nums):
                primes.append((p, order, j))
                break
            if j+1 == order:
                break
            s = ((3*u*u+2*c*u+A)*pow(2*v, -1, p) if j == 1 else (v-y)*pow(u-x, -1, p)) % p
            w = (s*s-u-x-c) % p
            u, v = w, (s*(u-w)-v) % p
        if len(primes) == 5:
            return primes
    raise AssertionError(("not enough nonsplit primes", a, b))


def split_primes(a, b, orders):
    _, c, _, A, B = constants(a, b, N5)
    delta = disc(c, A, B)
    primes = []
    for p in primerange(13, 3000):
        if p % 4 != 1 or delta % p == 0 or orders % p == 0:
            continue
        order = group_order(c, A, B, p)
        if gcd(order, 42*orders) == 1:
            primes.append(p)
            if len(primes) == 5:
                return primes
    raise AssertionError(("not enough auxiliary primes", a, b))


def positive_example():
    a, b = 7, 102
    _, c, _, A, _ = constants(a, b, N5)
    P = basepoint(a, b, N5)
    u, v = P
    for _ in range(3):
        s = (3*u*u+2*c*u+A)/(2*v)
        w = s*s-c-2*u
        u, v = w, s*(u-w)-v
    s = (v-P[1])/(u-P[0])
    w = s*s-c-u-P[0]
    point = w, v-s*(u-w)  # -9P
    X, Y = inverse(a, b, *point, N5)
    assert X > 0 and Y > 0 and X != a*a and Y != b*b
    assert forward(a, b, X, Y, N5) == point and local_images(a, b, point, N5) == (1, 0, 0)

    def unit(t, p):
        n = t.numerator*t.denominator
        while n % (p*p) == 0:
            n //= p*p
        return n

    primes = [p for p in primerange(3, 401)
              if all(pow(unit(t, p), (p-1)//2, p) == 1 for t in (X, Y))]
    assert primes == [3, 7, 13, 29, 53, 97, 107, 137, 139, 151, 157, 211, 223, 227,
                      239, 281, 313, 349, 383, 397]
    assert [unit(t, 2) % 8 for t in (X, Y)] == [7, 5]
    print("positive -9P", (a, b), float(X), float(Y), "both squares at", primes)


def run_gp(gp, command, stack):
    cmd = 'read("reflection_denominators.gp");\n'
    cmd += f'iferr({command},err,print(err);quit(1));\nquit;\n'
    out = subprocess.run([gp, "-q", "-f", "-s", str(stack)], input=cmd,
                         capture_output=True, text=True, cwd=HERE, check=True)
    if out.stderr:
        raise ArithmeticError(out.stderr)
    return [json.loads(row) for row in out.stdout.splitlines()]


def sign_check(gp):
    rows = window()
    excluded = local_check(rows)
    signs = (HERE/"data/reflection_denominator5.txt").read_text(encoding="ascii").split()
    signs = "".join(signs)
    assert len(signs) == len(rows) and set(signs) == {"+", "-"}
    assert signs[rows.index((7, 102))] == "+" and components(7, 102) != 2
    positive_example()
    if gp:
        table = run_gp(gp, f"reflection_signs({json.dumps(rows)})", 300000000)
        assert [(a, b) for a, b, _, _ in table] == rows
        assert all(s in (-1, 1) for _, _, _, s in table)
        assert signs == "".join("+" if s == 1 else "-" for _, _, _, s in table)
        print("minimum conductor", min(table, key=lambda r: r[2]))
    groups, seeds = Counter(), Counter()
    largest, largest_split = 0, 0
    witnesses = []
    for (a, b), sign in zip(rows, signs):
        witnesses.append(nonflex(a, b, N5))
        if (a, b) in excluded:
            assert sign == "+" and components(a, b) == 0
            continue
        component = components(a, b)
        if sign == "+" and component == 1:
            assert (a, b) == (84, 101)
        groups[sign, component] += 1
        if component != 2:
            seeds[seven_seed(a, b)] += 1
            nonsplit = nonsplit_primes(a, b)
            orders = 1
            for _, order, _ in nonsplit:
                orders *= order
            split = split_primes(a, b, orders)
            largest = max(largest, nonsplit[-1][0])
            largest_split = max(largest_split, split[-1])
            if (a, b) == (84, 101):
                assert seven_seed(a, b) == -23 and split == [37, 61, 73, 293, 337]
                assert nonsplit == [(67, 71, 9), (107, 97, 2), (151, 151, 3),
                                    (163, 173, 3), (179, 199, 1)]
                print("example", (a, b), seven_seed(a, b), nonsplit, split)
    assert max(witnesses) == 137
    assert (largest, largest_split) == (2803, 1237)
    assert sum(seeds.values()) == 925 and (min(seeds), max(seeds)) == (-163, 131)
    assert groups == {("+", 0): 464, ("+", 1): 1, ("+", 2): 253,
                      ("-", 0): 455, ("-", 1): 5, ("-", 2): 226}
    print("root number and real components", sorted(groups.items()), "GP" if gp else "stored signs")
    print("7-adic seed indices", sorted(seeds.items()), "largest primes", largest, largest_split)


def rank_check(gp):
    d = 395**6-210**6
    assert d % 11**2 == 0 and d % 11**3 and 143 % 11 == 0
    assert not any((x**6+y**6) % 11 == 0 for x in range(1, 11) for y in range(11))
    for f, e, b, rank in RANK_CASES:
        n = 32*(f**6-e**6)
        if gp:
            result, = run_gp(gp, f"reflection_rank({f},{e},{b},{rank})", 3500000000)
            assert result[:5] == [f, e, b, rank, rank]
            print("GP bounds and sign", result, flush=True)
        p = nonflex(0, b, n)
        P = basepoint(0, b, n)
        assert local_images(0, b, P, n) == (1, 0, 0)
        if rank == 1:
            print((f, e, 0, b), "nontriple at", p)
            continue
        assert (f, e, b) == (67, 42, 19)
        G = (Q(1462947060328276104, 257377849), Q(1761480314827699660576320384, 4129112831507))
        inverse(0, b, *G, n)
        assert local_images(0, b, G, n) == (1, 1, 2)
        rows = set(product(range(3), repeat=2))
        for p in (5, 17):
            add, mul, group, _ = reduction(0, b, p, n)
            triples = {mul(g, 3) for g in group}
            rows = {(i, j) for i, j in rows if
                    add(mul(reduce_point(G, p), i), mul(reduce_point(P, p), j)) in triples}
        assert rows == {(0, 0)}
        unit = f if (f-b) % 3 == 0 else -f
        assert ((2*unit-b)**2+5*b*b) % 9 == 0
        # A positive cubic point outside the marked cyclic subgroup.
        x, y = G
        _, c, _, A, _ = constants(0, b, n)
        slope = (3*x*x+2*c*x+A)/(2*y)
        u = slope*slope-c-2*x
        pt = (u, slope*(x-u)-y)
        X, Y = inverse(0, b, *pt, n)
        assert X > 0 and Y > 0 and forward(0, b, X, Y, n) == pt
        assert local_images(0, b, pt, n) == (0, 2, 1)
        print("positive 2G", X, Y)


def oracle(k, bound):
    # Direct two-plus-two, without the CRT or bit filters.
    out = set()
    for m in range(1, bound+1):
        n = k*m**6
        v = []
        j = 1
        while j**6 < n:
            v.append(j)
            j += 1
        sums = {}
        for i in v:
            for j in range(1, i+1):
                s = i**6+j**6
                if s >= n:
                    break
                for a, b in sums.get(n-s, []):
                    if gcd(m, i, j, a, b) == 1:
                        out.add((m, *sorted((i, j, a, b))))
                sums.setdefault(s, []).append((i, j))
                if 2*s == n and gcd(m, i, j) == 1:
                    out.add((m, j, j, i, i))
    return out


def search(exe, bound, control=None):
    cmd = [str(exe), str(bound)]
    if control is not None:
        cmd.append(str(control))
    lines = subprocess.check_output(cmd, text=True).splitlines()
    out, stats = set(), []
    for line in lines:
        kind, *args = line.split()
        if kind == "bound":
            assert args[1] == "tested"
            args = args[::2]
        vals = list(map(int, args))
        if kind == "hit":
            _, m, a, b, c, d = vals
            assert 1 <= m <= bound and min(a, b, c, d) > 0 and gcd(m, a, b, c, d) == 1
            if control is None:
                print("primitive solution", certify_candidate((43*m, a, b, c), (d, 42*m)))
            out.add((m, *sorted((a, b, c, d))))
        elif kind == "bound":
            assert vals == [bound, sum(gcd(i, 1302) == 1 for i in range(1, bound+1))]
        else:
            assert kind == "partition" and vals[0] == len(stats)
            stats.append(vals[1:])
    assert len(stats) == 5 and len(out) == sum(row[-1] for row in stats)
    return out, stats


def scan_check(exe, bound):
    residues = {i**6 % 31 for i in range(31)}
    assert not any(sum(t) % 31 == 0 for t in product(residues, repeat=4) if any(t))
    assert 4030000**6//64 < 2**127 and 30**6 < K < 31**6
    controls = [(6, 14, 21, 42), (6, 7, 42, 42), (3, 14, 42, 42),
                (2, 21, 42, 42), (1, 42, 42, 42), (276, 238, 21, 42)]
    for j, values in enumerate(controls):
        m = 5 if j == 5 else 1
        total = sum(x**6 for x in values)
        assert total % m**6 == 0
        hits, _ = search(exe, 5, j)
        assert (m, *sorted(values)) in hits
        assert oracle(total//m**6, 5) == hits
    assert search(exe, 12)[0] == oracle(K, 12)
    hits, stats = search(exe, bound)
    print("bound", bound, "hits", sorted(hits), "statistics", stats)
    if bound == 110000:
        assert not hits and [sum(col) for col in zip(*stats)][1:3] == [107435650589, 24872724]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp", help="PARI/GP executable")
    parser.add_argument("--search", type=Path, help="compiled search executable")
    parser.add_argument("--bound", type=int, default=110000)
    args = parser.parse_args()
    if args.search:
        scan_check(args.search.resolve(), args.bound)
    sign_check(args.gp)
    rank_check(args.gp)
    if not args.gp:
        print("Rank upper bounds need a separate --gp run.")
