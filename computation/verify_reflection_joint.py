"""Replay the last six fibres of the F:e = 43:42 integral-sum window.

Run the earlier verifiers too, including GP for ranks and Selmer dimensions.
Each nonzero partner in reflection_joint.json uses the same conic certificate
format as reflection_quartics.json. Zero classes use the doubling map.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import chain, product
import json
from math import gcd

import verify_reflection_selmer as sel
from verify_reflection_fibres import (
    F, TARGET, constants, forward, inverse, local_images, marked, pair,
    reduce_point, reduction, wanted_three,
)

# Keyed by a,b and the coefficient vector of Q. Each step gives a prime,
# the exponent used on the covers, and the expected number of pairs left.
STEPS = {
    (6, 49, "10"): [(2, 13, 2), (7, 1, 1), (11, 1, 0)],
    (7, 12, "01"): [(2, 13, 4), (7, 1, 2), (23, 1, 0)],
    (9, 14, "110"): [(2, 13, 1), (7, 1, 0)],
    (11, 42, "0100"): [(2, 13, 4), (7, 1, 2), (11, 1, 1), (31, 1, 0)],
    (12, 49, "01"): [(2, 13, 4), (7, 1, 2), (11, 1, 0)],
    (12, 49, "11"): [(2, 15, 2), (7, 1, 1), (19, 1, 0)],
}


def charts(p, m):
    return chain(((i, 1) for i in range(m)), ((1, j) for j in range(0, m, p)))


def bad_prime(key, cover, classes):
    # At 13 all possible w are units on the two specified covers. At 5
    # the common factor of R,M matters even when U has a pole.
    if key not in ((7, 12, "01"), (11, 42, "0100"), (12, 49, "11")):
        return classes
    p = 5 if key[0] == 12 else 13
    m = p**3
    R, M, _ = cover
    values = set()
    for i, j in charts(p, m):
        r = sel.ev(R, i, j) % m
        if r in sel.squares(m):
            values.add((gcd(m, r), gcd(m, sel.ev(M, i, j))))
    if p == 13:
        assert values == {(1, 1 if key[0] == 7 else 13)}
        return {d for d in classes if d % p}
    assert values == {(25, 25), (125, 25)}
    # v_5(M)=2, v_5(w)>=1 and a negative v_5(U) must be divisible by 4.
    return {d for d in classes if d % p == 0}


def joint_targets(a, b, p):
    """Rows (U,V,t,U',V') on a common local input. At 2 work mod 512."""
    q, c, h, A, B = constants(a, b)
    if p == 2:
        m = 512
        assert q % 4 == 0

        def diffs(i):
            return {(2*z-i)**2 % m for z in range(m)
                    if (i % 2 == 0 and z % 2 == 0) or
                    (i % 2 and z % 32 in (F % 32, -F % 32))}

        pairs = product(diffs(a), diffs(b))
    else:
        assert p % 4 == 3 and sel.disc(c, A, B) % p
        m = p
        pairs = ((x, y) for x, y in product(sel.squares(p), repeat=2)
                 if (pair(a, x)+pair(b, y)-TARGET) % p == 0)
    targets = set()
    for x, y in pairs:
        r, s = x+5*a*a, y+5*b*b
        t = (r+s) % m
        u, v = forward(a, b, x, y)
        if p == 2:
            assert t % 4 == 2
            shift = (q//2)*pow(3*(t//2), -1, m)
        elif t:
            shift = q*pow(3*t, -1, p)
        else:
            assert q % p
            targets.add((u % p, v % p, 0, None, None))
            continue
        up, vp = forward(a, b, s+shift-5*a*a, r-shift-5*b*b)
        targets.add((u % m, v % m, t, up % m, vp % m))
    if p == 2:
        assert {(t//2 % 8, u, v) for _, _, t, u, v in targets} == sel.partner_two(a, b)
    return targets


def allowed(a, b, cover, classes, p, k, targets, partner):
    """Square classes indexed by target row. Do not merge the rows here."""
    q = constants(a, b)[0]
    R, M, N = cover
    m = p**k
    sq = sel.squares(m)
    out = {row: set() for row in targets}
    assert (p == 2 and k >= 9) or (p > 3 and k == 1)
    for i, j in charts(p, m):
        r = sel.ev(R, i, j) % m
        if r not in sq:
            continue
        x, y = sel.ev(M, i, j) % m, sel.ev(N, i, j) % m
        if p != 2 and not r:
            assert x and y
        for w in sq[r]:
            w3 = w**3 % m
            prec_u = gcd(m, 512*r) if p == 2 else p
            prec_v = gcd(m, 512*w3) if p == 2 else p
            for row in targets:
                u, v, t, up, vp = row
                if partner:
                    u, v = up, vp
                if u is None:
                    # The second point reduces to O. Test t/w up to squares.
                    assert partner and p != 2 and t == 0 and q % p
                    if w:
                        continue
                    z = 2*q*y
                else:
                    if (x-u*r) % prec_u or (y-v*w3) % prec_v:
                        continue
                    z = t*w if partner else w
                out[row].update(d for d in classes if d*z % m in sq)
    return out


def joint_sieve(key, cover, classes, partner, support):
    a, b, _ = key
    candidates = {-1, 1}
    for prime in support:
        candidates |= {prime*d for d in candidates}
    pairs = set(product(bad_prime(key, cover, classes), candidates))
    print(key, "partner support", sorted(support))
    for p, k, expected in STEPS[key]:
        targets = joint_targets(a, b, p)
        left = allowed(a, b, cover, {d for d, _ in pairs}, p, k, targets, False)
        right = allowed(a, b, partner, {e for _, e in pairs}, p, k, targets, True)
        if (a, b, p) == (9, 14, 2):
            # Taking the two unions before joining would keep a spurious -6.
            assert set().union(*left.values()) == {-3}
            assert set().union(*right.values()) == {-6, -2}
            assert any(left[t] and -2 in right[t] for t in targets)
            assert all(not left[t] for t in targets if -6 in right[t])
        if (a, b, p) == (7, 12, 23):
            # At t=0 the reciprocal chart of the doubling cover has w=0.
            pole = (15, 0, 0, None, None)
            r, x, y = (sel.ev(poly, 1, 0) for poly in partner)
            assert r == 0 and x % p and y % p
            d = 2*constants(a, b)[0]*y*pow(x, -2, p) % p
            assert d in allowed(a, b, partner, {d}, p, 1, {pole}, True)[pole]
            assert pole in targets
        pairs &= {item for t in targets for item in product(left[t], right[t])}
        print(" ", p**k, sorted(pairs))
        assert len(pairs) == expected
    assert not pairs


def rank_three():
    # GP provides rank <= 3 and trivial torsion. Only 3-saturation is used.
    a, b = 16, 21
    points = [
        (Q(-186115286163270312, 2086022929), Q(7507798951299706573750080, 95274925236217)),
        (Q(-70848629198067816, 1438305625), Q(17893393194106913734210752, 54547740828125)),
        (Q(20146348744, 441), Q(5548003983853696, 9261)),
    ]
    assert marked(a, b) == (points[1][0], -points[1][1])
    for u, v in points:
        inverse(a, b, u, v)
    kernel = set(product(range(3), repeat=3))
    for p, size, count in [(5, 6, 9), (53, 54, 3), (59, 51, 1)]:
        add, mul, group, _ = reduction(a, b, p)
        assert len(group) == size
        triples = {mul(g, 3) for g in group}
        images = [reduce_point(point, p) for point in points]
        assert set(images) <= group
        if p == 5:
            assert images[1] is None
        kernel = {row for row in kernel if
                  add(add(mul(images[0], row[0]), mul(images[1], row[1])),
                      mul(images[2], row[2])) in triples}
        assert len(kernel) == count
    assert kernel == {(0, 0, 0)}
    assert [local_images(a, b, point)[2] for point in points] == [0, 0, 0]
    assert wanted_three(a, b) == 2
    print((a, b), "3-saturated, chi_3 image {0}, required 2")


def sum_denominators(values, m):
    """Common denominators of the two signed sums divided by m."""
    assert m > 0 and len(values) == 4
    out = set()
    for i, j, k in ((1, 2, 3), (2, 1, 3), (3, 1, 2)):
        for s, t in product((-1, 1), repeat=2):
            out.add(m//gcd(m, values[0]+s*values[i], values[j]+t*values[k]))
    return out


def denominator_controls():
    # Check the equivalent even-multiplicity criterion including zero residues.
    for m in (1, 5, 9):
        for values in product(range(m), repeat=4):
            counts = Counter(min(x % m, -x % m) for x in values)
            assert (1 in sum_denominators(values, m)) == all(n % 2 == 0 for n in counts.values())
    # Different primes can force different pairings. Only a modular example.
    values = (1, 41, 27, 2)
    assert sum(x**6 for x in values) % 65 == 0
    assert all(1 in sum_denominators(values, p) for p in (5, 13))
    assert sum_denominators(values, 65) == {5, 13, 65}


def verify():
    def data(name):
        return json.loads((sel.HERE/"data"/name).read_text(encoding="utf8"))

    lifts = data("reflection_quartics.json")
    extra = data("reflection_joint.json")
    used, seen = [], set()
    for a, b, basis in data("reflection_selmer.json"):
        if (a, b) not in sel.LEFT or (a, b) == (16, 21):
            continue
        f = sel.field(a, b)
        alphas = [sel.check_class(f, cover) for cover in basis]
        rows, _, marked_idx = sel.first_sieve(a, b, basis)
        charts_q = [row[2:] for row in lifts if row[:2] == [a, b]]
        assert {tuple(row[0]) for row in charts_q} == rows
        for row in charts_q:
            classes, _ = sel.lift_sieve(a, b, f, alphas, row)
            if not classes:
                continue
            key = a, b, "".join(map(str, row[0]))
            idx = [i ^ j for i, j in zip(row[0], marked_idx)]
            if any(idx):
                match, = [r for r in extra if r[:3] == [a, b, idx]]
                used.append(match)
                bad = sel.check_parametrization(a, b, f, alphas, match[2:])
                partner = match[3:6]
            else:
                partner, bad = sel.double_cover(a, b)
            q, _, h, _, _ = constants(a, b)
            support = {2, 3} | set(sel.primes(gcd(q, h))) | {p for p, e in bad.items() if e > 1}
            joint_sieve(key, row[1:4], classes, partner, support)
            seen.add(key)
    assert sorted(used) == sorted(extra) and seen == STEPS.keys()
    assert {(a, b) for a, b, _ in seen} | {(16, 21)} == sel.LEFT
    rank_three()
    denominator_controls()
    print("Last six excluded, subject to the preceding certificates and GP rank bounds.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    verify()
