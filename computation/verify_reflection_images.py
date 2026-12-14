"""Finite checks for reflection_local_images.md and the integral-sum window."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import re

from sympy import expand, primerange, symbols

from verify_reflection_fibres import (
    POINTS, RANK_ONE, SEED, TARGET, constants, forward, local_images, marked, pair,
    reduce_point, reduction, wanted_three,
)


def check_two():
    a, b, d = symbols("a b d")
    _, c, _, A, B = constants(a, b, 32*d)
    assert expand(A-c**2/3+256*675*a**4*b**4) == 0
    beta = 108*(a**12+b**12-d**2)+1188*d*(a**6+b**6)-6534*a**6*b**6
    assert expand(B-A*c/3+2*c**3/27-4096*beta) == 0
    for F, e, a, b in product(range(32), repeat=4):
        if not F % 2 or e % 2 or a % 2 == b % 2:
            continue
        d = F**6-e**6
        beta = 108*(a**12+b**12-d**2)+1188*d*(a**6+b**6)-6534*a**6*b**6
        assert beta % 32 == 4
    for a, b, x, y in product(range(8), repeat=4):
        if a % 2 == b % 2 or (a-x) % 2 or (b-y) % 2:
            continue
        u, _ = forward(a, b, x*x, y*y)
        assert (u+120*(a**4+b**4)) % 32 == 0


def check_three():
    # t mod 9 and the derivative used in the reduction of 2Q.
    for a, b, x, y in product(range(9), repeat=4):
        if (a % 3 == 0) == (b % 3 == 0) or (x*x-a*a) % 3 or (y*y-b*b) % 3:
            continue
        q, c, _, A, _ = constants(a, b)
        t = x*x+y*y+5*(a*a+b*b)
        u, v = forward(a, b, x*x, y*y)
        assert u % 9 == 0 and v % 27 == 0
        assert (3*u*u+2*c*u+A) % 81 == 27
        assert (v-6*q*t) % 81 == 0
        assert (v//27 - (1 if a % 3 else -1)*(t//3)) % 3 == 0


def check_seven():
    for i in range(1, 7):
        for a, b in ((i, 0), (0, i)):
            _, mul, group, allowed = reduction(a, b, 7)
            assert len(group) == 7
            g = reduce_point(marked(a, b), 7)
            assert g in group and g is not None
            assert allowed == {mul(g, 5)}


def nonflex_prime(a, b):
    _, c, _, A, B = constants(a, b)
    disc = c*c*A*A-4*A**3-4*c**3*B-27*B**2+18*c*A*B
    for p in primerange(5, 84):
        if disc % p:
            _, mul, group, _ = reduction(a, b, p)
            g = reduce_point(marked(a, b), p)
            assert g in group
            if g not in {mul(t, 3) for t in group}:
                return p
    raise AssertionError((a, b))


def partial_group():
    # This does NOT bound the image of a third independent point.
    a, b = 8, 21
    u, v = 87400584, 1185517544832
    x, y = Q(-8792743588856, 145161), Q(468234503233106048, 55306341)
    _, c, _, _, _ = constants(a, b)
    slope = Q(v-y, u-x)
    z = slope*slope-c-u-x
    assert (z, slope*(u-z)-v) == marked(a, b)
    assert local_images(a, b, (u, v)) == (1, 2, 0)
    assert local_images(a, b, (x, y)) == (0, 1, 0)
    assert wanted_three(a, b) == 1
    # Independence follows from the independent order-three images of P
    # and the first point (nonzero chi_2 for the latter only).
    assert nonflex_prime(a, b)


def window():
    primes, excluded, remaining = Counter(), Counter(), set()
    assert 54**6 < TARGET < 55**6
    for b in range(55):
        for a in range(b):
            if a**6+b**6 > TARGET:
                continue
            if any((a % p == 0) == (b % p == 0) for p in (2, 3, 7)):
                continue
            primes[nonflex_prime(a, b)] += 1
            for m in (11, 19, 31, 121):
                values = {pair(a, x*x) % m for x in range(m)}
                if not any((TARGET-pair(b, y*y)) % m in values for y in range(m)):
                    excluded[m] += 1
                    break
            else:
                remaining.add((a, b))
    assert sum(primes.values()) == 84
    assert excluded == {11: 9, 19: 1, 31: 14, 121: 5}
    # Check the coverage of the companion GP program, not its numerical output.
    # Run the latter separately to certify the upper bounds.
    gp = Path(__file__).with_name("verify_reflection_ranks.gp").read_text(encoding="utf-8")
    core = {(int(a), int(b)): int(r) for a, b, r in
            re.findall(r"check_cubic_quotient\((\d+),(\d+),(\d+)\)", gp)}
    # The final 3-saturation certificate is applied after the Selmer step.
    final_bound = core.pop((16, 21))
    assert final_bound == 3
    assert core == {ab: len(points) for ab, points in POINTS.items()} | dict.fromkeys(RANK_ONE, 1)
    extra = json.loads(gp.split("window_rank_one = ")[1].split(";")[0])
    rank_one = set(map(tuple, extra))
    assert len(extra) == len(rank_one) and not rank_one.intersection(core)
    certified = core.keys() | rank_one
    assert SEED.keys() <= certified <= remaining
    left = remaining-certified
    print("No rational flex, by prime:", dict(sorted(primes.items())))
    print("Local exclusions:", dict(excluded))
    print("With GP and fibre checks:", len(certified), "additional exclusions")
    print("Input to verify_reflection_selmer.py:", len(left), sorted(left))
    return left


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    check_two()
    check_three()
    check_seven()
    partial_group()
    window()
