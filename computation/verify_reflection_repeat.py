"""Local images for 2*x^6+y^6+z^6 and an optional fixed-ratio integer scan."""
import argparse
from itertools import product
from math import gcd
from pathlib import Path
import subprocess

from sympy import isprime, primerange
from search_elliptic_quadruples import certify_candidate

ANISOTROPIC = (2, 3, 7, 19, 31, 223)
FORBIDDEN = 5516574
RUNS = {
    59: [281303543, 11743634690, 1307561],
    65: [309903170, 14210724054, 351113],
    71: [338493552, 16894871671, 884227],
    79: [376657520, 20904636596, 822910],
}


def image_table():
    # For odd p>3 any solution with at least one nonzero coordinate is smooth.
    missing = {}
    anisotropic = []
    for p in primerange(5, 401):
        s = {i**6 % p for i in range(p)}
        pair = {(x+y) % p for x in s for y in s}
        if not any((-2*x-y) % p in s for x in s for y in s if x or y):
            anisotropic.append(p)
        absent = set(range(p))-{(2*x+y) % p for x in s for y in pair}
        if absent:
            missing[p] = absent
    assert missing == {7: {5, 6}, 13: {5, 6, 7, 8}, 31: {15, 23, 27, 29, 30}}
    assert anisotropic == list(ANISOTROPIC[2:])
    for p, mod in ((2, 8), (3, 9)):
        s = {i**6 % mod for i in range(mod)}
        assert s == {0, 1}
        assert {(2*x+y+z) % mod for x, y, z in product(s, repeat=3) if y} == {1, 2, 3, 4}
    # The four integral misses at 13 all have a denominator chart.
    assert (2*1**6+2**6+2**6) % 13 == 0
    return missing


def obstruction(d, missing):
    """For positive integer d, return a place excluding a Q_p point or None."""
    assert d > 0
    for p in ANISOTROPIC:
        t = d
        while t % p**6 == 0:
            t //= p**6
        if p in (2, 3):
            if t % (8 if p == 2 else 9) not in (1, 2, 3, 4):
                return p
        elif not t % p or t % p in missing.get(p, set()):
            return p
    return None


def scan(exe, f, bound):
    lines = subprocess.check_output([str(exe), str(f), str(bound)], text=True).splitlines()
    assert lines[-1].startswith("summary ")
    source, limit, tested, rows, blocks, roots, count = map(int, lines[-1].split()[1:])
    assert (source, limit) == (f, bound) and count == len(lines)-1
    assert tested == sum(gcd(i, FORBIDDEN) == 1 for i in range(1, bound+1))
    found = []
    for line in lines[:-1]:
        kind, *args = line.split()
        assert kind == "candidate"
        m, x, y, z = map(int, args)
        assert min(m, x, y, z) > 0 and m <= bound and gcd(m, x, y, z) == 1
        if f > 0:
            if 2*x**6+y**6+z**6 != (f**6-42**6)*m**6:
                print("modular collision", f, args)
                continue
            print("primitive solution", certify_candidate((f*m, x, x, y), (z, 42*m)))
        found.append((m, x, y, z))
    if f > 0:
        print(f, bound, tested, rows, blocks, roots, count)
        if bound == 1000000:
            assert [rows, blocks, roots] == RUNS[f] and count == 0
    return found


def verify(exe, bound):
    assert FORBIDDEN == 2*3*7*19*31*223
    assert isprime(1000000007) and 1000000007 % 12 == 11
    missing = image_table()
    assert 73 % 13 in missing[13] and obstruction(73, missing) is None
    assert obstruction(19**6, missing) is None
    assert obstruction(19**5, missing) == 19
    assert obstruction(2*42**6+6**6+7**6, missing) is None
    cases = {f: obstruction(f**6-42**6, missing) for f in range(43, 84) if gcd(f, 42) == 1}
    print("obstruction prime or None", cases)
    assert {f for f in cases if cases[f] is None} == RUNS.keys()
    if exe:
        controls = [(1, 42, 6, 7), (1, 42, 3, 14), (1, 42, 2, 21),
                    (1, 42, 1, 42), (5, 42, 444, 469)]
        for j, row in enumerate(controls):
            m, x, y, z = row
            k = 2*42**6+y**6+z**6 if m == 1 else 1171428300001
            assert 2*x**6+y**6+z**6 == k*m**6
            assert row in scan(exe, -j, 5)
        for f in RUNS:
            scan(exe, f, bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--search", type=Path)
    parser.add_argument("--bound", type=int, default=1000000)
    args = parser.parse_args()
    verify(args.search.resolve() if args.search else None, args.bound)
