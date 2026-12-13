"""Replace subsets of Pearson's six terms by one fewer rational sixth powers."""
from itertools import combinations
from math import gcd, prod
import json

from sympy import integer_nthroot

from search_elliptic_quadruples import certify_candidate

F = 32673727
BASES = (31884216, 21743400, 17333484, 16860816, 14329791, 10874440)
ANISO = (2, 3, 7, 31)


def sixths(m):
    return {pow(x, 6, m) for x in range(m)}


def local_block(n, k):
    """At an anisotropic prime, a rational representation must be integral."""
    for p in (7, 19, 31, 2, 3, 11, 43, 67, 79, 127, 223):
        m = {2: 8, 3: 9}.get(p, p)
        units = sixths(m) - {0}
        sums = {0}
        for _ in range(k):
            sums = {(x + y) % m for x in sums for y in units}
            if 0 in sums:
                break
        else:
            a = n
            while a % p**6 == 0:
                a //= p**6
            sums = {0}
            for _ in range(k):
                sums = {(x + y) % m for x in sums for y in units | {0}}
            if a % m not in sums:
                return [p, a % m]
    return None


def strip(n):
    scale = 1
    for p in ANISO:
        while n % p**6 == 0:
            scale *= p
            n //= p**6
    return n, scale


def triples(n):
    """Exact, unordered search in the two residue patterns of the surviving rows."""
    assert n % 7 == n % 9 == 1 and n % 8 in (1, 3)
    upper = int(integer_nthroot(n, 6)[0])
    roots7 = [x for x in range(1, 7**6) if pow(x, 6, 7**6) == n % 7**6]
    filters = [(p, sixths(p)) for p in (19, 31, 13, 37, 43, 61, 67, 73)]
    hits = set()
    xs = pairs = exact = 0
    wheel = prod(p for p, _ in filters[:3])
    for r in roots7:
        for x in range(r, upper + 1, 7**6):
            rem = n - x**6
            if x % 3 and rem % 729:
                continue
            if n % 8 == 1 and x % 2 and rem % 64:
                continue
            if n % 8 == 3 and x % 2 == 0:
                continue
            xs += 1
            # If x is not the unique 3-unit, designate y as that unit.
            step = 21 if x % 3 else 7 * 243
            starts = [step] if x % 3 else [
                y for y in range(7, step + 1, 7) if (rem - y**6) % 729 == 0]
            bound = int(integer_nthroot(rem, 6)[0])
            allowed = [(p, {i for i in range(p) if (rem-i**6) % p in powers})
                       for p, powers in filters]
            for start in starts:
                pairs += len(range(start, bound + 1, step))
                # Intersect the progression with three residue sets via CRT.
                offsets, period = [start], step
                for p, residues in allowed[:3]:
                    inv = pow(period, -1, p)
                    offsets = [a + period*((b-a)*inv % p)
                               for a in offsets for b in residues]
                    period *= p
                assert period == step * wheel
                tail = allowed[3:]
                for first in offsets:
                    for y in range(first, bound + 1, period):
                        if n % 8 == 3 and y % 2 == 0:
                            continue
                        if n % 8 == 1 and y % 2 and (x % 2 or (rem-y**6) % 64):
                            continue
                        for p, residues in tail:
                            if y % p not in residues:
                                break
                        else:
                            exact += 1
                            z, ok = integer_nthroot(rem-y**6, 6)
                            if ok and z > 0:
                                hits.add(tuple(sorted((x, y, int(z)))))
    return dict(x_count=xs, xy_count=pairs, root_checks=exact, hits=sorted(hits))


def main():
    assert __debug__ and sum(x**6 for x in BASES) == F**6 and gcd(*BASES, F) == 1
    for sample in [(1, 42, 84), (6, 35, 42), (3, 7, 21), (1, 21, 63)]:
        value = sum(x**6 for x in sample)
        assert tuple(sorted(sample)) in triples(value)["hits"]
        assert local_block(value, 3) is None
    assert 44**6 + 117**6 == 164634913 * 5**6
    assert local_block(164634913, 2) is None
    rows = {}
    for size in range(2, 6):
        for indices in combinations(range(6), size):
            key = ''.join(str(i+1) for i in indices)
            total = sum(BASES[i]**6 for i in indices)
            row = rows[key] = {"obstruction": local_block(total, size-1)}
            if row["obstruction"] or size != 4:
                continue
            reduced, g = strip(total)
            row["factor"] = g
            kept = [x for i, x in enumerate(BASES) if i not in indices]
            for d in (1, 5):
                result = triples(reduced * d**6)
                row[str(d)] = result
                for x, y, z in result["hits"]:
                    result.setdefault("certificates", []).append(
                        certify_candidate((F*d, kept[0]*d, kept[1]*d, g*x), (g*y, g*z)))
    print(json.dumps(dict(f=F, bases=BASES, rows=rows), indent=2))


if __name__ == "__main__":
    main()
