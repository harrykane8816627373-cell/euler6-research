#!/usr/bin/env python3
"""Generate true sixth-power pairs on a 2-descent coset and sieve large index windows."""

import argparse
import hashlib
import json
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm
from pathlib import Path
from typing import NamedTuple

from sympy import primerange

from audit_moving_sixth_pairs import local_at
from audit_single_cube_seeds import cube_root
from search_conic_pencil import add_points
from search_elliptic_quadruples import add_mod
from verify_k3_exact import checked_factorization


class Family(NamedTuple):
    seed: int
    c: int
    point: tuple

    @property
    def coefficients(self):
        return -self.c, self.c**2, 0


def family(t):
    quartic = t**4 - t*t + 1
    c = 1
    for p, e in checked_factorization(quartic).items():
        if e % 2:
            c *= p
    w = isqrt(c * quartic)
    assert w*w == c*quartic
    return Family(t, c, (Fraction(c*t*t), Fraction(c*t*w)))


def multiply(coeffs, point, n):
    result = None
    while n:
        if n & 1:
            result = add_points(coeffs, result, point)
        n >>= 1
        if n:
            point = add_points(coeffs, point, point)
    return result


def exact_ratio(row, n):
    if n < 1 or n % 2 == 0:
        raise ValueError("the index must be positive and odd")
    if n == 1:
        return Fraction(row.seed)
    half = multiply(row.coefficients, row.point, (n - 1)//2)
    u, v = half
    square_root_x_double = (u*u-row.c**2)/(2*v)
    double = add_points(row.coefficients, half, half)
    x0, y0 = row.point
    x1, y1 = double
    intercept = y0 - (y1-y0)/(x1-x0)*x0
    t = abs(intercept/(row.c * row.seed * square_root_x_double))
    x, y = add_points(row.coefficients, row.point, double)
    assert x == row.c*t*t
    w = y/(row.c*t)
    assert w*w == row.c*(t**4-t*t+1)
    return t


def to_cayley(d, t, z):
    if not (d > 0 and t >= 1 and z*z == d*(1+t**6)):
        raise ValueError("need d>0, t>=1 and z^2=d(1+t^6)")
    def point(sign):
        if t + sign == 0:
            return None
        return d*(t*t+1)/(t+sign)**2, 2*d*z/(t+sign)**3
    return point(1), point(-1)


def recover_ratio(d, plus, minus):
    if d <= 0 or plus is None:
        return None
    x, y = plus
    if not y or y*y != x*(x*x+6*d*x-3*d*d):
        return None
    if minus is None:
        return Fraction(1) if 2*x == d else None
    u, v = minus
    if not (d/2 < x < d < u and v and v*v == u*(u*u+6*d*u-3*d*d)):
        return None
    if 2*x*u != d*(x+u):
        return None
    s = abs(y/v)/(2*x/d-1)
    return (1+s)/(1-s)


def glue_pair(d, left_y, plus, minus):
    """Join a left ordinate to the two Cayley images, recovering both actual bases."""
    t = recover_ratio(d, plus, minus)
    if t is None or not left_y:
        return None
    total_base = cube_root(abs(2*Fraction(left_y)/plus[1]))
    if total_base is None:
        return None
    s = total_base/(1+t)
    r = t*s
    assert r**6+s**6 == left_y**2/d**3
    return s, r


def dual_map(d, point):
    if point is None or not point[0]:
        return None
    x, y = point
    return (x+6*d-3*d*d/x)/4, y*(1+3*d*d/x**2)/8


def decimal_digits(value):
    estimate = 1 + value.bit_length()*30103//100000
    while value < 10**(estimate-1):
        estimate -= 1
    while value >= 10**estimate:
        estimate += 1
    return estimate


def exact_certificate(row, n, include_coordinates):
    t = exact_ratio(row, n)
    r, s = t.numerator, t.denominator
    total = r**6+s**6
    # Taking d equal to the total lets us check the inverse without factoring this large integer.
    d = Fraction(total)
    z = d/s**3
    plus, minus = to_cayley(d, t if t >= 1 else 1/t, z if t >= 1 else z/t**3)
    t1 = max(t, 1/t)
    assert recover_ratio(d, plus, minus) == t1
    z1 = z if t >= 1 else z/t**3
    p = d*(1+t1*t1), d*z1
    q = d*(1+1/(t1*t1)), d*z1/t1**3
    coeffs = (-3*d, 3*d*d, 0)
    assert dual_map(d, plus) == add_points(coeffs, p, q)
    assert dual_map(d, minus) == add_points(coeffs, q, (p[0], -p[1]))
    coordinates = [max(r, s), min(r, s)]
    hasher = hashlib.sha256()
    for a in coordinates:
        size = (a.bit_length()+7)//8
        hasher.update(size.to_bytes(8,"big"))
        hasher.update(a.to_bytes(size,"big"))
    record = {"index": n, "base_digits": [decimal_digits(a) for a in coordinates],
              "rhs_digits": decimal_digits(total), "bases_sha256": hasher.hexdigest()}
    if include_coordinates:
        record["bases"] = coordinates
        record["rhs"] = total
    return record


@cache
def reduction_cycle(row, p):
    assert p >= 5 and row.c % p
    a, b, _ = row.coefficients
    g = tuple(int(t) % p for t in row.point)
    q = g
    points = [None]
    while q is not None:
        points.append(q)
        q = add_mod(q, g, a, b, p)
    return tuple(points)


def nontorsion_certificate(row):
    # For each primary part, use only reductions in the other characteristics.
    primes = tuple(p for p in (5, 7, 11, 17, 19, 23, 29, 31) if row.c % p)
    orders = {}
    for p in primes:
        squares = {i*i % p for i in range(1, p)}
        values = [x*(x*x-row.c*x+row.c**2) % p for x in range(p)]
        orders[p] = 1+sum(1 if not y else 2 if y in squares else 0 for y in values)
    bound = lcm(*(gcd(*(n for q,n in orders.items() if q != p)) for p in orders))
    point_orders = {p: len(reduction_cycle(row, p)) for p in primes}
    witness = next((p for p in primes if bound % point_orders[p]), None)
    certificate = {"curve_orders": orders, "torsion_order_divides": bound}
    if witness is not None:
        certificate.update(witness_prime=witness, witness_point_order=point_orders[witness])
    elif multiply(row.coefficients,row.point,bound) is not None:
        certificate["exact_multiple_nonzero"] = bound
    else:
        raise ArithmeticError(f"the supplied anchor of ratio {row.seed} is torsion")
    return certificate


@cache
def coefficient_cycle(row, p):
    if row.c % p == 0:
        # Over the ramified quadratic untwist, all odd multiples reduce to the same 2-torsion.
        return (0,)
    inv = pow(row.c, -1, p)
    # Only the sixth-power class matters. At infinity the numerator is a unit and the denominator vanishes.
    return tuple((pow(q[0]*inv % p, 3, p)+1) % p if q is not None else 1
                 for q in reduction_cycle(row, p))


@cache
def unit_class(p, value):
    return pow(value % p, (p-1)//gcd(6,p-1), p)


def unit_local_compatibility(p, a, b, k):
    if a == 0 or b == 0:
        return True
    e, unit = valuation_unit(k,p)
    if e%6:
        return unit_class(p, -a*pow(b,-1,p)) == 1
    return local_at(p, a, b, -unit)


@cache
def valuation_unit(n, p):
    e = 0
    while n%p == 0:
        n //= p
        e += 1
    return e, n%p


def ramified_conflict(row, k, p):
    if row.c%p or k%p:
        return False
    e, v = valuation_unit(k,p)
    _, u = valuation_unit(row.seed**6+1,p)
    return e%6 != 0 and (e%2 == 0 or pow(u*pow(v,-1,p)%p, (p-1)//2, p) != 1)


def compatibility(row1, row2, k, p):
    left_conflict, right_conflict = (ramified_conflict(row,k,p) for row in (row1,row2))
    return lambda a,b: (not (left_conflict and b) and not (right_conflict and a)
                        and unit_local_compatibility(p,a,b,k))


def common_index_obstruction(row1, row2, k):
    """Independently certify the obstruction modulo 3 across the reductions at 19 and 67."""
    records = []
    for p in (19,67):
        a, b = coefficient_cycle(row1,p), coefficient_cycle(row2,p)
        compatible = compatibility(row1,row2,k,p)
        i_mod_3 = sorted({i%3 for i in range(1,lcm(2,len(a))+1,2)
                         for j in range(1,lcm(2,len(b))+1,2)
                         if compatible(a[i%len(a)],b[j%len(b)])})
        records.append({"prime":p,"periods":[len(a),len(b)],"left_index_mod_3":i_mod_3})
    assert records[0]["left_index_mod_3"] == [0]
    assert records[1]["left_index_mod_3"] == [1,2]
    return records


def odd_profiles(row, p):
    cycle = coefficient_cycle(row, p)
    return cycle[1::2] if len(cycle)%2 == 0 else cycle


def bounded_pairs(row1, row2, k, primes, bound):
    """Count ordered odd indices in the square box via bitset intersections."""
    for p,modulus in ((2,8),(3,9)):
        if k%modulus == 1 and row1.seed%p and row2.seed%p:
            return {"status":"all_indices_excluded","prime":p,"method":"unique_unit"}
    indices = range(1, bound+1, 2)
    size = len(indices)
    all_indices = (1 << size)-1
    constraints = []
    root_rows = []
    for p in primes:
        left, right = coefficient_cycle(row1,p), coefficient_cycle(row2,p)
        a_values, b_values = sorted(set(odd_profiles(row1,p))), sorted(set(odd_profiles(row2,p)))
        compatible = compatibility(row1,row2,k,p)
        allowed = {a:[b for b in b_values if compatible(a,b)] for a in a_values}
        if not any(allowed.values()):
            return {"status": "all_indices_excluded", "prime": p,
                    "method":"ramified_quadratic_class" if row1.c*row2.c%p == 0 else "good_reduction",
                    "periods": [len(left), len(right)], "residues": [a_values,b_values]}
        if all(len(row)==len(b_values) for row in allowed.values()):
            continue
        buckets = {b:bytearray((size+7)//8) for b in b_values}
        for j,n in enumerate(indices):
            buckets[right[n%len(right)]][j//8] |= 1 << (j%8)
        masks = {b:int.from_bytes(v,"little") for b,v in buckets.items()}
        constraints.append((left, {a:sum(masks[b] for b in allowed[a]) for a in a_values}))
        root_rows.append(p)
    count = 0
    first = None
    for n in indices:
        mask = all_indices
        for cycle, choices in constraints:
            mask &= choices[cycle[n%len(cycle)]]
            if not mask:
                break
        count += mask.bit_count()
        if first is None and mask:
            first = [n, 2*((mask & -mask).bit_length()-1)+1]
    return {"status": "finite_window", "survivors": count, "first_survivor": first,
            "used_primes": root_rows}


@cache
def large_prime_certificate(p):
    fac = checked_factorization(p-1)
    children = [large_prime_certificate(q) for q in fac if q >= 2**64]
    for a in range(2,101):
        if pow(a,p-1,p) == 1 and all(gcd(pow(a,(p-1)//q,p)-1,p) == 1 for q in fac):
            return {"prime":p,"witness":a,"p_minus_one_factors":fac,"children":children}
    raise ArithmeticError(f"no primality witness found for {p}")


@cache
def exact_arm_factors(row, n):
    t = exact_ratio(row,n)
    r,s = t.numerator,t.denominator
    linear = r*r+s*s
    quartic = r**4-r*r*s*s+s**4
    square = isqrt(quartic//row.c)
    assert quartic == row.c*square*square
    factors = checked_factorization(linear)
    for p,e in checked_factorization(square).items():
        factors[p] = factors.get(p,0)+2*e
    for p in checked_factorization(row.c):
        factors[p] = factors.get(p,0)+1
    return sorted((r,s)), linear*quartic, factors


def small_exact_window(rows, k, support, bound):
    arms = [(row.seed,n,*exact_arm_factors(row,n)) for row in rows for n in range(1,bound+1,2)]
    large_primes = sorted({p for arm in arms for p in arm[4] if p >= 2**64})
    certificates = [large_prime_certificate(p) for p in large_primes]
    survivors = []
    for left,right in combinations_with_replacement(arms,2):
        a, b = left[3], right[3]
        primes = sorted(set(support)|set(left[4])|set(right[4])|set(primerange(2,421)))
        if all(local_at(p,a,b,-k) for p in primes):
            survivors.append({"seeds": [left[0],right[0]], "indices": [left[1],right[1]],
                              "bases": [left[2],right[2]], "coefficients": [a,b]})
    return {"maximum_odd_index": bound, "pairs": len(arms)*(len(arms)+1)//2,
            "everywhere_local": survivors, "large_prime_certificates": certificates}


def controls():
    for r,s in ((2,1),(117,44),(1,1),(2**127-1,2**61+1)):
        d = Fraction(r**6+s**6)
        t,z = Fraction(r,s),d/s**3
        plus,minus = to_cayley(d,t,z)
        assert recover_ratio(d,plus,minus) == t
        assert recover_ratio(d,plus,(minus[0],-minus[1]) if minus else None) == t
    d = Fraction(164634913)
    s, r = Fraction(44,5), Fraction(117,5)
    plus, minus = to_cayley(d, r/s, d/s**3)
    assert glue_pair(d,d**2,plus,minus) == (s,r)
    assert glue_pair(d,2*d**2,plus,minus) is None
    assert glue_pair(Fraction(2),Fraction(4),*to_cayley(Fraction(2),Fraction(1),Fraction(2))) == (1,1)
    assert exact_ratio(family(2),3) == Fraction(346,607)
    # Check all three unit-position rules and the ramified quadratic class on exact small odd multiples.
    for seed in (2,3,6,7,14,21,42):
        row = family(seed)
        for n in (1,3,5,7,13):
            t = exact_ratio(row,n)
            for p in (2,3,7):
                assert (t.numerator*t.denominator%p == 0) == (seed%p == 0)
            for p in checked_factorization(row.c):
                e, u = valuation_unit(t.numerator**6+t.denominator**6,p)
                _, actual = valuation_unit(seed**6+1,p)
                assert e%2 == 1 and pow(u*pow(actual,-1,p)%p,(p-1)//2,p) == 1
    # The residue at infinity and the direct residue of the compressed exact ratio agree.
    for t in range(2,7):
        row = family(t)
        for p in (5,7,11,19,31):
            if row.c%p:
                cycle = coefficient_cycle(row,p)
                for n in (1,3,5,7,9):
                    ratio = exact_ratio(row,n)
                    r,s = ratio.numerator,ratio.denominator
                    unit = s if s%p else r
                    assert (r**6+s**6)*pow(pow(unit,6,p),-1,p)%p == cycle[n%len(cycle)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bound", type=int, default=65535)
    ap.add_argument("--exact-bound", type=int, default=3)
    ap.add_argument("--seeds", type=int, nargs="+", default=[2,3,4,5,6,7,14,21,42])
    ap.add_argument("--out", type=Path)
    ap.add_argument("--glue", nargs="+", type=Fraction, metavar="Q",
                    help="D LEFT_Y PLUS_X PLUS_Y and, for unequal legs, MINUS_X MINUS_Y")
    args = ap.parse_args()
    if args.glue:
        if len(args.glue) not in (4,6):
            ap.error("--glue requires four or six rational values")
        d, left_y, x, y, *minus = args.glue
        result = glue_pair(d,left_y,(x,y),tuple(minus) if minus else None)
        print(" ".join(map(str,result)) if result else "No pair from this join.")
        return
    if min(args.bound,args.exact_bound) < 1:
        ap.error("bounds must be positive")
    controls()
    if min(args.seeds) < 2:
        ap.error("integer seed ratios must be at least 2")
    rows = [family(t) for t in sorted(set(args.seeds))]
    result = {"families": [{"seed_ratio": row.seed,"c": row.c,
                            "nontorsion": nontorsion_certificate(row),
                            "exact": [exact_certificate(row,n,n<=5) for n in (1,3,5,11,31,63)]}
                           for row in rows],
              "maximum_odd_index": args.bound, "fixed_outer_ratios": []}
    result["independent_529_cross_prime_obstruction"] = common_index_obstruction(
        family(3), family(21), 529**6-210**6)
    for f,a in ((529,210),(965,504)):
        k = f**6-a**6
        support = checked_factorization(k)
        assert all(e%6 for e in support.values())
        primes = set(primerange(5,100)) | set(support)
        windows = []
        for left,right in combinations_with_replacement(rows,2):
            # Large support primes are omitted from the modular window, but included in the exact local check.
            used = sorted(p for p in primes if p <= 6000)
            windows.append({"seeds":[left.seed,right.seed],**bounded_pairs(left,right,k,used,args.bound)})
        result["fixed_outer_ratios"].append(
            {"f":f,"a":a,"K":k,"K_factors":support,"prime_cap":6000,"windows":windows,
             "exact_local": small_exact_window(rows,k,support,args.exact_bound)})
    rendered = json.dumps(result,indent=2,sort_keys=True)+"\n"
    if args.out:
        args.out.write_text(rendered,encoding="utf-8",newline="\n")
    else:
        print(rendered,end="")


if __name__ == "__main__":
    main()
