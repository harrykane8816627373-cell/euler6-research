#!/usr/bin/env python3
"""Generate exact partial sixth-power lifts on elliptic curves with full 2-torsion."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm
from pathlib import Path
from time import perf_counter
from typing import NamedTuple

from sympy import integer_nthroot, primerange

from search_conic_pencil import multiples, square_root
from search_seven_specializations import local_tables, passes_small_primes, source_rows
from verify_k3_exact import valuation


ODD_DIFFERENCE_PRIMES = (3, 7, 19, 31, 223)


class Pencil(NamedTuple):
    mu: Fraction
    lam: Fraction
    k: Fraction
    point: tuple[Fraction, Fraction]


class Candidate(NamedTuple):
    seed: tuple[int, int, int, int]
    multiple: int
    coordinates: tuple[int, int, int, int]
    residual: int


def pencil(f, a, r, s):
    mu = Fraction(f*f-a*a, r*r+s*s)
    lam = Fraction(r*r-s*s, 2*f*a)
    k = mu*lam
    x = mu*Fraction((r+s)**2, 2*a*a)-k*k
    t = Fraction(f,a)
    assert k and x > 0 and t*t*x == (x+k*k)*(x+k*k+1)
    return Pencil(mu,lam,k,(x,t*x))


def residual(mu, lam, t_squared):
    delta = t_squared-1
    B = delta/mu
    return t_squared**3-1-B**3/4-3*B*lam*lam*t_squared


def family_obstruction(curve):
    for p in ODD_DIFFERENCE_PRIMES:
        e = valuation(abs(curve.lam.numerator),p) - valuation(curve.lam.denominator,p)
        if e <= 0 or not e % 2:
            continue
        v_mu = valuation(curve.mu.numerator,p) - valuation(curve.mu.denominator,p)
        if v_mu >= 2*e:
            return p
    return None


def verify_local_obstruction():
    inert = [int(p) for p in primerange(5,421) if p % 4 == 3]
    excluded = []
    for p in inert:
        sixths = {pow(x,6,p) for x in range(p)}
        if all((-2-x)%p not in sixths for x in sixths):
            excluded.append(p)
    assert tuple(excluded) == ODD_DIFFERENCE_PRIMES[1:]
    sixths = {pow(x,6,9) for x in range(9)}
    assert all((-2-x)%9 not in sixths for x in sixths)


def reconstruct(curve, point):
    x,y = point
    t = abs(y/x)
    r_plus_s = square_root(2*(x+curve.k**2)/curve.mu)
    if r_plus_s is None:
        raise ArithmeticError("an odd multiple left the seed's square class")
    r_minus_s = 2*curve.lam*t/r_plus_s
    r,s = sorted((abs(r_plus_s+r_minus_s)/2,abs(r_plus_s-r_minus_s)/2))
    if not r or not s:
        return None
    assert r*r+s*s == (t*t-1)/curve.mu
    assert (r*r-s*s)**2 == (2*curve.lam*t)**2
    den = lcm(t.denominator,r.denominator,s.denominator)
    return tuple(int(value*den) for value in (t,1,r,s))


def reduce(value, p):
    return value.numerator*pow(value.denominator,-1,p)%p


def add_mod(P,Q,a2,a4,p):
    if P is None or Q is None:
        return Q if P is None else P
    x,y = P
    z,w = Q
    if x == z:
        if (y+w)%p == 0:
            return None
        slope = (3*x*x+2*a2*x+a4)*pow(2*y,-1,p)%p
    else:
        slope = (w-y)*pow(z-x,-1,p)%p
    X = (slope*slope-a2-x-z)%p
    return X,(slope*(x-X)-y)%p


def modular_indices(curve, indices, tables):
    k2 = curve.k**2
    for p,allowed in tables:
        values = (curve.mu,k2,curve.lam,*curve.point)
        if any(v.denominator%p==0 for v in values):
            continue
        mu,k2mod,lam,x,y = (reduce(v,p) for v in values)
        if mu*k2mod*(k2mod+1)%p == 0:
            continue
        a2,a4 = (2*k2mod+1)%p,k2mod*(k2mod+1)%p
        P = (x,y)
        twice = add_mod(P,P,a2,a4,p)
        surviving = set()
        for index in range(1,max(indices)+1,2):
            if index in indices:
                if P is None or P[0] == 0:
                    surviving.add(index)
                else:
                    T = P[1]**2*pow(P[0],-2,p)%p
                    B = (T-1)*pow(mu,-1,p)%p
                    D = (T**3-1-B**3*pow(4,-1,p)-3*B*lam*lam*T)%p
                    if not D or D in allowed:
                        surviving.add(index)
            P = add_mod(P,twice,a2,a4,p)
        indices = surviving
        if not indices:
            break
    return indices


def seeds(path):
    for f, terms in source_rows(path):
        for triple in sorted(set(combinations(sorted(terms),3))):
            for a,r,s in sorted({triple,(triple[1],triple[0],triple[2]),(triple[2],*triple[:2])}):
                if r != s:
                    yield (f,a,r,s)


def sixth_ratios(terms, bound):
    from_seed = {Fraction(a,b) for a,b in combinations(sorted(set(terms)),2)}
    small = {Fraction(a,b) for b in range(1,bound+1) for a in range(1,b+1)}
    return from_seed | small


def sixth_pair(value, ratio_sums):
    for ratio, total in ratio_sums:
        shared = gcd(value, total)
        denominator, exact_den = integer_nthroot(total // shared, 6)
        if not exact_den:
            continue
        numerator, exact_num = integer_nthroot(value // shared, 6)
        if exact_num:
            scale = Fraction(int(numerator), int(denominator))
            return ratio.numerator * scale, ratio.denominator * scale
    return None


def certify_candidate(coords, pair):
    f,a,r,s = coords
    u,v = pair
    values = (a,r,s,u,v,f)
    den = lcm(*(v.denominator for v in values))
    nums = [int(den*v) for v in values]
    factor = gcd(*nums)
    primitive = tuple(v//factor for v in nums)
    if min(primitive)<=0 or sum(v**6 for v in primitive[:-1])!=primitive[-1]**6:
        raise ArithmeticError("the candidate does not satisfy the original sixth-power identity")
    return primitive


def polynomial_seeds(bound):
    """Test the complete positive polynomial-cube ansatz at bounded height."""
    cubes = [n**3 for n in range(bound+1)]
    sums = defaultdict(list)
    for a in range(1,bound):
        for b in range(a+1,bound):
            value = cubes[a]+cubes[b]
            if value >= cubes[bound]:
                break
            sums[value].append((a,b))

    rows, matches = 0, []
    for z in range(2,bound+1):
        for x in range(1,z):
            difference = cubes[z]-2*cubes[x]
            if difference <= 0:
                break
            for a,b in sums.get(difference,()):
                if gcd(a,b,x,z) != 1:
                    continue
                rows += 1
                value = 2*x*(2*cubes[x]+a*b*(a+b))
                root = isqrt(value)
                if root**2 == value:
                    matches.append((a,b,x,z,root))
    return rows,matches


def signed_polynomial_seeds(bound):
    """Find polynomial cubic sections allowing a mixed-sign seed point."""
    cubes = {n:n**3 for n in range(-bound,bound+1)}
    targets = defaultdict(list)
    for x in range(1,bound+1):
        for z in range(1,bound+1):
            targets[cubes[z]-2*cubes[x]].append((x,z))
    rows, matches = 0, []
    for i,j in combinations((n for n in cubes if n),2):
        if i+j == 0:
            continue
        for x,z in targets.get(cubes[i]+cubes[j],()):
            if gcd(i,j,x,z) != 1:
                continue
            rows += 1
            value = 2*x*(2*cubes[x]+i*j*(i+j))
            if value <= 0:
                continue
            root = isqrt(value)
            if root**2 == value:
                matches.append((i,j,x,z,root))
    return rows,matches


def residual_candidates(path, count, counts):
    local = list(local_tables())
    modular = [(p,allowed) for p,modulus,allowed in local
               if p==modulus and len(allowed)<p-1 and p>=11]
    inert = [int(p) for p in primerange(5,3000) if p%4==3]
    indices = set(range(3,2*count+2,2))
    seen = set()
    for row in seeds(path):
        curve = pencil(*row)
        if curve.mu == curve.lam**2:
            continue
        counts["seeds"] += 1
        if family_obstruction(curve):
            counts["whole pencil rejected"] += 1
            continue
        counts["provisional indices"] += len(indices)
        survive = modular_indices(curve,indices,modular)
        counts["modular indices"] += len(survive)
        if not survive:
            continue
        k2 = curve.k**2
        for i,P in multiples((2*k2+1,k2*(k2+1),0),curve.point,max(survive)):
            if i not in survive or P[0] == 0:
                continue
            coords = reconstruct(curve,P)
            if coords is None or coords in seen:
                continue
            seen.add(coords)
            counts["distinct partial lifts"] += 1
            f,a,r,s = coords
            D = f**6-a**6-r**6-s**6
            assert Fraction(D,a**6) == residual(curve.mu,curve.lam,(P[1]/P[0])**2)
            if D <= 0:
                continue
            counts["positive residuals"] += 1
            if not passes_small_primes(D,local):
                continue
            counts["small local survivors"] += 1
            if any(D%p==0 and valuation(D,p)%6 for p in inert):
                continue
            counts["inert valuation survivors"] += 1
            yield Candidate(row, i, coords, D)


def run(path, count, ratio_bound):
    start = perf_counter()
    ratios = sixth_ratios((),ratio_bound)
    for _,terms in source_rows(path):
        ratios.update(sixth_ratios(terms,ratio_bound))
    ratio_sums = [(w, w.numerator**6 + w.denominator**6) for w in sorted(ratios)]
    counts = Counter()
    for candidate in residual_candidates(path, count, counts):
        result = sixth_pair(candidate.residual, ratio_sums)
        if result is not None:
            print("Verified primitive counterexample:",certify_candidate(candidate.coordinates,result))
            return counts
    print(f"{len(ratios)} right-hand ratios; seconds={perf_counter()-start:.3f}")
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--multiples",type=int,default=3,help="number of odd multiples after the seed")
    parser.add_argument("--ratio-bound",type=int,default=12)
    parser.add_argument("--polynomial-bound",type=int,default=700)
    parser.add_argument("--signed-polynomial-bound",type=int,default=0)
    parser.add_argument("--seeds",type=Path,default=Path(__file__).with_name("data")/"seven_term_seeds.csv")
    args = parser.parse_args()
    if min(args.multiples,args.ratio_bound,args.polynomial_bound)<1:
        parser.error("positive bounds required")
    if args.signed_polynomial_bound<0:
        parser.error("signed polynomial bound must be nonnegative")
    verify_local_obstruction()
    print(dict(run(args.seeds,args.multiples,args.ratio_bound)))
    print("Polynomial cube seeds:",polynomial_seeds(args.polynomial_bound))
    if args.signed_polynomial_bound:
        print("Signed polynomial cube seeds:",signed_polynomial_seeds(args.signed_polynomial_bound))
