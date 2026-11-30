#!/usr/bin/env python3
"""Full Eisenstein and six-linear-factor descent for the last linked fibres."""

import argparse
import json
from functools import cache
from fractions import Fraction
from itertools import product
from math import gcd, prod
from time import perf_counter

from sympy import expand, symbols

from audit_elliptic_residuals import pari
from search_gaussian_linked_norm import model
from verify_eisenstein_lifts import UNITS, conjugate, multiply, norm, power, reduce_pair, split_factor
from verify_gaussian_mordell_anchor import beta_support


LINEAR_FORMS = ((1,0),(0,1),(1,-1),(1,1),(2,-1),(1,-2))
EVEN_PAIRS = ((1,4),(0,5),(2,3))
EVEN_CHARTS = tuple(pair for u,v in EVEN_PAIRS for pair in ((u,v),(v,u)))
RAMIFIED = (1,-1)


@cache
def primitive_residues(p, modulus):
    powers = {power(pair,6,modulus) for pair in product(range(modulus),repeat=2)
              if pair[0]%p or pair[1]%p}
    return powers,{x*x%modulus for x in range(modulus)},{pow(x,6,modulus) for x in range(modulus)}


def seed_passes(N, seed, p, modulus):
    powers,squares,sixths = primitive_residues(p,modulus)
    right = {N*x%modulus for x in sixths}
    M = norm(seed)
    for power6 in powers:
        a,c0 = reduce_pair(multiply(seed,power6),modulus)
        if (a%p or c0%p) and a in squares and M*(a+c0)%modulus in right:
            return True
    return False


def eisenstein_seeds(N, factors):
    assert abs(N)==prod(p**e for p,e in factors.items()) and gcd(N,6)==1
    assert all(0<e<3 for e in factors.values())
    branches = []
    for p,e in sorted(factors.items()):
        if p%3==1:
            pi,_ = split_factor(p)
            branches.append(((1,0),power(pi,e),power(conjugate(pi),e)))
    seeds = []
    for picks in product(*branches):
        for initial in ((1,0),RAMIFIED):
            seed = initial
            for pick in picks:
                seed = multiply(seed,pick)
            seeds.extend(multiply(unit,seed) for unit in UNITS)
    assert len(set(seeds))==len(seeds)
    counts = [len(seeds)]
    for p,modulus in ((2,32),(3,81),(5,5)):
        seeds = [seed for seed in seeds if seed_passes(N,seed,p,modulus)]
        counts.append(len(seeds))
    return counts,seeds


def sign_cases(N):
    # Representatives of the six intervals of P/Q, with Q>0.
    for slope in (-2,Fraction(-1,2),Fraction(1,4),Fraction(3,4),Fraction(3,2),3):
        signs = tuple(1 if a*slope+b>0 else -1 for a,b in LINEAR_FORMS)
        if prod(signs)*N>0:
            yield signs


def supports_at(p, vanished):
    a,b = LINEAR_FORMS[vanished]
    row = tuple((j,(-u*b+v*a)%p) for j,(u,v) in enumerate(LINEAR_FORMS) if j!=vanished)
    assert all(value for _,value in row)
    return row


def passes_support(delta, p, row):
    exponent = (p-1)//gcd(p-1,6)
    values = {pow(value*pow(delta[j],-1,p)%p,exponent,p) for j,value in row}
    return len(values)==1


def cube_chart_table():
    # Encode six cubic characters of (Z/9)^* as the digits in a base-three integer.
    places = tuple(3**j for j in range(6))
    transition = []
    charts = []
    for number in range(3**6):
        digits = [number//place%3 for place in places]
        row = [[number+((j+add)%3-j)*place for add in range(3)]
               for j,place in zip(digits,places)]
        transition.append(row)
        allowed = []
        for first,second in EVEN_CHARTS:
            edited = digits.copy()
            edited[first] = (edited[first]+1)%3
            edited[second] = (edited[second]+2)%3
            if edited[0]==edited[2]==edited[3]==edited[5] and edited[4]==(edited[0]+1)%3:
                allowed.append((first,second))
        charts.append(allowed)
    return transition,charts


def linear_allocations(N, factors, *, fast=True):
    primes = sorted(factors)
    powers = [p**factors[p] for p in primes]
    log9 = {pow(2,i,9):i%3 for i in range(6)}
    weights = [log9[p%9] for p in powers]
    transition,chart_table = cube_chart_table()
    support = [[supports_at(p,i) for i in range(6)] for p in primes]
    signs = list(sign_cases(N))
    base = [1,27,1,1,1,1]
    assignments = [0]*len(primes)
    mod9 = support_count = 0
    survivors = set()

    def visit(depth, code):
        nonlocal mod9,support_count
        if depth<len(primes):
            prime_power = powers[depth]
            for j in range(6):
                base[j] *= prime_power
                assignments[depth] = j
                visit(depth+1,transition[code][j][weights[depth]])
                base[j] //= prime_power
            return

        for first,second in chart_table[code] if fast else EVEN_CHARTS:
            positive = base.copy()
            positive[first] *= 2
            positive[second] *= 32
            for row in signs:
                delta = tuple(a*b for a,b in zip(positive,row))
                if any((delta[j]-delta[0])%9 for j in (2,3,5)) or (delta[4]-2*delta[0])%9:
                    continue
                mod9 += 1
                if all(passes_support(delta,p,support[i][assignments[i]]) for i,p in enumerate(primes)):
                    support_count += 1
                    survivors.add(delta)

    visit(0,0)
    assert support_count==len(survivors)
    return (6**len(primes)*len(signs)*len(EVEN_CHARTS),mod9,support_count),survivors


def certify_progression(gp):
    script = """default(factor_proven,1);
E=ellinit([0,0,0,0,-1728]); r=ellrank(E,0); t=elltors(E);
print([r[1],r[2],t[1],t[3]]); quit(0);
"""
    assert json.loads(pari(gp,script))==[0,0,2,[[12,0]]]


def positive_controls():
    P,Q = symbols("P Q")
    forms = [a*P+b*Q for a,b in LINEAR_FORMS]
    assert expand(sum(multiply(RAMIFIED,power((P,Q),6)))-9*prod(forms))==0

    # W=2, X=3 on W^6-X^3=37 different from the ramified seed.
    assert 2**6-3**3==37 and (4,-3) in eisenstein_seeds(37,{37:1})[1]
    # A genuine six-linear identity, testing the class compiler independently.
    P,Q = 59,27
    factors = {5:1,7:1,13:1,43:1,59:1}
    N = prod(factors)
    expected = tuple(a*P+b*Q for a,b in LINEAR_FORMS)
    assert prod(expected)==27*N*2**6
    assert expected in linear_allocations(N,factors)[1]

    # Check the moving quadratic coefficient without using any old fixed-ratio identity.
    i,j,lam = symbols("i j lam")
    d = i**6+j**6
    k = 3*lam**2*d
    R,S = i**3+j**3,i**3-j**3
    residue = (27*lam**6-2)*d**2-24*(i*j)**6
    assert expand(k**3-R**6-S**6-d*residue)==0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--direct", action="store_true",help="enumerate without the mod-9 cubic-character prefilter")
    args = parser.parse_args()
    start = perf_counter()
    positive_controls()
    certify_progression(args.gp)
    for i,j in ((7,2),(10,9)):
        k,C,G = model(i,j)
        N = C*G
        _,_,factors = beta_support(args.gp,i,j,k,C,G)
        seed_counts,seeds = eisenstein_seeds(N,factors)
        assert seeds==[RAMIFIED]
        counts,classes = linear_allocations(N,factors,fast=not args.direct)
        if i==7 and not args.direct:
            assert (counts,classes)==linear_allocations(N,factors,fast=False)
        sign = 1 if N>0 else -1
        assert classes=={(sign,864*abs(N),sign,sign,2*sign,sign)}
        print(f"{i}:{j}: seeds {seed_counts}; linear allocations {counts}; surviving {sorted(classes)}")
        print("  Three distinct rational cubes in arithmetic progression: impossible by rank zero.")
    print(f"seconds={perf_counter()-start:.3f}")


if __name__ == "__main__":
    main()
