#!/usr/bin/env python3
"""Conservative full-2-descent and formal-group certificates for two curves."""

import argparse
import json
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path

from search_conic_pencil import add_points
from search_gaussian_multisection import CERTIFIED_INDICES, witness_seed


def require(value, message):
    if not value:
        raise ArithmeticError(message)


def strip(n, p):
    if not n:
        raise ValueError('nonzero value required')
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v,n


def v(p, q):
    q = Q(q)
    return strip(q.numerator,p)[0]-strip(q.denominator,p)[0]


def mod(q,p):
    q = Q(q)
    return q.numerator*pow(q.denominator,-1,p)%p


def prime(p):
    return p>=2 and all(p % d for d in range(2,isqrt(p)+1))


def support(value, primes):
    remaining = abs(value)
    present = []
    for p in primes:
        e,remaining = strip(remaining,p)
        if e:
            present.append(p)
    require(remaining==1,'incomplete root-difference support')
    return present


def signed_products(primes):
    return [sign*prod(p for p,bit in zip(primes,bits) if bit)
            for bits in product((0,1),repeat=len(primes)) for sign in (1,-1)]


def local_class(x,p):
    exponent,unit = strip(x,p)
    char = unit%8 if p==2 else (1 if pow(unit%p,(p-1)//2,p)==1 else -1)
    return exponent%2,char


def local_image(roots,p):
    """Keep every local Kummer triple, possibly including spurious ones."""
    def multiply(a,b):
        return a[0]^b[0], (a[1]*b[1]%8 if p==2 else a[1]*b[1])

    identity = (0,1)
    result = {(identity,)*3}
    if p==2:
        for unit in (1,3,5,7):
            row = tuple((0,(unit-4*r)%8) for r in roots)
            if multiply(multiply(row[0],row[1]),row[2])==identity:
                result.add(row)
    digits = 3 if p==2 else 1
    max_depth = 0

    def descend(residue,depth,modulus):
        nonlocal max_depth
        max_depth = max(max_depth,depth)
        row = [local_class(residue-r,p) if residue!=r and depth>=strip(residue-r,p)[0]+digits else None for r in roots]
        missing = row.count(None)
        if missing>1:
            for j in range(p):
                descend(residue+j*modulus,depth+1,p*modulus)
            return
        partial = identity
        for item in row:
            if item is not None:
                partial = multiply(partial,item)
        if missing:
            row[row.index(None)] = partial
        elif partial!=identity:
            return
        result.add(tuple(row))

    descend(0,0,1)
    return result,max_depth


def descent(a,b,factors,local_primes):
    roots = (0,a,b)
    require(0<a<b and all(prime(p) for p in factors),'bad model or support primes')
    left,middle,right = (signed_products(support(d,factors)) for d in (a*b,a*(b-a),b*(b-a)))
    valid_right = set(right)
    triples = []
    for x,y in product(left,middle):
        z = x*y//gcd(x,y)**2
        if x>0 and z in valid_right:
            triples.append((x,y,z))
    steps = [{'place':'real','retained':len(triples)}]
    for p in local_primes:
        allowed,depth = local_image(roots,p)
        triples = [row for row in triples if tuple(local_class(q,p) for q in row) in allowed]
        steps.append({'place':p,'retained':len(triples),'depth':depth,'local_classes':len(allowed)})
    require(len(triples)==8,'rank-one upper bound failed')
    return triples,steps


def count(a,b,p):
    require(prime(p) and p>2 and a*b*(a-b)%p,'bad prime for torsion bound')
    vals = [x*(x-a)*(x-b)%p for x in range(p)]
    return p+1+sum(0 if z==0 else (1 if pow(z,(p-1)//2,p)==1 else -1) for z in vals)


def twice_and_check(a,b,P):
    x,y = P
    require(y*y==x*(x-a)*(x-b),'sample not on elliptic curve')
    return add_points((-a-b,a*b,0),P,P)


def attachment_curve():
    a,b = 15**4,34**4
    factors = (2,3,5,7,17,19,1381)
    triples,steps = descent(a,b,factors,factors)
    # At nonzero 2-torsion use the product of the other two coordinates.
    torsion = [(Q(1),)*3]
    for e in (0,a,b):
        diffs = [e-r for r in (0,a,b)]
        row = tuple(Q(d or prod(x for x in diffs if x)) for d in diffs)
        torsion.append(row)
    require(all(any(q<0 or isqrt(q.numerator)**2!=q.numerator for q in row) for row in torsion[1:]),
            '2-torsion class should exclude division by two')
    counts = {p:count(a,b,p) for p in (11,31)}
    require(gcd(*counts.values())==8,'unexpected torsion bound')
    Q0 = Q(34000),Q(27132000)
    require(v(5,Q0[0])%2==1 and all(v(5,row[0])%2==0 for row in torsion),'odd free index witness failed')
    x,y = twice_and_check(a,b,Q0)
    require((v(2,-x/y),mod(x,7),mod(y,7))==(2,1,0),'unexpected local witness')
    require(v(7,16*a*a*b*b*(a-b)**2)==4 and v(7,16*(a*a-a*b+b*b))==0,'expected split I4')
    require({(510*j)**2%7 for j in (3,4)}=={2} and mod(a,7)==mod(b,7)==1,'bad reduction chart')
    return {'roots':[0,a,b],'descent':steps,'retained':triples,'good_counts':counts,
            'formal_level_2':v(2,-x/y),'double_mod7':[mod(x,7),mod(y,7)]}


def gaussian_curve():
    curve,P = witness_seed()
    a,b = int(-curve.a),int(-curve.b)
    factors = (2,3,7,17,37,47,151,179,433,2316774883)
    triples,steps = descent(a,b,factors,factors[:-1])
    counts = {p:count(a,b,p) for p in (5,13)}
    require(gcd(*counts.values())==4,'unexpected torsion bound')
    require(v(433,P[0])%2==1 and v(433,a)%2==v(433,b)%2==0,'odd free index witness failed')
    x,y = twice_and_check(a,b,P)
    tau = -x/y
    require(v(2,tau)==6 and v(7,tau)==1,'unexpected formal levels')
    require(v(7,16*a*a*b*b*(a-b)**2)==12 and v(7,16*(a*a-a*b+b*b))==0,'expected multiplicative I12')
    require(a%7==b%7==6 and pow(6,3,7)==6,'expected nonsplit tangent')
    L = 6*curve.h.denominator
    m = Q(isqrt(curve.M.numerator),isqrt(curve.M.denominator))
    require(m*m==curve.M and v(2,L*m)==1 and v(7,L*m)==0,'unexpected coordinate scale')
    require(mod(curve.h/7**3,7)==1 and mod(L*m*tau/7,7)==1,'unexpected normalized formal unit')
    require(all(n%98==0 and n//98%7 in (1,6) for n in CERTIFIED_INDICES),
            'the necessary coefficient condition lost a documented local control')
    return {'roots':[0,a,b],'descent':steps,'retained':triples,'good_counts':counts,
            'formal_level_2':v(2,tau),'formal_level_7':v(7,tau),'rank':1,'free_index_prime_to':[2,7],
            'necessary_at_2':{'w_min_exponent':7,'r_exponent':3,'s_exponent':3},
            'necessary_at_7':{'w_exponent':3,'coefficient_over_49_mod7':[1,6]}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report',type=Path)
    args = parser.parse_args()
    result = {'attachment_curve':attachment_curve(),'other_gaussian_curve':gaussian_curve()}
    if args.report:
        args.report.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    for key,row in result.items():
        print(key,'rank <= 1; class counts:',[x['retained'] for x in row['descent']], 'torsion counts:',row['good_counts'])


if __name__=='__main__':
    main()
