#!/usr/bin/env python3
"""Transfer explicit directions across shared-leg fibers of the same cubic twist."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path

from sympy import integer_nthroot, primerange

from audit_shared_leg_transpose import DATA, allowed_images, directions, finite_group, multiply
from search_conic_pencil import add_points
from sieve_double_square_mw import combine, multiples, point_mod


def relation_sieve(d, points, prime_power, primes):
    relations = set(product(range(prime_power),repeat=len(points)))
    stages = []
    for p in primes:
        if d%p==0:
            continue
        add,_,exponent = finite_group(p,16*d*d%p)
        if exponent%prime_power:
            continue
        tables = [multiples(multiply(point_mod(point,p),exponent//prime_power,add),prime_power-1,
                            add,lambda x:(x[0],-x[1]%p)) for point in points]
        keep = {v for v in relations if combine(tables,v,add) is None}
        if keep!=relations:
            stages.append([p,len(keep)])
            relations = keep
        if len(relations)==1:
            break
    return relations,stages


def projected_sieve(row, points, beta, modulus, primes):
    p,q,k = (row[s] for s in ('P','Q','K'))
    d = p*q*k
    dimensions = len(beta[0])
    target = beta[0]
    allowed = {v for v in product(range(3),repeat=len(points))
               if tuple(sum(c*b[j] for c,b in zip(v,beta))%3 for j in range(dimensions))==target}
    lifts = range(0,modulus,3)
    choices = {tuple(z+q for z,q in zip(v[:-1],adjustment))+(v[-1],)
               for v in allowed for adjustment in product(lifts,repeat=len(points)-1)}
    initial = len(choices)
    stages = []
    for prime in primes:
        if d%prime==0 or not choices:
            continue
        add,reduced,exponent = finite_group(prime,16*d*d%prime)
        share = gcd(exponent,modulus)
        if share==1:
            continue
        scale = exponent//share
        images = {multiply(point,scale,add) for point in allowed_images(p,q,d,prime,reduced)}
        tables = [multiples(multiply(point_mod(point,prime),scale,add),bound,
                            add,lambda x:(x[0],-x[1]%prime))
                  for point,bound in zip(points,[share-1]*(len(points)-1)+[2])]
        reads = {tuple(i%share for i in v[:-1])+(v[-1],) for v in choices}
        good = {v for v in reads if combine(tables,v,add) in images}
        kept = {v for v in choices if tuple(i%share for i in v[:-1])+(v[-1],) in good}
        if kept!=choices:
            stages.append([prime,len(kept)])
            choices = kept
    return initial,stages,sorted(choices)


def generators(row):
    inputs = [row[s] for s in ('F','E','h','P','Q','K')]
    d = inputs[3]*inputs[4]*inputs[5]
    d0 = int(row['cube_free_D'])
    assert d%d0==0
    scale,exact = integer_nthroot(d//d0,3)
    assert exact and scale**3*d0==d
    return tuple((x/scale**2,y/scale**3) for x,y in directions(*inputs)),scale


def target_class(row, support):
    p,q,_ = row['factors']
    all_primes = p.keys()|q.keys()
    assert all((p.get(l,0)+2*q.get(l,0))%3==0 for l in all_primes-set(support))
    return tuple((p.get(l,0)+2*q.get(l,0))%3 for l in support)


def exact_transfers(d0, own, foreign):
    def add(a,b):
        return add_points((0,0,16*d0*d0),a,b)
    tables = [multiples(point,bound,add,lambda x:(x[0],-x[1]))
              for point,bound in zip(own,(3,3,1))]
    images = {combine(tables,v,add):v for v in product(range(-3,4),range(-3,4),range(-1,2))}
    return [images.get(point) for point in foreign]


def audit_twists(rows, primes):
    by_twist = defaultdict(list)
    for row in rows:
        by_twist[int(row['cube_free_D'])].append(row)
    result = []
    for d0,same in sorted(by_twist.items()):
        if len(same)==1:
            continue
        assert len(same)==2
        support = sorted({l for row in same for fact in row['factors'] for l in fact if d0%int(l)==0},key=int)
        torsion = tuple((-1 if d0%int(l)**2 else -2)%3 for l in support)
        t0 = (Fraction(0),Fraction(4*d0))
        normalized = [generators(row) for row in same]
        combined = [point for (a,b,_),_ in normalized for point in (a,b)]
        rel2, stages2 = relation_sieve(d0,combined,2,primes)
        rel3, stages3 = relation_sieve(d0,combined+[t0],3,primes)
        entry = {'D0':str(d0),'pairs':[[r[k] for k in ('F','E','h')] for r in same],
                 'relations_2':sorted(rel2),'relations_3':sorted(rel3),
                 'relation_stages_2':stages2,'relation_stages_3':stages3,'joint':[]}
        for row,other,((a,b,_),scale),((c,d,_),_) in zip(same,reversed(same),normalized,reversed(normalized)):
            points = [(x*scale**2,y*scale**3) for x,y in (a,b,c,d,t0)]
            own,foreign = (target_class(r,support) for r in (row,other))
            zero = (0,)*len(support)
            sieve = projected_sieve(row,points,(own,zero,foreign,zero,torsion),6,primes)
            if sieve[2]:
                sieve_36 = projected_sieve(row,points,(own,zero,foreign,zero,torsion),36,primes)
            else:
                sieve_36 = None
            entry['joint'].append({'mod6':sieve,'mod36':sieve_36,
                                   'foreign_point_combinations':exact_transfers(d0,(a,b,t0),(c,d))})
        result.append(entry)
        print(entry['pairs'],'relation counts',len(rel2),len(rel3),
              'lift residues',[(len(r['mod6'][2]),len(r['mod36'][2]) if r['mod36'] else 0) for r in entry['joint']],
              flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=DATA/'shared_leg_transpose.json')
    parser.add_argument('--prime-bound',type=int,default=1657)
    parser.add_argument('--output',type=Path,default=DATA/'shared_leg_transfers.json')
    args = parser.parse_args()
    source = json.loads(args.input.read_text(encoding='utf-8'))
    result = audit_twists(source['fibers'],tuple(map(int,primerange(5,args.prime_bound+1))))
    args.output.write_text(json.dumps({'prime_bound':args.prime_bound,'collisions':result},indent=2)+'\n',encoding='utf-8')


if __name__ == '__main__':
    main()
