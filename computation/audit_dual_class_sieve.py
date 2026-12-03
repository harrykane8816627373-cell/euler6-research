#!/usr/bin/env python3
"""Sieve a global Eisenstein descent space using the same local lift class."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache, lru_cache, partial
from itertools import product
from math import gcd, prod
from pathlib import Path

from sympy import integer_nthroot, primerange

from audit_crossed_pair_directions import construction
from audit_linked_sixth_product import factors
from audit_shared_leg_transpose import DATA, allowed_images, directions
from search_elliptic_quadruples import add_mod
from search_extra_cubic_classes import kernel
from sieve_double_square_mw import point_mod
from verify_eisenstein_lifts import evaluate, split_factor
from verify_k3_cubic_rank import cubic_rows, inert_cube_log, prime_ratio_mod, rational_cube_log


def dual_image(point, d, p):
    if point is None or not point[0]:
        return None
    x,y = point
    b = -432*d*d
    return ((x**3+4*b)*pow(9*x*x,-1,p)%p,
            y*(x**3-8*b)*pow(27*x**3,-1,p)%p)


@cache
def residue_character(p):
    if p%3==1:
        _,omega = split_factor(p)
        return lambda z: rational_cube_log(evaluate(z,omega,p),p,omega)
    return lambda z: inert_cube_log(z,p)


def local_character(point, d, p, character):
    if point is None:
        return 0
    x,y = point
    if p%3==1:
        _,omega = split_factor(p)
        c = 12*d*(1+2*omega)%p
        value = (y-c)%p
        return character((value,0)) if value else -character(((y+c)%p,0))%3
    assert x or y
    return character((y-12*d,-24*d))


def reduction_row(p, split, character):
    return [character((0,1))]+[character(prime_ratio_mod(pi,l,p)) for l,pi in split.items()]


def primitive_sextic(qs, scale):
    common = gcd(*qs)
    scalings = [prod(p**(e//6) for p,e in factors(n//common).items()) for n in qs]
    divisor = common*prod(scalings)**2
    assert scale%divisor==0
    return tuple(n//(common*t**6) for n,t in zip(qs,scalings)),scale//divisor


@lru_cache(maxsize=1024)
def reduced_points(prime, constant):
    squares = defaultdict(list)
    for y in range(prime):
        squares[y*y%prime].append(y)
    return [(x,y) for x in range(prime) for y in squares[(x**3+constant)%prime]]


def good_places(qs, anchor, d0, scale, split, primes, candidates):
    p,q,k = qs
    d = p*q*k
    stages = []
    for l in primes:
        if d%l==0 or not candidates:
            continue
        character = residue_character(l)
        row = reduction_row(l,split,character)
        add = partial(add_mod,a2=0,a4=0,p=l)
        plus = reduced_points(l,16*d0*d0%l)
        minus = reduced_points(l,-432*d0*d0%l)
        a = point_mod(anchor,l)
        aims = allowed_images(p,q,d,l,[(x*scale**2%l,y*scale**3%l) for x,y in plus])
        inv2,inv3 = pow(scale**2,-1,l),pow(scale**3,-1,l)
        normalized = {None if t is None else (t[0]*inv2%l,t[1]*inv3%l) for t in aims}
        values = set()
        for s in [None]+minus:
            if add(a,dual_image(s,d0,l)) in normalized:
                values.add(local_character(s,d0,l,character))
                if len(values)==3:
                    break
        keep = {v for v in candidates if sum(a*b for a,b in zip(v,row))%3 in values}
        if keep!=candidates:
            stages.append({'prime':l,'readout':row,'allowed':sorted(values),'remaining':len(keep)})
            candidates = keep
    return candidates,stages


def fiber_data(row):
    if 'input' in row:
        t = row['input']
        anchor,shift,_ = construction(t)[-1]
        key = {k:t[k] for k in ('F','E','arm1','arm2')}
    else:
        t = row
        p,q,k = (t[n] for n in ('P','Q','K'))
        anchor,shift,_ = directions(t['F'],t['E'],t['h'],p,q,k)
        key = {k:t[k] for k in ('F','E','h')}
    qs = tuple(int(t[n]) for n in ('P','Q','K'))
    fs = Counter()
    for n in qs:
        fs.update(factors(n))
    fs = {p:e%3 for p,e in sorted(fs.items()) if e%3}
    d0 = prod(p**e for p,e in fs.items())
    d = prod(qs)
    scale,exact = integer_nthroot(d//d0,3)
    assert exact and d0*scale**3==d
    normalized = lambda pt: (pt[0]/scale**2,pt[1]/scale**3)
    return key,qs,fs,d0,scale,normalized(anchor),normalized(shift)


def audit(row, primes):
    key,qs,fs,d0,scale,anchor,shift = fiber_data(row)
    if not fs or 3 in fs:
        return {'fiber':key,'status':'unsupported cubic descent'}
    _,matrix,_,columns = cubic_rows(fs)
    candidates = set(kernel(matrix,columns))
    assert len(candidates)==3**row['descent_dimensions'][1]
    split = {p:split_factor(p)[0] for p in fs if p%3==1}
    reduced,reduced_scale = primitive_sextic(qs,scale)
    assert prod(reduced)==d0*reduced_scale**3
    remaining,stages = good_places(reduced,anchor,d0,reduced_scale,split,primes,candidates)
    return {'fiber':key,'D0':str(d0),'basis_split_primes':list(split),'initial':len(candidates),
            'sextic_coefficients':reduced,'stages':stages,'remaining':sorted(remaining)}


def controls():
    # True joint lift with denominator at the good prime 7. Its own anchor
    # has zero dual class, so that class must survive including infinity.
    p,q,k = 1,7**6-1,1
    x = Fraction(1,7)**2
    d = p*q*k
    anchor = (-4*p*q*x*x,4*p*q*(p*x**3-q*x**3))
    assert anchor[1]**2==anchor[0]**3+16*d*d
    vectors,_ = good_places((p,q,k),anchor,d,1,{},(5,7,11,13,17,19),{(0,)})
    assert vectors=={(0,)}
    for l in (5,7,11,13):
        add = partial(add_mod,a2=0,a4=0,p=l)
        points = [None]+reduced_points(l,-432%l)
        character = residue_character(l)
        for a,b in product(points,repeat=2):
            assert local_character(add(a,b),1,l,character)==(
                local_character(a,1,l,character)+local_character(b,1,l,character))%3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prime-bound',type=int,default=997)
    parser.add_argument('--output',type=Path,default=DATA/'dual_class_sieve.json')
    args = parser.parse_args()
    controls()
    primes = tuple(map(int,primerange(5,args.prime_bound+1)))
    results = {}
    for name,label in (('shared_leg_transpose','fibers'),('crossed_pair_directions','rows')):
        data = json.loads((DATA/(name+'.json')).read_text(encoding='utf-8'))[label]
        group = []
        for row in data:
            reading = audit(row,primes)
            group.append(reading)
        results[name] = group
        counts = Counter((r['initial'],len(r['remaining'])) for r in group if 'remaining' in r)
        print(name,'counts',dict(sorted(counts.items())),flush=True)
        print('new closures',sum(r.get('remaining')==[] and not s['whole_curve_excluded']
                                 for r,s in zip(group,data)),flush=True)
    records = ',\n'.join('  '+json.dumps(name)+': [\n'+',\n'.join(json.dumps(r,separators=(',',':')) for r in rows)+'\n  ]'
                         for name,rows in results.items())
    args.output.write_text('{\n  "prime_bound": '+str(args.prime_bound)+',\n'+records+'\n}\n',encoding='utf-8')


if __name__ == '__main__':
    main()
