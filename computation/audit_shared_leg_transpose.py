#!/usr/bin/env python3
"""Enumerate shared-leg fibers and audit the two explicit cubic directions."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache, lru_cache, partial
from itertools import product
from math import gcd, prod
from pathlib import Path
from zipfile import ZipFile

from sympy import factorint, integer_nthroot, isprime, primerange

from audit_coupled_cubic_quotient import image, recover
from audit_linked_sixth_product import difference_factors, factors
from audit_moving_sixth_pairs import SMALL_PRIMES, local_at, sixths
from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import add_mod, certify_candidate
from sieve_double_square_mw import combine, multiples, point_mod
from verify_k3_cubic_rank import cubic_image_dimensions


DATA = Path(__file__).with_name('data')
SMALL_FIRST = (2, 3, 7, 19, 31, 43, 67, 79, 13, 37, 61, 73, 97)
MODULUS = 36


def tangent(p, q, u, v):
    a, b = p*u**3, q*v**3
    if a == b:
        return None
    return u*(a+2*b)/(a-b), -v*(2*a+b)/(a-b)


def directions(f, e, h, p, q, k):
    d = p*q*k
    first = image(p,q,k,Fraction(1),Fraction(-1))
    second = image(p,q,k,-Fraction(e,h)**2,Fraction(f,h)**2)
    a, b, c = f*f, e*e, -h*h
    left = a*a*b+b*b*c+c*c*a
    right = a*b*b+b*c*c+c*a*a
    assert left**3-right**3 == d
    shift = (Fraction(4*left*right),Fraction(4*(left**3+right**3)))
    torsion = (Fraction(0),Fraction(4*d))
    assert add_points((0,0,16*d*d),second,shift) == first
    return first, shift, torsion


@cache
def sum_factors(a, b):
    return dict(Counter(factors(a*a+b*b)) + Counter(factors(a**4-a*a*b*b+b**4)))


def complete_local(f, e, h, p, q, k):
    fact = (sum_factors(*sorted((f,h))),sum_factors(*sorted((e,h))),difference_factors(f,e))
    for n, decomposition in zip((p,q,k),fact):
        assert prod(l**j for l,j in decomposition.items()) == n
        assert all(isprime(l) for l in decomposition)
    primes = set().union(*fact,SMALL_PRIMES,(2,3,7))
    return next((l for l in sorted(primes) if not local_at(l,p,q,-k)),None),fact


def multiply(point, n, add):
    result = None
    while n:
        if n & 1:
            result = add(result,point)
        n //= 2
        if n:
            point = add(point,point)
    return result


@lru_cache(maxsize=4096)
def finite_group(prime, constant):
    add = partial(add_mod,a2=0,a4=0,p=prime)
    y_values = defaultdict(list)
    for y in range(prime):
        y_values[y*y%prime].append(y)
    points = [(x,y) for x in range(prime) for y in y_values[(x**3+constant)%prime]]
    exponent = len(points)+1
    for l in factorint(exponent):
        while exponent%l==0 and all(multiply(point,exponent//l,add) is None for point in points):
            exponent //= l
    return add,points,exponent


def allowed_images(p, q, d, prime, points, powers=(6,6)):
    """Projective reduction with two independent requested powers (3 or 6)."""
    assert d%prime != 0
    u_inv = pow(8*p*p*q,-1,prime)
    v_inv = pow(8*p*q*q,-1,prime)
    u_power, v_power = powers
    u_set = sixths(prime) if u_power == 6 else cubes(prime)
    v_set = sixths(prime) if v_power == 6 else cubes(prime)
    good = [point for point in points
            if (4*d+point[1])*u_inv%prime in u_set and (4*d-point[1])*v_inv%prime in v_set]
    # At infinity both cubed roots have a pole and their leading ratio cubed
    # is -Q/P. With only one square condition this ratio need only be a cube.
    if (-q*pow(p,-1,prime))%prime in (u_set if u_power==v_power else cubes(prime)):
        good.append(None)
    return good


@cache
def cubes(prime):
    return frozenset(pow(x,3,prime) for x in range(prime))


def cube_class_pairs(fact):
    support = sorted(set().union(*fact))
    fp, fq, fk = ([row.get(l,0) for l in support] for row in fact)
    beta = [(a+2*b)%3 for a,b in zip(fp,fq)]
    torsion = [-(a+b+c)%3 for a,b,c in zip(fp,fq,fk)]
    return {(i,t) for i,t in product(range(3),repeat=2)
            if all(((i-1)*a+t*b)%3==0 for a,b in zip(beta,torsion))}


def audit_group(p, q, k, generators, class_pairs, primes):
    d = p*q*k
    relations = {2:set(product(range(2),repeat=2)),3:set(product(range(3),repeat=3))}
    witnesses = {2:[],3:[]}
    allowed = {(i,j,t) for i,j in product(range(MODULUS),repeat=2)
               for t in range(3) if (i%3,t) in class_pairs}
    stages = []
    for prime in primes:
        if d%prime == 0:
            continue
        add,points,exponent = finite_group(prime,16*d*d%prime)
        reduced = [point_mod(point,prime) for point in generators]
        negate = lambda point: (point[0],-point[1]%prime)
        for l in (2,3):
            if len(relations[l]) == 1 or exponent%l:
                continue
            tables = [multiples(multiply(point,exponent//l,add),l-1,add,negate)
                      for point in reduced[:l]]
            keep = set()
            for coeffs in relations[l]:
                if combine(tables,coeffs,add) is None:
                    keep.add(coeffs)
            if keep != relations[l]:
                witnesses[l].append([prime,len(keep)])
                relations[l] = keep
        share = gcd(exponent,MODULUS)
        if allowed and share>1:
            scale = exponent//share
            a,b,t = [multiples(multiply(point,scale,add),bound,add,negate)
                     for point,bound in zip(reduced,(share-1,share-1,2))]
            images = {multiply(point,scale,add) for point in allowed_images(p,q,d,prime,points)}
            projected = {(i,j,u) for i,j,u in product(range(share),range(share),range(3))
                         if add(add(a[i],b[j]),t[u]) in images}
            keep = {(i,j,u) for i,j,u in allowed if (i%share,j%share,u) in projected}
            if keep != allowed:
                stages.append([prime,len(keep)])
                allowed = keep
        if not allowed and all(len(rel)==1 for rel in relations.values()):
            break
    return allowed,stages,relations,witnesses


def rank_data(fact, relations):
    counts = Counter()
    for row in fact:
        counts.update(row)
    support = {p:e%3 for p,e in counts.items() if e%3}
    d0 = prod(p**e for p,e in support.items())
    no_two_torsion = not integer_nthroot(16*d0*d0,3)[1]
    lower = 2 if ((no_two_torsion and len(relations[2])==1) or
                  (d0!=1 and len(relations[3])==1)) else None
    dims = cubic_image_dimensions(support) if support and 3 not in support else None
    return d0, lower, sum(dims)-1 if dims else None, dims, no_two_torsion


def transposed_identity(a, b, c, d):
    return (b+a)*(d+c)-(1-a)*(1-c) == a+c+a*d+b*c+b*d-1


def certify_lift(f, e, h, x, y):
    assert transposed_identity(Fraction(e,f)**6,Fraction(h,f)**6,x**6,y**6)
    return certify_candidate((Fraction(f),Fraction(e),f*x,h*x),(e*y,h*y))


def exact_window(p, q, k, generators, class_pairs, primes, bound, certify, joint):
    """Keep both branches for a single square, then open exact coordinates."""
    d = p*q*k
    boxes = {(i,j,t) for i,j in product(range(-bound,bound+1),repeat=2)
             for t in range(3) if (i%3,t) in class_pairs}
    original = len(boxes)
    left, right = set(boxes), set(boxes)
    for prime in primes:
        if not (left or right):
            break
        if d%prime == 0:
            continue
        add,points,exponent = finite_group(prime,16*d*d%prime)
        negate = lambda point: (point[0],-point[1]%prime)
        tables = [multiples(point_mod(point,prime),min(bound,exponent-1),add,negate)
                  for point in generators[:2]]
        torsion = multiples(point_mod(generators[2],prime),2,add,negate)
        a_set = set(allowed_images(p,q,d,prime,points,(6,3)))
        b_set = set(allowed_images(p,q,d,prime,points,(3,6)))
        for coeffs in left|right:
            i,j,t = coeffs
            if bound>=exponent:
                i,j = i%exponent,j%exponent
            value = add(add(tables[0][i],tables[1][j]),torsion[t])
            if value not in a_set:
                left.discard(coeffs)
            if value not in b_set:
                right.discard(coeffs)
    def add_exact(a,b):
        return add_points((0,0,16*d*d),a,b)
    seen = {}
    hits = []
    for i,j,t in sorted(left|right):
        for axis,n in enumerate((i,j,t)):
            if (axis,n) not in seen:
                point = generators[axis]
                seen[axis,n] = multiply(point,abs(n),add_exact)
                if n<0 and seen[axis,n] is not None:
                    x,y = seen[axis,n]
                    seen[axis,n] = (x,-y)
        point = add_exact(add_exact(seen[0,i],seen[1,j]),seen[2,t])
        uv = recover(p,q,k,*point) if point is not None else None
        if uv is None:
            continue
        assert p*uv[0]**3+q*uv[1]**3==k
        x,y = map(square_root,uv)
        if x or y:
            row = {'indices':[i,j,t],'bases':list(map(str,uv)),'squares':[bool(x),bool(y)]}
            if x and y:
                assert joint
                row['counterexample'] = certify(x,y)
            hits.append(row)
    return original,len(left),len(right),len(left|right),hits


def controls():
    # A genuine denominator at a good prime must reduce to infinity and
    # survive the projective image in both one-square and two-square modes.
    p,q,k = 1,7**6-1,1
    u=v=Fraction(1,7)**2
    x,y = image(p,q,k,u,v)
    assert recover(p,q,k,x,y)==(u,v) and x.denominator%7==0
    d = p*q*k
    _,points,_ = finite_group(7,16*d*d%7)
    for powers in ((6,6),(6,3),(3,6)):
        assert None in allowed_images(p,q,d,7,points,powers)
    a,b,c,w = map(Fraction,(2,3,5,7))
    assert transposed_identity(a,b,c,w) and transposed_identity(c,w,a,b)
    assert cubic_image_dimensions({2:1}) == (1,0)
    assert [len(finite_group(p,-27%p)[1])+1 for p in (5,7)] == [6,12]


def source_keys(archive):
    with ZipFile(archive) as z:
        rows = json.loads(z.read('euler6_joint_rethink/shared_leg.json'))['hits']
    return {(row['F'],row['E'],row['h']):row for row in rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--height',type=int,default=320)
    parser.add_argument('--prime-bound',type=int,default=1657)
    parser.add_argument('--index-bound',type=int,default=8)
    parser.add_argument('--attachment',type=Path)
    parser.add_argument('--output',type=Path,default=DATA/'shared_leg_transpose.json')
    args = parser.parse_args()
    assert args.height>=2 and args.prime_bound>=5 and args.index_bound>=1
    controls()
    reference = source_keys(args.attachment) if args.attachment else None
    primes = tuple(map(int,primerange(5,args.prime_bound+1)))
    counts = Counter()
    old_counts = Counter()
    rows = []
    sixth = [i**6 for i in range(args.height+1)]
    for f in range(2,args.height+1):
        F = sixth[f]
        for e in range(1,f):
            E = sixth[e]
            k = F-E
            g = gcd(f,e)
            old_pair = f<=250 and g==1 and gcd(f,42)==1
            for h in range(1,args.height+1):
                if gcd(g,h)>1:
                    continue
                p,q = F+sixth[h],E+sixth[h]
                old = old_pair and h<f and p>2*q
                counts['primitive'] += 1
                if old:
                    old_counts['positive'] += 1
                if any(not local_at(l,p,q,-k) for l in SMALL_FIRST):
                    continue
                counts['small_prime_pass'] += 1
                if old:
                    old_counts['finite_pass'] += 1
                bad,fact = complete_local(f,e,h,p,q,k)
                if bad:
                    continue
                counts['everywhere_local'] += 1
                if old:
                    old_counts['everywhere_local'] += 1
                    if reference is not None:
                        ref = reference.pop((f,e,h))
                        assert [p,q,k]==[ref[name] for name in ('P','Q','K')]
                        assert list(fact)==[{int(l):j for l,j in row.items()} for row in ref['factors']]
                copies = directions(f,e,h,p,q,k)
                classes = cube_class_pairs(fact)
                allowed,stages,relations,witnesses = audit_group(p,q,k,copies,classes,primes)
                d0,lower,upper,dims,no_two_torsion = rank_data(fact,relations)
                closed = (not allowed and lower==upper==2 and no_two_torsion and d0!=1
                          and all(len(rel)==1 for rel in relations.values()))
                tangent_seeds = [uv for u,v in ((Fraction(1),Fraction(-1)),
                                                 (-Fraction(e,h)**2,Fraction(f,h)**2))
                                 if (uv:=tangent(p,q,u,v)) and min(uv)>0]
                assert all(p*u**3+q*v**3==k for u,v in tangent_seeds)
                tangents = [{'bases':list(map(str,uv)),'squares':[bool(square_root(x)) for x in uv]}
                            for uv in tangent_seeds]
                for (u,v), info in zip(tangent_seeds,tangents):
                    if all(info['squares']):
                        info['counterexample'] = certify_lift(f,e,h,square_root(u),square_root(v))
                total,left,right,exact,hits = exact_window(p,q,k,copies,classes,primes,args.index_bound,
                                                            partial(certify_lift,f,e,h),bool(allowed))
                rows.append({'F':f,'E':e,'h':h,'P':p,'Q':q,'K':k,'attachment_box':old,
                             'factors':fact,'cube_free_D':str(d0),'rank_bounds':[lower,upper],
                             'descent_dimensions':dims,'rational_2_torsion':not no_two_torsion,
                             'relations':{l:sorted(rel) for l,rel in relations.items()},
                             'relation_stages':witnesses,'group_stages':stages,
                             'allowed_classes':len(allowed),'whole_curve_excluded':closed,
                             'tangents':tangents,'index_box':[total,left,right,exact],'hits':hits})
        if f%50 == 0:
            print('F',f,'counts',dict(counts),'old',dict(old_counts),flush=True)
    if reference is not None and args.height>=250:
        assert not reference
    metadata = {'height':args.height,'prime_bound':args.prime_bound,'index_bound':args.index_bound,
                'counts':counts,'attachment_counts':old_counts}
    records = ',\n'.join(json.dumps(row,separators=(',',':')) for row in rows)
    args.output.write_text(json.dumps(metadata,indent=2)[:-2]+',\n  "fibers": [\n'+records+'\n  ]\n}\n',
                           encoding='utf-8')
    print('counts',dict(counts),'attachment',dict(old_counts),flush=True)
    for label, subset in [('attachment',[r for r in rows if r['attachment_box']]),
                          ('new',[r for r in rows if not r['attachment_box']])]:
        print(label,len(subset),'cosets open',sum(bool(r['allowed_classes']) for r in subset),
              'whole exclusions',sum(r['whole_curve_excluded'] for r in subset),
              'index counts',[sum(r['index_box'][i] for r in subset) for i in range(4)],
              'hits',sum(len(r['hits']) for r in subset),flush=True)


if __name__ == '__main__':
    main()
