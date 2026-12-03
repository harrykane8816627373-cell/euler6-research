#!/usr/bin/env python3
"""Test the dual Kummer class on primitive 2-adic and 3-adic sextic charts."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, lcm
from pathlib import Path

from sympy import primerange

from audit_crossed_pair_directions import construction
from audit_dual_class_sieve import fiber_data, local_character, reduction_row, residue_character
from audit_linked_sixth_product import factors
from audit_shared_leg_transpose import DATA
from search_extra_cubic_classes import kernel
from sieve_double_square_mw import point_mod
from verify_eisenstein_lifts import conjugate, evaluate, multiply, norm, power, reduce_pair, split_factor
from verify_k3_cubic_rank import cubic_rows, prime_ratio_mod


def anchor_bases(row):
    if 'input' not in row:
        return Fraction(1),Fraction(-1)
    arms,scale,_ = construction(row['input'])
    _,b,c,_ = arms
    return (scale*c)**2,-(scale*b)**2


def line_weights(qs, anchor):
    p,q,k = qs
    u,v = anchor
    A,B = p*u**3,q*v**3
    assert A+B==k
    a = (A/u,B/v,-Fraction(k))
    b = (1/u,1/v,Fraction(1))
    rows = (tuple(int(x*lcm(*(v.denominator for v in row))) for x in row) for row in (a,b))
    return tuple(tuple(x//gcd(*row) for x in row) for row in rows)


def line_operand(weights, coords):
    x,y,z = coords
    (a,b,c),(d,e,f) = weights
    # omega^2=-1-omega.
    first = (c*z-a*x,b*y-a*x)
    second = (f*z-d*x,e*y-d*x)
    return multiply(conjugate(first),second)


def line_value(weights, coords):
    return line_operand(weights,tuple(t*t for t in coords))


def second_anchor(row):
    if 'input' in row:
        (a,b,c,d),scale,_ = construction(row['input'])
        u,v,w = (a*c)**2,(b*d)**2,(a*d)**2+(b*c)**2
        left,right = scale**2*(u*u-v*w),scale**2*(v*v-u*w)
        return (-(scale*d)**2,(scale*a)**2),left,right,1
    f,e,h = (row[key] for key in ('F','E','h'))
    A,B,C = f*f,e*e,-h*h
    left = A*A*B+B*B*C+C*C*A
    right = A*B*B+B*C*C+C*A*A
    return (-Fraction(e,h)**2,Fraction(f,h)**2),left,right,-1


def dual_anchor(row, qs, d0, scale, shift):
    (u,v),left,right,sign = second_anchor(row)
    p,q,k = qs
    d = p*q*k
    assert p*u**3+q*v**3==k and left**3-right**3==d
    x,y = Fraction(12*d,left-right)/scale**2,sign*Fraction(36*d*(left+right),left-right)/scale**3
    c = -432*d0*d0
    assert y*y==x**3+c
    z,w = (x**3+4*c)/(9*x*x),y*(x**3-8*c)/(27*x**3)
    assert (z,w)==(shift[0],sign*shift[1])
    return (u,v),(x,y)


def orientation(known_anchor, weights, qs, d0):
    (u,v),(x,y) = known_anchor
    p,q,k = qs
    d = p*q*k
    a,b = line_operand(weights,(u,v,Fraction(1)))
    s = lcm(a.denominator,b.denominator)
    value = int(s*a),int(s*b)
    for l in map(int,primerange(5,200)):
        if d%l==0 or norm(value)%l==0:
            continue
        character = residue_character(l)
        alpha = local_character(point_mod((x,y),l),d0,l,character)
        gamma = (character(value)-character(conjugate(value)))%3
        assert bool(alpha)==bool(gamma)
        if alpha:
            return (1 if alpha==gamma else -1),[l,alpha,gamma]
    return None,None


def anchor_class(point, d0, fs):
    _,matrix,_,columns = cubic_rows(fs)
    candidates = set(kernel(matrix,columns))
    split = {p:split_factor(p)[0] for p in fs if p%3==1}
    stages = []
    for p in map(int,primerange(5,200)):
        if d0%p==0:
            continue
        character = residue_character(p)
        row = reduction_row(p,split,character)
        value = local_character(point_mod(point,p),d0,p,character)
        keep = {v for v in candidates if sum(a*b for a,b in zip(v,row))%3==value}
        assert keep
        if keep!=candidates:
            stages.append((p,value,len(keep)))
        candidates = keep
        if len(candidates)==1:
            return candidates.pop(),stages
    return None,stages


def primitive_charts(qs, p, m):
    powers = [pow(t,6,m) for t in range(m)]
    coeffs = (*qs[:2],-qs[2])
    for i in range(3):
        j,k = sorted((j for j in range(3) if j!=i),key=lambda j:gcd(coeffs[j],m),reverse=True)
        lookup = defaultdict(list)
        for b in range(0,m,p if k<i else 1):
            lookup[coeffs[k]*powers[b]%m].append(b)
        coords = [0,0,0]
        coords[i] = 1
        for a in range(0,m,p if j<i else 1):
            coords[j] = a
            for b in lookup.get((-coeffs[i]-coeffs[j]*powers[a])%m,()):
                coords[k] = b
                yield tuple(coords)


def valuation(n,p):
    result = 0
    while n%p==0:
        n //= p
        result += 1
    return result


def unit_part(value, p, n, precision):
    N = norm(value)
    if not N:
        return None
    depth = valuation(N,p)
    if p%3==2:
        assert depth%2==0
        e = depth//2
        return tuple(x//p**e for x in value) if n-e>=precision else None
    if 2*n-depth<2*precision:
        return None
    a,b = value
    # lambda=1-omega is the ramified uniformizer and lambda^2=-3*omega.
    for _ in range(depth):
        assert (2*a-b)%3==0 and (a+b)%3==0
        a,b = (2*a-b)//3,(a+b)//3
    # Return numerator and denominator divided by the SAME uniformizer.
    return a,b


@cache
def cubic_units(p, precision):
    m = p**precision
    return {power((x,y),3,m) for x,y in product(range(m),repeat=2) if norm((x,y))%p}


def inverse(unit, m):
    return tuple(x*pow(norm(unit),-1,m)%m for x in conjugate(unit))


def class_unit(vector, split, m):
    element = power((0,1),vector[0],m)
    for p,e in zip(split,vector[1:]):
        if e:
            pi,_ = split_factor(p)
            ratio = multiply(pi,inverse(conjugate(pi),m))
            element = reduce_pair(multiply(element,power(ratio,e,m)),m)
    return element


def rationals_to_primitive(qs):
    common = gcd(*qs)
    return tuple(n//common for n in qs)


def split_root(p, n):
    _,root = split_factor(p)
    m = p
    for _ in range(1,n):
        root -= m*((root*root+root+1)//m)*pow(2*root+1,-1,p)
        m *= p
        root %= m
    assert (root*root+root+1)%m==0
    return root


def split_local_filter(qs, weights, split, states, p, n):
    m = p**n
    root = split_root(p,n)
    character = residue_character(p)
    unit_row = [character((0,1))]
    for l in split:
        pi,_ = split_factor(l)
        unit = (pow(evaluate(conjugate(pi),root,p),-2,p),0) if l==p else prime_ratio_mod(pi,l,p)
        unit_row.append(character(unit))
    count,unresolved = 0,0
    observed = set()
    for coords in primitive_charts(rationals_to_primitive(qs),p,m):
        count += 1
        value = line_value(weights,coords)
        a,b = evaluate(value,root,m),evaluate(conjugate(value),root,m)
        if not a or not b:
            unresolved += 1
            continue
        va,vb = valuation(a,p),valuation(b,p)
        observed.add(((va-vb)%3,character((a//p**va*pow(b//p**vb,-1,p)%p,0))))
    result = set(states)
    if not unresolved:
        v_index = split.index(p)+1 if p in split else None
        result = {(v,sgn) for v,sgn in states if (
            sgn*(v[v_index] if v_index is not None else 0)%3,
            sgn*sum(a*b for a,b in zip(v,unit_row))%3) in observed}
    return result,{'prime':p,'exponent':n,'projective_residues':count,'unresolved':unresolved,
                   'character_values':sorted(observed),'remaining':len(result)}


def local_filter(qs, weights, split, states, p, n):
    if p%3==1:
        return split_local_filter(qs,weights,split,states,p,n)
    precision = 3 if p==3 else 1
    m = p**n
    value_modulus = p**precision
    allowed = set()
    count,unresolved = 0,0
    for x,y,z in primitive_charts(rationals_to_primitive(qs),p,m):
        count += 1
        numerator = line_value(weights,(x,y,z))
        denominator = conjugate(numerator)
        a = unit_part(numerator,p,n,precision)
        b = unit_part(denominator,p,n,precision)
        if a is None or b is None:
            unresolved += 1
            continue
        value = reduce_pair(multiply(a,inverse(b,value_modulus)),value_modulus)
        allowed.add(value)
    cubes = cubic_units(p,precision)
    result = set(states)
    if not unresolved:
        result = {(v,sign) for v,sign in states if any(
            reduce_pair(multiply(a,inverse(class_unit(v,split,value_modulus),value_modulus)
                                 if sign==1 else class_unit(v,split,value_modulus)),value_modulus) in cubes
            for a in allowed)}
    return result,{'prime':p,'exponent':n,'projective_residues':count,'unresolved':unresolved,
                   'character_values':sorted(allowed),'remaining':len(result)}


def controls():
    assert inverse((1,1),27)==(0,26)
    assert unit_part((1,-1),3,4,3)==(1,0)
    assert unit_part((2,1),3,4,3)==(1,1)
    assert unit_part((2,0),2,2,1)==(1,0)
    # At a genuine sextic anchor the local class is trivial, including the
    # good denominator chart at 7 where the expression may vanish.
    qs = (1,7**6-1,1)
    weights = line_weights(qs,(Fraction(1,49),Fraction(1,49)))
    for p,n in ((2,4),(3,4),(7,2)):
        candidates,stage = local_filter(qs,weights,[],{((0,),1)},p,n)
        assert stage['projective_residues'] and candidates=={((0,),1)}


def audit(rows, prior, p2, p3, p7, support_bound, focus=False):
    for row,previous in zip(rows,prior):
        key,qs,fs,d0,scale,_,shift = fiber_data(row)
        assert key==previous['fiber']
        if not previous['remaining'] or (focus and (key['F'],key['E'],key.get('arm1'))!=(493,252,[17,14])):
            continue
        weights = line_weights(qs,anchor_bases(row))
        split = previous['basis_split_primes']
        known_anchor = dual_anchor(row,qs,d0,scale,shift)
        sign,witness = orientation(known_anchor,weights,qs,d0)
        delta,anchor_stages = anchor_class(known_anchor[1],d0,fs)
        other_weights = line_weights(qs,known_anchor[0])
        states = {(tuple(v),sgn) for v in previous['remaining'] for sgn in ((sign,) if sign else (-1,1))}
        stages = []
        places = [(2,p2),(3,p3),(7,p7)]
        support = sorted(set().union(*(factors(n) for n in rationals_to_primitive(qs))))
        places.extend((l,2) for l in support if l<=support_bound and l not in (2,3,7))
        for p,n in places:
            if not states:
                break
            states,stage = local_filter(qs,weights,split,states,p,n)
            stages.append(stage)
            if states and delta is not None and stage['unresolved']:
                shifted = {(tuple((a-b)%3 for a,b in zip(v,delta)),sgn) for v,sgn in states}
                shifted,other = local_filter(qs,other_weights,split,shifted,p,n)
                states = {(tuple((a+b)%3 for a,b in zip(v,delta)),sgn) for v,sgn in shifted}
                stage['second_anchor'] = other
        yield {'fiber':key,'initial':previous['remaining'],'orientation_witness':witness,
               'second_anchor_class':delta,'class_witnesses':anchor_stages,'stages':stages,
               'remaining':sorted(states)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--shared',action='store_true')
    parser.add_argument('--focus-493',action='store_true')
    parser.add_argument('--p2',type=int,default=8)
    parser.add_argument('--p3',type=int,default=5)
    parser.add_argument('--p7',type=int,default=3)
    parser.add_argument('--support-bound',type=int,default=17)
    parser.add_argument('--output',type=Path,default=DATA/'sextic_kummer_lines.json')
    args = parser.parse_args()
    assert args.p2>=1 and args.p3>=3 and args.p7>=1 and not (args.shared and args.focus_493)
    controls()
    prior = json.loads((DATA/'dual_class_sieve.json').read_text(encoding='utf-8'))
    results = {}
    keys = [('crossed_pair_directions','rows')]
    if args.shared:
        keys.append(('shared_leg_transpose','fibers'))
    for name,label in keys:
        rows = json.loads((DATA/(name+'.json')).read_text(encoding='utf-8'))[label]
        results[name] = list(audit(rows,prior[name],args.p2,args.p3,args.p7,args.support_bound,args.focus_493))
        print(name,len(results[name]),'new closures',sum(not r['remaining'] for r in results[name]),flush=True)
    records = ',\n'.join('  '+json.dumps(name)+': [\n'+',\n'.join(json.dumps(r,separators=(',',':')) for r in rows)+'\n  ]'
                         for name,rows in results.items())
    settings = {'p2':args.p2,'p3':args.p3,'p7':args.p7,'support_bound':args.support_bound}
    args.output.write_text('{\n  "settings": '+json.dumps(settings)+',\n'+records+'\n}\n',encoding='utf-8')


if __name__ == '__main__':
    main()
