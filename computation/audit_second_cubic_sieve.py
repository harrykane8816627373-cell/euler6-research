#!/usr/bin/env python3
"""Sieve the rational 3-isogeny class after dividing by three on a sextic fiber."""

import argparse
import json
from fractions import Fraction
from functools import partial
from itertools import product
from pathlib import Path

from sympy import primerange

from audit_dual_class_sieve import fiber_data, primitive_sextic, reduced_points, residue_character
from audit_linked_sixth_product import factors
from audit_sextic_kummer_lines import dual_anchor
from audit_shared_leg_transpose import DATA, allowed_images, multiply
from search_conic_pencil import add_points
from search_elliptic_quadruples import add_mod
from search_extra_cubic_classes import kernel
from sieve_double_square_mw import point_mod
from verify_k3_cubic_rank import cubic_rows


def rational_character(point, d, p, character):
    if point is None:
        return 0
    _,y = point
    value = (y-4*d)%p
    return character((value,0)) if value else -character(((y+4*d)%p,0))%3


def quotient_filter(qs, anchor, d, scale, support, candidates, primes):
    p,q,k = qs
    D = p*q*k
    stages = []
    for l in primes:
        if D%l==0 or not candidates:
            continue
        character = residue_character(l)
        row = [character((prime,0)) for prime in support]
        add = partial(add_mod,a2=0,a4=0,p=l)
        plus = reduced_points(l,16*d*d%l)
        a = point_mod(anchor,l)
        s2,s3 = scale**2%l,scale**3%l
        aims = allowed_images(p,q,D,l,[(x*s2%l,y*s3%l) for x,y in plus])
        inv2,inv3 = pow(s2,-1,l),pow(s3,-1,l)
        acceptable = {None if t is None else (t[0]*inv2%l,t[1]*inv3%l) for t in aims}
        values = set()
        for t in [None]+plus:
            if add(a,multiply(t,3,add)) in acceptable:
                values.add(rational_character(t,d,l,character))
                if len(values)==3:
                    break
        if len(values)==3:
            continue
        keep = {v for v in candidates if sum(a*b for a,b in zip(v,row))%3 in values}
        if keep!=candidates:
            stages.append({'prime':l,'readout':row,'allowed':sorted(values),'remaining':len(keep)})
            candidates = keep
    return candidates,stages


def audit(row, prior, primes):
    key,qs,fs,d0,scale,anchor,shift = fiber_data(row)
    assert key==prior['fiber']
    delta = prior['second_anchor_class']
    residues = {tuple(v) for v,_ in prior['remaining']}
    if not residues or delta is None:
        return {'fiber':key,'unread':sorted(residues),'branches':[],'closed':False}
    _,(x,y) = dual_anchor(row,qs,d0,scale,shift)
    b = -432*d0*d0
    direction = ((x**3+4*b)/(9*x*x),y*(x**3-8*b)/(27*x**3))
    add = partial(add_points,(0,0,16*d0*d0))
    reduced,scale = primitive_sextic(qs,scale)
    matrix,_,columns,_ = cubic_rows(fs)
    candidates = set(kernel(matrix,columns))
    p_fact,q_fact = map(factors,qs[:2])
    beta = tuple((p_fact.get(l,0)+2*q_fact.get(l,0))%3 for l in fs)
    torsion = tuple(fs.values())
    span = {tuple((i*a+j*b)%3 for a,b in zip(beta,torsion))
            for i,j in product(range(3),repeat=2)}
    assert span<=candidates
    branches = []
    for i in range(3):
        alpha = tuple(i*a%3 for a in delta)
        if alpha not in residues:
            continue
        residues.remove(alpha)
        translate = add(anchor,multiply(direction,i,add))
        remaining,stages = quotient_filter(reduced,translate,d0,scale,sorted(fs),candidates,primes)
        branch = {'index':i,'initial':len(candidates),'stages':stages,'remaining':len(remaining),
                  'remaining_in_known_cubic_span':len(remaining&span)}
        if len(remaining)<=9:
            branch['remaining_vectors'] = sorted(remaining)
        branches.append(branch)
    return {'fiber':key,'unread':sorted(residues),'branches':branches,
            'closed':bool(branches) and not residues and all(not b['remaining'] for b in branches)}


def controls():
    # At a genuine point with a 7-denominator, Q=O satisfies the division
    # relation. Its trivial class must be allowed by the reduction at 7.
    p,q,k = 1,7**6-1,1
    D = p*q*k
    u=Fraction(1,7)**2
    a=-4*p*q*u*u,4*p*q*(p-q)*u**3
    keep,_ = quotient_filter((p,q,k),a,D,1,[],{()},(7,13,19))
    assert keep=={()}
    for l in (7,13):
        add = partial(add_mod,a2=0,a4=0,p=l)
        character = residue_character(l)
        points = [None]+reduced_points(l,16%l)
        for a,b in product(points,repeat=2):
            assert rational_character(add(a,b),1,l,character)==(
                rational_character(a,1,l,character)+rational_character(b,1,l,character))%3


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prime-bound',type=int,default=997)
    p.add_argument('--focus-493',action='store_true')
    p.add_argument('--input',type=Path,default=DATA/'sextic_kummer_lines.json')
    p.add_argument('--output',type=Path,default=DATA/'second_cubic_sieve.json')
    args = p.parse_args()
    controls()
    source = json.loads(args.input.read_text(encoding='utf-8'))
    primes = tuple(int(l) for l in primerange(7,args.prime_bound+1) if l%3==1)
    out = {}
    for name,label in [('crossed_pair_directions','rows'),('shared_leg_transpose','fibers')]:
        if name not in source or (args.focus_493 and name!='crossed_pair_directions'):
            continue
        rows = json.loads((DATA/(name+'.json')).read_text(encoding='utf-8'))[label]
        def key(r):
            t=r.get('input',r)
            return tuple((k,tuple(t[k]) if isinstance(t[k],list) else t[k]) for k in ('F','E','h','arm1','arm2') if k in t)
        read = {key(r['fiber']):r for r in source[name] if r['remaining']}
        data = [audit(r,read[key(r)],primes) for r in rows if key(r) in read and
                (not args.focus_493 or (r['input']['F']==493 and r['input']['arm1']==[17,14]))]
        out[name] = data
        print(name,'examined',len(data),'closed',sum(row['closed'] for row in data),flush=True)
    records = ',\n'.join('  '+json.dumps(name)+': [\n'+',\n'.join(json.dumps(r,separators=(',',':')) for r in rows)+'\n  ]'
                         for name,rows in out.items())
    args.output.write_text('{\n  "prime_bound": '+str(args.prime_bound)+',\n'+records+'\n}\n',encoding='utf-8')


if __name__ == '__main__':
    main()
