#!/usr/bin/env python3
"""Construct and sieve two signed cubic anchors from independent paired arms."""

import argparse
import json
from fractions import Fraction
from itertools import product
from pathlib import Path

from sympy import primerange

from audit_coupled_cubic_quotient import image, recover
from audit_linked_sixth_product import factors
from audit_shared_leg_transfers import projected_sieve, relation_sieve
from audit_shared_leg_transpose import DATA, audit_group, cube_class_pairs, exact_window, rank_data
from search_conic_pencil import add_points, square_root
from search_elliptic_quadruples import certify_candidate
from sieve_double_square_mw import multiples


def construction(row):
    f,e = row['F'],row['E']
    p,q,k = (int(row[n]) for n in ('P','Q','K'))
    arm,other = row['arm1'],row['arm2']
    for (a,b),(c,d) in product((arm,arm[::-1]),(other,other[::-1])):
        if f*b*d!=e*a*c:
            continue
        scale = Fraction(f,a*c)
        A,B,C,D = a*a,b*b,c*c,d*d
        u,v,w = A*C,B*D,A*D+B*C
        left,right = u*u-v*w,v*v-u*w
        assert (u**3-v**3)*scale**6==k
        assert (A**3+B**3,C**3+D**3)==(p,q)
        assert left**3-right**3==p*q*(u**3-v**3)
        first = image(p,q,k,scale**2*C,-scale**2*B)
        second = image(p,q,k,-scale**2*D,scale**2*A)
        shift = (4*left*right*scale**4,4*(left**3+right**3)*scale**6)
        assert add_points((0,0,16*(p*q*k)**2),first,shift)==second
        return [a,b,c,d],scale,(first,shift,(Fraction(0),Fraction(4*p*q*k)))
    return None


def certify(row, x, y):
    a,b = row['arm1']
    c,d = row['arm2']
    return certify_candidate((row['F'],a*x,b*x,c*y),(d*y,row['E']))


def positive_seeds(row, p, q, k, generators):
    add = lambda a,b: add_points((0,0,16*(p*q*k)**2),a,b)
    negate = lambda pt: (pt[0],-pt[1])
    a,b = [multiples(pt,4,add,negate) for pt in generators[:2]]
    found = []
    for i,j in product((-2,1,4),range(-4,5)):
        point = add(a[i],b[j])
        uv = recover(p,q,k,*point) if point else None
        if not uv:
            continue
        x,y = map(square_root,uv)
        hit = {'index':[i,j],'bases':list(map(str,uv)),'squares':[bool(x),bool(y)]}
        if x and y:
            hit['counterexample'] = certify(row,x,y)
        found.append(hit)
    return found


def additional_direction(row, p, q, k, generators, cubic_hits, fact, primes):
    d = p*q*k
    first,second,torsion = generators
    found = []
    add = lambda a,b: add_points((0,0,16*d*d),a,b)
    negate = lambda pt: (pt[0],-pt[1])
    a,b = [multiples(pt,3,add,negate) for pt in (first,second)]
    combinations = {add(a[i],b[j]):[i,j] for i,j in product(range(-3,4),repeat=2)}
    support = sorted(set().union(*fact))
    p_f,q_f,k_f = fact
    target = tuple((p_f.get(l,0)+2*q_f.get(l,0))%3 for l in support)
    torsion_class = tuple(-sum(f.get(l,0) for f in fact)%3 for l in support)
    zero = (0,)*len(support)
    for hit in cubic_hits:
        uv = tuple(map(Fraction,hit['bases']))
        pt = image(p,q,k,*uv)
        result = {'bases':hit['bases'],'known_combination':combinations.get(pt)}
        if pt not in combinations:
            rel2,wit2 = relation_sieve(d,[first,second,pt],2,primes)
            rel3,wit3 = relation_sieve(d,[first,second,pt,torsion],3,primes)
            result.update(relations_2=sorted(rel2),relations_3=sorted(rel3),
                          relation_stages_2=wit2,relation_stages_3=wit3)
            if len(rel2)==1 or len(rel3)==1:
                result['rank_at_least_3'] = True
                for modulus in (6,12,18,36):
                    _,stages,remain = projected_sieve(row,[first,second,pt,torsion],
                                                     [target,zero,target,torsion_class],modulus,primes)
                    if not remain or modulus==36:
                        result.update(modulus=modulus,group_stages=stages,allowed_classes=len(remain))
                        break
        found.append(result)
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prime-bound',type=int,default=1657)
    parser.add_argument('--index-bound',type=int,default=8)
    parser.add_argument('--lattice',type=Path,default=DATA/'ternary_cubic_lattices.json')
    parser.add_argument('--output',type=Path,default=DATA/'crossed_pair_directions.json')
    args = parser.parse_args()
    primes = tuple(map(int,primerange(5,args.prime_bound+1)))
    base = json.loads((DATA/'moving_sixth_pairs.json').read_text(encoding='utf-8'))['local_fibers']
    def key(row):
        return tuple(row[n] for n in ('F','E','P','Q','K'))
    lattice = {key(r['input']):r['hits'] for r in json.loads(args.lattice.read_text(encoding='utf-8'))['fibers']} if args.lattice.exists() else {}
    result = []
    for row in base:
        constructed = construction(row)
        if not constructed:
            continue
        p,q,k = (int(row[n]) for n in ('P','Q','K'))
        arms,scale,points = constructed
        fact = [factors(n) for n in (p,q,k)]
        classes = cube_class_pairs(fact)
        allowed,stages,relations,witnesses = audit_group(p,q,k,points,classes,primes)
        d0,lower,upper,dims,no_two_torsion = rank_data(fact,relations)
        closed = (not allowed and lower==upper==2 and no_two_torsion and d0!=1
                  and all(len(rel)==1 for rel in relations.values()))
        sizes = exact_window(p,q,k,points,classes,primes,args.index_bound,
                             lambda x,y:certify(row,x,y),bool(allowed))
        positive = positive_seeds(row,p,q,k,points)
        extra = additional_direction(row,p,q,k,points,lattice.get(key(row),()),fact,primes)
        result.append({'input':{n:row[n] for n in ('F','E','P','Q','K','arm1','arm2')},
                       'ordered_arms':arms,'scale':str(scale),'D0':str(d0),
                       'rank_bounds':[lower,upper],'descent_dimensions':dims,
                       'relations':{l:sorted(v) for l,v in relations.items()},
                       'relation_stages':witnesses,'group_stages':stages,
                       'allowed_classes':sorted(allowed),'whole_curve_excluded':closed,
                       'positive_seeds':positive,'index_box':list(sizes[:4]),'lifts':sizes[4],
                       'lattice_readings':extra})
        print(row['F'],row['E'],'rank',lower,upper,'positive',len(positive),
              'mod36',len(allowed),'new directions',sum(r.get('rank_at_least_3',False) for r in extra),flush=True)
    args.output.write_text(json.dumps({'prime_bound':args.prime_bound,'index_bound':args.index_bound,
                                       'uses_lattice_output':bool(lattice),'rows':result},indent=2)+'\n',encoding='utf-8')


if __name__ == '__main__':
    main()
