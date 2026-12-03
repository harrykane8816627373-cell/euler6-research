#!/usr/bin/env python3
"""Search primitive cubic seeds with three simultaneous support lattices."""

import argparse
import json
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path

from sympy import Matrix, integer_nthroot, isprime
from sympy.ntheory.residue_ntheory import nthroot_mod

from audit_coupled_cubic_quotient import image, recover
from audit_linked_sixth_product import factors
from search_conic_pencil import square_root
from search_elliptic_quadruples import certify_candidate
from sieve_gaussian_ratio_lattices import ceil_div


DATA = Path(__file__).with_name('data')


def support_conditions(coefficients, use):
    fact = [factors(abs(a)) for a in coefficients]
    conditions = []
    for p in sorted(set().union(*fact)):
        valuations = [row.get(p,0) for row in fact]
        active = [i for i,e in enumerate(valuations) if e]
        if p==3 or len(active)!=1 or valuations[active[0]]>=3:
            continue
        assert isprime(p)
        index = active[0]
        i,j = [t for t in range(3) if t!=index]
        exponent = valuations[index]
        m = p**exponent
        a,b = coefficients[i],coefficients[j]
        target = -b*pow(a,-1,p)%p
        roots = [int(r) for r in nthroot_mod(target,3,p,all_roots=True)]
        assert len(roots)==(gcd(3,p-1) if pow(target,(p-1)//gcd(3,p-1),p)==1 else 0)
        if exponent==2:
            roots = [(r-p*((a*r**3+b)//p)*pow(3*a*r*r,-1,p))%m for r in roots]
        assert all((a*r**3+b)%m==0 for r in roots)
        if not roots:
            return [(m,i,j,roots)]
        conditions.append((m,i,j,roots))
    selected = []
    for item in sorted(conditions,key=lambda row:Fraction(row[0],len(row[3])),reverse=True):
        if len(item[3])*prod(len(row[3]) for row in selected)<=use:
            selected.append(item)
    return selected


def refine(basis, m, i, j, root):
    readout = [row[i]-root*row[j] for row in basis]
    pivot = next(k for k,a in enumerate(readout) if gcd(a,m)==1)
    inv = pow(readout[pivot],-1,m)
    row = basis[pivot]
    result = []
    for k, old in enumerate(basis):
        if k==pivot:
            result.append(tuple(m*a for a in old))
        else:
            step = readout[k]*inv%m
            result.append(tuple(a-step*b for a,b in zip(old,row)))
    return result


def reduced_lattices(conditions):
    modulus = prod(m for m,_,_,_ in conditions)
    for roots in product(*(row[3] for row in conditions)):
        basis = [(1,0,0),(0,1,0),(0,0,1)]
        for (m,i,j,_),root in zip(conditions,roots):
            basis = refine(basis,m,i,j,root)
        try:
            matrix = Matrix(basis).lll()
        except AssertionError:
            matrix = Matrix(exact_lll(basis))
        assert abs(matrix.det())==modulus
        basis = [tuple(map(int,row)) for row in matrix.tolist()]
        assert all((row[i]-root*row[j])%m==0 for row in basis
                   for (m,i,j,_),root in zip(conditions,roots))
        yield basis


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def gram_schmidt(basis):
    orthogonal, norms, projections = [], [], []
    for v in basis:
        line = [Fraction(dot(v,w),norm) for w,norm in zip(orthogonal,norms)]
        w = [a-sum(mu*b for mu,b in zip(line,col)) for a,col in zip(v,zip(*orthogonal))] if line else list(v)
        orthogonal.append(w)
        norms.append(dot(w,w))
        projections.append(line)
    return norms,projections


def exact_lll(basis):
    basis = list(basis)
    i = 1
    while i<len(basis):
        norms, projections = gram_schmidt(basis)
        for j in range(i-1,-1,-1):
            mu = projections[i][j]
            nearest = (2*mu.numerator+mu.denominator)//(2*mu.denominator)
            if nearest:
                basis[i] = tuple(a-nearest*b for a,b in zip(basis[i],basis[j]))
                norms, projections = gram_schmidt(basis)
        if norms[i]>=(Fraction(3,4)-projections[i][i-1]**2)*norms[i-1]:
            i += 1
        else:
            basis[i-1],basis[i] = basis[i],basis[i-1]
            i = max(1,i-1)
    return basis


def integer_zeros(coefficients, lo, hi):
    """Find every integer zero on an interval by splitting at critical points."""
    a,b,c,d = coefficients
    if not (a or b or c):
        return range(lo,hi+1) if d==0 else ()
    cuts = {lo,hi}
    if a:
        discriminant = b*b-3*a*c
        if discriminant>=0:
            root = isqrt(discriminant)
            for s in (root,root+1,-root,-root-1):
                split = (-b+s)//(3*a)
                cuts.update((split,split+1))
    elif b:
        split = -c//(2*b)
        cuts.update((split,split+1))
    cuts = sorted({n for n in cuts if lo<=n<=hi})

    def value(n):
        return ((a*n+b)*n+c)*n+d

    roots = {n for n in cuts if value(n)==0}
    for left,right in zip(cuts,cuts[1:]):
        low,high = value(left),value(right)
        if high*low>=0:
            continue
        while right-left>1:
            mid = (left+right)//2
            actual = value(mid)
            if not actual:
                roots.add(mid)
                break
            if actual*low>0:
                left = mid
            else:
                right = mid
    return sorted(roots)


def lattice_box(basis, height, equation=None, counts=None):
    """Enumerate a containing Euclidean ball exactly, then filter the box."""
    norms, projections = gram_schmidt(basis)
    coords = [0,0,0]

    def visit(i, budget):
        center = sum((coords[j]*projections[j][i] for j in range(i+1,3)),Fraction(0))
        a,b = center.numerator,center.denominator
        radius = isqrt(int(Fraction(b*b*budget,norms[i])))
        lo,hi = ceil_div(-radius-a,b),(radius-a)//b
        if i==0:
            direction,second,third = basis
            start = [coords[1]*s+coords[2]*t for s,t in zip(second,third)]
            if not start[2] and not direction[2]:
                return
            if counts is not None:
                counts['integer_slots'] += max(0,hi-lo+1)
            if equation and hi-lo>=24:
                terms = list(zip(equation,direction,start))
                cubic = (sum(k*x**3 for k,x,y in terms),3*sum(k*x*x*y for k,x,y in terms),
                         3*sum(k*x*y*y for k,x,y in terms),sum(k*y**3 for k,x,y in terms))
                if any(cubic):
                    indices = integer_zeros(cubic,lo,hi)
                else:
                    assert not any(start)
                    indices = [n for n in (-1,1) if lo<=n<=hi]
                if counts is not None:
                    counts['long_lines'] += 1
            else:
                indices = range(lo,hi+1)
            for n in indices:
                a,b,c = (v+n*s for v,s in zip(start,direction))
                if 0<c<=height and 0<abs(a)<=height and 0<abs(b)<=height and gcd(a,b,c)==1:
                    yield a,b,c
            return
        for n in range(lo,hi+1):
            coords[i] = n
            yield from visit(i-1,budget-norms[i]*(n+center)**2)

    yield from visit(2,3*height*height)


def primitive_coefficients(p,q,k):
    common = gcd(p,q,k)
    # Extract individual cubes and keep scales to recover the original coordinates.
    result, scales = [], []
    for value in (p//common,q//common,-k//common):
        fact = factors(abs(value))
        scale = prod(p**(e//3) for p,e in fact.items())
        result.append(value//scale**3)
        scales.append(scale)
    return result,scales


def run_fiber(row, cap, budget, max_lattices):
    p,q,k = (int(row[key]) for key in ('P','Q','K'))
    coeffs,scales = primitive_coefficients(p,q,k)
    a,b,c = coeffs
    conditions = support_conditions(coeffs,max_lattices)
    lattice_count = prod(len(row[3]) for row in conditions)
    determinant = prod(row[0] for row in conditions)
    height = min(cap,max(1,int(integer_nthroot(determinant*budget//max(1,lattice_count),3)[0])))
    checked = 0
    counts = {'integer_slots':0,'long_lines':0}
    hits = []
    for basis in reduced_lattices(conditions):
        for x,y,z in lattice_box(basis,height,coeffs,counts):
            # A non-unit in either active coordinate cannot be primitive on the curve.
            if any(gcd((x,y,z)[i],m)>1 for m,i,_,_ in conditions):
                continue
            checked += 1
            if a*x**3+b*y**3+c*z**3:
                continue
            u,v = Fraction(x*scales[2],z*scales[0]),Fraction(y*scales[2],z*scales[1])
            point = image(p,q,k,u,v)
            left,right = square_root(u),square_root(v)
            if u>0 and v>0:
                assert recover(p,q,k,*point)==(u,v)
            hit = {'coordinates':[x,y,z],'bases':list(map(str,(u,v))),
                   'signs':[u>0,v>0],'squares':[bool(left),bool(right)]}
            if left and right and 'F' in row:
                i,j = row['arm1']
                s,t = row['arm2']
                hit['counterexample'] = certify_candidate((row['F'],i*left,j*left,s*right),
                                                          (t*right,row['E']))
            hits.append(hit)
    return {'input':row,'coefficients':coeffs,'coordinate_scales':scales,'height':height,
            'determinant':str(determinant),'lattices':lattice_count,'conditions':conditions,
            'checked':checked,'enumeration':counts,'hits':hits}


def controls():
    # A genuine denominator and a support prime attached to the left arm.
    p,q,k = 11,5,11*2**3+5*3**3
    result = run_fiber({'P':p*7**3,'Q':q*7**3,'K':k},80,20000,128)
    assert any(row['bases']==['2/7','3/7'] for row in result['hits'])
    conditions = support_conditions((11,5,-223),128)
    height = 14
    actual = [v for basis in reduced_lattices(conditions) for v in lattice_box(basis,height)]
    direct = {v for v in product(range(-height,height+1),repeat=3)
              if v[0] and v[1] and v[2]>0 and gcd(*v)==1
              and all(any((v[i]-r*v[j])%m==0 for r in roots) for m,i,j,roots in conditions)}
    assert set(actual)==direct
    for coefficients in product(range(-2,3),repeat=4):
        want = [n for n in range(-18,17) if not sum(c*n**(3-i) for i,c in enumerate(coefficients))]
        assert list(integer_zeros(coefficients,-18,16))==want


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--budget',type=int,default=80000)
    p.add_argument('--cap',type=int,default=10**12)
    p.add_argument('--lattices',type=int,default=243)
    p.add_argument('--f',type=int)
    p.add_argument('--output',type=Path,default=DATA/'ternary_cubic_lattices.json')
    args = p.parse_args()
    controls()
    source = json.loads((DATA/'moving_sixth_pairs.json').read_text(encoding='utf-8'))['local_fibers']
    results = []
    for row in source:
        if args.f is not None and row['F']!=args.f:
            continue
        source_row = {name:row[name] for name in ('F','E','P','Q','K','arm1','arm2')}
        result = run_fiber(source_row,args.cap,args.budget,args.lattices)
        print(row['F'],row['E'],result['height'],result['lattices'],result['checked'],
              'hits',result['hits'],flush=True)
        results.append(result)
    args.output.write_text(json.dumps({'budget':args.budget,'cap':args.cap,'max_lattices':args.lattices,
                                       'fibers':results},indent=2)+'\n',encoding='utf-8')


if __name__ == '__main__':
    main()
