#!/usr/bin/env python3
"""Search 3-isogeny classes outside two certified shared or crossed directions."""

import argparse
import json
from itertools import product
from math import prod
from pathlib import Path

from audit_linked_sixth_product import factors
from audit_shared_leg_transpose import DATA
from search_ternary_cubic_lattices import run_fiber
from verify_k3_cubic_rank import cubic_rows


def kernel(matrix, columns):
    rows = [list(row) for row in matrix]
    pivots = []
    for j in range(columns):
        i = len(pivots)
        k = next((k for k in range(i,len(rows)) if rows[k][j]),None)
        if k is None:
            continue
        rows[i],rows[k] = rows[k],rows[i]
        pivot = [a*pow(rows[i][j],-1,3)%3 for a in rows[i]]
        rows[i] = pivot
        for k,row in enumerate(rows):
            if k!=i and row[j]:
                rows[k] = [(a-row[j]*b)%3 for a,b in zip(row,pivot)]
        pivots.append(j)
    free = [j for j in range(columns) if j not in pivots]
    for values in product(range(3),repeat=len(free)):
        vector = [0]*columns
        for j,a in zip(free,values):
            vector[j] = a
        for pivot,row in zip(pivots,rows):
            vector[pivot] = -sum(row[j]*vector[j] for j in free)%3
        assert all(sum(a*b for a,b in zip(vector,row))%3==0 for row in matrix)
        yield tuple(vector)


def coefficient_partition(fs, vector):
    a,b,c = 1,1,1
    for (p,e),v in zip(sorted(fs.items()),vector):
        if v==0:
            c *= p**e
        elif v==e:
            a *= p**e
        else:
            assert v==2*e%3
            b *= p**e
    return a,b,c


def extra_covers(row, *, all_partitions=False):
    fact = [factors(int(row[k])) for k in ('P','Q','K')]
    support = sorted(set().union(*fact))
    fs = {l:sum(f.get(l,0) for f in fact)%3 for l in support}
    fs = {l:e for l,e in fs.items() if e}
    beta = tuple((fact[0].get(l,0)+2*fact[1].get(l,0))%3 for l in fs)
    assert all((fact[0].get(l,0)+2*fact[1].get(l,0))%3==0 for l in set(support)-fs.keys())
    torsion = tuple(fs.values())
    span = {tuple((i*a+j*b)%3 for a,b in zip(beta,torsion))
            for i,j in product(range(3),repeat=2)}
    assert len(span)==9
    matrix,_,columns,_ = cubic_rows(fs)
    candidates = set(kernel(matrix,columns))
    assert span<=candidates
    while candidates-span:
        vector = min(candidates-span)
        batch = {tuple((sign*a+b)%3 for a,b in zip(vector,s)) for sign in (1,-1) for s in span}
        assert len(batch)==18 and batch<=candidates
        candidates -= batch
        pairs = [(coefficient_partition(fs,v),v) for v in batch]
        partitions = {}
        for coefficients, rep in sorted(pairs,key=lambda item:(max(item[0]),item)):
            partitions.setdefault(tuple(sorted(coefficients)),(coefficients,rep))
        representatives = list(partitions.values()) if all_partitions else [next(iter(partitions.values()))]
        for (p,q,k),rep in representatives:
            assert p*q*k==prod(l**e for l,e in fs.items())
            yield rep,{'P':p,'Q':q,'K':k}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--budget',type=int,default=7000)
    p.add_argument('--focus-493',action='store_true')
    p.add_argument('--lattice-limit',type=int,default=243)
    p.add_argument('--output',type=Path,default=DATA/'new_cubic_classes.json')
    args = p.parse_args()
    base = json.loads((DATA/'moving_sixth_pairs.json').read_text(encoding='utf-8'))['local_fibers']
    shared = {'F':317,'E':84,'h':294,'P':317**6+294**6,'Q':84**6+294**6,'K':317**6-84**6}
    tested = [shared]+[r for r in base if r['F']==493 and tuple(r['arm1']) in ((17,14),(21,17))]
    assert len(tested)==3
    if args.focus_493:
        tested = [r for r in tested if r.get('arm1')==[17,14]]
    result = []
    for row in tested:
        data = []
        for vector,cover in extra_covers(row,all_partitions=args.focus_493):
            reading = run_fiber(cover,10**12,args.budget,args.lattice_limit)
            data.append({'class_vector':vector,**reading})
            print(row['F'],row['E'],cover,'height',reading['height'],'tested',reading['checked'],
                  'hits',reading['hits'],flush=True)
        result.append({'fiber':{k:row[k] for k in ('F','E','P','Q','K','h','arm1','arm2') if k in row},'covers':data})
    args.output.write_text(json.dumps({'budget':args.budget,'lattice_limit':args.lattice_limit,
                                      'fibers':result},indent=2)+'\n',encoding='utf-8')


if __name__ == '__main__':
    main()
